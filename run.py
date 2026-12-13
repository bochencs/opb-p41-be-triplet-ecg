import os
os.environ['VECLIB_MAXIMUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import ctypes as ct
import time
import sys
import numpy as np
import scipy.linalg as la

lib = ct.CDLL('./ecg.so')
threads = min(8,max(1,int(os.getenv('WORKERS', '4'))))
lib.compute.restype = None


def matrix(mode, spin, left, right=None, grad=None, shift=0.):
    triangular = right is None
    left = np.ascontiguousarray(left, dtype=float)
    right = left if triangular else np.ascontiguousarray(right, dtype=float)
    overlap = np.empty((len(left), len(right)))
    ham = np.empty_like(overlap)
    lib.compute(mode, spin, len(left), len(right),
                *(ct.c_void_p(arr.ctypes.data) for arr in (left, right, overlap, ham)),
                threads, int(triangular), ct.c_void_p(grad.ctypes.data if grad is not None else 0), ct.c_double(shift))
    return overlap, ham


def sample(rng, name, count):
    vals = np.zeros((count, 11))
    vals[:, :4] = np.exp(rng.normal(np.log([3, 7, .32, .1]), [1.1, 1.6, 1.1, 1.2], (count, 4)))
    if name.startswith('he'):
        vals[:, 2] *= 5
    if name in ['s', 'p3']:
        vals[:, 3] *= .34
    if name == 'a':
        vals[:, 2] *= .53
    for pos, (row, col) in enumerate(zip(*np.tril_indices(4, -1)), 4):
        if name.startswith('he') and col < 2:
            continue
        vals[:, pos] = vals[:, row] * np.exp(rng.normal(-3, 2, count)) * (rng.random(count) < .57)
    vals[:, 10] = 2 if name == 'a' else 3
    if name == 'd':
        vals[rng.random(count) < .48, 10] = 2
    return vals


def trial(rng, name, basis, count):
    cand = sample(rng, name, count)
    if len(basis):
        size = count*4//5
        base = basis[rng.integers(len(basis), size=size)].copy()
        prob = rng.uniform(.08, .8, (size, 1))
        select = rng.random((size, 10)) < prob
        select[np.arange(size), rng.integers(10, size=size)] = True
        values = base[:, :10]
        change = np.exp(rng.normal(size=values.shape)*rng.uniform(.12, 1.4, (size, 1)))
        values[select] *= change[select]
        reset = select & ((rng.random(values.shape) < .23) | (values == 0))
        values[reset] = cand[:size, :10][reset]
        cand[:size] = base
    return cand


def solve(overlap, ham, roots=1):
    norm = 1/np.sqrt(np.diag(overlap))
    scale = np.outer(norm, norm)
    energy, coeff = la.eigh(ham*scale, overlap*scale, subset_by_index=[0, roots-1])
    return energy, norm[:, None]*coeff


def grow(name, limit, rounds):
    mode = {'he':0,'hep':1,'be':0,'bep':1,'p':1,'p3':1,'s':0,'a':3,'d':2}[name]
    spin = 2 if name.startswith('he') else 0 if name.startswith('be') else 1
    rng = np.random.default_rng(431+sum(map(ord, name)))
    basis = np.empty((0, 11))
    if os.path.exists(name+'.npy'):
        basis = np.load(name+'.npy')
    overlap, ham = matrix(mode, spin, basis)
    start = time.time()
    for step in range(rounds):
        size = len(basis)
        count = min(128, max(48, size//4))
        cand = trial(rng, name, basis, count)
        block, kinetic = matrix(mode, spin, cand)
        cross, coupling = matrix(mode, spin, cand, basis)
        if not size:
            best = np.argmin(kinetic.diagonal()/block.diagonal())
            basis = cand[[best]]
            overlap, ham = matrix(mode, spin, basis)
            continue
        roots = 2 if name == 'p3' and size > 5 else 1
        energy, coeff = solve(overlap, ham, roots)
        shift = min(energy[0] - .001, -2.18 if spin == 2 else -14.68)
        chol = la.cho_factor(ham-shift*overlap)
        residual = coupling-shift*cross
        proj = la.cho_solve(chol, residual.T)
        gram = kinetic-shift*block-residual@proj
        drive = coupling@coeff-(cross@coeff)*energy
        if roots == 2:
            drive[:, 0] *= .45
        chosen = []
        for iteration in range(min(count//6, 1+size//6)):
            diag = gram.diagonal()
            score = np.sum(drive**2, axis=1)/np.maximum(diag, 1e-100)
            score[diag < 1e-8*(kinetic-shift*block).diagonal()] = -1
            best = np.argmax(score)
            if score[best] <= 1e-16:
                break
            chosen.append(best)
            vec = gram[:, best]/diag[best]
            drive -= np.outer(vec, drive[best])
            gram -= np.outer(vec, gram[best])
            gram[best, best] = -1
        pick = np.array(chosen, dtype=int)
        basis = np.vstack((basis, cand[pick]))
        def join(old, side, square):
            return np.block([[old, side[pick].T], [side[pick], square[np.ix_(pick, pick)]]])
        overlap = join(overlap, cross, block)
        ham = join(ham, coupling, kinetic)
        if len(basis) > limit:
            energy, coeff = solve(overlap, ham, roots)
            inv = la.cho_solve(la.cho_factor(ham-(energy[0]-.001)*overlap), np.eye(len(basis)))
            loss = np.sum(coeff**2, axis=1)/inv.diagonal()
            keep = np.sort(np.argsort(loss)[-limit:])
            basis = basis[keep]
            overlap = overlap[np.ix_(keep, keep)]
            ham = ham[np.ix_(keep, keep)]
        if step%20 == 0 or step == rounds-1:
            print(name, step, size, *energy, round(time.time()-start, 2), flush=True)
            np.save(name, basis)


if __name__ == '__main__':
    grow(sys.argv[1], *map(int, sys.argv[2:]))
