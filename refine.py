from run import matrix, solve, np, la, sys, time
from scipy.optimize import minimize

lower = np.tril_indices(4)
off = np.tril_indices(4, -1)
diag = np.arange(4)


def unpack(basis):
    array = np.zeros((len(basis), 4, 4))
    array[:, *off] = -basis[:, 4:10]
    array += array.transpose(0, 2, 1).copy()
    array[:, diag, diag] = basis[:, :4]-array.sum(axis=2)
    return array


def pack(array, labels):
    return np.column_stack((array.sum(axis=2), -array[:, *off], labels))


def evaluate(mode, spin, basis, shift, weights):
    size = len(basis)
    jac = np.zeros((size, size, 20))
    overlap, ham = matrix(mode, spin, basis, grad=jac, shift=shift)
    energy, coeff = solve(overlap, ham, len(weights))
    density = (coeff*weights)@coeff.T
    density *= 2
    density[np.diag_indices(size)] *= .5
    grad = np.einsum('ij,ijk->ik', density, jac[:, :, :10])+np.einsum('ij,ijk->jk', density, jac[:, :, 10:])
    full = np.zeros((size, 4, 4))
    full[:, *lower] = grad
    full += full.transpose(0, 2, 1).copy()
    return energy, full


def test():
    rng = np.random.default_rng(5)
    archive = np.load('basis.npz')
    for mode, name in enumerate(['trace','diffuse','dplus','aplus']):
        basis = archive[name][:12]
        array = unpack(basis)
        delta = rng.normal(size=array.shape)*.001
        delta += delta.transpose(0, 2, 1).copy()
        def value(step):
            return solve(*matrix(mode, 1, pack(array+step*delta, basis[:,10])))[0][0]
        energy, grad = evaluate(mode, 1, basis, value(0), [1])
        print(name, energy, (value(.0001)-value(-.0001))/.0002, np.sum(grad*delta)/2)


def refine(name, count, steps=65, fixed_shift=False):
    mode = {'s':0,'p':1,'p3':1,'d':2,'a':3,'be':0,'bep':1}[name]
    spin = 0 if name.startswith('be') else 1
    basis = np.load(name+'.npy')
    start = time.time()
    for cycle in range(count):
        overlap, ham = matrix(mode, spin, basis)
        roots = 2 if name == 'p3' else 1
        energy, coeff = solve(overlap, ham, roots)
        chol = np.linalg.cholesky(unpack(basis))
        amplitude = np.abs(coeff[:,-1])*np.sqrt(abs(np.diag(ham-energy[-1]*overlap)))
        scale = np.clip(amplitude/np.median(amplitude), .25, 1000)[:,None,None]
        def transform(flat):
            change = np.zeros_like(chol)
            change[:, *lower] = flat.reshape(-1, 10)
            change /= scale
            change[:, diag, diag] = np.exp(change[:, diag, diag])
            new = chol@change
            return pack(new@new.transpose(0,2,1), basis[:,10]), new, change
        def objective(flat):
            trial, new, change = transform(flat)
            current = energy[-1] if fixed_shift else solve(*matrix(mode, spin, trial), roots)[0][-1]
            levels, grad = evaluate(mode, spin, trial, current, [0,1] if roots==2 else [1])
            deriv = chol.transpose(0,2,1)@grad@new/scale
            deriv[:, diag, diag] *= change[:, diag, diag]
            return (levels[-1]-energy[-1])*1e6, deriv[:, *lower].ravel()*1e6
        result = minimize(objective, np.zeros(len(basis)*10), jac=True, method='L-BFGS-B', options={'maxiter':steps, 'maxcor':15 if steps==25 else 30})
        basis = transform(result.x)[0]
        print(name, cycle, len(basis), energy[-1]+result.fun*1e-6, result.nfev, round(time.time()-start,2), flush=True)
        np.save(name, basis)


if __name__ == '__main__':
    if len(sys.argv)==1:
        test()
    else:
        refine(sys.argv[1], int(sys.argv[2]))
