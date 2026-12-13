from refine import unpack, pack
from run import np, la, time, matrix, solve, sample, sys


def positive(system, rhs):
    norm = np.diag(system)**-.5
    scaled = system*np.outer(norm,norm)
    scale = norm if rhs.ndim==1 else norm[:,None]
    return scale*la.cho_solve(la.cho_factor(scaled),rhs*scale)


def propose(rng, name, basis, coeff, count):
    prob = np.abs(coeff)**.45
    ids = rng.choice(len(basis), count, p=prob/prob.sum())
    base = basis[ids].copy()
    array = unpack(base)
    chol = np.linalg.cholesky(array)
    change = rng.normal(size=array.shape)*rng.uniform(.02,.38,(count,1,1))
    change *= rng.random(array.shape)<rng.uniform(.05,.6,(count,1,1))
    change = np.tril(change)
    diag = np.arange(4)
    change[:,diag,diag] = np.exp(change[:,diag,diag])
    new = chol@change
    cand = pack(new@new.transpose(0,2,1),base[:,10])
    for idx in range(count//2):
        first = rng.integers(4)
        second = rng.integers(first+1)
        vec = np.eye(4)[first]
        if first!=second:
            vec -= np.eye(4)[second]
        mag = 1/np.linalg.norm(la.solve_triangular(chol[idx],vec,lower=True))**2
        new[idx] = array[idx]+np.outer(vec,vec)*mag*np.expm1(rng.normal(.4,1.35))
    cand[:count//2] = pack(new[:count//2],base[:count//2,10])
    cand[-count//8:] = sample(rng,name,count//8)
    return cand


def extend(name, limit, output, source='', batch=24, factor=5):
    mode = {'s':0,'p':1,'p3':1,'a':3,'d':2,'be':0,'bep':1}[name]
    spin = 0 if name.startswith('be') else 1
    rng = np.random.default_rng(978+limit+mode)
    basis = np.load(name+'.npy')
    if name=='p' and not source:
        basis = np.vstack((basis,np.load('p3.npy')))
    if source:
        initial = np.load(source+'.npy')
        ref, vector = solve(*matrix(0 if mode==1 else 1,spin,initial))
        def rhs(block):
            if mode==1:
                return matrix(4,spin,block,initial)[0]@vector[:,0]
            return matrix(mode+3 if mode else 4,spin,initial,block)[0].T@vector[:,0]
        drive = rhs(basis)
    overlap, ham = matrix(mode, spin, basis)
    start = time.time()
    while True:
        size = len(basis)
        if source:
            shift = ref[0]+(.045 if spin else 0.)
            coeff = positive(ham-shift*overlap,drive)[:,None]
            value = [2*drive@coeff[:,0]]
        else:
            value, coeff = solve(overlap,ham,2 if name=='p' else 1)
            shift = value[0]-.005
        if size>=limit or (size-len(np.load(name+'.npy')))%120==0:
            print(name,size,*value,round(time.time()-start,2),flush=True)
            np.save(output,basis)
        if size>=limit:
            break
        norm = np.sqrt(np.diag(ham-shift*overlap))
        cand = propose(rng,name,basis,norm*np.linalg.norm(coeff,axis=1),batch*factor)
        block, kinetic = matrix(mode,spin,cand)
        cross, coupling = matrix(mode,spin,cand,basis)
        residual = coupling-shift*cross
        gram = kinetic-shift*block-residual@positive(ham-shift*overlap,residual.T)
        if source:
            added = rhs(cand)
            deriv = added[:,None]-residual@coeff
        else:
            deriv = coupling@coeff-(cross@coeff)*value
        chosen = []
        for _ in range(min(batch,limit-size)):
            diag = gram.diagonal()
            score = np.sum(deriv**2,axis=1)/np.maximum(diag,1e-100)
            score[diag<1e-9*(kinetic-shift*block).diagonal()] = -1
            best = np.argmax(score)
            if score[best]<=0:
                break
            chosen.append(best)
            vec = gram[:,best]/diag[best]
            deriv -= np.outer(vec,deriv[best])
            gram -= np.outer(vec,gram[best])
            gram[best,best] = -1
        pick = np.array(chosen)
        basis = np.vstack((basis,cand[pick]))
        if source:
            drive = np.r_[drive,added[pick]]
        def join(old, side, square):
            return np.block([[old,side[pick].T],[side[pick],square[np.ix_(pick,pick)]]])
        overlap = join(overlap,cross,block)
        ham = join(ham,coupling,kinetic)


if __name__=='__main__':
    extend(sys.argv[1],int(sys.argv[2]),*sys.argv[3:])
