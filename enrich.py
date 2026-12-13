from expand import positive, propose
from refine import pack, unpack
from run import np, matrix, solve, la, time, sys, sample


def select(gram, diagonal, rhs, count):
    chosen = []
    for _ in range(count):
        diag = gram.diagonal()
        score = np.sum(rhs**2,axis=1)/np.maximum(diag,1e-100)
        score[diag<2e-9*diagonal] = -1
        best = np.argmax(score)
        if score[best]<=0:
            break
        chosen.append(best)
        vec = gram[:,best]/diag[best]
        rhs -= np.outer(vec,rhs[best])
        gram -= np.outer(vec,gram[best])
        gram[best,best] = -1
    return np.array(chosen,dtype=int)


def enrich(name, path, target, output, source='', seed=18):
    mode = {'s':0,'p':1,'d':2,'a':3,'be':0,'bep':1,'hep':1,'he':0}[name]
    spin = 0 if name.startswith('be') else 2 if name.startswith('he') else 1
    rng = np.random.default_rng(seed+mode+target)
    initial = np.load(path+'.npy')
    size = len(initial)
    basis = np.zeros((target,11))
    basis[:size] = initial
    overlap = np.empty((target,target))
    ham = np.empty_like(overlap)
    overlap[:size,:size],ham[:size,:size] = matrix(mode,spin,initial)
    start = time.time()
    drive = np.empty(target)
    if source:
        src = np.load(source+'.npy')
        ref, vector = solve(*matrix(int(mode!=1),spin,src))
        def field(block):
            if mode==1:
                return matrix(4,spin,block,src)[0]@vector[:,0]
            return matrix(mode+3 if mode else 4,spin,src,block)[0].T@vector[:,0]
        drive[:size] = field(initial)
    while True:
        ov, hh = overlap[:size,:size], ham[:size,:size]
        roots = 2 if name=='p' else 1
        if not source:
            levels, coef = solve(ov,hh,roots)
            shift = levels[0]-.002
            value = levels
        else:
            shift = ref[0]+(.055 if spin==1 and mode!=1 else 0.)
            system = hh-shift*ov
            norm = np.diag(ov)**-.5
            factor = la.lu_factor(system*np.outer(norm,norm))
            def inverse(rhs):
                return norm[:,None]*la.lu_solve(factor,norm[:,None]*rhs)
            coef = inverse(drive[:size,None])
            value = [2*drive[:size]@coef[:,0]]
        print(name,size,*value,round(time.time()-start,2),flush=True)
        np.save(output,basis[:size])
        if size>=target:
            break
        batch = min(96,target-size)
        count = 384
        weights = np.sqrt(abs(np.diag(hh-shift*ov)))*np.linalg.norm(coef,axis=1)
        cand = sample(rng,name,count) if spin==2 else propose(rng,name,basis[:size],weights,count)
        if source:
            subset = rng.choice(len(src),count//4,replace=False)
            extra = src[subset].copy()
            extra[:,10] = 2 if mode==3 else 3
            if mode==2:
                extra[:,10] = rng.integers(0,4,len(extra))
            if mode==3:
                extra[:,10] = rng.integers(0,3,len(extra))
            if mode==0:
                radial = unpack(extra)
                scale = rng.uniform(.65,1.35,(len(extra),1))
                radial[:,3,:] *= scale
                radial[:,:,3] *= scale
                extra = pack(radial,extra[:,10])
            cand[:len(extra)] = extra
        if spin==2:
            cand[:,0:2] = 1
            cand[:,4:9] = 0
        block, kinetic = matrix(mode,spin,cand)
        cross, coupling = matrix(mode,spin,cand,basis[:size])
        residual = coupling-shift*cross
        if source:
            added = field(cand)
            deriv = added[:,None]-residual@coef
            proj = inverse(residual.T)
        else:
            deriv = coupling@coef-(cross@coef)*levels
            proj = positive(hh-shift*ov,residual.T)
        gram = kinetic-shift*block-residual@proj
        pick = select(gram,(kinetic-shift*block).diagonal(),deriv,batch)
        if not len(pick):
            raise ArithmeticError('No independent candidates')
        dest = slice(size,size+len(pick))
        basis[dest] = cand[pick]
        if source:
            drive[dest] = added[pick]
        for full, side, tile in [(overlap,cross,block),(ham,coupling,kinetic)]:
            full[dest,:size] = side[pick]
            full[:size,dest] = side[pick].T
            full[dest,dest] = tile[np.ix_(pick,pick)]
        size += len(pick)


if __name__=='__main__':
    enrich(sys.argv[1],sys.argv[2],int(sys.argv[3]),*sys.argv[4:])
