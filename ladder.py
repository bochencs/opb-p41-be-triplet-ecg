from run import matrix, np, la, solve, sys
from expand import positive


def normalized(mode, spin, basis):
    overlap, ham = matrix(mode, spin, basis)
    norm = np.diag(overlap)**-.5
    return overlap*np.outer(norm,norm), ham*np.outer(norm,norm), norm


def near(overlap,ham,shifts):
    energies, vectors = [], []
    for shift in shifts:
        factor = la.lu_factor(ham-shift*overlap)
        vec = np.ones(len(overlap))
        for _ in range(7):
            vec = la.lu_solve(factor,overlap@vec)
            vec /= np.sqrt(vec@overlap@vec)
        energy = vec@ham@vec/(vec@overlap@vec)
        residual = ham@vec-energy*(overlap@vec)
        if np.max(abs(residual))>1e-6:
            raise ArithmeticError(np.max(abs(residual)))
        energies.append(energy)
        vectors.append(vec)
    return np.array(energies),np.column_stack(vectors)


def singlet():
    with np.load('basis.npz') as archive:
        even, odd = archive['bef'], archive['becal']
    overlap, ham, norm = normalized(0,0,even)
    level, coeff = solve(overlap,ham)
    drive = matrix(4,0,odd,even)[0]@(norm*coeff[:,0])
    overlap, ham, norm = normalized(1,0,odd)
    drive *= norm
    for size in [5427,7747,len(odd)]:
        system = ham[:size,:size]-level[0]*overlap[:size,:size]
        print(size,level[0],2*drive[:size]@positive(system,drive[:size]),flush=True)


def field(blocks, reference, initial):
    metric, ham = blocks[0]
    anchor = metric@initial
    constrained = la.lu_factor(ham-reference*metric+np.outer(anchor,anchor))
    factors = [(ov,dip,la.lu_factor(hh-reference*ov)) for ov,hh,dip in blocks[1:]]
    values = []
    for strength in (1e-4,5e-5):
        vector = initial.copy()
        others = [np.zeros(len(ov)) for ov,_,_ in factors]
        offset = 0.
        for _ in range(7):
            back = np.zeros_like(vector)
            for idx,(ov,dip,factor) in enumerate(factors):
                others[idx] = la.lu_solve(factor,offset*(ov@others[idx])-strength*(dip@vector))
                back += strength*(dip.T@others[idx])
            offset = initial@back
            delta = la.lu_solve(constrained,offset*(metric@vector)-back)
            vector = initial+delta-initial*(anchor@delta)
        values.append(float(-2*offset/strength**2))
    return *values,(4*values[1]-values[0])/3


def ladder(files, steps, spin=1, check=False):
    with np.load('basis.npz') as archive:
        bases = [archive[path][:max(row[idx] for row in steps)] for idx,path in enumerate(files)]
    if any(len(basis)<max(row[idx] for row in steps) for idx,basis in enumerate(bases)):
        raise ValueError('Basis too small')
    odd = bases[0]
    po, ph, pn = normalized(1,spin,odd)
    state = []
    for mode, basis in zip([0,2,3],bases[1:]):
        overlap, ham, norm = normalized(mode,spin,basis)
        dipole = matrix(4 if not mode else mode+3,spin,odd,basis)[0]*np.outer(pn,norm)
        state.append((overlap,ham,dipole))
    for sizes in steps:
        size = sizes[0]
        op, hp = po[:size,:size], ph[:size,:size]
        pe, pc = near(op,hp,[-14.567244,-14.398969]) if spin==1 and size>1500 else solve(op,hp,2)
        blocks = [(ov[:cap,:cap], ham[:cap,:cap], dip[:size,:cap]) for cap,(ov,ham,dip) in zip(sizes[1:],state)]
        os, hs, ps = blocks[0]
        se, sc = near(os,hs,[-14.430068]) if spin==1 else solve(os,hs)
        rhs = ps@sc[:,0]
        pol = 2*rhs@la.lu_solve(la.lu_factor(hp-se[0]*op),rhs)
        poles = 2*(pc.T@rhs)**2
        adjusted = pol+sum(poles*(1/np.array([-.137176,.031099])-1/(pe-se[0]))) if spin==1 else pol
        print('states',*sizes,*pe,se[0],pe[1]-se[0],pol,adjusted,flush=True)
        if check and sizes==steps[-1]:
            print('S field',field([(os,hs),(op,hp,ps)],se[0],sc[:,0]),flush=True)
            if size<7000:
                energy, coeff = la.eigh(hp,op)
                moments = (coeff.T@rhs)**2
                print('S spectral',2*sum(moments/(energy-se[0])), 'TRK',2*moments@(energy-se[0]),'poles',poles/(pe-se[0]),flush=True)
            else:
                projected = la.lu_solve(la.lu_factor(op),rhs)
                print('S TRK',2*projected@(hp-se[0]*op)@projected,'poles',poles/(pe-se[0]),flush=True)
        if spin!=1 or len(blocks)==1:
            continue
        parts = []
        for ov, ham, dip in blocks:
            drive = dip.T@pc[:,0]
            def response(omega):
                return drive@positive(ham-(pe[0]+omega)*ov,drive)
            parts.append([2*response(0),response(.1)+response(-.1)])
            if check and sizes==steps[-1]:
                energy, coeff = la.eigh(ham,ov)
                moments = (coeff.T@drive)**2
                gap = energy-pe[0]
                print('spectral',2*sum(moments/gap),2*sum(moments*gap/(gap**2-.01)),'TRK',2*moments@gap,'first',gap[0],flush=True)
        zz,xx = np.array([[1,4/3,0],[0,1,1]])@parts
        print('parts',*np.ravel(parts),'results',zz[0],xx[0],(zz[1]+2*xx[1])/3,flush=True)
        if check and sizes==steps[-1]:
            for weights in ([1,4/3,0],[0,1,1]):
                combined = [(op,hp)]+[(ov,ham,np.sqrt(weight)*dip.T) for weight,(ov,ham,dip) in zip(weights,blocks) if weight]
                print('P field',field(combined,pe[0],pc[:,0]),flush=True)


if __name__=='__main__':
    files = ['diffuse','trace','dplus','aplus']
    action = sys.argv[1]
    if action=='singlet':
        singlet()
    elif action=='cal':
        ladder(['hepf','hef'],[[700,412]],2,True)
        ladder(['beimage','bef'],[[5427,1924]],0,True)
    elif action=='study':
        ladder(files,[[1160,cap+1524,cap,cap] for cap in [400,1000,2080,2752,3232]]+[[1160,4756,4384,4384]])
    elif action=='states':
        ladder(files,[[size,4756,4384,4384] for size in [2100,3464,4424]])
    elif action=='spectrum':
        ladder(files[:2],[[4424,4756]],1,True)
    elif action=='full':
        ladder(files,[[6624,4756,4384,4384],[9524,6496,6362,5735]],1,True)
    elif action=='diffuse':
        ladder(['diffuse','wide'],[[12424,7656]],1,True)
    else:
        raise SystemExit('Choose cal, singlet, study, states, spectrum, full or diffuse')
