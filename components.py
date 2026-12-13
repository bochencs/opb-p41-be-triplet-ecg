from ladder import normalized, near, positive, matrix, np, la


def component(odd, vector, reference, mode, basis):
    overlap, ham, norm = normalized(mode,1,basis)
    drive = np.empty(len(basis))
    for start in range(0,len(basis),512):
        part = slice(start,start+512)
        dipole = matrix(4 if mode==0 else mode+3,1,odd,basis[part])[0]
        drive[part] = (vector@dipole)*norm[part]
    projected = la.lu_solve(la.lu_factor(overlap),drive)
    moment = 2*projected@(ham-reference*overlap)@projected
    def term(omega):
        return drive@positive(ham-(reference+omega)*overlap,drive)
    return np.array([2*term(0.),term(.1)+term(-.1),moment])


def components(bases):
    odd = bases['diffuse']
    overlap, ham, norm = normalized(1,1,odd)
    energy, coeff = near(overlap,ham,[-14.567244])
    print('P',len(odd),energy[0],flush=True)
    del overlap,ham
    parts = []
    for mode, name in [(0,'trace'),(2,'dplus'),(3,'aplus')]:
        basis = bases[name]
        parts.append(component(odd,coeff[:,0]*norm,energy[0],mode,basis))
        print(name,len(basis),*parts[-1],flush=True)
    zz,xx = np.array([[1,4/3,0],[0,1,1]])@parts
    print('zz',*zz,'xx',*xx,'scalar',*((zz+2*xx)/3),flush=True)


if __name__=='__main__':
    components(np.load('basis.npz'))
