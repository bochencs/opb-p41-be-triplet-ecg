from refine import np, unpack, pack, sys


def images(source, target, channels, dilation=1.):
    radial = unpack(source)
    radial[:,3,:] *= dilation
    radial[:,:,3] *= dilation
    blocks = [target]
    for label in channels:
        blocks.append(pack(radial,np.full(len(source),label)))
    merged = np.vstack(blocks)
    _, indices = np.unique(np.round(merged,10),axis=0,return_index=True)
    return merged[np.sort(indices)]


def build(atom):
    source = np.load(atom+'s.npy' if not atom else 'be.npy')
    base = np.load('pt.npy' if not atom else 'bepf.npy')
    combined = images(source,base,[3,2,1,0])
    print(atom,len(combined),flush=True)
    np.save(atom+'image',combined)


def augmented():
    odd = np.load('p.npy')
    excited = np.load('p3.npy')
    even = np.load('s.npy')
    polar = images(odd,np.load('image.npy'),[0,1,2])
    polar = images(even,polar,[3],.61)
    polar = images(excited,polar,[3],1.36)
    np.save('polar',polar)
    scalar = images(excited,np.load('st.npy'),[3])
    scalar = images(even,scalar,[3],.68)
    scalar = images(odd,scalar,[3],1.08)
    np.save('scalar',scalar)
    for name, labels in [('d',[3,2,1,0]),('a',[2,1,0])]:
        basis = images(odd,np.load(name+'t.npy'),labels)
        np.save(name+'full',basis)
        print(name,len(basis))
    print(len(polar),len(scalar))


def diffuse():
    excited = np.load('p3.npy')
    even = np.load('s.npy')
    polar = images(excited,np.load('polar.npy'),[0,1,2])
    polar = images(excited,polar,[3],.64)
    polar = images(even,polar,[3],1.41)
    scalar = images(excited,np.load('scalar.npy'),[3],.76)
    scalar = images(even,scalar,[3],1.33)
    np.save('diffuse',polar)
    np.save('wide',scalar)
    print(len(polar),len(scalar))


def response_space():
    odd = np.load('p.npy')
    radial = unpack(odd)
    direction = np.zeros((4,4))
    direction[3,:] += .5
    direction[:,3] += .5
    inverse = np.linalg.inv(np.linalg.cholesky(radial))
    scaled = inverse@direction@inverse.transpose(0,2,1)
    step = .045/np.linalg.norm(scaled,axis=(1,2))
    scalar = np.vstack([np.load('scalar.npy')]+[pack(radial+sign*step[:,None,None]*direction,odd[:,10]) for sign in [-1,1]])
    np.save('trace',scalar)
    for name, labels in [('d',[3,2]),('a',[2])]:
        basis = images(odd,np.load(name+'full.npy'),labels,.73)
        basis = images(np.load('s.npy'),basis,labels,1.23)
        np.save(name+'plus',basis)
        print(name,len(basis))


if __name__=='__main__':
    if sys.argv[1]=='response':
        response_space()
    elif sys.argv[1]=='diffuse':
        diffuse()
    elif sys.argv[1]=='full':
        augmented()
    else:
        build(sys.argv[1])
