from pathlib import Path
from run import grow, np, os
from refine import refine
from expand import extend
from enrich import enrich
from images import build, augmented, diffuse, response_space, images


def load(name):
    return np.load(name+'.npy')


def generate():
    Path('search').mkdir(exist_ok=False)
    os.chdir('search')
    for name in ('p','s','p3','a','d'):
        grow(name,400,400 if name=='s' else 210)
        refine(name,8 if name=='p3' else 6,25,True)
    for name in ('be','bep','he','hep'):
        grow(name,220,140)
        if name.startswith('be'):
            refine(name,6,25)
    for name in ('p','s','be'):
        extend(name,1300,name+'x')
    for name in ('s','d','a'):
        extend(name,2080,name+'r','px')
    extend('bep',1300,'bepr','bex')
    for name in ('s','be'):
        np.save(name,load(name+'x')[:580])
    odd = load('px')
    np.save('p',np.vstack((odd[:400],odd[800:980])))
    np.save('p3',odd[400:980])
    for name in ('p','p3','s','be'):
        refine(name,5)
    for name in ('s','be'):
        enrich(name,name,1924,name+'f')
    enrich('he','he',412,'hef')
    enrich('hep','hep',700,'hepf','hef')
    enrich('bep','bepr',3316,'bepf','bef')
    np.save('pair',np.vstack((load('p'),load('p3'))))
    np.save('su',np.vstack((load('sf'),load('sr')[400:])))
    enrich('p','pair',3464,'pf')
    enrich('p','pf',4424,'pt','sf')
    enrich('s','su',4756,'st','pair')
    for name in ('d','a'):
        enrich(name,name+'r',4384,name+'t','pair')
    build('')
    build('be')
    augmented()
    diffuse()
    response_space()
    extended = images(load('be'),load('beimage'),[3,2],.71)
    extended = images(load('be'),extended,[3,2],1.35)
    np.save('becal',images(load('be'),extended,[3,2],.48))
    names = 'diffuse wide trace dplus aplus hepf hef beimage bef becal'.split()
    np.savez_compressed('basis.npz',**{name:load(name) for name in names})


if __name__=='__main__':
    generate()
