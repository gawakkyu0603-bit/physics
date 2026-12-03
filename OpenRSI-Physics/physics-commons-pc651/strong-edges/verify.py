"""Spectral checks for a strong Ising bond, multiple dimers and chord monotonicity."""
from itertools import product
import numpy as np
from scipy.linalg import eigvalsh

def spin_table(n):
    return np.array(list(product((-1,1),repeat=n)),dtype=int)

def normalized_weights(spins,edges,fields):
    energy=spins@np.array(fields)
    for u,v,j in edges:
        energy=energy+j*spins[:,u]*spins[:,v]
    return np.exp(energy-energy.max())

def spectrum(n,edges,fields):
    spins=spin_table(n)
    weights=normalized_weights(spins,edges,fields)
    generator=np.zeros((len(spins),len(spins)))
    idx=np.arange(len(spins))
    for x in range(n):
        other=idx^(1<<(n-1-x))
        rates=weights[other]/(weights+weights[other])
        generator[idx,idx]+=rates
        generator[idx,other]=-np.sqrt(weights*weights[other])/(weights+weights[other])
    return eigvalsh(generator)

def effective(n,edges,fields,pairs):
    spins=spin_table(n)
    weights=normalized_weights(spins,edges,fields)
    signs=spin_table(len(pairs))
    sectors={}
    for sig in signs:
        mask=np.ones(len(spins),dtype=bool)
        for z,(u,v) in zip(sig,pairs):
            mask &= (spins[:,u]==z)&(spins[:,v]==z)
        sectors[tuple(sig)]=weights[mask].sum()
    gen=np.zeros((len(signs),len(signs)))
    for i,sig in enumerate(signs):
        for j,(u,v) in enumerate(pairs):
            opp=i^(1<<(len(pairs)-1-j))
            mask=spins[:,u]!=spins[:,v]
            for k,(w,x) in enumerate(pairs):
                if k!=j:
                    mask &= (spins[:,w]==sig[k])&(spins[:,x]==sig[k])
            mass=weights[mask].sum()/2
            gen[i,i]+=mass/sectors[tuple(sig)]
            gen[i,opp]=-mass/np.sqrt(sectors[tuple(sig)]*sectors[tuple(signs[opp])])
    return eigvalsh(gen)

def single(name,n,edges,uv):
    fields=[0.0]*n
    spins=spin_table(n)
    weights=normalized_weights(spins,edges,fields)
    corr=np.average(spins[:,uv[0]]*spins[:,uv[1]],weights=weights)
    r=(1-corr)/(1+corr)
    baseline=spectrum(n,edges,fields)[1]
    onset=max(0,.5*np.log(r*(2-baseline)/baseline))
    gaps=[]
    for j in [0.0,.2,onset,onset+.2,onset+1,3,4,6,8]:
        g=spectrum(n,edges+[(*uv,j)],fields)[1]
        upper=2*r*np.exp(-2*j)/(1+r*np.exp(-2*j))
        assert 0<g<=upper+1e-12
        gaps.append(g)
    assert gaps[2]>gaps[3]>gaps[4]
    coeff=2*r
    estimates=gaps[-3:]*np.exp(2*np.array([4,6,8]))
    assert abs(estimates[-1]/coeff-1)<5e-4
    assert np.all(np.abs(estimates[:-1]-coeff)>np.abs(estimates[1:]-coeff))
    print(f'{name}: c0={corr:.8f}; onset={onset:.6f}; limit={coeff:.8f}; scaled(J=4,6,8)={estimates.round(8)}')
    return corr

def comparison():
    path=[(0,1,.18),(1,2,.65),(2,3,.49),(3,4,.81),(4,5,.94),(5,6,.27)]
    cases=[('path with interior chord',path,(1,5)),('cycle with chord',path+[(0,6,.62)],(1,5))]
    n=7
    for name,base,uv in cases:
        g=[spectrum(n,base+[(*uv,j)],[0.0]*n)[1] for j in np.linspace(0,2.5,21)]
        assert np.all(np.diff(g)<0)
        print(f'{name}: {len(g)} gaps, first={g[0]:.8f}, last={g[-1]:.8f}')

if __name__=='__main__':
    single('dimer',2,[],(0,1))
    single('triangle plus two branches',5,[(0,2,.69),(1,2,.47),(2,3,1.1),(1,4,.88)],(0,1))
    single('complete graph minus tested bond',5,[(i,j,(2+i+j)/8) for i in range(5) for j in range(i+1,5) if (i,j)!=(0,1)],(0,1))
    n=6
    edges=[(0,3,.6),(2,4,-.5),(1,2,.3),(4,5,.7),(1,5,.4),(3,5,-.25)]
    fields=[.1,-.3,.22,-.12,.5,-.7]
    pairs=[(0,1),(2,3)]
    truth=effective(n,edges,fields,pairs)[1:]
    errors=[]
    for j in (3,4,5,6):
        actual=spectrum(n,edges+[(u,v,j) for u,v in pairs],fields)[1:len(truth)+1]*np.exp(2*j)
        errors.append(np.max(np.abs(actual-truth)))
    assert np.all(np.diff(errors)<0) and errors[-1]<2e-4
    print('Two strong dimers, signed edges and fields: effective spectrum',truth.round(9))
    print('Maximum scaled slow-mode errors (J=3,4,5,6)',np.array(errors).round(9))
    comparison()

