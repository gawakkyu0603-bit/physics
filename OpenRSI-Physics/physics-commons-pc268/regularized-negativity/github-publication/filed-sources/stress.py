"""Separate matrix-level tests of the two-qubit Rains and separable witnesses."""
from pathlib import Path
import json
import numpy as np

rng=np.random.default_rng(2682026)
def complex_array(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def ket(n):
    v=complex_array(n);return v/np.linalg.norm(v)
def projector(v):
    return np.outer(v,v.conj())
def pt(mat):
    return mat.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def grouped(mat):
    return mat.reshape((2,)*8).transpose(0,2,1,3,4,6,5,7).reshape(16,16)
def pt_four(mat):
    return grouped(grouped(mat).reshape(4,4,4,4).transpose(0,3,2,1).reshape(16,16))
def eigen_function(mat,fn):
    w,v=np.linalg.eigh(mat)
    return (v*fn(w))@v.conj().T
def negativity(mat):
    return np.maximum(-np.linalg.eigvalsh(pt(mat)),0).sum()
def lower(nu):
    x=.5+nu;y=.5-nu
    return np.log(2)+sum(w*np.log(w) for w in (x,y) if w>1e-15)

def witness(p,t):
    v=np.array([np.sqrt(p),0,0,np.sqrt(1-p)])
    return eigen_function(pt(projector(v)),lambda w:np.exp(-t*w))

def sep_support(p,t):
    k=np.sqrt(p*(1-p));A,B,R=np.exp(-t*p),np.exp(-t*(1-p)),np.exp(t*k)
    return max(np.cosh(t*k),(R**2-A*B)/(2*R-A-B))

def tests():
    worst_spectral=0.;worst_product=0.;worst_rains=0.
    plist=np.unique(np.r_[np.linspace(.5,1,181),.5+1e-5,.5+.5e-7,1-1e-10])
    tlist=np.geomspace(1e-5,26,71)
    for p in plist:
        for t in tlist:
            a=pt(witness(p,t));ratio=max(abs(np.linalg.eigvalsh(a)))/np.cosh(t/2)
            worst_spectral=max(worst_spectral,float(ratio))
    assert worst_spectral<=1+1e-12
    for _ in range(5000):
        p,q=rng.uniform(.5,1,2);t,u=rng.uniform(.01,8,2)
        XX=np.kron(witness(p,t),witness(q,u))
        # Product across the laboratories, with each lab having an unrestricted
        # entangled two-qubit vector; reorder to the adjacent-pair convention.
        psi=np.kron(ket(4),ket(4)).reshape(2,2,2,2).transpose(0,2,1,3).reshape(16)
        ratio=np.vdot(psi,XX@psi).real/(sep_support(p,t)*sep_support(q,u))
        worst_product=max(worst_product,float(ratio))
        # An admissible positive Rains reference obtained by trace-norm rescaling,
        # typically NPT. It need not be separable or have trace one.
        tau=projector(ket(16));tau/=np.linalg.norm(pt_four(tau),ord='nuc')
        ratio=np.trace(tau@XX).real/(np.cosh(t/2)*np.cosh(u/2))
        worst_rains=max(worst_rains,float(ratio))
    assert max(worst_product,worst_rains)<1+1e-12
    minimum_gap=float('inf');both_npt=0
    for _ in range(600):
        # Explicitly correlated input (a coherent pair-vector perturbation).
        psi=np.kron(ket(4),ket(4))+.2*ket(16);psi/=np.linalg.norm(psi);Om=projector(psi)
        a=Om.reshape(4,4,4,4);u=negativity(a.trace(axis1=1,axis2=3))
        v=negativity(a.trace(axis1=0,axis2=2));both_npt+=int(min(u,v)>1e-8)
        Z=complex_array((16,16));tau=Z@Z.conj().T+.1*np.eye(16)
        tau/=np.linalg.norm(pt_four(tau),ord='nuc')
        d=-np.vdot(psi,eigen_function(tau,np.log)@psi).real
        minimum_gap=min(minimum_gap,float(d-lower(u)-lower(v)))
    assert minimum_gap>0
    return dict(single_spectra=len(plist)*len(tlist),maximum_spectral_to_cosh=worst_spectral,
                sampled_grouped_separable=5000,maximum_sep_test_ratio=worst_product,
                sampled_npt_references=5000,maximum_PPTprime_test_ratio=worst_rains,
                correlated_pure_states=600,with_both_marginals_NPT=both_npt,
                min_relative_entropy_gap_to_sampled_reference_nats=minimum_gap)

if __name__=='__main__':
    data=json.dumps(tests(),indent=2)+'\n';print(data)
    Path(__file__).with_name('stress-results.json').write_text(data)
