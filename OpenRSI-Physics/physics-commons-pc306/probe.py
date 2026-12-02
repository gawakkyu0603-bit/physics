# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Yohtaro Soga
"""Independent finite-block tests of coherent information. Entropies in bits."""

import argparse
from itertools import combinations
from pathlib import Path
from fractions import Fraction
import json
import numpy as np


def entropy(mats):
    vals = np.linalg.eigvalsh(mats)
    vals = np.maximum(vals, 0)
    return -np.sum(vals*np.log2(np.maximum(vals,1e-300)),axis=-1)


def sectors(amps,p):
    amps=np.asarray(amps)
    if amps.ndim==2: amps=amps[None]
    amps=amps / np.linalg.norm(amps,axis=(1,2))[:,None,None]
    b,r,d = amps.shape
    n=d.bit_length()-1
    states=amps.reshape((b,r)+(2,)*n)
    out=np.zeros((b,n+1))
    for s in range(n+1):
        dim=1<<s
        phase=(1-2*p)**np.array([[(i^j).bit_count() for i in range(dim)] for j in range(dim)])
        for sub in combinations(range(n),s):
            order=[0,1]+[k+2 for k in sub]+[k+2 for k in range(n) if k not in sub]
            tensor=states.transpose(order).reshape(b,r*dim,-1)
            joint=(tensor@tensor.conj().transpose(0,2,1))*np.tile(phase,(r,r))
            bob=np.trace(joint.reshape(b,r,dim,r,dim),axis1=1,axis2=3)
            out[:,s]+=entropy(bob)-entropy(joint)
    return out


def rate(sec,q):
    n=sec.shape[1]-1
    return sec @ np.array([q**(n-s)*(1-q)**s for s in range(n+1)])


def make_witness(directory,nums,p,q):
    directory.mkdir(parents=True,exist_ok=True)
    f=lambda x:[x.numerator,x.denominator]
    directory.joinpath('witness.json').write_text(json.dumps(dict(
        p=f(p),q=f(q),n=nums.shape[1].bit_length()-1,
        amplitudes=[[[int(t.real),int(t.imag)] for t in row] for row in nums])),encoding='ascii')


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--witness-root',type=Path,
                     help='write the three physical checker inputs under this directory')
    root=cli.parse_args().witness_root
    # Coherent, genuinely off-diagonal perturbation of a biased two-use code.
    pair=np.array([[1000,0,1j,0],[0,0,0,40]],complex)
    p=Fraction(1,4)
    for name,q in [('control',Fraction(13,100)),('at_gap',Fraction(1,5)),('inside_gap',Fraction(201,1000))]:
        if root is not None:
            make_witness(root/name,pair,p,q)
        print(name,f'p={float(p)} q={float(q)} Ic={rate(sectors(pair,float(p)),float(q))[0]:.12g}')

    rng=np.random.default_rng(306)
    for n in (2,3,4):
        count=80 if n<4 else 40
        d=1<<n
        # Mixtures of correlated coherent sparse vectors, including highly biased priors.
        states=np.zeros((count,2,d),complex)
        for ix in range(count):
            co=rng.normal(size=(2,d))+1j*rng.normal(size=(2,d))
            mask=rng.random((2,d))<(.2+.6*rng.uniform())
            for row in (0,1):
                mask[row,rng.integers(d)]=True
            co*=mask
            co/=np.linalg.norm(co,axis=1)[:,None]
            u=10**rng.uniform(-4,-.31)
            states[ix]=co*np.sqrt([1-u,u])[:,None]
        for pp in (.05,.15,.25,.35,.45):
            g=(1-2*pp)**2/(1+(1-2*pp)**2)
            sec=sectors(states,pp)
            vals=rate(sec,g+1e-4)
            # Exclude exactly rank-one purifications which by definition give zero.
            ranks=np.linalg.svd(states,compute_uv=False)[:,1]>1e-7
            print(f'n={n} rank2={sum(ranks)} p={pp:.2f} q-g=.0001 max_Ic={max(vals[ranks]):.9g}')

if __name__=='__main__':
    main()
