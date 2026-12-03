# SPDX-License-Identifier: Apache-2.0
"""Independent small-chain check using exact Gibbs conditionals and dense matrices."""
from fractions import Fraction as F
from itertools import product
import math
import numpy as np


def kernels(vertices, edges):
    states=list(product((-1,1),repeat=vertices))
    weights=[math.prod(q if x[i]==x[j] else F(1) for i,j,q in edges) for x in states]
    total=sum(weights)
    pi=np.array([float(w/total) for w in weights])
    updates=[]
    for i in range(vertices):
        indices=[n^(1<<(vertices-1-i)) for n in range(len(states))]
        kernel=np.zeros((len(states),len(states)))
        for n,m in enumerate(indices):
            kernel[n,n]=float(weights[n]/(weights[n]+weights[m]))
            kernel[n,m]=float(weights[m]/(weights[n]+weights[m]))
        assert np.max(np.abs(pi@kernel-pi))<5e-15
        updates.append(kernel)
    return states,pi,updates


def mixture_distance(distribution,pi):
    return np.abs(distribution-pi).sum(axis=1).max()/2


def mix(kernel,pi):
    cur=np.eye(len(pi))
    for t in range(1,999):
        cur=cur@kernel
        if mixture_distance(cur,pi)<=0.25:
            return t
    raise ArithmeticError("test truncated")


def sweep(updates,order):
    result=np.eye(len(updates[0]))
    for i in order:result=result@updates[i]
    return result


def theta_of_star(spins,pi,center):
    groups={}
    for x,p in zip(spins,pi):
        leaves=tuple(v for j,v in enumerate(x) if j!=center)
        groups.setdefault(leaves,[]).append((x[center],p))
    return sum(sum(h*p for h,p in g)**2/sum(p for h,p in g) for g in groups.values())


if __name__=="__main__":
    examples=[
        (3,[(0,1,F(7,3)),(0,2,F(5))],[1,0,2]),
        (4,[(0,1,F(4,3)),(2,3,F(5))],[3,0,2,1]),
        (5,[(0,1,F(13,5)),(0,2,F(4)),(3,4,F(7,2))],[1,4,0,3,2]),
        (5,[(0,1,F(3)),(2,3,F(2))],[4,2,1,0,3]),
    ]
    for n,edges,order in examples:
        xs,pi,updates=kernels(n,edges)
        Q=sweep(updates,order)
        P=sum(updates)/n
        tQ,tP=mix(Q,pi),mix(P,pi)
        assert n*tQ<=8*tP
        print(f"{n} spins, {len(edges)} edges: sweeps {tQ}, random updates {tP}, update ratio {n*tQ/tP:.8f}")
    xs,pi,updates=kernels(3,examples[0][1])
    theta=theta_of_star(xs,pi,0)
    for order in ((0,1,2),(1,0,2),(2,1,0)):
        Q=sweep(updates,order)
        d=Q@Q-pi
        for t in range(3,9):
            expected=theta**(t-2)*d
            actual=np.linalg.matrix_power(Q,t)-pi
            assert np.max(np.abs(expected-actual))<5e-15
        print(f"order {order}: exact-form residual below 5e-15 at sweeps 3 through 8, theta {theta:.12f}")
