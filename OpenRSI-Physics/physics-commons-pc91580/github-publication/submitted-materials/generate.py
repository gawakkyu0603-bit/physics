"""Optional witness search. Run python generate.py candidate.txt from this folder.
Needs NumPy. All output must be checked by the integer verifier.
"""
from check import SCALE, tables, spectral_bounds, cases, domain
import numpy as np
from collections import Counter
import time
import sys

def read_data():
    global q, C, A, T
    q = np.array((np.arange(65536)[:,None] >> np.arange(16)) & 1,dtype=np.int64)
    T = q @ np.array(list(tables()),dtype=np.int64).T
    U = np.array(spectral_bounds()[0],dtype=np.int64)
    C = SCALE*T - 2*U[:,None]
    A = 8 - C/(2*SCALE)


def exact_weights(xx, indices, active):
    from fractions import Fraction
    from math import lcm
    k=len(indices)
    A=[[Fraction(int(C[m,i])) for i in indices]+[-1,0] for m in active]
    A.append([1]*k+[0,1])
    for j in range(k+1):
        h=next(r for r in range(j,k+1) if A[r][j])
        A[j],A[h]=A[h],A[j]
        d=Fraction(A[j][j])
        A[j]=[v/d for v in A[j]]
        for r in range(k+1):
            if r!=j:
                A[r]=[v-A[r][j]*z for v,z in zip(A[r],A[j])]
    den=lcm(*(row[-1].denominator for row in A[:-1]))
    nums=[int(row[-1]*den) for row in A[:-1]]
    if min(nums)>=0 and sum(nums)>0 and all(sum(int(C[m,i])*n for n,i in zip(nums,indices))>=0 for m in xx):
        return nums

def visit(xx, dep=0):
    stats['nodes'] += 1
    stats['depth'] = max(stats['depth'],dep)
    # Maximize sum p with A p <= 1. A nonnegative vector p of mass
    # at least 1/8 yields a feasible mixture upon normalization.
    M = np.zeros((len(xx)+1,61))
    M[:-1,:60] = A[xx]
    M[:-1,-1] = 1
    M[-1,:-1] = -1
    labels = np.arange(60)
    rows = np.arange(len(xx))+60
    for it in range(180):
        j = np.argmin(M[-1,:60])
        if M[-1,j] > -1e-9:
            break
        c = M[:-1,j]
        k = np.argmin(np.where(c>1e-10,M[:-1,-1]/np.maximum(c,1e-30),1e80))
        d = M[k,j]
        r = M[k].copy()/d
        r[j] = 1/d
        b = M[:,j].copy()
        M[:,j] = 0
        M -= np.outer(b,r)
        M[k] = r
        labels[j],rows[k] = rows[k],labels[j]
    stats['pivots'] += it
    if M[-1,-1] >= .125-1e-10:
        indices = rows[rows<60]
        weights = M[:-1,-1][rows<60]/M[-1,-1]
        cc = C[xx][:,indices]
        for denominator in (1,2,3,4,5,6,8,10,12,16,20,24,30,48,100,240,600,1000,10000,1000000,100000000):
            nums = np.rint(denominator*weights).astype(np.int64)
            if nums.min()>=0 and nums.sum()>0 and np.min(cc@nums)>=0:
                stats['leaves'] += 1
                stats['tests'] += len(xx)
                stream.write("L "+" ".join(f"{j} {x}" for j,x in sorted(zip(indices,nums)) if x)+"\n")
                return
        nums = exact_weights(xx,indices,xx[labels[labels>=60]-60])
        if nums is not None:
            stats['exact'] += 1
            stats['leaves'] += 1
            stats['tests'] += len(xx)
            stream.write("L "+" ".join(f"{j} {x}" for j,x in sorted(zip(indices,nums)) if x)+"\n")
            return
    # Prefer an ordering comparison separating conflicting active cuts.
    a = np.flatnonzero((M[-1,:60]>1e-10)&(labels>=60))
    w = M[-1,a]
    inds = xx[labels[a]-60]
    Q = q[inds]
    S = Q.T@(w[:,None]*(1-Q))
    score = S*S.T
    if score.max()<1e-14:
        print("need finer bound", it, inds, w, 1/M[-1,-1]-8, len(xx))
        raise RuntimeError
    i,j = np.unravel_index(score.argmax(),score.shape)
    stream.write(f"B {i} {j}\n")
    visit(xx[q[xx,i]>=q[xx,j]],dep+1)
    visit(xx[q[xx,j]>=q[xx,i]],dep+1)


if __name__=='__main__':
    start = time.time()
    read_data()
    stats = Counter()
    with open(sys.argv[1],"x",encoding="ascii",newline="\n") as stream:
        for x,y in cases():
            stats['roots'] += 1
            stream.write(f"R {x} {y}\n")
            visit(np.array(domain(x,y)))
    print(stats)
    print("elapsed",time.time()-start)
