"""Independent finite audit of PC-91585 with Python 3.9+ and NumPy.
Run python -I -B audit585.py without -O. No input files are needed.
"""
from math import comb, factorial, prod
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions for the independent audit")

P = 2**20
cap = 70
N = 2*cap + 1
assert P**3 <= np.iinfo(np.int64).max
# Factorials and binomial coefficients use arbitrary precision.
odd = [prod(range(1,2*m,2)) for m in range(2*N-1)]
fac = [factorial(2*m) for m in range(N)]
T = np.zeros((N,N,cap), dtype=np.int64)
for i in range(N):
    for j in range(N):
        L, R = 2*i, 2*j
        K, total = L+R, odd[i+j]
        counts = [comb(L,2*k)*comb(R,2*k)*fac[k]*odd[i-k]*odd[j-k]
                  for k in range(min(i,j)+1)]
        assert sum(counts) == total
        assert sum(2*k*v for k,v in enumerate(counts))*(K-1) == L*R*total
        assert (sum(2*k*(2*k-1)*v for k,v in enumerate(counts))*(K-1)*(K-3)
                == L*R*(L-1)*(R-1)*total)
        tail = 0
        for k in range(min(i,j),0,-1):
            tail += counts[k]
            if k <= cap:
                T[i,j,k-1] = (P*tail)//total
assert np.all((T >= 0) & (T <= P))
assert np.all(np.diff(T,axis=0) >= 0)
assert np.all(np.diff(T,axis=1) >= 0)
assert np.all(np.diff(T,axis=2) <= 0)
print("Kernels and factorial moments", N*N)
T = T.reshape(N*N,cap)
w = np.zeros(cap+1, dtype=np.int64)
w[1] = P
means = {1:2396744, 10:3217922, 100:11325090, 500:46512412,
         1000:90178946, 1200:107600290, 1300:116282590}
for n in range(1,1301):
    # Nonnegative terms. All convolution sums are <= P^2.
    tails = np.cumsum(np.convolve(w,w)[::-1])[::-1]//P
    p = tails - np.r_[tails[1:],0]
    assert p.min() >= 0 and p.sum() == P
    # No packing or symmetry reduction. Each column sum is <= P^3.
    b = (np.outer(p,p).ravel() @ T)//(P**2)
    w = np.r_[P,b] - np.r_[b,0]
    assert w.min() >= 0 and w.sum() == P
    if n in means:
        value = 2*w.dot(np.arange(cap+1, dtype=np.int64))
        assert value == means[n]
        print(n,value,P)
assert value > 110*P
print("PASS")
