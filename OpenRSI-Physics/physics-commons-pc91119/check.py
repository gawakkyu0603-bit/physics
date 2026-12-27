"""Small-ring algebra diagnostic for the triangular elimination in proof.md.

Uses a test diagonal (periodic logarithm) and sample four-site hopping terms.
It checks the transformation and signs. It is not Coulomb spectral data.
Requires Python and NumPy. Run python -B check.py.
"""
from itertools import combinations
import numpy as np


L = 12
N = L // 2
ALL = (1 << L) - 1
VAC = [sum(1 << j for j in range(p, L, 2)) for p in [0, 1]]
DIPS = {v ^ ((1 << j) | (1 << ((j+1) % L))) for v in VAC for j in range(L)}


def rotate(n):
    return ((n << 1) & ALL) | (n >> (L-1))


def bad(n):
    return L - (n ^ rotate(n)).bit_count()


def charge(n):
    return sum(j for j in range(L) if n & (1 << j)) % L


def hop(n, i, m, t):
    sign = 1
    for b, create in [(i+m, 0), (i+t, 0), (i+t+m, 1), (i, 1)]:
        h = 1 << (b % L)
        if bool(n & h) == bool(create):
            return None
        if (n & (h-1)).bit_count() % 2:
            sign = -sign
        n ^= h
    return n, sign


def algebra():
    words = [sum(1 << j for j in c) for c in combinations(range(L), N)]
    checks = 0
    for n in words:
        for m, t in [(1,2), (1,3), (2,3), (1,5), (-1,3), (5,4)]:
            for i in range(L):
                h = hop(n, i, m, t)
                if h is None:
                    continue
                p, sign = h
                assert charge(n) == charge(p)
                assert hop(p, i+m, -m, t) == (n, sign)
                assert hop(n ^ ALL, i+m, -m, t) == (p ^ ALL, sign)
                seam = (-1)**((N-1)*((n >> (L-1))+(p >> (L-1))))
                assert hop(rotate(n), i+1, m, t) == (rotate(p), seam*sign)
                checks += 1
    print("valid directed move checks", checks)
    return [sorted(n for n in words if charge(n) == a) for a in range(L)]


def pair(n):
    return sum(-np.log(2*np.sin(np.pi*(j-i)/L))/np.pi
               for i in range(L) for j in range(i+1, L)
               if n & (1 << i) and n & (1 << j))


def matrix(words, w, r):
    indices = {n:i for i,n in enumerate(words)}
    h = np.diag([pair(n)-pair(VAC[0]) for n in words])
    for i in range(L):
        for m, t, c in [(1,2,w), (1,3,r), (2,3,r/3), (1,5,r/4)]:
            for j, n in enumerate(words):
                p = hop(n, i, m, t)
                if p is not None:
                    k, sign = indices[p[0]], p[1]
                    h[k,j] += sign*c
                    h[j,k] += sign*c
    return h


def create(blocks, amps):
    """Build all guarded creations from the two vacuum columns."""
    mats = []
    for words in blocks:
        a = np.zeros((len(words), len(words)))
        indices = {n:i for i,n in enumerate(words)}
        for v, amps_v in amps.items():
            for p, c in amps_v.items():
                if p == v or not c:
                    continue
                s = p ^ v
                guard = s | rotate(s) | (s >> 1) | ((s & 1) << (L-1))
                for j, n in enumerate(words):
                    if (n ^ v) & guard == 0:
                        assert bad(n ^ s) > bad(n)
                        a[indices[n ^ s], j] += c
        mats.append(a)
    return mats


def triangular_exp(h):
    t = ans = np.eye(len(h))
    for j in range(1, L//2+2):
        t = (h @ t) / j
        ans = ans + t
    assert np.max(np.abs(t)) == 0
    return ans


def vacuum_columns(blocks, mats):
    out = {}
    diag = []
    for v in VAC:
        b = charge(v)
        words = blocks[b]
        j = words.index(v)
        out[v] = {n:mats[b][i,j] for i,n in enumerate(words) if n != v}
        diag.append(mats[b][j,j])
    assert abs(diag[0]-diag[1]) < 1e-12
    return out, sum(diag)*.5


def compress(blocks, mats, scalar):
    out = []
    for words, h in zip(blocks, mats):
        dip = [j for j,n in enumerate(words) if n in DIPS]
        if dip:
            out.append(h[np.ix_(dip, dip)]-np.eye(len(dip))*scalar)
    return out


def run(blocks, ratio):
    w, r = .004, .001*ratio
    hs = [matrix(words, w, r) for words in blocks]
    comp0 = compress(blocks, hs, 0)
    estimate = min(np.linalg.eigvalsh(h)[0] for h in comp0)
    eigen = np.sort(np.concatenate([np.linalg.eigvalsh(h) for h in hs]))
    assert abs(eigen[1]-eigen[0]) < 1e-12
    gap = eigen[2]-eigen[0]
    print(f"test w={w:g}, r={r:g} gap error / r^2 = {(gap-estimate)/r**2:.8g}")
    for step in range(5):
        amps, scalar = vacuum_columns(blocks, hs)
        residual = max(sum(abs(a) for a in col.values()) for col in amps.values())
        if step == 0:
            assert residual > r
        print(f"  step={step} vacuum column residual {residual:.3e}")
        if residual < 1e-14:
            break
        vs = create(blocks, amps)
        for v in VAC:
            b = charge(v)
            j = blocks[b].index(v)
            idx = [i for i,n in enumerate(blocks[b]) if n != v]
            lhs = (hs[b]-vs[b])[np.ix_(idx,idx)]-scalar*np.eye(len(idx))
            sol = np.linalg.solve(lhs, -hs[b][idx,j])
            amps[v] = {blocks[b][i]:a for i,a in zip(idx, sol)}
        aa = create(blocks, amps)
        hs = [triangular_exp(-a) @ h @ triangular_exp(a)
              for a,h in zip(aa, hs)]
    assert residual < 1e-13
    assert abs(scalar-eigen[0]) < 1e-12
    comp = compress(blocks, hs, scalar)
    error = max(np.linalg.norm(a-b,1) for a,b in zip(comp, comp0))
    print(f"  centered band change / r^2 = {error/r**2:.8g}")
    assert error < 1000*r*r
    assert abs(gap-estimate) < 1000*r*r
    # This is a low-dimensional diagnostic of similarity, independent of the
    # proof's volume-uniform estimates.
    ev2 = np.concatenate([np.linalg.eigvals(h) for h in hs])
    assert max(abs(ev2.imag)) < 1e-10
    assert max(abs(np.sort(ev2.real)-eigen)) < 1e-10


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    blocks = algebra()
    for r in [1., .5, .25]:
        run(blocks, r)

