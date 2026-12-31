"""Exact finite checks of the cut and localization identities in proof.md."""
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")

cuts = cells = 0
for n in (17, 32, 65, 96, 129):
    m = n-1
    weights = [comb(m,i) for i in range(n)]
    for a in range(n):
        # v_i = sqrt(weights[i]) * p_i. Unnormalized. J_{i,i+1} =
        # sqrt((i+1)(m-i))/n. Work with n H so all gaps are at least 2.
        lam = m-2*a
        p = [1]
        for i in range(m):
            p.append((lam*p[i]-i*(p[i-1] if i else 0)) / F(m-i))
        assert lam*p[m] == m*p[m-1]
        assert p[::-1] == [(-1)**a*x for x in p]
        mass = [w*x*x for w,x in zip(weights,p)]
        total = sum(mass)
        left = 0
        for j in range(n//2):
            left += mass[j]
            assert 2*left <= total
            assert (j+1)*(m-j)*(mass[j]+mass[j+1])*total >= 4*left*(total-left)
            cuts += 1
        for length in [16,64]:
            # Use integer cutoffs of height length/4.
            for b in range(0,n-length+1,length):
                z = [min(i,length//4,length-1-i) for i in range(length)]
                edges = [weights[i]*(m-i)*p[i]*p[i+1] for i in range(b,b+length-1)]
                norm = sum(u**2*w for u,w in zip(z,mass[b:b+length]))
                value = sum(2*e*u*v for e,u,v in zip(edges,z,z[1:]))
                error = sum(e*(u-v)**2 for e,u,v in zip(edges,z,z[1:]))
                assert norm > 0 and lam*norm-value == error
                assert abs(error) <= n*sum(mass[b:b+length])
                cells += 1
print("Exact cut tests", cuts)
print("Exact cutoff identities", cells)

# Check the bin endpoint convention for non-integral and exact endpoints.
# C is replaced by a range of positive rational values to test the inequalities.
pairs = 0
for b in range(2, 19):
    L = 4**b
    for C in [F(1),F(10,3),F(64),F(10**30+1,13)]:
        sizes = [int(C*L/4**(2*a))+1 for a in range(b//2+1)]
        for i,u in enumerate(sizes):
            assert (u-1)*4**(2*i) <= C*L < u*4**(2*i)
            for j,v in enumerate(sizes[i:],i):
                assert v*4**(2*(j-i)) <= 2*u
                pairs += 1
print("Nested bin comparisons",pairs)
# The asymptotic inequality uses log(4) < 2.
assert F(1,16)>F(56,4096)
print("Positive logarithmic count margin")
