"""Independent integer bracket for PC-273, loss of product independence.

All coefficients, including the proposed dual variables, are obtained
without floating point. No local root isolation or external data required.
Use Python 3.9+ without -O or -OO. SPDX-License-Identifier: Apache-2.0
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt

S = ((-1,-1,0,-2), (3,1,-1,0), (-2,3,3,3), (-3,-2,1,-2), (-3,1,0,2),
     (3,3,-2,-3), (1,-1,0,1), (-2,3,1,1), (0,-1,2,1), (-3,1,-3,-3),
     (0,-3,-1,2))
D = 10**21
LO = 720647187049608065004
HI = 720647187049608065006
G = 2**90
V = tuple(product((0, 1), repeat=3))


def dual(H, site):
    """Upper bound for w*Hw where w=(A,B)+e and |e_j| <= LO/D.

    Assign costs alpha,beta >= 0 to the two discs. With T=diag(alpha,beta)
    and T-H > 0, complete the square in w itself (not the displacement).
    The supremum cannot exceed (LO/D)^2 tr T - s*Ts + (Ts)*(T-H)^(-1)(Ts),
    where s=(A,B). All entries of H include a common positive scale 2G.
    """
    p0, q0, c, d = H
    a, b = 2*p0, 2*q0
    x, y, u, v = site
    m = x*x+y*y
    n = u*u+v*v
    e = c*(x*u+y*v)+d*(x*v-y*u)
    k = c*c+d*d
    # Integer coordinate descent. It is sufficient to find any feasible
    # costs. No optimization claim is used in the bound.
    q = max(G, 1-b)
    for _ in range(26):
        j, l = a*q+k, b+q
        h = isqrt(j*j*m+2*j*l*e+l*l*k*n)
        p = 1 + max(-a, (k*LO+D*h)//(q*LO))
        j, l = b*p+k, a+p
        h = isqrt(j*j*n+2*j*l*e+l*l*k*m)
        q = 1 + max(-b, (k*LO+D*h)//(p*LO))
    alpha, beta = a+p, b+q
    det = p*q-k
    assert min(alpha,beta) >= 0 and p > 0 and det > 0
    inv = q*alpha**2*m+2*alpha*beta*e+p*beta**2*n
    return -alpha*m-beta*n - (-inv//det) - (-(alpha+beta)*LO**2//D**2)


@lru_cache(None)
def upper(H):
    return [dual(H,site) for site in S]


def separated(face, corner, width):
    candidates = [(i,j) for i in range(11) for j in range(11) if i != j]
    for end in V:
        pt = [x+width*b for x,b in zip(corner,end)]
        pt.insert(face,-G)
        f = upper(tuple(pt))
        g = upper(tuple(-u for u in pt))
        candidates = [(i,j) for i,j in candidates if f[i] + g[j] < 0]
        if not candidates:
            return False
    return True


def exclude():
    # Each direction is on some negative face after sign and scaling.
    for face in range(4):
        todo = [((-G,-G,-G),2*G)]
        smallest, total, count = 2*G, 0, 0
        while todo:
            corner, width = todo.pop()
            if separated(face,corner,width):
                smallest = min(width,smallest)
                count += 1
                total += width**3
            else:
                assert width > 1 and width % 2 == 0
                w = width//2
                for e in V:
                    todo.append((tuple(u+w*t for u,t in zip(corner,e)),w))
        assert total == (2*G)**3
        print('Negative face', face, 'excluded leaves', count,
              'depth', (2*G).bit_length()-smallest.bit_length(), flush=True)


def attain():
    # At HI/D fix the matrix coefficients and t once. In each row the
    # points at zero and a displayed displacement have opposite signs,
    # so exact intermediate displacements solve the diagonal equations.
    a, b, c, d, t = [F(j,D) for j in (759898502535777871540,-D,667693832246047511170,
                                     293123448210557518990,238738176031434015382)]
    angles = {3:(1127717634671110,-4337365942636292),
              4:(472582672760125,-315100879664696),
              6:(480979372671604,586095005388029),
              8:(-728592128080070,124327221086552),
              9:(-518788689766650,-2600656958787398)}
    other = {1:(-62,-77,91,21), 2:(-96,-25,-67,-57),
             5:(89,-43,59,-12), 7:(81,-57,21,82),
             10:(-89,43,-48,-16), 11:(-14,-98,6,-21)}

    def phase(z):
        # Rational point exp(2i arctan(z / 10^15)) on the unit circle.
        t = F(z, 10**15)
        return (1-t*t)/(1+t*t), 2*t/(1+t*t)

    def residual(x,y,u,v):
        return a*(x*x+y*y)+b*(u*u+v*v)+c*(x*u+y*v)+d*(x*v-y*u)-t

    minimum = F(1)
    for i, s in enumerate(S,1):
        if i in angles:
            p, q = angles[i]
            z = phase(p) + phase(q)
        else:
            z = tuple(F(k,100) for k in other[i])
        assert z[0]**2+z[1]**2<=1 and z[2]**2+z[3]**2<=1
        before = residual(*s)
        after = residual(*(u+v*F(HI,D) for u,v in zip(s,z)))
        assert before*after < 0
        minimum = min(minimum, abs(before), abs(after))
    print('All eleven rows straddle zero. Minimum absolute residual times 10^21,'
          ' rounded down', minimum*D//1, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    attain()
    exclude()
    print('Strict bracket', LO, HI, 'in units of 1/10^21.')
