"""Exact 81-point interpolation of the two first-orbit holomorphic coefficients."""
from pathlib import Path
from itertools import product
from math import prod
import json
from verify_sos import webs

root=Path(__file__).parent
r=json.loads((root/'sos-candidate.json').read_bytes())[0]
alpha=tuple(r['pattern'])
anti=webs(alpha)
hol=webs(tuple(3-j for j in alpha))
assert anti==[((2,3),(4,5)),((2,5),(3,4))]
for a,b,c,d in product((-1,0,1),repeat=4):
    spin=[(1,0),(0,1),(1,a),(1,b),(1,c),(1,d)]
    def bracket(i,j):
        x,y=spin[i];u,v=spin[j]
        return x*v-y*u
    h=[prod(bracket(i,j) for i,j in g) for g in hol]
    observed=[sum(r['coefficients'].get(str(2*i+j),0)*w for i,w in enumerate(h)) for j in range(2)]
    U,V,W=a*b+c*d,a*c+b*d,a*d+b*c
    assert observed==[-5*(a*d-b*c)*(U-V),-(a*d-b*c)*(4*U-V-W)]
print('Both holomorphic factors agree on the entire 3^4 grid; individual degree bound 2.')
