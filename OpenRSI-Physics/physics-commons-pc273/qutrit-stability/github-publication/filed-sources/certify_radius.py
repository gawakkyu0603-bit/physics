"""Fraction-only checks for the radius around the stated 11-site diagonal pair.

Independent of the numerical optimizer. The small primitive labels are repeated
here so this stand-alone certificate uses only the Python standard library.
"""

from fractions import Fraction as Q
from itertools import combinations

labels = [(-1,-1,0,-2), (3,1,-1,0), (-2,3,3,3), (-3,-2,1,-2),
          (-3,1,0,2), (3,3,-2,-3), (1,-1,0,1), (-2,3,1,1), (0,-1,2,1),
          (-3,1,-3,-3), (0,-3,-1,2)]
groups = [0]*3+[1]*4+[2]*4
w = [Q(i,121824811) for i in (15201839,83104644,23518328,16743856,58691863,
                               16863840,29525252,53771930,19188730,9187203,39676948)]
h = [(a*a+b*b,c*c+d*d,a*c+b*d,a*d-b*c) for a,b,c,d in labels]
assert all(v>0 for v in w)
for g in range(3):
    assert sum(v for v,s in zip(w,groups) if s==g)==1
mom = [[sum(v*p[a] for v,p,s in zip(w,h,groups) if s==g) for a in range(4)]
       for g in range(3)]
assert mom[0]==mom[1]==mom[2]
b = [[v-t for v,t in zip(p,mom[0])] for p in h]
assert max(abs(v) for row in b for v in row)<14
assert max(max(p[:2]) for p in h)<=18
c = [[[sum(w[s]*b[s][a]*b[s][j] for s,g in enumerate(groups) if g==i)
       for j in range(4)] for a in range(4)] for i in range(3)]


def above_sixteenth(matrix):
    """Unpivoted symmetric elimination of G-I/16 certifies positivity."""
    mat = [row[:] for row in matrix]
    for i in range(len(mat)):
        mat[i][i] -= Q(1,16)
    for i in range(len(mat)):
        pivot = mat[i][i]
        assert pivot>0
        for j in range(i+1,len(mat)):
            scale = mat[j][i]/pivot
            for l in range(i+1,len(mat)):
                mat[j][l] -= scale*mat[i][l]


for i,j in combinations(range(3),2):
    above_sixteenth([[2*(c[i][a][l]+c[j][a][l]) for l in range(4)] for a in range(4)])
diag = [[4*(c[g][a][l] if g==t else 0)+int(a==l)
         for t in range(3) for l in range(4)] for g in range(3) for a in range(4)]
above_sixteenth(diag)
print("Rational LDL test: three 4 by 4 and one 12 by 12 Gram blocks exceed I/16.")
r, eps, delta = Q(1,256),Q(1,8192),Q(1,80000)
bound = 4*(Q(7,2)*eps + 28*r*r + 2*eps*(2*r+r*r)+r**3)
assert bound<r
assert 9*delta<eps and delta<Q(1,4) and Q(35,4)**2>4*18
print(f"Brouwer self-map bound {bound} < r={r}; 9*delta={9*delta} < epsilon={eps}.")
