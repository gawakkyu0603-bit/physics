from fractions import Fraction as Q
from itertools import product

def coeff(a,b):
    D=(a+b)*(a*a+b*b)
    return (a*a+a*b+b*b)/D, a*b/D

values=[Q(i) for i in range(1,5)]
ng=nz=0
for a,b,c,d in product(values,repeat=4):
    g,e=coeff(a,b)
    h,v=coeff(c,d)
    G,E=coeff(a*c,b*d)
    assert g>e>0 and h>v>0
    assert G-E>=g*h-e*v and G+E>g*h+e*v
    ng+=1
for a,c in product(values,repeat=2):
    for b,d in product([Q(0)]+values,repeat=2):
        if b*d: continue
        g,e=coeff(a,b)
        h,v=coeff(c,d)
        G,E=coeff(a*c,b*d)
        assert E==e*v==0 and G>=g*h
        assert (G==g*h)==(b==d==0)
        nz+=1
print(ng,nz)
