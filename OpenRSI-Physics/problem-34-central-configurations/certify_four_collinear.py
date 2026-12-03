"""Rational interval proof of a positive Newtonian six-body central configuration."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

S=10**30


class Interval:
    def __init__(self, lo, hi=None):
        self.lo=F(lo)
        self.hi=F(lo if hi is None else hi)
        assert self.lo<=self.hi
    def __add__(self, other):
        z=iv(other);return Interval(self.lo+z.lo,self.hi+z.hi)
    __radd__=__add__
    def __neg__(self):return Interval(-self.hi,-self.lo)
    def __sub__(self,other):return self+-iv(other)
    def __rsub__(self,other):return iv(other)+-self
    def __mul__(self,other):
        z=iv(other);c=[a*b for a in (self.lo,self.hi) for b in (z.lo,z.hi)]
        return Interval(min(c),max(c))
    __rmul__=__mul__
    def inv(self):
        assert self.lo*self.hi>0
        return Interval(1/self.hi,1/self.lo)
    def sqrt(self):
        assert self.lo>0
        def low(v):return isqrt(v.numerator*S*S//v.denominator)
        return Interval(F(low(self.lo),S),F(low(self.hi)+1,S))
    def maxabs(self):return max(abs(self.lo),abs(self.hi))
    def mid(self):return (self.lo+self.hi)/2


def iv(x):return x if isinstance(x,Interval) else Interval(x)


class Jet:
    def __init__(self,v,d=None):
        self.v=iv(v);self.d=[iv(z) for z in ([0]*4 if d is None else d)]
    def __add__(self,o):
        z=jet(o);return Jet(self.v+z.v,[a+b for a,b in zip(self.d,z.d)])
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,[-x for x in self.d])
    def __sub__(self,o):return self+-jet(o)
    def __rsub__(self,o):return jet(o)+-self
    def __mul__(self,o):
        z=jet(o);return Jet(self.v*z.v,[a*z.v+self.v*b for a,b in zip(self.d,z.d)])
    __rmul__=__mul__
    def inv(self):
        y=self.v.inv();return Jet(y,[-a*y*y for a in self.d])
    def __truediv__(self,o):return self*jet(o).inv()
    def __rtruediv__(self,o):return jet(o)*self.inv()
    def sqrt(self):
        y=self.v.sqrt();return Jet(y,[a*(2*y).inv() for a in self.d])


def jet(x):return x if isinstance(x,Jet) else Jet(x)


def system(box):
    a,b,A,B=[Jet(x,[int(i==j) for j in range(4)]) for i,x in enumerate(box)]
    h=F(7,4)
    def terms(x):
        da=(x-1)*(x-1)+h*h;db=(x+1)*(x+1)+h*h
        u=1/(da*da.sqrt());v=1/(db*db.sqrt())
        return u+v,(x-1)*u+(x+1)*v,(1-x)*u+(1+x)*v
    fa,ta,ja=terms(a);fb,tb,jb=terms(b);lam=fa*(1+A+B)
    aa=1/(4*a*a);bb=1/(4*b*b);apart=1/((a+b)*(a+b));between=1/((b-a)*(b-a))
    return [fa-fb, A*aa+B*(apart-between)+ta-lam*a,
            B*bb+A*(apart+between)+tb-lam*b, F(1,4)+A*ja+B*jb-lam]


def inverse(matrix):
    B=[list(row)+[F(i==j) for j in range(4)] for i,row in enumerate(matrix)]
    for j in range(4):
        i=next(i for i in range(j,4) if B[i][j]);B[i],B[j]=B[j],B[i]
        p=B[j][j];B[j]=[v/p for v in B[j]]
        for i in range(4):
            if i!=j:B[i]=[x-B[i][j]*y for x,y in zip(B[i],B[j])]
    return [[F(round(x*10**12),10**12) for x in r[4:]] for r in B]


def main():
    c=[F(t) for t in ['0.24926577935125','0.83679122099193','0.03297893086674','0.04096505889467']]
    rad=F(1,10**8);X=[Interval(x-rad,x+rad) for x in c];X0=[Interval(x) for x in c]
    residual=system(X0);J=[z.d for z in system(X)]
    R=inverse([[t.mid() for t in z.d] for z in residual])
    E=[[iv(int(i==j))-sum((R[i][k]*J[k][j] for k in range(4)),iv(0))
        for j in range(4)] for i in range(4)]
    shifts=[-sum((R[i][k]*residual[k].v for k in range(4)),iv(0)) for i in range(4)]
    lins=[sum(e.maxabs() for e in row) for row in E]
    bound=max(z.maxabs()/rad+b for z,b in zip(shifts,lins))
    assert bound<F(1,10000)
    # R invertible: E=I-RJ(X) has norm <1, so RJ(x) is invertible on X.
    assert X[0].lo>0 and X[0].hi<X[1].lo and X[1].hi<1 and 0<X[2].lo and X[2].hi<X[3].lo and X[3].hi<1
    result={'half_height':'7/4','upper_pair_mass':'1','center_a_b_massA_massB':list(map(str,c)),
        'radius_each_coordinate':str(rad),'exact_rational_interval_krawczyk':True,
        'maximum_centered_image_radius_divided_by_input_radius_less_than':'1/10000',
        'approximate_image_radius_ratio_for_orientation':float(bound),'three_distinct_positive_mass_values':True}
    Path(__file__).with_name('four-collinear-certified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(result)
if __name__=='__main__':main()
