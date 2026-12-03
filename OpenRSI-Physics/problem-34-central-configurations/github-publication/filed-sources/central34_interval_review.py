"""Independent interval contraction with analytic derivatives for the six-body example."""
from fractions import Fraction
from pathlib import Path
import json
import mpmath as mp

iv=mp.iv
iv.dps=45
mp.mp.dps=55

def interval(q):
    return iv.mpf(q.numerator)/q.denominator

def equations(X):
    a,b,A,B=X;h=iv.mpf(7)/4
    def fields(x):
        m=x-1;n=x+1;s=m**2+h**2;t=n**2+h**2
        u=1/(s*iv.sqrt(s));v=1/(t*iv.sqrt(t))
        up=-3*m*u/s;vp=-3*n*v/t
        return (u+v,up+vp,m*u+n*v,u+v+m*up+n*vp,-m*u+n*v,-u+v-m*up+n*vp)
    f,fp,T,Tp,J,Jp=fields(a);g,gp,U,Up,K,Kp=fields(b)
    l=f*(1+A+B);lp=fp*(1+A+B);k=(b+a)**(-2);m=(b-a)**(-2)
    kp=-2/(a+b)**3;ma=2/(b-a)**3;mb=-ma
    F=[f-g,A/(4*a**2)+B*(k-m)+T-l*a,B/(4*b**2)+A*(k+m)+U-l*b,
       iv.mpf(1)/4+A*J+B*K-l]
    D=[[fp,-gp,0,0],
       [-A/(2*a**3)+B*(kp-ma)+Tp-l-a*lp,B*(kp-mb),1/(4*a**2)-a*f,k-m-a*f],
       [A*(kp+ma)-b*lp,-B/(2*b**3)+A*(kp+mb)+Up-l,k+m-b*f,1/(4*b**2)-b*f],
       [A*Jp-lp,B*Kp,J-f,K-f]]
    return F,D


def main():
    src=Path(__file__).with_name('four-collinear-certified.json')
    obj=json.loads(src.read_text());q=[Fraction(s) for s in obj['center_a_b_massA_massB']]
    r=Fraction(obj['radius_each_coordinate']);c=list(map(interval,q))
    X=[iv.mpf([interval(x-r).a,interval(x+r).b]) for x in q];f,d=equations(c);_,B=equations(X)
    J=mp.matrix([[mp.mpf(float(iv.mpf(t).mid)) for t in row] for row in d])
    pre=J**(-1);RR=[[interval(Fraction(round(float(pre[i,j])*10**11),10**11)) for j in range(4)] for i in range(4)]
    bound=[]
    for i in range(4):
        delta=abs(sum(RR[i][k]*f[k] for k in range(4)))/interval(r)
        for j in range(4):
            delta+=abs(iv.mpf(int(i==j))-sum(RR[i][k]*B[k][j] for k in range(4)))
        bound.append(delta)
    assert all(y < iv.mpf(1)/10000 for y in bound)
    assert X[0].a>0 and X[0].b<X[1].a and X[1].b<1 and X[2].a>0 and X[3].a>0
    print('Independent upper endpoints of centered-row image radius / input radius:')
    print([float(x.b) for x in bound])

if __name__=='__main__':main()
