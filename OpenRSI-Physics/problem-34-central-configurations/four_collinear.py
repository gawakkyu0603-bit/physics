"""Independent inverse-mass search for four collinear central masses plus two off-line bodies."""
from math import sqrt
from pathlib import Path
import json

def get(h,a):
    def inv(x):return (x*x+h*h)**(-1.5)
    def F(x):return inv(x-1)+inv(x+1)
    def T(x):return (x-1)*inv(x-1)+(x+1)*inv(x+1)
    def J(x):return (1-x)*inv(1-x)+(1+x)*inv(1+x)
    f=F(a)
    # Find outer root, enforcing that a is on the strictly ascending branch.
    if F(a+.000001)<=f:return
    left=a+.000001;right=2+a
    if F(right)>f:return
    for _ in range(60):
        mid=(left+right)/2
        if F(mid)>f:left=mid
        else:right=mid
    b=(left+right)/2
    if b-a<.0001:return
    aa=1/(4*a*a)-f*a;ab=-1/(b-a)**2+1/(a+b)**2-f*a;ac=f*a-T(a)
    ba=1/(b-a)**2+1/(a+b)**2-f*b;bb=1/(4*b*b)-f*b;bc=f*b-T(b)
    d=aa*bb-ab*ba
    if abs(d)<1.e-10:return
    ma=(ac*bb-ab*bc)/d;mb=(aa*bc-ba*ac)/d
    return .25+ma*J(a)+mb*J(b)-f*(1+ma+mb),b,ma,mb

def main():
    results=[]
    for k in range(2,195):
        h=k/100;prior=None
        for j in range(1,501):
            a=j/501
            z=get(h,a)
            if z is None or min(z[2:])<=0:prior=None;continue
            if prior and z[0]*prior[1][0]<0:
                left,l=prior;right=a
                for _ in range(45):
                    mid=(left+right)/2;w=get(h,mid)
                    if w[0]*l[0]>0:left=mid
                    else:right=mid
                root=(left+right)/2;w=get(h,root)
                if abs(w[0])<1.e-7:
                    results.append([h,root,*w[1:]])
            prior=(a,z)
    print('solutions',len(results),results[::max(1,len(results)//12)],flush=True)
    Path(__file__).with_name('four-collinear-numeric.json').write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__':main()
