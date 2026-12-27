"""A rational all-pass profile with 90 real poles. Requires numpy and python-flint 0.9.0."""
from pathlib import Path
from math import prod
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from flint import arb, arb_mat, ctx
import numpy as np
if not __debug__: raise RuntimeError('Run with assertions enabled')
ctx.prec=144
d=[arb(a) for a in Path(__file__).with_name('d90.txt').read_text('ascii').split()]
n=len(d)
assert n==90 and all(0<a<arb('.21') for a in d)
x=[arb(47)*(2*j+1-n)/200 for j in range(n)]
r=[t.tanh() for t in x]
D=[1/t.cosh() for t in x]
C=[[1/(t-u).cosh() for u in x] for t in x]
lam=[d[i].tanh()*prod((t-u+d[j]).tanh()/(t-u).tanh() for j,u in enumerate(x) if i!=j) for i,t in enumerate(x)]
assert all(l>0 for l in lam)
S=arb(7)
assert all(sum(row)<S for row in C)
a=[l*t for l,t in zip(lam,r)]
b=[l*t for l,t in zip(lam,D)]
assert all(-S*u<arb('.45') and S*abs(u)<arb('1.1') for u in a)
delta=arb('.28')
assert arb('.45')+arb('1.1')*2*delta/((2*delta).cos()*arb(1).exp())<1-arb(1)/4
s=[(-2*t).exp() for t in x]
M=4*S*sum(y*y for y in b)
pi=arb.pi()
norm=4*S*sum(y*y*t.exp() for y,t in zip(b,x))*pi.sqrt()/(2*(2*(2*delta).cos()).sqrt())
h=arb('.06')
left,right=-480,420
strip=2*norm/((2*pi*delta/h).exp()-1)
yl=(left*h).exp()
yr=(right*h).exp()
tail=M*(yl+(-2*s[-1]*yr**2).exp()/(4*s[-1]*yr))
linear=prod((t-u).tanh()/v for t,u,v in zip(x,d,r))+sum(t.exp()*y*z/v for t,y,z,v in zip(x,b,D,r))
mat=arb_mat(C)
c=np.array(C,dtype=float)
total=arb(0);allowance=arb(0)
for k in range(left,right+1):
    y=(k*h).exp()
    E=[(-y*y*f).exp() for f in s]
    p=[l*g for l,g in zip(a,E)]
    v=[l*g for l,g in zip(b,E)]
    # Floating-point proposals. Only their certified residuals are needed.
    trial=np.linalg.solve(np.eye(n)+np.array(p,dtype=float)[:,None]*c,np.array(v,dtype=float))
    z=[arb(float(t)) for t in trial]
    Cz=list(mat*arb_mat(n,1,z))
    res=[t-u-f*g for t,u,f,g in zip(v,z,p,Cz)]
    val=sum(g*(t+e) for g,t,e in zip(Cz,v,res))
    err=4*S*sum(abs(t)**2 for t in res)
    total+=h*y*val
    allowance+=h*y*err
print('linear',linear)
print('quadrature',total)
print('residual budget',allowance)
print('strip budget',strip)
print('tails budget',tail)
A=linear-2/pi.sqrt()*(total+allowance+strip+tail)
assert A>0
bound=3*A*A/pi
print('lower certificate',bound)
assert bound>arb('1.53543309')
