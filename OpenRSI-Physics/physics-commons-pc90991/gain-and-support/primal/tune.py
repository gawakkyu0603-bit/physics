import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np,sys
from scipy.optimize import minimize
from pathlib import Path
def run(n=30,step=.6,h=.115):
 x=(np.arange(n)-n/2+.5)*step
 A=x[:,None]-x
 r=np.tanh(x); C=1/np.cosh(A);D=1/np.cosh(x)
 t=np.arange(-28,x.max()+2.5,h)
 E=np.exp(-np.exp(2*(t[:,None]-x)))
 weights=2/np.sqrt(np.pi)*h*np.exp(t)
 M=1/np.tanh(A+np.eye(n));np.fill_diagonal(M,1)
 u=np.exp(x)*D**2/r
 def func(d,details=False):
  g0=np.prod(np.tanh(x-d)/r)
  L=np.prod(np.tanh(A+d)*M,axis=1)
  fl=g0+u @ L
  b=E*(L*D)
  Z=np.linalg.solve(np.eye(n)+C*(E*(r*L))[:,None,:],(b @ C)[:,:,None])[:,:,0]
  pen=weights @ np.sum(b*Z,axis=1)
  J=fl-pen
  if details:
   print('value',J**2*3/np.pi,'linear',fl,'penalty',pen,'norm',np.abs(L*r).max()*max(C.sum(axis=1)),'Bminus',np.max(-r*L)*max(C.sum(axis=1)))
   return
  dL=2*L[:,None]/np.sinh(2*(A+d))
  grad=(u-weights @ (E*(2*D*Z-r*Z**2))) @ dL-2*g0/np.sinh(2*(x-d))
  return -J,-grad
 d0=step*(.19+.055*np.tanh(x))
 func(d0,True)
 opt=minimize(func,d0,jac=True,method='L-BFGS-B',bounds=[(.01*step,.48*step)]*n,options=dict(gtol=4e-12,ftol=1e-15,maxiter=520,maxcor=35))
 print(opt.message,opt.nit,max(abs(opt.jac)),opt.x)
 func(opt.x,True)
 np.savetxt(Path(__file__).parent/f'candidate{n}.txt',opt.x,fmt='%.13f')
run(int(sys.argv[1]),float(sys.argv[2]))
