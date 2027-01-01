"""Exploratory replay only. Use the published exact certificates for proofs."""
import numpy as np
from scipy.optimize import linprog
def opt(t,ph):
 c=-np.expm1(-t)/t
 x=np.arange(.005,20,.01)
 p=np.exp(-x[:,None]/t)
 A=-p*c
 A[:,ph]=-p[:,ph]*np.exp(-d[ph])
 C=1+np.zeros(len(t))
 C[ph]=(1+d[ph])*np.exp(-d[ph])
 S=t/np.exp(t)
 z=np.linspace(.001,1,1200)
 g=z[:,None]**((t-.5)*10)*t**2.5
 M=np.block([[A,-np.eye(len(x))],[-g,np.zeros((len(g),len(x)))]])
 bounds=[(-20,0) if q else (0,20) for q in ph]+[(0,None)]*len(x)
 res=linprog(np.r_[C,.01*np.ones(len(x))],A_ub=M,b_ub=np.zeros(len(M)),A_eq=np.r_[S,np.zeros(len(x))][None,:],b_eq=[1],bounds=bounds)
 v=res.x[:len(t)]
 print(res.fun/2,v,v*t**2.5,d)
 print("rounded", np.rint(10000*v*t**2.5).astype(int))
 return .01*p[A@v>0].sum(0)
t=np.array([.5,.7,.9,1.7])
ph=np.array([False,True,False,True])
d=np.array([0.,0.,0.,.2])
for _ in range(1):d=opt(t,ph)
