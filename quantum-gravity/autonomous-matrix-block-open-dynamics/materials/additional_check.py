import numpy as np
from itertools import combinations_with_replacement
from scipy.sparse import coo_matrix,diags,identity
from scipy.sparse.linalg import expm_multiply
from math import sqrt
def run(L):
 basis=[tuple(np.bincount(w,minlength=7)) for n in range(L+3) for w in combinations_with_replacement(range(7),n)]
 iof={w:i for i,w in enumerate(basis)}
 count=np.array(basis).sum(axis=1)
 d=len(basis);n=np.sum(count<=L)
 def a(k):
  i,j,x=[],[],[]
  for c,w in enumerate(basis):
   if w[k]:
    u=list(w);u[k]-=1
    i.append(iof[tuple(u)]);j.append(c);x.append(sqrt(w[k]))
  return coo_matrix((x,(i,j)),shape=(d,d)).tocsr()
 aa=[a(j) for j in range(7)]
 b=[(m+m.T)/sqrt(2) for m in aa]
 x=b[:3]; y=b[3:6]
 P=identity(d,format='csr')[:,:n]
 C=[(x[i]@y[j]-x[j]@y[i])@P for i,j in [(1,2),(2,0),(0,1)]]
 Q=sum(t.T@t for t in C)
 H=diags(count[:n]+3.5)+0.35*Q
 s=np.zeros(n); vac=np.zeros(n);vac[0]=1
 for k in (3,4,5):
  w=[0]*7;w[k]=2;s[iof[tuple(w)]]=1/sqrt(3)
 print('L,dim,amp',L,n,s@Q@vac)
 assert abs(s@Q@vac-sqrt(3/2))<1.e-13
 for t in [1e-2,5e-3,1e-3,1e-4]:
  val=abs(s@expm_multiply(-1j*t*H,vac))**2/(t*t)
  print(t,val,abs(val-.18375))
 assert abs(val-.18375)<1e-7
for L in (4,5,6):run(L)
