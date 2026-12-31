from fractions import Fraction as Q
from random import Random
r=Random(91621)
def cross(a,b,p):
 return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])
def hull(V):
 out=[]
 for points in (V,V[::-1]):
  p=[]
  for x in points:
   while len(p)>1 and cross(p[-2],p[-1],x)<=0:p.pop()
   p.append(x)
  out+=p[:-1]
 return out
pc=cc=inc=cnt=0
for k in range(250):
 V=hull(sorted(set((r.randrange(-30,31),r.randrange(-30,31))for i in range(r.randrange(12,45)))))
 if len(V)<4:continue
 pc+=1;seen=False
 for i,w in enumerate(V):
  a=V[i-1];b=V[(i+1)%len(V)]
  A=max(cross(w,b,x) for x in V);B=max(cross(a,w,x) for x in V)
  e=lambda x:Q(cross(w,b,x),A)
  f=lambda x:Q(cross(a,w,x),B)
  z=max(V,key=lambda x:e(x)+f(x))
  if e(z)+f(z)<=1:continue
  seen=True;cc+=1
  t=f(z)/f(b);s=e(z)/e(a)
  assert s+t>1
  assert all(s*av+t*bv-zv==(s+t-1)*wv for av,bv,zv,wv in zip(a,b,z,w))
  if e(a)==1 or f(b)==1:inc+=1
  A0=s*(1-e(a));B0=t*(1-f(b));Q0=s+t-1
  gap=Q0-A0-B0
  delta=gap/(4*(1+A0))
  sc=Q(1,2)+delta;tc=Q(1,2)+1/(4*delta)
  assert (sc-Q(1,2))*(tc-Q(1,2))==Q(1,4)
  assert A0*sc-(Q0-B0)/2<0
  for l in range(len(V)):
    norm=lambda x:cross(V[l-1],V[l],x)
    p=s*norm(a);rr=t*norm(b);q=Q0*norm(w)
    assert p+rr>=q
    # T's two diagonal entries and common off-diagonal
    a11=p*sc+(rr-q)/2;a22=q*tc+(rr-q)/2;a12=(rr-q)/2
    assert a11>=0 and a22>=0 and a11*a22>=a12*a12
    cnt+=1
 assert seen
print('polygon samples, corners, extra incidence',pc,cc,inc)
print('PSD positive generator evaluations',cnt)
