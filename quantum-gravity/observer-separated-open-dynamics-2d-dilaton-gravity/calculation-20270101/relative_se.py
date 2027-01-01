import math
for T in (1/12,1/(24*math.pi**2)):
 K=[0,0]+[(-1)**j*math.factorial(j)*48*math.pi**2*T**(j+1)*(1-T**(j-1))/(j-1) for j in range(2,9)]
 m=[1,0]
 for n in range(2,9):m.append(sum(math.comb(n-1,k-1)*K[k]*m[n-k]for k in range(2,n+1)))
 for j,p in enumerate(([-m[2],0,1],[-m[3],-3*m[2],0,1],[-m[4]+6*m[2]**2,-4*m[3],-6*m[2],0,1]),2):
  print(T,j,(sum(a*b*m[u+v]for u,a in enumerate(p)for v,b in enumerate(p))/100000)**.5/abs(K[j])*100)
