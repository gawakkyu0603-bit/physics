# Independent review of the PC-90991 lower certificate

2026-12-27 UTC. I checked the following SHA-256 snapshots.

| File | SHA-256 |
|---|---|
| lower.md | 1DC7AF023C2394BE327B34079D2B80FCF4830EC701A2F338C6E83685B0E25780 |
| lower.py | D7A752A5EF155838DD55797BFA8298D649233BABC81C6F7FE0D6AB41EBEF3265 |
| d90.txt | F5209E4D4881CFCFA6B8F87FCBEB0D5624985905E3D258394EBB7FAD1F44B3D2 |
| pc90991/solution.md | 6BE6EC6C36B7CE2FFA538AAF80640839FF5EB84D6282E575F6C3E9C3E350A297 |

I found no correction required for the claimed lower bound $G>1.53543309$ under equation (2) of [the solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739). The full asymptotic theorem is an input to this review.

## Analytic checks

* With $q=e^{-2iu}$ the lower semicircle has $T=i\tan u$ and $W=e^{-i\pi/4}(\tan u)^{-1/2}$. Reflection gives $E(gW)=L/(2\sqrt\pi)$. Thus the linear term in (2) is $2\sqrt\pi cJ$ and its competition with $-\pi^2c^2/3$ gives $3J^2/\pi$ for $J>0$.
* Each factor is the ratio of two Blaschke factors. The only poles in the disk are $r_i$, with $|x_i|\ge0.235$. The displacement checks $0<d_i<0.21$ prevent pole-zero collisions. On a closed annulus with inner radius strictly above all $|r_i|$ the rational function is bounded. This justifies radial passage using the integrable bound on $W$ and the bounded inner exponential. In $gW/q$, the additional pole at zero contributes $\prod a_i/r_i$. Each $r_i$ contributes $R_i e^{x_i}/r_i$ with $R_i=D_i^2\lambda_i$. The sign of $1/r_i$ matters at the negative poles.
* Extracting the $q^{-j}$ coefficient gives $\sum_i R_i r_i^{j-1}e^{-s_iy^2}$. The extra factor $r_i$ in the Hankel diagonal is necessary since the first entry is $B_2$. No orthogonality assumption enters here. In particular $\|U\|^2=\|U^TU\|\le S$ by symmetry and the row sum test. The lower bound on $I+K$ follows by discarding the positive diagonal terms before applying this estimate. The inverse is taken in the original Hilbert space. For $z$ in the 90 coordinates the residual in that space is exactly $U(b-z-\operatorname{diag}(p)Cz)$. Completing the square gives the stated trial expression and its one-sided error. Density permits this infinite but square-summable trial.
* On the complex strip the continuation is bilinear with transpose. For $s>0$, the derivative along the argument $\theta$ of $\exp(-se^{2t}e^{i\theta})$ for real $t$ has absolute value $z_0\exp(-z_0\cos\theta)$ with $z_0=se^{2t}$. Integration for $|\theta|\le2\delta$ gives the perturbation used in the code. The resulting inverse bound is strict and holds throughout the strip. The majorant is integrable on every horizontal and decays uniformly on the two vertical ends. Thus contour shifts for the periodized Fourier coefficients give the displayed geometric error series. For the right truncation $4s_{89}u_*^2=4\exp(50.4-41.83)>1$, so the comparison with the decreasing integral is valid. Both truncations start with the first omitted node one step beyond the corresponding integral endpoint.

## Numerical checks

Running the original script with python-flint 0.9.0 gave a linear coefficient of $1.37648960343237805939\ldots$, trapezoid value $0.09611922861840903164\ldots$, and allowances $5.17749\cdot10^{-32}$, $2.88420\cdot10^{-13}$, $1.68916\cdot10^{-13}$ for the solves, infinite trapezoid and discarded nodes respectively. The reported lower endpoint was $1.5354330937042406459\ldots$.

I also ran the code below in the directory containing d90.txt. It changes the grid, precision and residual estimate. It computes the residues directly as products in the disk, using unnormalized columns $V_{ji}=r_i^{j-1}$ with Gram matrix $G_{ik}=1/(1-r_ir_k)$. In this paragraph $G$ denotes the matrix. Write $v=Vb$, $K=V\operatorname{diag}(p)V^T$ for $b_i=R_i e^{-s_i y^2}$ and $p_i=r_i b_i$. With $e=b-z-\operatorname{diag}(p)Gz$, the absolute difference between $P$ and $b^TGz$ is bounded by
$$
 \kappa^{-1}\|Vb\|\|Ve\|
 \le\kappa^{-1}\left(\sum_i |b_i|/D_i\right)
                 \left(\sum_i |e_i|/D_i\right).
$$
Here $\kappa>0.32748$ is a lower bound for the smallest singular value on the new strip. The normalized row sum was below $6.685$, and the bounds for the negative part and total norm were below $0.412$ and $1.023$. On 1191 nodes the integral estimate was $0.096119228618439173735\ldots$ with total error allowance below $9.85\cdot10^{-16}$. This also certifies the requested threshold, with the independent endpoint $1.5354330937054053317\ldots$.

```python
from flint import arb as R, arb_mat as Mat, ctx
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from math import prod
ctx.prec=224
n=90
x=[R(94*i-4183)/200 for i in range(n)]
r=[t.tanh() for t in x]
a=[(t-R(d)).tanh() for t,d in zip(x,Path("d90.txt").read_text().split())]
D=[(1-t*t).sqrt() for t in r]
res=[(t-a[i])*(1-t*t)/(1-a[i]*t)*prod(
    (t-w)*(1-u*t)/((t-u)*(1-w*t)) for j,(w,u) in enumerate(zip(a,r)) if i!=j)
    for i,t in enumerate(r)]
assert all(z>0 for z in res)
s=[(1-t)/(1+t) for t in r]
G=[[1/(1-t*u) for t in r] for u in r]
rho=max(sum(a*b*t for t,b in zip(row,D)) for a,row in zip(D,G))
coeff=[t*h/(u*u) for t,h,u in zip(r,res,D)]
minus=rho*max(-t for t in coeff)
mx=rho*max(abs(t) for t in coeff)
d=R(29)/100
kappa=1-minus-mx*2*d/((2*d).cos()*R(1).exp())
assert kappa>R(1)/4
print('rho, neg, norm, margin',*[t.str(15) for t in (rho,minus,mx,kappa)])
L=prod(u/t for u,t in zip(a,r))+sum(h/(t*z.sqrt()) for h,t,z in zip(res,r,s))
print('constant', L.str(28))
H=R(1)/20
M=Mat(G)
A=np.array(G,dtype=float)
left,right=-680,510
val=R(0)
defect=R(0)
for j in range(left,right+1):
    y=(j*H).exp()
    b=[h*(-y*y*z).exp() for h,z in zip(res,s)]
    p=[t*w for t,w in zip(b,r)]
    z=[R(float(t)) for t in np.linalg.solve(np.eye(n)+np.array(p,float)[:,None]*A,np.array(b,float))]
    Gz=list(M*Mat(n,1,z))
    e=[u-t-w*v for u,t,w,v in zip(b,z,p,Gz)]
    val+=y*sum(t*u for t,u in zip(b,Gz))
    defect+=y*sum(t/u for t,u in zip(b,D))*sum(abs(t)/u for t,u in zip(e,D))/kappa
pi=R.pi()
co=[(t/u)**2*rho/kappa for t,u in zip(res,D)]
R1=sum(t/z.sqrt() for t,z in zip(co,s))*(pi/(2*(2*d).cos())).sqrt()/2
a0=(left*H).exp()
a1=(right*H).exp()
z=s[-1]
assert 4*z*a1**2>1
tail=sum(co)*(a0+(-2*z*a1**2).exp()/(4*z*a1))
err=H*defect+tail+2*R1/((2*pi*d/H).exp()-1)
print('trapezoid, solve error, all error',*[v.str(20) for v in (H*val,H*defect,err)])
j0=L-2*(H*val+err)/pi.sqrt()
assert j0>0
print('bound',(3*j0*j0/pi).str(24))
assert 3*j0*j0/pi > R('1.53543309')
```
