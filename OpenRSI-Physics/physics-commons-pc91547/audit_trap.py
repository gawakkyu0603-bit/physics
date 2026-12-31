"""Independent Laplace-space consistency checks for the local weak-contrast draft."""
from math import sqrt, pi, cos, sin, fsum

tests=0
worst=0.0
for s in (.01,.1,.5,2.):
    z=s+1
    C=sqrt(z*z-1)
    rho=1/(z+C)
    for q in (.1,.45,1.,2.1,pi):
        a,b=cos(q/2),sin(q/2)
        d=z*z-a*a
        for k in (1,2,3,5,10,32):
            f=fsum((k-j)*rho**(abs(j)+abs(k-j)-k)*cos(j*q) for j in range(-250,251+k))/C**2
            h=z/(2*C*d)*(k+a*b*sin(k*q)/d)+(1-cos(k*q))/(4*b*b*d)*(1+2*a*a*b*b/d)
            # Independent integral for the quadratic Fourier-resolvent term
            if k<=5 and s<1:
                N=2048
                v=fsum(sin(k*p)*sin(p)/((z-cos(p))**2*(z-cos(p+q))) for p in (2*pi*j/N for j in range(N)))/N
                assert abs(v/(rho**k*h)-1)<1e-10
            worst=max(worst,abs(f/h-1))
            assert k/18<=f*C*d/z<=5*k*k
            tests+=1
print("Laplace checks",tests,"maximum relative discrepancy",worst)
assert worst<1e-10

