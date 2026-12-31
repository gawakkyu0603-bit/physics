"""Independent numerical consistency checks on finite chains for the Stokes draft."""
import numpy as np

def matrix(h,b,eps,theta,N):
    q=np.arange(1,N+1)
    t=q*h
    invL=(np.sinh(t)*np.cosh(t)-t)/(2*q*b*np.sinh(t)**2)
    invH=(np.sinh(t)*np.cosh(t)+t)/(2*q*b*np.cosh(t)**2)
    c=(invH-invL)/2
    M=np.diag(np.repeat(1+(invL+invH)/2,2)).astype(complex)
    i=np.arange(0,2*N,2)
    M[i,i+1]=-c*np.exp(-1j*q*theta)
    M[i+1,i]=M[i,i+1].conj()
    z=eps/2
    M+=np.diag(np.full(2*N-2,-z),2)+np.diag(np.full(2*N-2,-z),-2)
    v=np.zeros(2*N)
    v[:2]=z
    return M,v,c

def audit(h,b,eps,theta,N):
    def energy(th):
        M,v,c=matrix(h,b,eps,th,N)
        return (1-v @ np.linalg.solve(M,v)).real
    dt=1e-5
    diff=(energy(theta+dt)-energy(theta-dt))/(2*dt)
    M,v,c=matrix(h,b,eps,theta,N)
    z=eps/2
    q=np.arange(1,N+1)
    u=np.r_[1,np.linalg.solve(M,v)[::2]]
    j=np.real(u[1:]*np.conj(u[:-1]))
    grad=2*np.sum(q*c*np.imag(np.exp(1j*q*theta)*u[1:]**2))
    logdet=np.array([np.linalg.slogdet(M[2*i:,2*i:])[1] for i in range(N+1)])
    P=z**(2*np.arange(N+1))*np.exp(logdet-logdet[0])
    f=c*P[1:]
    s=2*(q*f @ np.sin(q*theta))
    for i in range(1,N):
        for r in range(i,N):
            k=q[:N-r]
            s+=4*j[i-1]*f[r-1]/(z*P[i-1]*P[i])*(f[r:] @ (k*np.sin(k*theta)))
    print((h,b,eps,theta,N),'finite difference',diff,'direct derivative',grad,'sine pairing',s)
    assert abs(s-grad)<1e-10 and abs(diff-grad)<1e-8
for p in [(.5,1,.8,.8,12),(.08,4,.97,1.1,15),(.1,.1,.95,2.8,17),(.3,50,.995,.04,16)]:
    audit(*p)
