"""PC-91095. Numerical diagnostics, not proof. Python >=3.10, standard library."""
from decimal import Decimal as Q, localcontext
from math import floor, ceil

def mesh(D, pi):
    # Inverse quadratic phase on the increasing branch. The edge phases are half-integers.
    phase = lambda t: (D*t-3*t*t/2)/(pi*pi)
    inv = lambda y: (D-(D*D-6*pi*pi*y).sqrt())/3
    left = floor(phase(-D)-Q('0.5'))+Q('0.5')
    right = ceil(phase((D-20)/3)-Q('0.5'))+Q('0.5')
    assert -D-1 <= inv(left) <= -D and (D-20)/3 <= inv(right) <= (D-10)/3
    for k in range(ceil(left),ceil(right)):
        t = inv(k)
        assert abs(phase(t)-k) < Q('1e-40')
        s = 1+t.exp()
        w = 2*(s-1)*pi*pi/(s**3*(D-3*t))
        assert w>0
        yield s,w

def run(digits, D):
    with localcontext() as ctx:
        ctx.prec = digits
        # Gauss-Legendre pi.
        a,b,t,p = Q(1),1/Q(2).sqrt(),Q('0.25'),1
        for _ in range(10):
            c=(a+b)/2
            t-=p*(a-c)**2
            a,b,p=c,(a*b).sqrt(),2*p
        pi=(a+b)**2/(4*t)
        D=Q(D)
        pts=list(mesh(D,pi))
        # Integrate the squared H norm of the uncompressed mesh error directly.
        # With z=s+t-1, the Gram entry is z^-2+(s+t)z^-3+3st/(2z^4).
        val=Q(1)
        for j,(s,w) in enumerate(pts):
            val-=4*w/(s*s)
            for k in range(j+1):
                r,h=pts[k]
                z=s+r-1
                val+=(1+(j!=k))*w*h*(z*z+(s+r)*z+Q('1.5')*s*r)/(z**4)
        assert val>0
        high=sum(s>1+1 for s,w in pts)
        assert high<=D*D/(6*pi*pi)+1
        return high,len(pts),val.sqrt()*D.exp()/D**2

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print('Quadratic mesh before compression. Scaled error is exp(D) ||G0-G*||_H / D^2.')
    for d in [24,36,48,60,72]:
        u=run(112,d)
        v=run(144,d)
        assert u[:2]==v[:2] and abs(u[2]-v[2])<Q('1e-20')
        print('D=%d positive-log nodes=%d total nodes=%d scaled error=%.10f'%(d,*v))
    print('PASS. Finite checks only. No nonlinear optimum is inferred.')
