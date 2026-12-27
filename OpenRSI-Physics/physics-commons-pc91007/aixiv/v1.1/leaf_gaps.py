"""Additional exact diagnostics for PC-91007, run beside the pinned check.py. Apache-2.0."""
from check import K0, K1, Q, certified

def walk(l,h,d,e,depth=0):
    if not certified(l,h,d,e):
        assert depth < 20
        x,y=(l+h)/2,(d+e)/2
        for i,j in ((l,x),(x,h)):
            for m,n in ((d,y),(y,e)):
                yield from walk(i,j,m,n,depth+1)
        return
    b,m=(1+2*l)/3,1-l
    P=max(Q(9,2)*b**3*d,Q(4,3)*b**4)
    T=(Q(49,16)-Q(25,4)*d*(1-d))*h**2
    y=max(l*l,(1-2*e)**2/(1-e))
    a1,b1=3*K0*l*l*d,1-4*K1*h
    a2,b2=K0*l*P-Q(16,27)*K1*h*m**3*e,1-Q(32,27)*K1*h*m*m
    g=a2+b2*y-T
    if g<=0:
        g=a1+b1*y-T
        if b1<0:g=min(g,((a1-T)*b2-(a2-T)*b1)/(b2-b1))
    assert b2>0 and g>0
    yield b2,g,Q(1,4**depth)

s,g,w=zip(*walk(Q(1,10),Q(1),Q(0),Q(1,2)))
assert sum(w)==1 and len(s)==1831
assert min(s)==Q(39869,80000) and min(g)==Q(289307016345041,91458405306204160000)
print(len(s),min(s),min(g),sum(w))
