"""PC-90983. Outward fixed-point enclosure of the reference functions.
Python >=3.10, no external dependencies. Do not use -O.
"""
from math import isqrt
if not __debug__:
    raise SystemExit("Enable assertions")
U = 10**48
class I:
    __slots__ = ("l","h")
    def __init__(self,l,h=None):
        self.l=l
        self.h=l if h is None else h
        assert self.h>=l
    def __add__(x,y):
        y=q(y)
        return I(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __neg__(x):return I(-x.h,-x.l)
    def __sub__(x,y):return x+(-q(y))
    def __rsub__(x,y):return q(y)+(-x)
    def __mul__(x,y):
        if type(y) is int and y>=0:return I(x.l*y,x.h*y)
        y=q(y)
        if x.l>=0 and y.l>=0:return I(x.l*y.l//U,-(-x.h*y.h//U))
        c=(x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return I(min(c)//U,-(-max(c)//U))
    __rmul__=__mul__
    def __truediv__(x,y):
        if type(y) is int:
            assert y>0
            return I(x.l//y,-(-x.h//y))
        assert y.l>0
        return x*I(U*U//y.h,-(-U*U//y.l))
    def __rtruediv__(x,y):return q(y)/x
    def sqrt(x):
        return I(isqrt(x.l*U),isqrt(x.h*U)+1)
    def __repr__(x):return "[%.9g,%.9g]"%(x.l/U,x.h/U)
def q(x):
    if isinstance(x,I):return x
    assert type(x) is int
    return I(U*x)
def span(a,b):
    return I(q(a).l,q(b).h)
def expminus(x):
    assert 0<=x.l<=x.h<=U
    z=r=q(1)
    for n in range(1,25):
        z=-z*x/n
        r=r+z
    return span(r-z*x/25,r)
def step(end,source,e,h):
    # integral from left gridpoint to right + e times end;
    # e = exp(-rate*h). Source is enclosed on the whole cell.
    local=h*span(e,1)*source
    mid=span(e,1)*end+span(0,h)*source
    return e*end+local,mid
def certify(K=512,T=64):
    h=q(1)/K
    n=T*K
    e1,e2,e3=[expminus(h*i/4) for i in (1,2,3)]
    S0=[]
    ex=q(1)
    for i in range(n):
        t=I(i*h.l,(i+1)*h.h)
        r=t+4
        b=span(e2*ex,ex)/160
        f2=b*r*r
        V=r*r+(r+4)*(r+4)
        S=b*V
        p=(1-S-f2).sqrt()
        S0.append([t,r,V,f2,S,p])
        ex=ex*e2
    ST=ex*((T+4)**2+(T+8)**2)/160
    # Backward, m*r has rate 3/4. y is the longitudinal response.
    mr=span(q(133)/100,q(137)/100)*(T+4)
    y=span(-2,2)*ST
    for c in reversed(S0):
        t,r,V,f2,S,p=c
        mr,mrc=step(mr,r*p,e3,h)
        m=mrc/r
        k=p/(1-S)
        y,yc=step(y,(1-k*m)*f2/(1-S),q(1),h)
        dm=(q(3)/4-1/r)*m-p
        dk=k*f2*((q(3)/2-2/r)/(2*p*p)-1/(1-S))
        c.extend([m,yc+k*m,(k*m-1)*f2/(1-S)+dk*m+k*dm])
    m0=mr/4
    b0=y+q(8).sqrt()*m0/q(5).sqrt()
    c0=q(10)/3-q(10).sqrt()*m0
    print("m(0), b, c",m0,b0,c0)
    assert (q(13)/10).h<m0.l and m0.h<(q(134)/100).l
    assert q(1).h<b0.l and b0.h<q(2).l and -U<c0.l<=c0.h<0
    # Unnormalized W+ S integrated from the right.
    wend=ST*span(q(T)/12+q(8)/5,q(T)/12+q(26)/10)
    apend=span(0,q(T)/12+q(28)/10)
    cost=span(0,q(1)/100000)
    min_g=10*U
    min_w=10*U
    for c in reversed(S0):
        t,r,V,f2,S,p,m,z,dz=c
        g=t*t/48+11*t/12+(z-b0-c0*t/r)/2
        dg=t/24+q(11)/12+(dz-4*c0/(r*r))/2
        cost=cost+2*h*g*g*f2
        min_g=min(min_g,dg.l)
        wend,wt=step(wend,S*dg,q(1),h)
        wp=wt/S
        H=g+wp
        wm=g+S*H/(1-S)
        min_w=min(min_w,(dg-wm*f2/(1-S)).l)
        assert wp.h<=(q(41)/10+t/10).l, (t,wp)
        if t.l>=9*U//4:assert wm.l>41*U//10
        apend,ap=step(apend,wp*r*(r+4)/V,e2,h)
        d=(4*q(160).sqrt()*m0+t*(32+6*t+t*t/3))/V
        c.extend([wp,H,wm,ap,d])
    print("minima g' and W-' lower (scaled)",min_g,min_w)
    assert min_g>0 and min_w>0
    print('J(f)',cost)
    assert cost.h<297*U//10
    assert S0[9*K//4][4].h<30*U//100
    assert S0[9*K//4][4].l>29*U//100
    amr=4*apend*q(10).sqrt() # 4/f(0) = sqrt(160)
    max_m=0
    for c in S0:
        t,r,V,f2,S,p,m,z,dz,wp,H,wm,ap,d=c
        amr,a=step(amr,r*wm*p/(1-S),e1,h)
        am=a/r
        c.append(am)
        ratio=(d*ap+f2/S*m*am)/(4*H)
        max_m=max(max_m,ratio.h)
        assert ratio.h<U,(t,ratio)
    print("max stretch ratio upper (scaled)",max_m)
    assert (amr/(T+4)).h<4*(q(T*T)/48+9*q(T)/10).l
    HT=span(q(T*T)/48+9*q(T)/10,q(T*T)/48+T+10)
    tail=span(0,q(28)/10)*ST*HT
    max_tail=0
    for c in reversed(S0):
        t,r,V,f2,S,p,m,z,dz,wp,H,wm,ap,d,am=c
        if t.l<9*U//4: break
        integrand=f2*((r+4)/r*d*wp+p*am)/2
        tail,it=step(tail,integrand,q(1),h)
        mean=2+(8*(2*r+4)+32)/V
        loss=((1+t/6)*((q(41)/10+t/10)/2+q(16)/100)/2+2*(12*wm/5+q(6)/5)/9)/H
        total=mean+it/(S*H)+loss
        max_tail=max(max_tail,total.h)
        assert total.h<6*U,(t,total)
    print("max cutoff sum upper (scaled)",max_tail)
    print("PASS",n,"cells, scale",U)
def moments():
    # u >= 64. Both integrands are bounded by exp(-u/4).
    h=q(1)/512
    e=expminus(h/4)
    ex=q(1)
    J=[q(0) for _ in range(4)]
    for i in range(64*512):
        u=I(i*h.l,(i+1)*h.h)
        w=span(e*ex,ex)
        b=u+4
        a1=w*w*u*b/(u*u+b*b)
        a2=w*(q(2).sqrt()*u/4 if i<1024 else q(3)/4)
        J=[x+h*y for x,y in zip(J,[a1,u*a1,a2,u*a2])]
        ex=ex*e
    for j,v in enumerate([q(1)/2,q(16)/10,q(24)/10,q(12)]):
        assert (J[j]+(272 if j%2 else 4)*ex).h<v.l
    print("auxiliary upper integrals through 64",J)
if __name__=="__main__":
    moments()
    certify()
