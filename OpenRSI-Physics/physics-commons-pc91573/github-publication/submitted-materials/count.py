"""Count all mirror shapes for 2 <= A <= 61/20. Python-flint 0.9.0."""
from flint import arb as R, ctx
from collections import Counter
ctx.prec = 92
half = R(1)/2
p = (1+R(5).sqrt())/2
counts = Counter()

def data(x,k,s):
    y=(1-(x-half)*(x-half)).sqrt()
    w=s*(1-x*x).nonnegative_part().sqrt()
    z=y+w
    a=1+2*x
    b=half*half+z*z
    d=4*x*x
    if not (a>0 and b>0 and d>0): return None
    U,V,C=((-k*t.log()/2).exp() for t in (a,b,d))
    u,v,c=1-U,1-V,1-C
    B=2*x*z
    T=w+B
    G=2*B*T*u*v-T*T*u*u-4*B*w*v*c
    M=u*T/(2*z*v)
    L=u*y*(2*x-M)/(v*w)
    dy=(half-x)/y
    dw=-x/w
    dz=dy+dw
    du=k*U/a
    dv=k*V*z*dz/b
    dc=k*C/x
    dB=2*(z+x*dz)
    dT=dB+dw
    J=2*((dB*T+B*dT)*u*v+B*T*(du*v+u*dv))-2*T*u*(dT*u+T*du)
    J-=4*((dB*w+B*dw)*v*c+B*w*(dv*c+v*dc))
    return a,b,d,G,J,M,L

def visit(left,right,s,low,high,anchor=None,level=0):
    x=left.union(right)
    k=low.union(high)
    z=data(x,k,s)
    counts['cells']+=1
    if z:
        a,b,d,g,j,m,l=z
        if anchor is None:
            if b>a or b>d or g>0 or g<0 or m<0 or l<0:return
        elif (j>0 or j<0) and m>0 and l>0:
            if anchor=='concave':
                if not (b<a and b<d):raise ArithmeticError('minimum')
            return
    if level>=36:raise ArithmeticError(x,k,s,anchor,z)
    if 16*(right-left)>high-low:
        mid=(left+right)/2
        visit(left,mid,s,low,high,anchor,level+1)
        visit(mid,right,s,low,high,anchor,level+1)
    else:
        mid=(low+high)/2
        visit(left,right,s,low,mid,anchor,level+1)
        visit(left,right,s,mid,high,anchor,level+1)

def run():
    lo,hi=R(2),R(61)/20
    for s in [-1,1]:
        for a,b,root in [(-375,-315,None),(-315,-304,'star' if s==-1 else None),
                          (-304,-250,None),(250,530,None),(530,544,'concave' if s==-1 else None),
                          (544,804,None),(804,814,'convex' if s==1 else None),(814,1000,None)]:
            visit(R(a)/1000,R(b)/1000,s,lo,hi,root)
    for i in range(1024):
        k=lo+(hi-lo)*R(2*i+1,1)/2048
        h=data(R(530)/1000,k,-1)[3]
        t=data(R(544)/1000,k,-1)[3]
        if not h*t<0:raise ArithmeticError(h,t)
    print('Cells',counts['cells'],'brackets',1024)
    print('PASS')
if __name__=='__main__':run()
