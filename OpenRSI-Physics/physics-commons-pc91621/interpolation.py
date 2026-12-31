from fractions import Fraction as F
from itertools import product
def P(n):
    return F(2)**n
A=P(-6);B=P(-18);ee=P(-1800);la=P(-120)
N=P(600);dd=P(-260);nu=P(-750);s=P(-170)
checks=[
2*(A-4*B)>=F(1,64),
2*(A+4*B)<=1,
P(-2047)<=ee,
8*B*56<=1,
64*3<=P(8),
64+3*64**2<=P(14),
64+2*64**2+3*(64**2+2*64**3)<=P(23),
2*P(8)+4*P(14)+F(3,2)*(4*P(23)+12*P(14))<P(28),
P(28)/2<=P(30),
2*96<=P(30),
N*nu+(24/dd+15)*P(30)*(8/N+N*ee)<la,
P(11)*N*ee/nu<1,
P(-130)+P(11)*N*ee/(nu*s)+P(30)*(s+ee/s)<la,
1-4*la>F(1,2),
5/B<P(21),
F(3,8)-(F(3,8))**3>F(1,4),
F(5,8)-(F(5,8))**3>F(1,4),
3+1+2*B*P(21)<P(6),
P(6)/(2*B/4)<=P(25),
32*(1+F(33,32))*P(25)<P(32),
P(32)+P(21)<P(33),
3*4**3<P(8),
3*(2*P(8)+1)<P(11),
20*P(11)*P(33)*la<F(1,4)
]
print('rational margins',sum(checks),len(checks))
# Tents interpolate |cos| exactly on arcs where the signs agree.
# Each 2D sin-cos vector linear identity also has an exact rational test.
count=0
for a,b in [(3,4),(5,12),(8,15),(7,24)]:
    c=F(a*a-b*b,a*a+b*b); t=F(2*a*b,a*a+b*b)
    # coefficient (sin(delta-theta), sin(theta))/sin(delta)
    for m,n in product(range(-19,20),repeat=2):
        C=F(m*m-n*n,m*m+n*n) if m or n else F(1)
        S=F(2*m*n,m*m+n*n) if m or n else F(0)
        ck=(t*C-c*S)/t; ck1=S/t
        if ck+c*ck1!=C or t*ck1!=S:raise ArithmeticError
        count+=1
print('rational interpolation identities',count)
print('witness margin factors',float((N*nu+(24/dd+15)*P(30)*(8/N+N*ee))/la),float((P(-130)+P(11)*N*ee/(nu*s)+P(30)*(s+ee/s))/la))
