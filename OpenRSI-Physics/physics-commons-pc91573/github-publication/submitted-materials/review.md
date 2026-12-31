# Independent audit of the three-shape count

**Verdict.** I found no gap in the reduction or the finite certificate for $2\le k\le61/20$, conditional on the uniform reflection theorem with its shortest-edge convention. I checked `census.md` at SHA-256 prefix `b88c5c2450dc` and `count.py` at `8fea393e2540`. This review concerns the count of shapes and mass vectors, up to the stated equivalence.

## Analytic checks

1. In unit order $(p_0,p_2,p_4,p_1,p_3)$ the mirror pairs are the first two and the third and fifth points. The complementary lengths in the order $p_0,\ldots,p_4$ are $b,b,a,d,a$. In particular $r=b$ by the normalized representative used in the uniform theorem. The inequalities $b\ge1/2$, $a,d\ge b$ give $x\ge-3/8$ and $|x|\ge1/4$. Reality of $w$ gives $|x|\le1$ and then $y>0$. Both signs of $w$ and both signs of $x$ are retained. The cases $w=0$ and $z=0$ are correctly excluded. At $z=0$ the ordinate difference of the two forces in the manuscript is $\alpha y$, with $a^2=3/2$.
2. Computing the five accelerations in these coordinates gives the three scalar consistency equations in the manuscript, including the signs for negative $x,w,z$. The first two give $2z\beta M=\alpha T$ and $w\beta L=\alpha y(2x-M)$. The remaining equation becomes $4xw\gamma=\alpha(2x-M)T$. Multiplication by $2z\beta$ and substitution of $M$ yields $G=0$. All divisions are reversible by the excluded cases, $y>0$, and $\beta\ne0$. Both marked regular intervals have $b$ bounded away from one, as does the concave interval. The force field with scalar linear part has the required center after mass-weighted summation. Pairing the full attractions yields a positive multiplier because $\sum_{i<j}m_i m_j |q_i-q_j|^{2-k}>0$. The temporary mass scale is immaterial after normalization.
3. The equal-mass regular roots $x=(1-\sqrt5)/4$ and $x=(1+\sqrt5)/4$ have $w<0$ and $w>0$, respectively. Their different radii at unit-edge scale prevent their identification even after forgetting the ordering. On the middle marked interval $w<0$ and $y^2-w^2=x-1/4>0$ imply $0<z<y$. The apex is strictly inside the trapezoid. The derivative and endpoint tests give exactly one root for every exponent, and the implicit function theorem applies locally even at the ends of the exponent interval. Uniqueness makes the local branches agree.

## Reproduction and independent checks

- Running `python count.py` with `python-flint==0.9.0` reproduced `Cells 489620 brackets 1024` and `PASS`. With squared lengths in the implementation, the derivatives of $(\alpha,\beta,\gamma)$ are $(k a^{-k}/a^2,k b^{-k}zz'/b^2,k d^{-k}/x)$ in the manuscript's length notation. I checked all product-rule terms of $G'$ and the two signs of $w'=-x/w$. Unmarked boxes include the endpoints of the marked ones. The union and midpoint operations cover both children, and the nonnegative restriction for $1-x^2$ preserves every admissible point.
- A separate interval calculation used $P=T\alpha$, $Q=B\beta$, $H=w\gamma$, $G=P(2Q-P)-4QH$ and $L=(2Q-P)\alpha y/(2z\beta^2w)$. At 128 bits, with a different splitting ratio and an explicit guard before all mass divisions, it closed 255,768 boxes at maximum depth 26. All 1,313 exponent brackets passed the equivalent endpoint test $4xw\gamma-\alpha(2x-M)T$. The code below reproduces this second calculation.
- As a numerical diagnostic only, I formed the original accelerations at 129 equally spaced exponents, solved three component differences as a linear system for $M,L,\lambda$ at each trial $x$, and used the fourth difference for the concave scalar root. Over all three families the maximum absolute component residual in the original equations was below $2\times10^{-15}$ in double precision. The count relies on interval enclosures.

<details>
<summary>Independent interval calculation</summary>

~~~python
from flint import arb as R, ctx
ctx.prec=128
half=R(1)/2
def nz(v):return v>0 or v<0
def val(x,k,s,root):
    y=(1-(x-half)*(x-half)).sqrt()
    w=s*(1-x*x).nonnegative_part().sqrt()
    z=w+y
    a=1+2*x
    b=half*half+z*z
    d=4*x*x
    if not root and (b>d or b>a):return True
    if not (a>0 and b>0 and d>0):return False
    A,B,D=[(v.sqrt().log()*(-k)).exp() for v in (a,b,d)]
    u,v,g=1-A,1-B,1-D
    T=w+2*x*z
    P,Q,H=T*u,2*x*z*v,w*g
    F=P*(2*Q-P)-4*Q*H
    if not root and nz(F):return True
    if not (nz(z) and nz(v) and nz(w)):return False
    M=P/(2*z*v)
    L=(2*Q-P)*u*y/(2*z*v*v*w)
    if not root:return M<0 or L<0
    if not (M>0 and L>0 and (root!=2 or (b<d and b<a))):return False
    y1=(half-x)/y
    w1=-x/w
    z1=y1+w1
    X1=2*(z+x*z1)
    P1=(w1+X1)*u+T*k*A/a
    Q1=X1*v+2*x*z*z*k*B*z1/b
    H1=w1*g+w*k*D/x
    return nz(2*((Q-P)*P1+P*Q1)-4*(Q1*H+Q*H1))
X=[(-375,-315,0),(-315,-304,1),(-304,-250,0),(250,530,0),(530,544,2),(544,804,0),(804,814,3),(814,1000,0)]
num=0
last=0
for i,j,tag in X:
    for s in (-1,1):
        t=tag if s==(-1 if tag==1 or tag==2 else 1) else 0
        st=[(R(i)/1000,R(j)/1000,R(2),R(61)/20,0)]
        while st:
            l,r,u,v,d=st.pop()
            num+=1
            last=max(d,last)
            if val(l.union(r),u.union(v),s,t):continue
            if d>=40:raise ArithmeticError(l,r,u,v,d)
            if 23*(r-l)>v-u:
                m=(l+r)/2
                st.extend([(l,m,u,v,d+1),(m,r,u,v,d+1)])
            else:
                m=(u+v)/2
                st.extend([(l,r,u,m,d+1),(l,r,m,v,d+1)])
print('Cells',num,'depth',last)
for j in range(1313):
    k=2+R(21)/20*R(2*j+1,1)/2626
    sides=[]
    for i in (530,544):
        x=R(i)/1000
        w=-(1-x*x).sqrt()
        z=(1-(x-half)*(x-half)).sqrt()+w
        a=(1+2*x).sqrt()
        b=(half*half+z*z).sqrt()
        D=2*x
        T=w+2*x*z
        A,V,C=[1-(t.log()*(-k)).exp() for t in (a,b,D)]
        M=A*T/(2*z*V)
        sides.append(4*x*w*C-A*(2*x-M)*T)
    if not (sides[0]*sides[1]<0):raise ArithmeticError(k)
print('Brackets 1313 PASS')
~~~

</details>
