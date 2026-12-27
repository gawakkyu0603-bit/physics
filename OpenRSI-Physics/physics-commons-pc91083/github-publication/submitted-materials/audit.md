# Independent audit of the towing gap from area one eighth

**Verdict, 27 December 2026.** I found no substantive defect in the claimed partial theorem for [PC-091083](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433). Under the stated hypotheses, the argument establishes
\[
 S(A)-M(A)\ \ge\ \frac1{20}+2(A-1/8)\qquad(A\ge1/8).
\]
This leaves the all-area question open. The [Zhang–Cui note](https://github.com/DelicateNorman/channel-towing-symmetry/tree/0840b9809dd6faa7758cc6b1df709774b836c5e3) reports strict improvement for sufficiently small areas and for \(A\ge 9/8\). Its small-area assertion has no explicit threshold here. The additional explicit interval is \([1/8,9/8)\). I did not reverify the earlier small-body Green-function sign certificate, which the new comparison does not use.

I reviewed the problem snapshot, the supplied TeX of the prior note and the proposed [proof](solution.md), [checker](check.py), [data](certificate.json) and [record](log.md). I reran the standard-library verifier and then checked both numerical inequalities by different methods in rational arithmetic. This is a computational review by a separate AI worker, without human peer review or formal verification.

## 1. Lower bound for all symmetric bodies

**Zero flux.** Distributionally,
\[
 \partial_x\int_{-1}^1u_1(x,y)\,dy=-u_2(x,1)+u_2(x,-1)=0.
\]
The flux is square integrable on the infinite line, hence zero. This identity includes the solid region. It gives both zero wall values for the stream function defined by vertical integration. The corresponding derivative identity \(\psi_x=-u_2\) follows from the bottom trace and yields the needed \(H^2\) regularity. Averaging with \(-\psi(x,-y)\) preserves the constraints and decreases or preserves energy. For the averaged field \(\psi-y\) has zero gradient in a connected open body and is odd, hence vanishes there. It follows on almost every projected slice that \(\psi(h)=h\) and \(v(h)=1\), even if the section contains fluid gaps. This uses the continuous slice representatives for \(\psi,v\). No condition on \(v\) throughout the filled hull is needed. The projection is an interval by connectedness and \(\int 2h\ge A\) has the correct direction for the positive multipliers.

**Transverse cost.** The core moment of \(p'=v_y+T'\) against \(y\) on \([0,h]\) is \(-C\). The wall-side residual after subtracting the linear interpolant has integral \(-G\), with zero endpoint traces. The squared norms of the testing functions are \(h^3/3\) and \((1-h)^3/12\). Doubling the half-strip result gives the three weights \(2,6,24\) in \(g_T\). In the cross term \(\int v_yP_2'=0\) requires both vanishing velocities on the walls and zero mean. Also
\(\int_{-1}^1P_2\cos(k_ny)\,dy=6(-1)^n/k_n^2\).
Consequently \(\int(T')^2=\sum k_n^2t_n^2-6z^2\). The minus sign in \(W\) is correct.

**Longitudinal cost.** The sine coefficient of \(\psi\) is \(p_n/k_n\) by the zero wall values. This yields \(p_n\in H^2(\mathbb R)\) directly from \(\psi\in H^2\). Keeping \(2\int |v_x|^2\) and \(\int |\psi_{xx}|^2\) everywhere, and projecting \(\int |v_y|^2\) only off the projection interval, avoids double counting. Orthogonality with norm one gives exactly the three modal terms in the proof. The proposed comparison function has continuous derivatives through order three. At the join,
\[
 -P-2U=a/4-3d/2=-1/2+bd,\qquad 2P+3U=2d.
\]
Thus its weak fourth derivative produces no boundary distribution. The right forcing is one inside, zero outside. Integrating its inside profile directly gives
\[
 R=P+a^2/6+d/(2a)-bd/2
   =5a/8-1/4+a^2/6+(2+a)^2/[16a(3/2+b)].
\]
Scaling back from \(\xi=kx\) gives the cross term \(2k^2t_n\int_Ip_n\) and cost \(Lk^2t_n^2R\), as required for cancellation.

**Lengths and endpoints.** The small-length Jensen bound uses \(H\ge1/2\) and \(g_0(H)/(2H)\ge112\). The tangent at \(24/125\) has slope \(9384500000/104060401>90\) and intercept \(137477000/104060401>1\). For the remaining lengths, replacing \(b\) by \(1.4142\) increases the positive rational term. Expanding \(k^2(1+R)\) then leaves positive coefficients for positive powers of \(k\), so \(355/113\) is safe. Multiplication by \(L\) yields a convex penalty, including the linear term \(-6Lz^2\). The two length endpoints therefore suffice for each fixed height. Integrating the resulting bound in \(x\) produces \(25/2+\lambda(A-1/8)\), which dominates the advertised affine lower bound since \(\lambda\ge45\).

## 2. Independent continuous-height check

The supplied verifier accepted 241 cells with maximum depth seven. I checked the signs in its half-angle bounds, the midpoint trigonometric error budgets, and the quadratic minorant estimate. In particular \(G''=(1-h)V''/2\) and \(C''=-V'-hV''\), and the accumulated midpoint error controls the function and first derivative. The near-wall shortcut uses \(G(1)=1\). The ten length rows are contiguous from \(0.125\) to \(7.013\).

My alternative check avoids trigonometric interval subdivision. Let \(K\) be the larger of the two endpoint thresholds on the right of the proposed inequality (2). Define \(D_0=C/h^3\) by continuation at zero. For \(0<h<1\), the inequality is equivalent to positivity of
\[
 U=2(1-h)^2 V^2+6h^3(1-h)^3D_0^2+24G^2
   -(2\lambda h+K)(1-h)^3.
\]
For each row, approximate \(V\) by the degree-100 even Taylor polynomial using \(p=3.141592653589793\) in place of \(\pi\). Round coefficient \(j\) down to a multiple of \(2(j+1)10^{-40}\). The constant coefficient is unchanged. Since \(\sum|t_n|<3,\ |z|<2\), the error is bounded by \(10^{-12}h^2\). Indeed each frequency substitution costs at most \(n^2\pi|\pi-p|h^2\) by the sine bound, the Taylor remainder at most \(16^{102}h^{102}/102!\), and rounding all nonconstant coefficients costs less than \(10^{-35}h^2\). The errors in \(D_0\) and \(G\) are at most \(2\cdot 10^{-12}\) each. The true bounds \(|V|\le6,\ |G|\le9,\ |D_0|\le252\) follow from the mass bounds, \(V'(0)=0\), \(|V''|\le756\), and \(C'=-hV'\). Hence the total error in \(U\) is below \(10^{-7}\).

I rounded \(K\) upward by at most \(10^{-80}\) and subtracted \(10^{-5}\) before testing the resulting degree-202 polynomial. In the Bernstein basis on \([0,1]\) a polynomial with strictly positive coefficients is positive, by nonnegativity and partition of unity. Exact midpoint subdivision until this condition held took 19 terminal intervals across all ten rows, at depth at most two. In input order the counts were \(1,2,1,1,1,2,3,3,3,2\). This independently proves the full height inequality, with room for the approximation error.

## 3. Upper bound, geometry and area

The data give 40 as \(N\), 55 as \(J\), 56 horizontal knots and 111 vertical knots before endpoint repetition, with a \(58\times113\) coefficient array. All interior knot increments are strictly positive. The widest central body section lies between \(0.41820294\) and \(0.65379706\), with height \(H_*=0.23559412\). The nested positive spans give a finite staircase polygon with connected interior. The corners, including reentrant ones, satisfy the Lipschitz condition. There is positive wall clearance.

Summing horizontally over strips of constant vertical index, instead of summing the proposed vertical columns, gave
\[
 A_*=\frac{312500001690121}{2500000000000000},
 \qquad
 \sigma=\frac{312500000000000}{312500001690121},
 \qquad \sigma A_*=\tfrac18 .
\]
I checked the linear reproduction condition at all the active coefficients by these horizontal strips. The vertical Greville numerator is multiplied by \(10^6\) because the knot denominator is \(10^8\), averaging uses three knots, and the coefficient denominator is \(3\cdot10^{14}\). This gives exactly \(\psi=y+\mathrm{const}\). Clamping the last two rows and outer two columns at each wall gives zero value and normal derivative there. The first two rows are equal, so the normal derivative vanishes at the reflection seam. Traces of the tangential derivative agree by the common trace of the spline. Thus the reflected and zero-extended function belongs to \(H^2\).

The horizontal rescaling introduces factors \(\sigma,\sigma^{-1},\sigma^{-3}\) for squared derivatives with zero, one and two horizontal differentiations, respectively. I instead built the Gram integrals directly on the scaled knots. For extra length \(d=(A-1/8)/H_*\ge0\), translating the two halves apart and inserting the central profile matches the value and both first derivatives. The added area is \(H_* d\), and the only added energy is \(d\int|\psi_{yy}(0,y)|^2dy\). Each finite target area gives a bounded body. The construction enforces zero flux through the clamped stream function and requires no force or torque restrictions.

## 4. Independent rational energy integral

The supplied verifier uses cell polynomials and outward rounding of the Gram entries. Its maximum over four corners is valid for either sign of the coefficient product. I recomputed the result with no rounding using the truncated-power divided difference
\[
 B_i(x)=(t_{i+4}-t_i)[t_i,\ldots,t_{i+4}]\bigl(s-x\bigr)_+^3 .
\]
For repeated knots the divided difference of order \(d\) uses the derivative divided by \(d!\). Derivatives in \(x\) are obtained before taking differences. The seven open nodes \(j/8\), \(1\le j\le7\), in each cell integrate the polynomial products exactly through degree six with the weights in Appendix B. Negative weights cause no precision issue in exact arithmetic. I kept the two Gram matrices rational and contracted them with the data over common integer denominators. The right-half norms in increasing order of horizontal derivative were approximately \(4.83750236412024,\ 0.481691309664217,\ 0.417244002564759\). The following floors were obtained by integer division.
\[
 \lfloor10^{13}E_*\rfloor=124362579720268,\qquad
 \left\lfloor10^{13}H_*^{-1}\int_{-1}^1|\psi_{yy}(0,y)|^2dy\right\rfloor
 =428712251112455.
\]
They imply both desired strict upper estimates \(E_*<249/20\) and slope \(<43\). The proof therefore survives independent continuous-height and spline-integration checks. The remaining difficulty concerns smaller areas. Extrapolating the affine bounds there would be invalid because the multiplier step and the inserted-length step both use \(A\ge1/8\).

## Reproduction

I ran the original command `python -I -B check.py` in `research`. Both independent snippets below were run using the Python standard library from its parent directory. The input SHA-256 digests are listed for version control.

~~~text
EE7D4018C52DEFCF66AC4B657CE92AFCBA2B43DC7A9B1FE1D8D3CD74ECBF8CA6  research/proof.md
64950B4715C17B780B7B6D61096227887416C409855F737945CBE36787A660BB  research/check.py
D57C7E981E32EFDAA997F1D27C607F7DC617162D903611FA898781A4C23BFDE0  research/certificate.json
~~~

### Appendix A. Polynomial lower check

~~~python
from fractions import Fraction as F
from math import factorial,comb,lcm
import json
rows=json.load(open('certificate.json'))['lower']
p=F('3.141592653589793')
assert F(16**102,factorial(102))<F(1,10**30)
def arc(n,d):return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(d))
assert p<16*arc(5,14)-4*arc(239,5)<16*arc(5,15)-4*arc(239,4)<p+F(1,10**15)
def prod(*polys):
    z=[1]
    for q in polys:
        y=[0]*(len(z)+len(q)-1)
        for i,a in enumerate(z):
            if not a:continue
            for j,b in enumerate(q):y[i+j]+=a*b
        z=y
    return z
def plus(*polys):
    ans=[0]*max(map(len,polys))
    for p in polys:
        for j,v in enumerate(p):ans[j]+=v
    return ans
def prove(a):
    d=len(a)-1;c=[comb(d,j) for j in range(d+1)];D=lcm(*c)
    p=[v*(D//x) for v,x in zip(a,c)]
    v=[sum(p[k]*comb(j,k) for k in range(j+1)) for j in range(d+1)]
    def sub(v,n):
        if min(v)>0:return 1,n
        assert n<14
        A=[];B=[]
        for j in range(d+1):
            A.append(v[0]<<(d-j));B.append(v[-1]<<(d-j));v=[u+w for u,w in zip(v,v[1:])]
        a,b=sub(A,n+1);c,e=sub(B[::-1],n+1)
        return a+c,max(b,e)
    return sub(v,0)
for l,r,la,*v in rows:
    t=[F(x,10**6) for x in v]
    z=sum((-1)**j*x for j,x in enumerate(t,1))
    assert sum(map(abs,t))<3 and abs(z)<2
    def K(L):
        W=-6*z*z
        for j,v in enumerate(t,1):
            k=F(355*j,113);a=k*L/2
            W+=k*k*v*v*(F(3,4)+5*a/8+a*a/6+(2+a)**2/(16*a*F('2.9142')))
        return W+(F(25,2)-F(la,8))/L
    bound=max(K(F(l,1000)),K(F(r,1000)))
    S=10**40
    # Round the V coefficient at degree j to multiples of 2(j+1)/S.
    V=[0]*101
    for j in range(0,101,2):
        w=(-1)**(j//2)*sum(v*(n*p)**j for n,v in enumerate(t,1))/factorial(j)
        if j==0:w+=1+z/2
        if j==2:w-=3*z/2
        V[j]=2*(j+1)*(w*S//(2*(j+1)))
    B=[0]+[x//(j+1) for j,x in enumerate(V)]
    C=plus(B,prod([0,-1],V))
    assert all(x==0 for x in C[:3])
    A=[1,-1]
    G=plus(B,[x//2 for x in prod(A,V)])
    f=plus(prod([2],A,A,V,V),prod([0,0,0,6],A,A,A,C[3:],C[3:]),prod([24],G,G),prod([-int(bound*S*S//1)-1,-2*la*S*S],A,A,A),[-S*S//100000])
    print(l,r,prove(f),flush=True)
~~~

### Appendix B. Exact scaled integral

~~~python
import json
from fractions import Fraction as F
from math import factorial,comb,lcm
p=json.load(open('certificate.json'))['upper']
X,Y,C,N,J,offset=[p[k] for k in ['X','Y','C','N','J','offset']]
base=10**8;scale=3*10**14
assert len(C)==len(X)+2 and all(len(t)==len(Y)+2 for t in C)
assert X[0]==0 and Y[0]==-base and Y[-1]==base
assert C[0]==C[1] and all(v==0 for i,row in enumerate(C) for j,v in enumerate(row) if i>=len(X) or j<2 or j>=len(Y))
H=Y[J+N-1]-Y[J-N+1]
print('height',H,'lower',Y[J-N+1],'upper',Y[J+N-1])
area=F(sum(2*X[i]*(Y[J+N-i]-Y[J+N-i-1]+Y[J-N+i+1]-Y[J-N+i]) for i in range(1,N)),base**2)
print('area before scaling',area)
a=F(1,8)/area
ys=[Y[0]]*3+Y+[Y[-1]]*3
for r in range(1,N):
    for j in [J-r,J+r-1]:
        for t in range(j,j+4):
            for i in range(N-r+3):
                assert C[i][t]==offset+sum(ys[t+1:t+4])*10**6
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
nodes=[F(i,8) for i in range(1,8)]
weights=[]
for r in nodes:
    v=[1]
    for t in nodes:
        if t!=r:v=mul(v,[-t/(r-t),1/(r-t)])
    weights.append(sum(x/(j+1) for j,x in enumerate(v)))
for j in range(7):assert sum(x**j*w for x,w in zip(nodes,weights))==F(1,j+1)
print('weights',list(map(str,weights)))
def B(T,x,k):
    deg=3-k
    y=[max(F(0),t-x)**deg for t in T]
    for d in range(1,5):
        y=[(y[i+1]-y[i])/(T[i+d]-T[i]) if T[i+d]!=T[i] else
           (comb(deg,d)*(T[i]-x)**(deg-d) if T[i]>x and d<=deg else F(0)) for i in range(5-d)]
    return y[0]*(T[4]-T[0])*(-1)**k*F(factorial(3),factorial(deg))
def gram(kn,k):
    T=[kn[0]]*3+kn+[kn[-1]]*3
    G=[{} for _ in range(len(kn)+2)]
    for i,(l,r) in enumerate(zip(kn,kn[1:])):
        assert r>l
        for t,w in zip(nodes,weights):
            x=l+t*(r-l)
            b=[B(T[j:j+5],x,k) for j in range(i,i+4)]
            assert sum(b)==(1 if k==0 else 0)
            for p,cp in enumerate(b,i):
                for q,cq in enumerate(b,i):G[p][q]=G[p].get(q,0)+(r-l)*w*cp*cq
    L=lcm(*(v.denominator for row in G for v in row.values()))
    return [{i:x.numerator*(L//x.denominator) for i,x in row.items()} for row in G],L
def mat(A,C):return [[sum(c*C[j][k] for j,c in row.items()) for k in range(len(C[0]))] for row in A]
E=0
for k in range(3):
    U,Lu=gram([F(x,base)*a for x in X],k)
    V,Lv=gram([F(y,base) for y in Y],2-k)
    L=mat(U,C);R=mat(V,list(zip(*C)))
    d=F(sum(v*R[j][i] for i,row in enumerate(L) for j,v in enumerate(row)),Lu*Lv*scale**2)
    print('order',k,'norm2',float(d),'denominator bits',d.denominator.bit_length(),flush=True)
    if k==0:
        slope=F(base*sum(R[j][0]*v for j,v in enumerate(C[0])),H*Lv*scale**2)
        print('slope',float(slope),flush=True)
    E+=(2,4,2)[k]*d
print('energy',float(E),'interval',E*10**13//1,slope*10**13//1)
assert E<F(249,20) and slope<43
~~~

## Release response

The area range and the earlier small-area result are distinguished in the opening and closing statements. The supplied generator and a separate diagnostic are optional. The proof relies on the exact certificate. Development paths and hashes refer to the files before packaging. Local links and the two embedded verification input paths now refer to their locations in this directory.
