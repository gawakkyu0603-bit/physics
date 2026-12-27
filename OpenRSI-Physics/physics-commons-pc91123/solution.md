# Strict decrease of the inclination instability density near evection

**Solution of [PC-91123, Issue 9718](https://github.com/OpenRSI-Foundation/physics-commons/issues/9718).** Yes. In fact $P'(a)<0$ and $P(a)>0$ for every $a>0$.

The [pinned proposal of Zhang and Cui, pp. 3–6](https://github.com/DelicateNorman/evection-inclination/blob/975e1df8877465962737799252e6a1d8c8ef7625/proof.tex) gives a branch duality, a scattering criterion $P=(2/\pi)\arctan |r|$ and an exponential upper bound. We use the duality on two opposite sides of a complex-time rectangle. Its monodromy measures the scattering amplitude through a connection between the two singularities inside. The connection is controlled by a positive integral operator of norm at most $1/8$.

Set
$$
 \sigma=\sqrt{2a},\qquad \kappa=\sqrt{(1+a)/2},\qquad
 g(x)=\sigma^2+x(1-x).
$$
Here is the resulting formula, with all integrations on a fixed real interval:
$$
 \boxed{\quad
 \tan\!\left(\frac{\pi P(a)}2\right)=|r(a)|
 =\frac{\pi\sqrt e}{2\sigma\sinh(\pi\kappa)}\,\psi(0),
 \qquad (I+K)\psi=1 ,
 \quad} \tag{1}
$$
$$
 (Kf)(u)=\int_u^1 dx\int_x^1
 \frac{e^{x-y}x^2(1-y)^2}{4(1-x)y\sqrt{g(x)g(y)}}\, f(y)\,dy .
 \tag{2}
$$
We will prove that $7/8\le\psi\le1$ and $0<\partial_{\log\sigma}\psi(0)\le1/4$. Thus even the factor $1/\sigma$ more than offsets any increase of $\psi(0)$. We also get the leading strong-precession asymptotic
$$
 P(a)\sim\frac{2\sqrt e}{\sqrt{2a}}\exp\!\left(-\pi\sqrt{(1+a)/2}\right).
 \tag{3}
$$

## 1. Real-axis transfer

We recall the reduction to fix the normalizations. Write
$$
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 B=\operatorname{diag}(1,-1),\quad
 \mathcal R(s)=e^{\kappa Js},\quad
 \Omega=\sqrt{1+1/a},\quad p=\frac{w}{a\Omega}.
$$
For the larger root let $R=y/a$ and $D=\sin^2\theta+2\delta$. In time $s$ defined by $dt/ds=\sqrt{a/2}\,R$ with midpoint $\theta(0)=\pi/2$, the energy equation gives
$$
 R=e^{2b},\qquad \sinh b=\sqrt{D/(8a)},\qquad
 \theta'=-\sqrt{D(1+D/(8a))}.
$$
The vector $(q,p)^T$ satisfies the linear system with coefficient
$$
 A_\delta(s)=\kappa
 \begin{pmatrix}0&-R^{-2}\\ (a+R\cos^2\theta)/(1+a)&0\end{pmatrix}.
$$
This is even on the half turn $[-L_\delta,L_\delta]$ from $\theta=\pi$ to $0$. At $\delta=0$ direct substitution gives, with $C=\cosh s$ and $d=(1+8a)^{-1/2}$,
$$
 R=\frac{C+d}{C-d},\qquad
 c=\cos\theta=\frac{\sinh s}{\sqrt{C^2-d^2}},\qquad
 h=\sin\theta=\frac{\sqrt{1-d^2}}{\sqrt{C^2-d^2}}.
$$
In particular the limiting coefficient is meromorphic:
$$
 A(s)=\kappa\begin{pmatrix}
 0&-\big((C-d)/(C+d)\big)^2\\
 \big(a+(C^2-1)/(C-d)^2\big)/(1+a)&0
 \end{pmatrix}. \tag{4}
$$

Write $F'=AF$, $F(0)=I$. Then $M=\lim_{x\to\infty}\mathcal R(-x)F(x)$ exists by integrability of $A-\kappa J$ on the real half line. Put
$$
 S=MBM^{-1}B,\qquad r=M_{\cdot1}\cdot M_{\cdot2}.
$$
Since $BAB=-A$ and $A$ is even, $F(-x)=BF(x)B$. The transfer $T_x$ from $-x$ to $x$ consequently satisfies
$$
 T_x=\mathcal R(x) S\mathcal R(x)+o(1).
 \tag{5}
$$
All transfers have determinant one. In the unitary basis of columns $(1,\mp i)^T/\sqrt2$, the real matrix $S$ has the form
$$
 \begin{pmatrix}\alpha&\bar\beta\\ \beta&\bar\alpha\end{pmatrix},
 \qquad |\alpha|^2-|\beta|^2=1,\qquad |\beta|^2=r^2 .
$$
Indeed direct multiplication gives $\|S\|_F^2=2+4r^2$.

For clarity, (5) gives the same leading trace at $x=L_\delta$ for the finite-gap half turn. On its positive half, $\|A_\delta-\kappa J\|\le C_a\sqrt D$ since $R=1+O_a(\sqrt D)$ and $1-\cos^2\theta\le D$. The integral of this bound on $[x,L_\delta]$ is at most $C_a\theta(x)$ by the angle equation. Compact convergence followed by $x\to\infty$ thus gives $L^1$ convergence of the perturbations extended by zero. The rotated initial-value integral equation gives convergence of the rotated transfers, and evenness gives the trace assertion. Furthermore
$$
 L_\delta=\int_0^{\pi/2}\frac{d\theta}{\sqrt{D(1+D/(8a))}}
 =\tfrac12\log(1/\delta)+\ell(a)+o(1)
$$
by subtracting $(\theta^2+2\delta)^{-1/2}$, with remainder $O_a(\sqrt{\theta^2+2\delta})$ near zero. The half-turn trace is therefore $2|\alpha|\cos(\kappa\log(1/\delta)+\varphi)+o(1)$. A change of starting phase conjugates the transfer. The full turn squares the half-turn map since the coefficients repeat, so the criterion is absolute half-turn trace greater than two. The vanishing trace error affects the limiting fraction only within arbitrarily small neighborhoods of the finitely many threshold phases per period. This proves $P=(2/\pi)\arctan |r|$, including the case $r=0$.

## 2. A rectangle of height $i\pi$

Along the upper side $s=x+i\pi$ the coefficient (4) is obtained from the real one at $x$ by replacing $R$ with $R^{-1}$ while keeping $c^2$. The real branch duality from the proposal takes the following form:
$$
 G(x)=\begin{pmatrix}-R c&-\Omega h\\ h/\Omega&-c/R\end{pmatrix},
 \qquad G'+GA(x)=A(x+i\pi)G.
 \tag{6}
$$
Here $R,c,h$ use the real argument $x$. This identity can also be checked directly using $R'=-2d\sinh x/(C-d)^2$, $c'=C(1-d^2)/(C^2-d^2)^{3/2}$, $h'=-C\sinh x\,h/(C^2-d^2)$ and $\Omega\sqrt{1-d^2}=4\kappa d$. In particular $\det G=1$, $G(-\infty)=I$ and $G(+\infty)=-I$. Thus the left-to-right transfer on the top edge is $G(x)T_xG(-x)^{-1}=-T_x+o(1)$. The minus sign is important.

On a rectangle of real extent $[-x,x]$ and imaginary height $\pi$ the two upwards transfers converge to $D_*=\mathcal R(i\pi)$, because (4) tends to $\kappa J$ uniformly along each vertical side. Starting at the bottom left and going counterclockwise, the trace of the resulting monodromy tends by (5) to
$$
 -\operatorname{tr}(D_*^{-1} S^{-1}D_* S)
   =-2+4\sinh^2(\pi\kappa)\,r^2 . \tag{7}
$$
For the equality, $D_*$ has diagonal entries $e^{-\pi\kappa},e^{\pi\kappa}$ in the basis of Section 1.

For every $x>0$ the enclosed singularities are precisely $s=i\arccos d$ and $s=i(\pi-\arccos d)$. The trace is independent of the size of the rectangle by analytic continuation and conjugacy under change of base point. It equals the trace of the product of the two positive local monodromies, based between the singularities with connecting paths along the intervening segment. Indeed the boundary can be shrunk to two small circles joined by the segment traversed in both directions. The order of the two factors does not affect the trace.

## 3. Connection between the two singularities

On the imaginary segment put $s=it$ and $u=(1-\cos t/d)/2$, increasing from zero to one with $du/dt=\sqrt{g(u)}$. This is a holomorphic coordinate locally along the segment, including each endpoint, with the square root positive on it. Set $Q=q$, $Y=-i\kappa p$. In this section primes denote derivatives in $u$. Equation (4) becomes
$$
 Y=p_0 Q',\qquad Y'=-b_0 Q,\qquad
 p_0=\frac{(1-u)^2\sqrt g}{u^2},\qquad
 b_0=\frac{\sqrt g}{2u^2}-\frac{a}{2\sqrt g}.
 \tag{8}
$$
The change of dependent variables is constant, so the monodromy trace is unchanged.

The scalar equation $(p_0 Q')'+b_0 Q=0$ has regular singular ends. At zero the exponents are $0,3$, from $p_0'/p_0=-2/u+O(1)$ and $b_0/p_0=O(1)$. At $v=1-u=0$ one has $p_0\sim\sigma v^2$ and $b_0\to\sigma/4$, giving a repeated exponent $-1/2$. By the regular-singular expansion choose the following two real solutions on the open segment:
$$
 Q_L=\frac{u^3}{3\sigma}(1+O(u))\quad(u\to0),\qquad
 Q_R=v^{-1/2}(1+O(v))\quad(v\to0),
$$
with analytic factors after the displayed powers are removed. Put $c_*=\lim_{u\downarrow0}Q_R(u)$. The possible logarithm at zero multiplies the higher power and does not affect this limit. We will show $c_*>0$ in Section 4.

The constant determinant $Q_R Y_L-Q_L Y_R$ equals $c_*$ by evaluation at zero, since $Y_L\to1$ and $Y_R=O(1/u)$. To compute both local logarithms, first note that $Q_R=c_*+O(u^2)$ as $u\to0$. The linear coefficient vanishes by the $-2/u$ term in $p_0'/p_0$. Now
$$
 b_0=\frac{\sigma}{2u^2}+\frac{1}{4\sigma u}+O(1),
 \qquad
 Y_R=\frac{\sigma c_*}{2u}-\frac{c_*}{4\sigma}\log u+O(1).
$$
Thus the logarithmic part of the right solution at zero is $-c_* Q_L\log u/(4\sigma)$ in the $Q$ component. At the other end use
$$
 (Q_L/Q_R)'=\frac{c_*}{p_0 Q_R^2}=\frac{c_*}{\sigma v}+O(1).
$$
Consequently $Q_L/Q_R=-(c_*/\sigma)\log v$ plus a function analytic at $v=0$. Both $Q_R$ and its derivative acquire the square-root sign change upon a positive loop there. In the ordered solution basis $(L,R)$ the two monodromies are therefore
$$
 T_0=\begin{pmatrix}1&-\pi i c_* /(2\sigma)\\0&1\end{pmatrix},
 \qquad
 T_1=\begin{pmatrix}-1&0\\2\pi i c_* /\sigma&-1\end{pmatrix}.
$$
Their product has trace $-2+\pi^2 c_*^2/\sigma^2$. Comparing with (7) gives
$$
 |r|=\frac{\pi c_*}{2\sigma\sinh(\pi\kappa)}
 \tag{9}
$$
once positivity is established.

## 4. A uniform bound for the connection and its derivative

Factor the right solution as
$$
 Q_R(u)=H(u)\psi(u),\qquad
 H(u)=\frac{e^{(1-u)/2}}{\sqrt{1-u}} .
$$
The exponential makes the residual small with a fixed sign. Indeed $H'/H=u/(2(1-u))$, so (8) gives
$$
 \frac{(p_0 H')'}H+b_0
 =\frac{(1-u)g'}{4u\sqrt g}+\frac{\sqrt g}{4}-\frac{a}{2\sqrt g}
 =\frac{(1-u)^3}{4u\sqrt g}.
$$
It follows that
$$
 (m\psi')'=-n\psi,\qquad
 m=\frac{e^{1-u}(1-u)\sqrt g}{u^2},\qquad
 n=\frac{e^{1-u}(1-u)^2}{4u\sqrt g}.
$$
The right normalization gives $\psi(1)=1$ and $m\psi'\to0$ there. Integrate twice towards the left. This yields (2) and $(I+K)\psi=1$ since the kernel is $n(y)/m(x)$ for $u<x<y<1$. The equation extends to $u=0$ by continuity. For $0<x<y<1$ the kernel is bounded by
$$
 \frac14 e^{x-y}\left(\frac{x(1-y)}{y(1-x)}\right)^{3/2}\le\frac14
$$
using $g(x)\ge x(1-x)$ at both arguments. In particular all integrals converge and $\|K\|_{C[0,1]\to C[0,1]}\le1/8$.

For any continuous nonnegative nonincreasing $f$, $Kf$ is also nonnegative and nonincreasing and satisfies $Kf\le f/8$ pointwise. Thus the alternating Neumann series gives
$$
 \tfrac78 f\le (I+K)^{-1}f\le f .
$$
Applying this to $f=1$ proves $7/8\le\psi\le1$. In particular $c_*=\sqrt e\,\psi(0)>0$, completing (1).

Write a dot for $\partial_{\log\sigma}$. The derivative of the kernel is the kernel multiplied by
$$
 -\left(\frac{\sigma^2}{g(x)}+\frac{\sigma^2}{g(y)}\right).
$$
This and the uniform majorant justify differentiation in operator norm by dominated convergence on the whole triangle. The bounded inverse then gives
$$
 (I+K)\dot\psi=-\dot K\psi=:f .
$$
This $f$ is nonnegative and nonincreasing by its integration domain, strictly positive at zero, and $f\le2K\psi=2(1-\psi)\le1/4$. Applying the same inverse bounds yields $0<\dot\psi(0)\le1/4$. Finally
$$
 \partial_{\log\sigma}\log |r|
 = \frac{\dot\psi(0)}{\psi(0)}-1
   -\pi\kappa\coth(\pi\kappa)\frac{a}{1+a}
 \le -\frac57-\pi\kappa\coth(\pi\kappa)\frac{a}{1+a}<0 .
$$
Since $\sigma$ increases with $a$, (1) proves strict decrease throughout the requested range. The density stays positive at every finite strength. As $\sigma\to\infty$ the kernel tends to zero almost everywhere under the same bound, so $\psi(0)\to1$. Formula (3) follows.

The proof concerns the exact limiting system of the question, with no uniform-in-gap assertion about a prior orbital averaging limit.
