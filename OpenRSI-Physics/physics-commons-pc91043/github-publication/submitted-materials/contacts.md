# The terminal set of negative contacts

This supplement uses the notation and compact saturation theorem of [proof.md](solution.md). In particular $D=w-K$, $u=-\phi$, $L=(-\Delta)^{3/2}$, $Lu=2\pi\beta$ and $Lw=2\pi\mu-3\,dX$. The fixed source is Zhang and Cui, [The edge of a friction pad](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.pdf). We use its stated lower bound $K>0.1122$ as an input. The only additional numerical certificate here is [check.py](check.py).

**Claim.** There is a common radius $b>1$ such that on $(b,\infty)$ we have $\phi=w=0$ and $\beta$ has strictly negative analytic density. In $(1,b)$ the negative part of $\beta$ is purely atomic, with no possible accumulation except $b$. The statement concerns the support of the fixed dual and applies to every primal limit. In particular the terminal flat portion cannot be preceded by a separate cluster of negative contacts.

## 1. The inside of the disk

We first certify $\phi(y)>0$ for $0\le y<1$. Let
$$
\begin{aligned}
k&=0.1122,\quad a=1.935,\quad q=0.345718,\quad h=1.192733,\quad
Y=1/q,\quad p=(Y-3/2)/(Y-h),\\
F(z)&=A(z,1),\qquad B(z)=\int_0^1 t A(z,t)\,dt,\\
D_0(x)&=Y^3[3B(x/Y)-pF(hx/Y)-(1-p)F(x)],\\
S(x)&=A(x,1)-A(x,2)+1,\qquad H(x)=9D_0(x)+aS(x).
\end{aligned}
$$
These are the two trial rings from §9 of the note. The first term of $D_0$ integrates $A(x,t)$ against $\rho$ on $[0,Y]$. The other two terms subtract masses $Y^2ph,Y^3(1-p)$ at $Y/h,1$ respectively. Thus $\int D_0\,d\beta\ge K$ because $\phi$ is the distance potential of $\beta$, $\int\phi\,d\rho=K$ and the exterior sign holds. Also $\int S\,d\beta=-\phi(2)\ge0$. We will use
$$
H(x)-9k<t(x)=1-\partial_2 A(x,1),\qquad
H(x)+9k>f(x)=1+x-A(x,1)
\quad(x\ge0).
\tag{A}
$$
Indeed by convexity in $y$,
$$
t(x)\le \frac{A(x,y)-y-A(x,1)+1}{1-y}\le f(x)\qquad(0\le y<1).
$$
The middle expression and $H$ both vanish at $x=0$. Integration against $\beta$ and the variation bound off zero give $\phi(y)/(1-y)\ge9(K-k)>0$.

Here are the certificate details. For $x\ge8$, the positive distance series $F(v)=\sum c_n v^{2n}$ for $v\le1$, with $c_n=\binom{1/2}{n}^2$, gives
$$
0\le A(x,z)-x-z^2/(4x)\le z^4/(54x^3)\qquad(0\le z\le3)
$$
by a geometric majorant from the term $c_2=1/64$. Thus, writing $m=Y^3(3Y/4-pY/h-(1-p))>0$,
$$
-\frac{Y^3[p(Y/h)^3+1-p]}{54x^3}
\le D_0(x)\le \frac{m}{4x}+\frac{Y^6}{108x^3}.
$$
We have $1/2\le S(x)\le1-3/(4x)$ by the same bounds, $f(x)\le1$, and $t(x)\ge1-1/x$ by the differentiated series, since $\sum 2n c_n=F'(1)=2/\pi<1$. For the first inequality of (A) the resulting upper bound on $H-9k-t$ is convex in $1/x$ so it suffices to test $0$ and $1/8$. The second follows by the bounds at $x=8$.

On $[0,8]$ the script uses a grid of step $1/256$. Both $f,t$ increase, by the distance series for $t$ on either side of one and the Lipschitz bound for $f$. Write $H=P-Q$ for the two convex functions in the script's function `parts`, in the order shown. For any convex function $V$ the secant on $[x_i,x_{i+1}]$ majorizes $V$ with error at most $V_{i+1}-2V_i+V_{i-1}$, by extending the previous secant. This also applies at zero by even extension of $P,Q$. These endpoint and curvature tests give lower bounds exceeding $1/50$ for both margins on the entire grid.

For clarity, the fixed point arithmetic uses $U=2^{80}$ and indices $0\le n\le M=1024$. The series for $B$ from §10 of the note have coefficients $c_n/(3-2n)$ on the inside and $c_n/(2n+2)$ on the outside after extracting the prefactor $z$. For $t$ the inside series is $1+\sum (2n-1)c_n x^{2n}$ and the outside one is $1-x\sum 2n c_n x^{-2n}$. For $n\ge1$, $c_n\le1/[(2n+1)(2n-1)^2]$ by the adjacent ratio bound for the squared central binomial coefficient divided by $16^n$. For $n>M$ this gives tails at most $1/(4M^2)$ for $F,B$ before prefactors and at most $1/(4M-2)$ for the derivative series by summing $(2n-1)^{-2}$ using an integral. The inside lower estimate for $t$ only drops positive terms. Rounding down the squared argument and each coefficient and each Horner product costs at most $10(M+1)^2/U$ before prefactors, by summing the per-step errors and using the coefficient bound 2 and squared argument in $[0,1]$. All comparisons are rational.

## 2. Flatness and a signed integral at a cluster

Let $b>1$ be any accumulation radius of the negative support of $\beta$. By continuity $w(b)=w'(b)=0$ and $\beta\le0$ near $b$. We claim that $b$ is also an accumulation radius of $\operatorname{supp}\mu$. On any gap of $\mu$ we have
$$
\Delta^2 w(X)=-\int |X-Y|^{-3}\,d\mu(Y)<0 .
\tag{B}
$$
One way to see this is to apply $\Lambda=(-\Delta)^{1/2}$ to $Lw=2\pi\mu-3\,dX$ and use its off-diagonal kernel. The constant drops out and the integral converges by the local mass bounds in §2 of the main proof. More explicitly one can apply the identity first to $Lw=2\pi\nu$ for the finite measure $\nu$ and then separate the constant under testing. Thus $\Delta w$ is strictly concave in $\log r$ on a gap. There cannot be two interior zeros of $w$ there. At both $\Delta w\ge0$ by nonnegativity, so strict concavity would give $\Delta w>0$ between them, contradicting the zero endpoint derivatives after integrating $(r w')'=r\Delta w$. This proves the claim, even if a hypothetical isolated atom occurred at $b$.

By complementarity $u$ has zeros accumulating at $b$, and $u=u'=0$ at each of them and at $b$. We will show that
$$
\int_{\mathbb R^2} \frac{u(Y)}{|X-Y|^5}\,dY\le0
\qquad (|X|=b)
\tag{C}
$$
as an absolutely convergent integral. In fact $\Delta u=-|\cdot|^{-1}*\beta$ by the distance representation. Near $b$ this is a continuous term plus a nonnegative circular logarithmic potential, since $\beta\le0$ there. Its radial mean on intervals with endpoint $b$ and other endpoint a nearby zero of $u$, with weight $r\,dr$, is zero. The identity follows by integrating $(ru')'=r\Delta u$ and using local integrability of the logarithmic potential. Lower semicontinuity first gives finiteness at $b$. These means then converge to the value at $b$, so $\Delta u(b)=0$.

Here is the elementary detail for the last passage. Near the positive radius $b$ the angular mean of $|X-Y|^{-1}$ at radii $r,s$ is bounded above and below by positive constants times $1+\log^+(1/|r-s|)$, by integrating $(|r-s|^2+\theta^2)^{-1/2}$ up to constant factors. Its average over a segment of length $d$ ending at $b$ is bounded above by $C(1+\log^+(1/|b-s|))$. For $|b-s|\ge2d$ this is immediate and otherwise it follows from integrating the logarithm explicitly. This majorant is integrable against the local positive measure by finiteness at $b$, so dominated convergence applies.

Let $P_z=e^{-z\Lambda}$ be the ordinary Poisson extension and put $J(z)=(1-z\partial_z)P_z u(X)$. Then
$$
J(z)=\frac{3z^3}{2\pi}\int \frac{u(Y)}{(|X-Y|^2+z^2)^{5/2}}\,dY,\qquad
J'(z)/z=P_z\Delta u(X),\qquad
(J'(z)/z)'=P_z Lu(X).
$$
We have $J(0)=0$ and $P_z\Delta u(X)\to0$ since $P_z(|\cdot|^{-1})(X)=(|X|^2+z^2)^{-1/2}$ and the Coulomb integral converges absolutely at $X$. The identity follows also by integrating the Poisson kernel in its height variable from $z$ to infinity. The rightmost expression is at most $Cz$ since $\beta\le0$ near the circle. Integration twice gives $J(z)\le C z^4$. The negative part of $u$ is separated from $X$ and integrable. Fatou's lemma on the positive part proves (C).

## 3. A sharp cut

Write $u=u_i+u_e$ and $w=w_i+w_e$ for the restrictions to radii below and above $b$, extended by zero. For $r>b$, put
$$
I(r)=\int u_i(Y)|X-Y|^{-5}\,dY,\qquad |X|=r .
$$
Then $I(r)<0$. Indeed (C) and $u_e\ge0$ give the weak inequality at $b$. For $0\le s<b$ write $B_5(r,s)$ for the angular average of $|X-Y|^{-5}$. The ratio $B_5(r,s)/B_5(b,s)$ is strictly decreasing in $s$ because the series are $r^{-5}$ and $b^{-5}$ times the same positive series evaluated at $(s/r)^2$ and $(s/b)^2$. This follows by pairing unequal indices in the derivative of the quotient. Comparing the ratio to its value at $s=1$ and using §1 gives strict negativity for $r>b$.

The restrictions belong to $H^{3/2}(\mathbb R^2)$. For the original functions this follows from compact support and $L$ being a finite measure on each function. Indeed the transforms are $O(|\xi|^{-3})$ at infinity. Near the cut both functions are $C^{1,\alpha}$ for every $\alpha<1$, by the radial kernel estimate in §3 of the main proof, also valid for the finite right side $Lu$. The values and gradients vanish on the cut, so the restrictions retain this regularity. Taking $\alpha>1/2$ suffices for locally square integrable half derivatives of the gradient by the difference quotient formula. Thus all pairings below are legitimate by symmetry of the $H^{3/2}$ form. Pairing against a finite measure agrees with ordinary integration by smooth approximation and Sobolev embedding.

With $c=9/(2\pi)$ we get
$$
\begin{aligned}
3\int u_e\,dX
&\le \langle w_e, Lu\rangle-\langle u_e,Lw\rangle \\
&=c\iint_{\substack{|X|>b\\ |Y|<b}}
\frac{w(X)u(Y)-u(X)w(Y)}{|X-Y|^5}\,dX\,dY \\
&\le c\int w_e(X) I(|X|)\,dX\le0 .
\end{aligned}
$$
The second line follows by cancellation of the exterior pairings. One can separate the supports by dilating the exterior functions first and then taking the dilation factor down to one, using continuity of dilation in $H^{3/2}$. The integrals converge absolutely by the $O(|r-b|^{1+\alpha})$ vanishing of each restricted function and the angular bound $B_5(r,s)\le C|r-s|^{-4}$ locally near $b$. It follows that $u_e=w_e=0$ by nonnegativity and the strict sign of $I$. On $r>b$ the measure $2\pi\beta=Lu$ therefore has planar density $cI(r)<0$, analytic by the kernel expansion.

Finally $\beta$ is negative near infinity by compact support of $u$ and $\int u<0$. The negative support stays away from the closed unit disk. Indeed $D$ is strictly concave as a function of $x^2$ on $0<x<1$. This follows either from the series for the distance, or directly by integrating (B) twice from the regular origin to see that $\Delta w$ decreases and hence $w'(r)/r$ decreases. Thus a minimum there is impossible. The rim cannot be a minimum either, since the positive atom of $\mu$ there gives a negative divergent logarithm in $\Delta w$ with all other local measure contributions nonpositive. Explicitly $\Delta w=-|\cdot|^{-1}*\nu$, bounded above near the rim by a constant minus its atom times the angular Coulomb kernel. Integrating $(rw')'=r\Delta w$ excludes a minimum at the rim. By continuity and $D(0)=0$ the asserted separation follows. Taking the first accumulation point of the negative support finishes the claim.

