# The universal core threshold for collinear three-vortex scattering

**Solution to [PC-91104, Issue 9725](https://github.com/OpenRSI-Foundation/physics-commons/issues/9725).**

For the density class and the collinear energy in the question, the universal powers are exactly $[q_*,\infty)$, with

$$
 \boxed{0.62774388432182114186 < q_* < 0.62774388432182114187.}
$$

In particular **every admissible core at $q=1$ passes**. The proof gives a one-dimensional test and a terminating procedure for any desired absolute accuracy. The decimal enclosure uses the accompanying interval program `check.py`. The reduction and termination proof do not require that particular precision.

The key is to look at the last possible loss of the inequality as the power increases. A limiting equality must occur away from both very spread-out and very concentrated cores. First variations at that equality force the log density to be affine in the powered coordinate, with no cutoff. This step is needed because the candidate test involves only stretched exponentials while the question quantifies over all increasing convex potentials.

## 1. Setting, normalizations and the signed kernel

Write $H(u)=\int_0^u \log(u/t)\rho(t)\,dt$ with $H(0)=0$, so $H'(u)=M(u)/u$. As in [Zhang and Cui's note, Sections 1 and 3](https://github.com/DelicateNorman/vortex-core-threshold/blob/b2c36a782da2d19ad7b6497cf3bfefb8eca5ca48/proof.tex), order $x\ge y$ and set

$$
 r=\frac{s-b}{2x},\quad D=1-4r+r^2,\quad
 b=xD,\quad y=xr^2,\quad s=x(1-r)^2.
$$

These formulas follow from $x+y=2s-b$ and $xy=(s-b)^2/4$. They parametrize exactly $-1\le r<r_\infty=2-\sqrt3$, $x>0$. In particular $s-b=2rx$, and the binary point is $r=0$.

For a fixed density and shape, differentiation with respect to $\log b$ gives

$$
 \frac{d}{d\log b}[H(x)+H(y)-2H(s)]
 =M(x)+M(y)-2M(s)<0
$$

by concavity and strict increase of $M$ and $x+y<2s$. Thus it suffices to consider $H(b)\le\log4$. A strict failure at larger $b$ gives a strict failure at the unique scale $H(b)=\log4$. Existence of that scale follows from $H'(u)>0$ and $M(u)\to1$.

We may rescale all squared lengths and the density together, replacing $\rho(t)$ by $d\rho(dt)$ and every argument of $H$ by its value divided by $d$. We take $\max(x,b)=1$ through Section 4. This gives $1/6\le x\le1$, $b\le1$, and a compact shape interval on adjoining $r_\infty$ with $b=0$. We use the unnormalised density $f(t)=e^{-V(t^q)}$, $Z=\int f$, $\rho=f/Z$. Define

$$
 \begin{aligned}
 l_a(t)&=[\log(a/t)]_+,\qquad l_0=0,\\
 k(t)&=l_x(t)+l_y(t)+l_b(t)-2l_s(t),\\
 h_b(t)&=l_b(t)-\log4,\qquad
 G(f)=\int h_b f,\qquad W(f)=\int k f.
 \end{aligned}
$$

All unspecified integrals extend over $0<t<\infty$. Failure now means $G(f)\le0$ and $W(f)>0$. The sign of $W$ is the sign of the excess over the binary benchmark. Its kernel is zero beyond one and $\int k=0$.

For $r\ne0,r_\infty$, two of $x,y,b$ are less than $s$ and the third is greater than $s$ and equals one. In increasing $t$ the slopes of $k$ as a function of $\log t$ are $-1,0,1,-1,0$, allowing zero-length pieces. It tends to $+\infty$ at zero and is positive at $s$. Since it integrates to zero, its signs are $+,-,+$ on $(0,1)$. Therefore

$$
 K(t)=\int_0^t k(v)\,dv
$$

has a unique interior zero $c$, is positive to its left and negative to its right until one. Also $k(c)<0$. In particular

$$
 W(f)=\int_{(0,\infty)} K(t)\,(-df(t)) . \tag{1}
$$

This Stieltjes formula includes jumps at cutoffs.

### A strict uniform-disk comparison

We need the location

$$
 c<T:=eb/4. \tag{2}
$$

Indeed $K(T)<0$ as follows. For a disk of radius parameter $T$ the unnormalised potential is $\int_0^T l_a(v)\,dv=a$ for $a\le T$ and $T(1+\log(a/T))$ for $a\ge T$. If $y\ge T$, then $s,x,b\ge T$ and

$$
 K(T)/T=1+\log(xyb/(s^2T))=2\log|1-b/s|<0.
$$

If $y<T\le\min(x,s)$, then $K(T)=y+T\log(xb/s^2)$. Set $v_0=y/b=r^2/D<e/4$. Since
$$
 \frac{s^2}{xb}=1+(5-4r+r^2)v_0\ge1+4v_0 ,
$$
concavity of $\log(1+4v_0)$ and $\log(1+e)>1$ give $\log(s^2/(xb))>4v_0/e$. If $x<T\le s$, we have $r<0$ and
$$
 K(T)=2s-b+T(\log(bT/s^2)-1).
$$
At fixed $b$ this expression is nondecreasing in $s\ge T$. As $r$ increases toward zero both $s$ and $x$ increase, so its largest possible value in this case is bounded by the already negative value at $x=T$. Finally if $s<T$, then $x,y<s$ and $K(T)=-b+T(1+\log(b/T))<0$. This proves (2).

For the uniform density on $[0,R]$ with $R<1$, feasibility $G\le0$ requires $R\ge T$, so (2) implies strict negativity of $W$. This also explains why a disk that is exactly flat through the entire tested interval must be excluded separately.

## 2. Compactness and the possible contact at the threshold

Increasing $q$ shrinks the class by composition of a convex increasing function with a power greater than one. For fixed $V,b,s$ the inequality is closed in $q$ by dominated convergence, using the exponential bound from convexity at infinity. We next show directly that some finite power passes and describe the limiting equality from below. The argument avoids assuming the proposers' earlier numerical certificates.

### Spread-out cores

For a nonbinary shape in the open physical range define $\widehat K=K/(s-b)^2$. Uniformly,

$$
 |\widehat K|\le18000,\qquad
 \int_0^1 \widehat K(t)t^{-1/2}\,dt\le -\frac{8}{900}. \tag{3}
$$

For the first bound, if $|r|\ge1/20$, then $|s-b|=2|r|x\ge1/60$ and $|K|\le5$. Otherwise $x,b,s\ge1/2$. Use the uniform-disk potential above, now with cutoff $t$, as a function of its argument. Its derivative lies in $[0,1]$ and is Lipschitz with constant at most two on $[1/2,1]$. Expand at $s$ for arguments $x,b$, use $x+b-2s=-y$, $y=(s-b)^2/(4x)$ and $|x-s|\le(3/2)|s-b|$. This gives even $|\widehat K|\le5$.

For the second bound integration by parts gives the left side as
$$
 -\frac89\frac{x^{3/2}+y^{3/2}+b^{3/2}-2s^{3/2}}{(s-b)^2}
 =-\frac89\frac{D^{3/2}-B}{4r^2\sqrt x},\qquad
 B=2(1-r)^3-1-|r|^3 .
$$
The last positive quotient exceeds $1/100$. For $r<0$,
$D^3-B^2=r^2(3-14r+3r^2)$ and $D^{3/2}+B\le30$. For $0<r\le0.21$,
$$
 D^3-B^2=r^2(3-10r-21r^2+24r^3-8r^4).
$$
The parenthesis decreases on this interval and exceeds $0.18$ at the right endpoint. Here $D^{3/2}+B\le2$ and is positive by the displayed identity. For $r>0.21$ the decreasing polynomial $B=1-6r+6r^2-3r^3$ is below $-0.02$. These estimates prove (3).

Take $\delta=\eta=10^{-8}$. Any violating profile satisfies
$$
 f(1-\delta)\le1-\eta. \tag{4}
$$
Otherwise in (1) use $-f'=q t^{-1/2}f(t)\,t^{q-1/2}V'(t^q)$. The last two factors $t^{q-1/2}V'(t^q)$ form a nonnegative nondecreasing function. Against the single sign change of $\widehat K$, replacing this function by its value at $c$ gives an upper bound. With just $f(t)$ and $t^{-1/2}$ remaining, the integral is still negative. Indeed discard the negative part beyond $1-\delta>c$, and use $1-\eta\le f\le1$ before that. The total possible loss in (3) is at most $36000(\delta+\eta)<8/900$. This proves (4). Convexity now gives $f(t)\le e^{-\eta\sqrt t}$ for $t\ge1$.

### Concentrated cores

Any violating profile also satisfies $Z\ge10^{-12}$. For $f$ decreasing with $f(0)=1$, we have $f(2Z)\le1/2$. Convexity gives
$$
 f(t)\le \exp(-\sqrt{t/Z}/3),\qquad t\ge2Z .
$$
Consequently $\int t^2\rho(t)\,dt\le200000 Z^2$, by splitting at $2Z$ and using $\int_0^\infty v^2 e^{-\sqrt v/3}dv=2\cdot3^6\cdot5!$. Thus $M(1000Z)>1/2$ by Markov's inequality and $G\le0$ implies $b\le16000 Z$.

Suppose $Z<10^{-12}$. Then $x=1$ and $r>1/4$ since $b=D<1/16$, so $y\ge1/16$ and $x>s>b$. For the normalized potential write
$$
 H(u)=\log u-\int\log t\,\rho(t)\,dt+T_\rho(u),\qquad
 T_\rho(u)=\int_u^\infty\log(t/u)\rho(t)\,dt.
$$
The tail decreases, and $T_\rho(y)\le200000 Z^2/y^2<Z$. Using $xy=(s-b)^2/4$ gives
$$
 W/Z\le H(b)-\log4+2\log(1-b/s)+T_\rho(y)<0 .
$$
For the final sign, if $b<Z$ use $H(b)\le b/Z<1$. Otherwise use $H(b)\le\log4$ and $2\log(1-b/s)\le-2b/s\le-2Z$. This excludes concentration.

### Limits including binary contact

Take any sequence of violations whose powers converge in $[1/2,\infty]$. Pass to convergent shapes and a subsequence of the monotone $f_n$ converging at all continuity points of a monotone limit $f$ (diagonal selection at rational arguments suffices). The preceding bounds give convergence of masses and all needed logarithmic integrals by domination, with $Z>0$. The feasibility condition $G\le0$ persists.

For finite limiting $q$, the limit has the form
$$
 f(t)=e^{-V(t^q)}\ (0\le t<R),\qquad f(t)=0\ (t>R), \tag{5}
$$
where $0<R\le\infty$ and $V$ is finite, convex and nondecreasing before $R^q$, with $V(0)=0$. Here and below an isolated endpoint does not affect the density. To see this, choose any continuity point $t_1<R$ with $f(t_1)>0$. The convex functions $V_n$ are uniformly bounded between zero and $-\log f_n(t_1)$ on $[0,t_1^{q_n}]$. On every shorter interval their slopes are bounded by a common secant bound, including at zero. Local uniform subsequential convergence and exhaustion give (5). If instead $q_n\to\infty$, then for $0<t<t_1$,
$$
 -\log f_n(t)\le (t/t_1)^{q_n}[-\log f_n(t_1)]\longrightarrow0 .
$$
Hence the limit is uniform on $[0,R]$, with $R\le1-\delta$ by (4). For finite powers, too, a limit that is flat on its support must have $R\le1-\delta$. A nonuniform profile with $R>1-\delta$ has already started decreasing before one.

At a nonbinary shape $W$ is continuous under these limits. At $r_\infty$ we have $b=0$ and $s=(x+y)/2$. Concavity of $H$ gives strict negativity because $H$ cannot be affine on $[y,1]$. Indeed $H''=(t\rho(t)-M(t))/t^2$ is strictly negative on an interval below one once the density has dropped. Thus $r_\infty$ is impossible.

At $r=0$, $b=x=s=1$, the informative upper limit is
$$
 \limsup_n\frac{4W_n}{(s_n-b_n)^2}
 \le B_0(f):=1+4f(1-)-5\int_0^1 f(t)\,dt . \tag{6}
$$
For a continuity point $t_0<1$ close to one let $M_n^0=\int_0^{t_0}f_n$. Use the unnormalised potential $P_n=Z_n H_n$. On $[t_0,1]$, $P_n'\ge M_n^0$ and $P_n''\le f_n(t_0)/t_0-M_n^0$. Expand $P_n(x_n),P_n(b_n)$ at $s_n$ and use $P_n(y_n)\le y_n$. After division by $(s_n-b_n)^2$ this gives the upper bound
$$
 \frac{1-M_n^0}{4x_n}
 +\frac{1+(1-r_n/2)^2}{2}\left(\frac{f_n(t_0)}{t_0}-M_n^0\right).
$$
Now let $n$ tend to infinity and $t_0$ increase to one. Conversely for fixed (5), with $b=1$ and $r\uparrow0$ from below, the left-sided expansion is exact in the limit and equals $B_0/4$ for the quotient without the factor four. This uses $f(0)=1$ and the left limit at one. In particular any universal power must give $B_0\le0$ for all feasible profiles in its closure.

Uniform limits with $R\le1-\delta$ are impossible. In the ordinary case this follows from (2), and at binary contact feasibility requires $R\ge e/4$, giving $B_0=1-5R<0$. This rules out violations at unbounded powers. Thus there is a finite closed half-line of universal powers. The strict example in Section 6 puts its endpoint $q_*$ above $1/2$.

At $q_*$ the universal inequality extends to every finite-mass profile (5). For clarity, approximate $V$ on expanding compact subintervals of $[0,R^q)$ by convex piecewise linear interpolation starting at zero. Extend with increasing terminal slopes tending to infinity if the support is finite. Round the corners by convolution after extending the initial affine piece to the left, subtract the value at zero and add a positive linear term tending to zero. This gives admissible potentials converging at interior arguments and diverging past any finite cutoff. Smoothing radii can be chosen so the uniform error on each piecewise linear approximation is below $1/n$, using its finite maximum slope. A common positive lower linear bound at infinity follows from a fixed positive secant, or the terminal extension for a flat disk. Dominated convergence then transfers the original max inequality even at $G=0$. The binary conclusion follows by the preceding one-sided expansion.

Apply the compactness argument to violations at powers increasing to $q_*$. At the limit $G\le0$, and universality forces an equality, either $W=0$ for an ordinary shape or $B_0=0$ at the binary shape. The limit is nonuniform. In the ordinary case its initial plateau ends at some $a<c$ and $R>c$, since (1) requires drops on both sides of $c$ and the nonuniform part starts before one. In the binary case $a<\min(1,R)$. The potential is strictly increasing after that plateau while finite.

## 3. An equality at the threshold forces an uncut stretched exponential

Use the signed measure $\nu=k(t)\,dt$ at an ordinary shape. At the binary contact use
$$
 \nu=\delta_0+4\delta_1-5\,\mathbf 1_{(0,1)}(t)\,dt .
$$
At an atom use $f(0)=1$ and $f(1-)$ for its value. Thus in either case $\int f\,d\nu=0$ and $\int d\nu=0$. For this section put $q=q_*$, $u=t^q$, $P(t)=V(u)$ and let the integration against $f$ stop at the support endpoint. All differentiations involving $P e^{-P}$ are integrable. At a finite cutoff where $P$ tends to infinity the differentiated density has limit zero. On infinite support convexity gives at least linear growth in $u$ at infinity.

### First variations

There exists $\lambda\ge0$, with $\lambda G(f)=0$, such that
$$
 d\mu=f(t)\,[d\nu-\lambda h_b(t)\,dt],\qquad
 \int d\mu=0,\quad \int P\,d\mu=0,\quad \int u\,d\mu\ge0. \tag{7}
$$

Here are the details. Vary $V$ first by replacing it by $(1+\epsilon)V$. At a binding constraint the derivative of $G$ is $-\int h_b P f>0$. Indeed $h_b$ is nonincreasing with zero mean under $f/Z$ and $P$ is nondecreasing. Their covariance is strictly negative by comparing points close to zero with a positive-measure set of larger points beyond the plateau. The derivative of $\int f\,d\nu$ in this direction is nonnegative because negative $\epsilon$ is feasible. Take $\lambda$ to be the ratio of these derivatives. If the constraint is slack take $\lambda=0$, since both signs of this variation are feasible. This gives the first two identities in (7). Now add $\epsilon u$, $\epsilon\ge0$, to the potential. In the binding case adjust the multiplier of $V$ by the implicit function theorem to keep $G=0$. The derivative of the objective along the resulting feasible curve is $-\int u\,d\mu\le0$. In the slack case no adjustment is needed. For the linear addition on infinite support a small negative coefficient still permits differentiation by exponential domination, even when monotonicity is required only for positive coefficients.

### The sign pattern

In the ordinary case the density of $\mu$ has the signs of $k-\lambda h_b$ on $(0,R)$. Up to $\min(y,b)$ its slope in $\log t$ is $\lambda-1$. From there to $s$ it is nondecreasing, and after $s$ it is nonnegative because $s\ge2b/3$ and $k\ge0$ there. In the binary case the atom at zero is positive and the density on $(0,1)$ is $-5-\lambda h_1$, nondecreasing there. The possible atom at one and density beyond one are nonnegative. Thus in either case there are at most two changes, in the order $+,-,+$ if both occur.

Both changes must occur, with nonzero mass of each sign on the indicated parts. To verify this, the measure is nonzero where $P$ varies strictly. In the ordinary case $a<c<R$, $c<eb/4<b$ and $k(c)<0$. The function $k-\lambda h_b$ cannot vanish identically on a neighborhood of $c$. On the initial decreasing segment coincidence would require $\lambda=1$ and $xy/s^2=1/4$, impossible since $0<b/s\le3/2$. On a constant negative segment $h_b$ varies, and on a rising segment the slopes prevent coincidence. The binary density likewise cannot vanish on an interval inside $(a,\min(1,R))$. If there were at most one sign change, subtracting a constant between the $P$ values on the two sign parts would force $\int P\,d\mu$ to have a strict sign by monotonicity and (7), a contradiction. Zero intervals cause no difficulty because $P$ is strictly increasing on some interval of nonzero density.

### Eliminating curvature of the potential

Let $L$ be the supremum of $u=t^q$ on the support of $|\mu|$, possibly infinite. For $0<w<L$ set
$$
 A(w)=\int (u-w)_+\,d\mu .
$$
Then $A(w)>0$. In the initial positive part this follows from
$$
 A(w)=\int u\,d\mu+\int (w-u)_+\,d\mu
$$
and the strictly positive mass arbitrarily near, or at, zero. In the last positive part use the defining integral and $w<L$. Between the two sign changes $A$ is concave because its distributional second derivative is the pushforward of $\mu$ by $u=t^q$. In the binary case the last positive part might consist of a single atom at the endpoint. Concavity still gives strict positivity in the interior. Even if the initial and terminal positive parts are both single atoms and the two endpoint values are zero, the nonzero negative middle density prevents the concave function from being identically zero.

Represent the convex potential as
$$
 V(u)=\alpha u+\int_{(0,R^q)}(u-w)_+\,d\zeta(w),
 \qquad \alpha\ge0,\quad \zeta\ge0 .
$$
This follows by integrating the nondecreasing right derivative. At any included terminal atom take the limit from the left. Using (7),
$$
 0=\int P\,d\mu=\alpha\int u\,d\mu+\int A(w)\,d\zeta(w).
$$
Interchange is justified by $\int P\,d|\mu|<\infty$ and the nonnegative representation. Both terms are nonnegative, and $A=0$ beyond the support. Therefore $V(u)=\alpha u$ for $0\le u<L$, with $\alpha>0$ since the measure sees a strictly increasing region.

### Eliminating cutoffs and slackness

If $\lambda>0$, the positive final part extends to $R$ because the ordinary density is strictly positive past $s$ and equals $\lambda\log4$ past one before multiplication by $f$. If the cutoff occurs earlier, the final positive segment before $s$ is nondecreasing in the unweighted sign function following its trough. In the binary case the density is nondecreasing before one and positive past one. Thus $L=R^q$. If $\lambda=0$, then $L=\min(R,1)^q$ since the ordinary kernel stays positive just below one and the binary measure has an atom at one when included. In this case $R<1$ in the binary setting would already contradict the two changes.

For finite $R$ with $\lambda>0$, or $R<1$ with $\lambda=0$, extend the affine potential unchanged to a cutoff just beyond $R$. This adds positive first-order mass to the Lagrangian $\int f\,d\nu-\lambda G(f)$. More explicitly, the right derivative with respect to the cutoff is
$$
 e^{-\alpha R^q}\big(\nu_{\rm ac}(R+)-\lambda h_b(R)\big)>0 ,
$$
where $\nu_{\rm ac}$ denotes the Lebesgue density. For $R<1$ the last positive segment has positive value at the cutoff, by the preceding sign description. At or beyond one in the binding positive-multiplier case the bracket is $\lambda\log4$. At the binary cutoff $R=1$ the left-limit atom remains present and unchanged. If $G=0$, adjust the slope by the same nonzero constraint derivative as before. This right-handed adjustment leaves the displayed derivative as the derivative of the feasible objective. If $G<0$, use the extension directly. Both contradict maximality.

It remains to exclude $\lambda=0$ when $R\ge1$. Here $f=e^{-\alpha u}$ up to one, so (7) gives $\int u\,d\mu=0$ as well. For a strictly convex function $\Phi(u)$ its graph lies above the line through its values at the two sign changes on the outer parts and below it on the middle part. Subtracting that line shows $\int\Phi\,d\mu>0$ whenever the integral exists. This includes the case in which a sign change is at a terminal or initial atom. Taking $\Phi=e^{\alpha u}$ yields $\int d\nu>0$, contrary to $\int d\nu=0$.

We have proved that the contact profile is a pure stretched exponential on the entire half-line and $H(b)=\log4$. In particular this conclusion follows from the full convex-potential problem, without any assumption that the one-parameter family is extremal.

## 4. A scalar test, with a strict crossing in the power

Rescale now to $b=1$, also in the binary case. For any $q\ge1/2$, let $a(q)>0$ be defined by
$$
 f_q(t)=e^{-a(q)t^q},\qquad Z_q=\Gamma(1+1/q)a(q)^{-1/q},\qquad
 \int_0^1\log(1/t)f_q(t)\,dt=Z_q\log4. \tag{8}
$$
Existence and uniqueness follow from strict monotonicity of $H$ under rescaling, with the left side divided by $Z_q$ ranging from zero to infinity. The parameter is continuously differentiable because at a root $-\int h_1 t^q f_q>0$ by the same covariance argument. All integrals can be differentiated locally by exponential domination.

For $-1\le r<r_\infty$, use $x=1/D$, $y=r^2/D$, $s=(1-r)^2/D$. Define $J(q,r)=\int f_q\,d\nu$, using the binary measure at $r=0$ and the ordinary kernel elsewhere. The preceding section proves $J(q_*,r_*)=0$ for some shape $r_*$. Rescaling preserves the sign and equality of the excess.

For each fixed shape, **every zero of $J$ as a function of $q$ has strictly negative derivative**. At such a zero write $u=t^q$, $a=a(q)$. The signed measure $f_q\,d\nu$ has signs $+,-,+$, zero total mass and zero integral against $e^{a u}$, the latter since $\int d\nu=0$. Subtract the secant of $e^{au}$ between the two sign changes as above. Its slope is positive, so $\int u f_q\,d\nu<0$. Therefore
$$
 \lambda=\frac{\int u f_q\,d\nu}{\int u h_1 f_q\,dt}>0 .
$$
Now $d\mu=f_q(d\nu-\lambda h_1\,dt)$ annihilates both $1$ and $u$. The sign argument from Section 3, invariant under rescaling, gives the two changes $+,-,+$. Differentiating the objective and subtracting $\lambda$ times the derivative of the constraint yields
$$
 \partial_q J=-\frac{a}{q}\int u\log u\,d\mu<0 ,
$$
using strict convexity of $u\log u$ with its continuous value at zero. Thus there can be at most one zero for each fixed shape, with strict positivity below any such zero and strict negativity above.

Combining the threshold contact with this crossing and universality gives

* For $q<q_*$ some $J(q,r)>0$. If the contact shape is binary, positivity of $B_0$ gives ordinary strict violations for $r$ close to zero by the one-sided expansion.
* For $q=q_*$ all tests are nonpositive with a zero at some shape.
* For $q>q_*$ all tests are strictly negative. A zero would give a violation immediately below it while still above $q_*$.

This is the promised one-dimensional test. The separate binary value is essential in statements about strict signs because the unscaled ordinary excess always vanishes at $r=0$.

## 5. Certified shape tests and arbitrary refinement

Write $P(t)=\int_0^t\log(t/v) f_q(v)\,dv$ for the unnormalised potential at the scale (8), $m(t)=P'(t)$ and $w=a(q)t^q$. The following paired series were also used by the proposers for their single counterexample.
$$
 P(t)=t\sum_{j\ge0}\frac{(-w)^j}{j!(1+jq)^2},\qquad
 m(t)=\sum_{j\ge0}\frac{(-w)^j}{j!(1+jq)} .
$$
With $w\le16$, each sum truncated at $N$ has absolute error at most $16^{N+1}/(N+1)!$ by the Taylor remainder for $e^{-v}$ on the nonnegative real axis before integration. The factor $t$ in $P$ is applied afterwards. In particular $m(0)=1$. Both $m(t)$ and $f_q(t)$ are nonincreasing.

Define the smooth-shape expression
$$
 E(r)=P(x)+P(y)-2P(s)+P(1)
$$
even at $r=0$, where $E(0)=E'(0)=0$. For $r\ne0$ it is $J(q,r)$. At zero use $E''(0)=2B_0(f_q)$, which will follow also from the next formulas. For the three arguments $z=x,y,s$ put $z'=g_z/D^2$ and $R_z=(z')^2/z$ with the removable $y=0$ singularity filled in:

| $z$ | $g_z$ | $R_z$ |
|---|---|---|
| $x$ | $4-2r$ | $(4-2r)^2/D^3$ |
| $y$ | $2r(1-2r)$ | $4(1-2r)^2/D^3$ |
| $s$ | $2(1-r^2)$ | $4(1+r)^2/D^3$ |

The contribution of $P(z)$ to the second derivative is
$$
 (f_q(z)-m(z))R_z
 +m(z)\left(\frac{g_z'}{D^2}+\frac{2(4-2r)g_z}{D^3}\right). \tag{9}
$$
Indeed $P''(z)=(f_q(z)-m(z))/z$ for $z>0$. The term involving $R_y$ tends to zero at binary contact, so the formula extends continuously there. Applying the mean value theorem to $E'$ on either side proves the second derivative exists with this value.

### The unbounded end of the shape interval

For $1/4\le r<2-\sqrt3$ we have $x>s$, $y\ge1$, $s/y\le9$. At (8), the logarithmic tail comparison from Section 2 gives
$$
 E(r)/Z_q\le 2\log(1-1/s)+T_\rho(y)
 \le\frac1s\left(-2+\frac{9\mu_2}{2e\,y}\right),
 \qquad \mu_2=\frac{\Gamma(3/q)}{\Gamma(1/q)}a^{-2/q}.
$$
Here $\log_+v\le v^2/(2e)$ and $\mu_2$ is the normalized second moment. Thus $9\mu_2/(2e)<2$ suffices on this entire tail. It is verified below over the small bracket we use for refinement.

### The compact shape interval

Split $[-1,1/4]$ at zero. On each half, $x,y,s,D$ are monotone individually. The program encloses $m,f_q$ by their endpoint values, then uses interval arithmetic in (9). For a cell meeting zero, an upper bound $E''<0$ proves strict negativity away from zero and $B_0<0$. For any other cell of center $c$ and radius $h$, the following strict inequality suffices:
$$
 E(c)+h|E'(c)|+\tfrac12 h^2\sup_{\text{cell}}|E''|<0 .
$$
All values and the scale (8) are enclosed, so these tests include the error of scale determination. Unresolved cells are bisected. A strictly positive value of $E$ at any nonzero rational shape certifies a lower bound instead.

### Why this gives arbitrary accuracy

Start from the strict numerical bracket in Section 6. Over this whole bracket, `refine.py` checks by interval substitution in (8) that $5/2<a(q)<13/5$. It checks $(13/5)16^q<16$ and $9\mu_2/(2e)<2$ there as well, using $a=5/2$ as a conservative lower endpoint in the moment bound. This suffices because $x,y,s\le16$ on the compact interval. Bisection of the scale uses only certified signs. If a midpoint is undecidable, try points on either side, or retain the last valid bracket and increase precision.

At each step take the two trisection points in the current $q$ interval. Try the compact shape test at each with increasing work limits, Taylor orders and ball precision until a strict upper or lower certificate is obtained. At least one trial power differs from $q_*$. For such a trial the following arguments guarantee termination.

* Below $q_*$ there is an open interval of ordinary positive excess by Section 4, including when the contact at $q_*$ is binary. A breadth-first bisection finds a positive center unless its ancestors were proved negative, which would be impossible.
* Above $q_*$, $E''(0)<0$ and $E<0$ away from zero. Continuity certifies a neighborhood of zero. On compact subintervals away from it, the strictly negative maximum and bounded derivatives suffice for a finite cover. More explicitly, on a nested sequence of unresolved dyadic cells shrinking to zero, the bound from (9) eventually proves strict concavity if a cell touches zero. The only nested path shrinking to zero after splitting at zero consists of such cells. On every other nested path the midpoint Taylor bound eventually becomes strictly negative. Finite branching then gives a finite tree.
* The enclosures converge as numerical precision and series order increase. For the unique monotone scale equation, any fixed finite number of refinement steps can eventually be certified by midpoint or quarter-point signs. Thus the scale enclosures also shrink to zero. A finite tree of strict tests or a finite path to a strict witness will be recognized on a sufficiently accurate retry. Earlier successful negative tests may prune parts of that tree.

One decision reduces the bracket length by a factor at most $2/3$. Repetition therefore attains any prescribed positive absolute accuracy. No decision at the exact threshold is required.

## 6. The explicit enclosure

The two powers used in `check.py` are exact rationals
$$
 q_-=0.62774388432182114186,\qquad q_+=0.62774388432182114187 .
$$
For each one the program starts with the sign bracket $[5/2,13/5]$ for (8), bisects 150 times, and uses the enclosing ball of both final endpoints. Taylor order 130 and Arb precision 224 bits are used throughout. Decimal values below are for orientation. Decisions use strict ball comparisons.

* At $q_-$ the rational shape $r=-0.00391498892010296128$ gives unnormalised excess $E(r)$ between $1.4797\times10^{-25}$ and $1.4799\times10^{-25}$. The scale is approximately $2.52601372250401644565$. This is an actual violation since $H(1)=\log4$ at the enclosed root.
* At $q_+$ the scale is approximately $2.52601372250401644563$. The tail constant $9\mu_2/(2e)$ is below $1.676$. The compact interval closes in 2 binary-neighborhood cells and 254 other cells with maximum bisection depth 34. Thus all ordinary tests and the binary test are strictly negative at this power.

By Section 4 these are strict lower and upper bounds respectively. In particular $q_*<1$, answering the question about the entire $q=1$ class.

Run in an environment with Python 3 and `python-flint`, tested with version 0.9.0.

```sh
python -B check.py
python -B refine.py 1e-25
```

The first command is the certificate for the displayed decimal bracket. The optional second command refines it to a rational interval of width at most $10^{-25}$ using the procedure in Section 5. In the test run it gave

$$
 \frac{218880758367647442136704614647}{348678440100000000000000000000}
 < q_* <
 \frac{14592050557843162809113643161}{23245229340000000000000000000}.
$$

## 7. Scope and earlier work

The [proposers' pinned note](https://github.com/DelicateNorman/vortex-core-threshold/tree/b2c36a782da2d19ad7b6497cf3bfefb8eca5ca48) gives the shape and scale reductions, a local binary diagnostic, a proposed enclosure $0.6277<q_*\le14$, and a Gaussian calculation. We reuse their parameterization and potential identities. The compactness argument, extremal-profile characterization, strict crossing in the power, and rigorous shape test above are the ingredients that yield the arbitrary-accuracy answer. A local binary stability check alone would not certify the compact shape interval.

[Gotoda and Sakajo, Eqs. (3.6)–(3.7)](https://arxiv.org/pdf/1705.00146) give the regularized vortex distance equations and conserved quantity. [Gotoda](https://arxiv.org/abs/2410.14973) studies enstrophy variation in point-vortex collapse, and [Grotto and Viviani](https://arxiv.org/abs/2612.18314) study stochastic perturbations of a three-vortex collapse. The result here concerns the deterministic collinear energy inequality in the stated class of radial profiles. It does not assert uniqueness of a contact shape or classify degenerate scattering trajectories.
