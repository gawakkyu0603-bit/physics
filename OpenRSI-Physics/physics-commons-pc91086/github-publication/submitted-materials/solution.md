# Quantitative recurrence for the excess work of qutrit batteries

**PC-91086. Partial result.** For the specified Gibbs energy we obtain an unconditional iterated-logarithm lower bound on cumulative excess work. More precisely, the growth is comparable to the number of failures of a nearest-integer Fibonacci recurrence. This separates the positivity question from the full distribution of the phase. The existence of a positive limiting logarithmic coefficient remains open.

## 1. Result and relation to previous work

Use the setting of [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578). Let $\varphi=(1+\sqrt5)/2$, $\psi=1-\varphi$, and let $X$ take the values $0,1,\varphi$ with Gibbs probabilities $p_0,p_1,p_2$ at inverse temperature $\beta$ chosen to give entropy $\log 2$. Write $e=\mathbb E X$, $w=1/2-e$, and use the separately optimized works $W_n$ to define

$$
D_n=W_{n+1}-W_n-w,\qquad R_N=\sum_{n=1}^N(D_n)_+ .
$$

Let $F_0=0,F_1=1,F_{j+2}=F_{j+1}+F_j$. Define the nearest integers and their recurrence errors by

$$
b_j=\lfloor F_j e+1/2\rfloor,\qquad
\delta_j=b_{j+2}-b_{j+1}-b_j,\qquad
G(J)=\sum_{j=2}^{J}|\delta_j|.
$$

**Theorem.** Take $9F_J^2\le N<9F_{J+1}^2$, $J\ge2$. There are fixed positive constants such that

$$
cG(J)-C\ \le R_N\le\ C G(J)+C,\qquad
G(J)\ge \log^* N-O(1). \tag{1}
$$

Here $\log^*$ counts natural logarithms needed to reach a value at most one. If $\delta_a,\ldots,\delta_{b-1}$ all vanish, then

$$
b\le C a\varphi^{4a}\qquad (b>a\ge2). \tag{2}
$$

Thus positive lower logarithmic growth is equivalent to positive lower density of the nonzero errors. If all finite words of the ternary sequence $\delta_j$ have limiting frequencies, the quotient $R_N/\log N$ converges and its limit is positive exactly when the frequency of nonzero errors is positive. No frequency assumption is needed in (1) or (2).

The [fixed note of Zhang and Cui](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/proof.tex) gives the leading Fourier expansion, averaging within size windows, the four-mode positivity test and divergence without a rate. Its §7 proves $e\notin\mathbb Q(\varphi)$ by Gelfond–Schneider. Its §8 gives the continuous nonnegative block observable $B$ and a reduction with an $o(1)$ error per block. We use these ingredients with attribution. The new arithmetic step is a bound on the lengths of quiet intervals for this particular $e$. We also show that the block errors are absolutely summable, so the upper comparison with $G$ remains informative for sparse errors. On blocks where a recurrence error occurs, the strict positive margin and the earlier vanishing error bound already suffice for the lower comparison.

## 2. Separating the Gibbs energy from quadratic integers

Write $x=\exp(-\beta)$ and $y=x^\varphi$. The energy and entropy identities give

$$
y=Y_e(x),\quad \frac{1+x+y}{2}=x^e,\quad
Y_\alpha(t)=\frac{\alpha-(1-\alpha)t}{\varphi-\alpha}.
$$

We have $0<e<1$ since $\beta>0$ decreases the mean from $(1+\varphi)/3<1$.

**Separation lemma.** For all $r,s\in\mathbb Z$ and $H=\max(2,|r|,|s|)$,

$$
|e-r-s\varphi|\ge \exp(-C H^4\log H). \tag{3}
$$

**Proof.** Put $\alpha=r+s\varphi$ and $\epsilon=|e-\alpha|$. We can restrict to $\epsilon$ sufficiently small and $H$ large. Indeed equality is impossible by the qualitative argument of Zhang and Cui, also given below. On a fixed small closed interval about $x$ inside $(0,1)$ the function $Y_\alpha$ stays in a compact subinterval of $(0,1)$ and has negative derivative, uniformly for $\alpha$ close to $e$. Put $L_\alpha(t)=(1+t+Y_\alpha(t))/2$ and consider

$$
g(t)=\log L_\alpha(t)-r\log t-s\log Y_\alpha(t).
$$

At $x$, replacing the two subscripts $\alpha$ by $e$ gives $(e-\alpha)\log x$. Hence $|g(x)|\le C H\epsilon$. Also

$$
g'(t)=\frac{L_\alpha'(t)}{L_\alpha(t)}-\frac{\alpha}{t}
        +s\left(\frac{\varphi}{t}-\frac{Y_\alpha'(t)}{Y_\alpha(t)}\right).
$$

The bracket is bounded below by a positive constant and $|s|\asymp H$ since $\alpha$ is bounded. Thus $|g'|\ge cH$ with constant sign. Shrinking the allowed $\epsilon$ independently of $H$, we get a root $\xi$ in the interval with $|\xi-x|\le C\epsilon$. Put $\eta=Y_\alpha(\xi)$. Then

$$
L_\alpha(\xi)=\xi^r\eta^s,\qquad
|\log\eta-\varphi\log\xi|\le C\epsilon. \tag{4}
$$

The first equation is algebraic after clearing powers and denominators. The two affine factors have distinct roots, since $L_\alpha$ vanishes at $-\varphi/(\varphi-1)$ and $Y_\alpha$ at $\alpha/(1-\alpha)>0$. The negative root is also different from zero, proving the equation is nontrivial even for signed $r,s$. Thus $\xi,\eta$ are algebraic. Gelfond–Schneider implies the second expression in (4) is nonzero. For $\epsilon=0$ the same algebraic argument applies directly to $\xi=x,\eta=y$ without the derivative estimate, excluding equality for every $H$.

Here are the size bounds needed for a quantitative version. Let $D=[\mathbb Q(\varphi,\xi):\mathbb Q]$ and write $h$ for absolute logarithmic height. We claim

$$
D\le CH,\qquad h(\xi),h(\eta)\le C H\log H/D.
$$

Clearing the first equation in (4) yields a polynomial in $\xi$ over $\mathbb Z[\varphi]$ of degree $O(H)$, with coefficient sum in absolute value at most $(CH)^{CH}$ in either embedding. In fact each side is a product of $O(H)$ linear or constant factors of coefficient size $O(H)$, using the common denominators $2$ and $\varphi-\alpha$. The same bounds hold in the variable $\eta$ by substituting $\xi=(\alpha-(\varphi-\alpha)\eta)/(1-\alpha)$ in $(1+\xi+\eta)/2=\xi^r\eta^s$. Multiplication by the conjugate polynomial gives nonzero integral polynomials with the same orders of magnitude. Each minimal polynomial divides the corresponding integral polynomial. Its logarithmic Mahler measure is bounded by the logarithm of the latter's coefficient sum, by multiplicativity and Jensen's formula. This measure equals the degree times $h$. Each individual degree is at least $D/2$ because $\mathbb Q(\varphi,\xi)=\mathbb Q(\varphi,\eta)$. This proves the bounds.

We use [Philippon and Waldschmidt, *Lower bounds for linear forms in logarithms*, Theorem 2.1, pp. 282–283](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/Durham1986PW.pdf#page=2), for **algebraic coefficients**. For the two real logarithms in (4) take both height parameters equal to $V_*=C_0 H\log H/D$, the auxiliary parameter $E_*=H$, and a fixed $W$ dominating the heights of $0,1,-\varphi$. For large $H$, $V_*\ge1$. For either $z=\xi,\eta$,

$$
V_*\ge\max\{h(z),|\log z|/D,2/D\},\qquad
1<E_*\le\min\{\exp(DV_*/2),\exp(1)DV_*/|\log z|\}
$$

by increasing $C_0$, since the real logarithms are bounded. The theorem gives

$$
\begin{aligned}
-\log|\log\eta-\varphi\log\xi|
&\le C D^4 V_*^2
 \frac{(W+\log(E_* D V_*))\log(E_* D)}{(\log E_*)^3}\\
&\le C D^2 H^2\log H\le C H^4\log H .
\end{aligned}
$$

Combining this with (4) proves (3), absorbing fixed factors into $C$.

## 3. Bounding the gaps

Let $t_j=F_j e-b_j$, so $|t_j|\le1/2$ and $\delta_j=t_j+t_{j+1}-t_{j+2}\in\{-1,0,1\}$. The quadratic integers

$$
\alpha_j=\varphi^{-j}(b_{j+1}-\psi b_j)
$$

satisfy

$$
\alpha_{j+1}-\alpha_j=\varphi^{-j-1}\delta_j,\qquad
e-\alpha_j=\varphi^{-j}(t_{j+1}-\psi t_j). \tag{5}
$$

Indeed $\varphi$ is a unit and $F_{j+1}-\psi F_j=\varphi^j$. The conjugate $\psi^{-j}(b_{j+1}-\varphi b_j)$ is $O(\varphi^j)$, since $F_{j+1}-\varphi F_j=\psi^j$. As $\alpha_j$ itself stays bounded, both of its integer coefficients in the basis $1,\varphi$ are $O(\varphi^j)$.

A zero run in (2) makes $\alpha_a=\alpha_b$. Equations (3) and (5) imply

$$
\exp(-Ca\varphi^{4a})\le |e-\alpha_a|=|e-\alpha_b|\le\varphi^{-b},
$$

giving (2). In particular the nonzero indices $j_1<j_2<\cdots$ are infinite, and applying (2) starting at $j_k+1$ gives $j_{k+1}\le\exp(C_1 j_k)$, including adjacent indices by adjusting the constant. Choose $C_2>1$ so large that $C_2 j_{k+1}\le\exp(C_2 j_k)$ for every $k$. If $j_k\le J<j_{k+1}$ then $\log^* J\le k+O(1)$ by iteration. Since $N\le\exp(C J)$ we have $\log^* N\le \log^* J+O(1)$, proving the second inequality in (1).

For comparison, an extra hypothesis $|e-r-s\varphi|\ge cH^{-A}$ for some finite $A>0$ would give $b=O(a)$ and hence $G(J)\gg\log J$. Even this stronger hypothetical bound alone would only give $R_N\gg\log\log N$ by this method. We do not assume it.

## 4. From recurrence errors to positive work

Write $V=\operatorname{Var}X$ and $\tau=p_0p_1p_2/V$. We recall Zhang and Cui's notation. For integer pairs $(a,b)$ and $\lambda>0$ put

$$
q=\frac{a+\varphi b}{\sqrt\lambda},\qquad
r=\sqrt{\lambda/5}\,(a+\psi b),\qquad
c_{ab}(\lambda)=\frac{\beta\exp(-2\pi^2\tau r^2)}{2\pi^2 q^2}.
$$

For $\theta,z$ on the two-dimensional unit torus define

$$
\begin{aligned}
P_\lambda(\theta,u)&=\sum_{q>0}c_{ab}(\lambda)
 \cos(2\pi(a\theta_1+b\theta_2+qu)),\\
M_\lambda(\theta)&=\max_{u\in\mathbb R}
       \{P_\lambda(\theta,u)-\beta u^2/2\},\\
f(\lambda,\theta,z)&=[M_\lambda(\theta)-M_\lambda(\theta+z)-1/(2\beta)]_+,\\
B(z)&=\int_9^{9\varphi^2}\int_{\mathbb T^2}
          f(\lambda,\theta,z)\,d\theta\,\frac{d\lambda}{\lambda},
\end{aligned}
$$

where $d\theta$ is Haar probability. For $x_j=(F_j e,F_{j+1}e)\pmod1$, the quantitative block estimate proved in §5 below is

$$
\sum_{9F_j^2\le n<9F_{j+1}^2}(D_n)_+
 =B(x_j)+O(F_j^{-1/300}). \tag{6}
$$

Consequently at complete blocks one has a constant $K_0$ with

$$
R_{9F_J^2-1}=K_0+\sum_{j=2}^{J-1} B(x_j)+O(F_J^{-1/300}). \tag{7}
$$

At intermediate $N$ the right side with an $O(1)$ remainder suffices, by boundedness and positivity of the block sums.

Two properties of $B$ from the original §§7–8 are essential. First, $B$ is zero on a fixed neighborhood of the origin by uniform continuity of $M_\lambda$ on the compact parameter range. Second, $B(z)\ge c_*>0$ whenever $\|z_1\|\ge1/3$, with $\|\cdot\|$ distance to an integer. To recall the latter proof, at $\lambda=9$ and $X'=z_1+u/3,\ Y'=z_2+\varphi u/3$ take the four frequencies $(1,0),(0,1),(1,1),(-1,1)$. Their coefficients exceed $.211,.166,.083,.083$. The loss relative to the maximum at zero is at least

$$
\beta u^2/2+.377(1-\cos(2\pi X')).
$$

Indeed the sum from the last three modes is bounded below by $.166[2-(1+\cos(2\pi X'))\cos(2\pi Y')]$. For $t=\|X'\|\ge1/4$ the bound exceeds $.35$. Otherwise it is at least $16(.377)t^2+9(1.49)(1/3-t)^2/2>.35$, using the sine chord and $|u|\ge3(1/3-t)$. Since $.35>1/(2\beta)$, continuity and compactness give the asserted uniform positive integral. The short interval check accompanying this paper verifies these numerical inequalities.

Each nonzero $\delta_j$ forces some $|t_k|\ge1/3$ for $j\le k\le j+2$. Each $k$ accounts for at most three such $j$, so (7) gives the lower comparison in (1) up to fixed endpoint costs.

For the reverse direction extend the Fibonacci sequence to all integers by its recurrence and define $b_j,t_j,\delta_j$ there as before. With $s_j=t_{j+1}-\psi t_j$ we have $s_{j+1}=\varphi s_j-\delta_j$. Boundedness in both directions gives the absolutely convergent formulas

$$
s_j=\sum_{m\ge0}\varphi^{-1-m}\delta_{j+m},\qquad
t_j=\sum_{\ell\ge0}\psi^\ell s_{j-1-\ell}. \tag{8}
$$

Truncating both sums to $0\le m,\ell<L$ approximates $(t_j,t_{j+1})$ with error $O(\varphi^{-L})$, using only the word $\delta_{j-L},\ldots,\delta_{j+L}$. For fixed sufficiently large $L$, a zero word forces $B(x_j)=0$. Hence only $O(G(J)+1)$ summands in (7) can be nonzero. This proves the upper comparison.

The same truncation approximates $B(x_j)$ uniformly by a function of a finite word. Thus limiting word frequencies suffice for convergence of the block average by uniform approximation. Since $\log N=2J\log\varphi+O(1)$, the limit of $R_N/\log N$ then exists. The positivity criterion follows from (1).

An additional consequence concerns how exceptional zero lower growth would be. Among real $u\in[0,1]$ replacing $e$ in the nearest-integer sequence, the set with $\liminf G(J)/J=0$ has Hausdorff dimension zero. For fixed $b_2,b_3$ the errors through $J$ determine $b_{J+2}$, restricting $u$ to an interval of length $1/F_{J+2}$. At most $\sum_{k\le\epsilon J}\binom Jk 2^k$ words have $G(J)\le\epsilon J$. This count is at most $(1+2\epsilon)^J\epsilon^{-\epsilon J}$ by weighting a word with $k$ nonzero letters by $\epsilon^k$. There are boundedly many initial choices. For any $d>0$ choose $\epsilon$ so small that the resulting sums of interval lengths to power $d$ are summable over $J$. The limsup cover proves the assertion. It does not decide membership for the physical $e$.

## 5. A summable error in the block expansion

We detail a quantitative version of Zhang and Cui's §§2–6. The powers here are chosen for convenience. Write $T=F_j^2$, $\lambda=n/T$ and work uniformly for $8\le\lambda\le26$. Put

$$
v_j=(F_j,F_{j+1}),\quad z_j=p_1 v_j+p_2 v_{j+1},\quad
d_n=\beta^{-1}\log(\beta\sqrt{2\pi nV}),\quad
\theta_{j,n}=nz_j+d_n v_j\pmod1 .
$$

### Lattice truncation and continuity

Use $(k,m)=a v_j+b v_{j+1}$, a bijective integer coordinate change by the Fibonacci determinant. Let $Q=k/\sqrt n$ and $R=\sqrt n(m-\varphi k)$. Binet's formula gives

$$
|Q-q|+|R-(-1)^j r|\le C(|a|+|b|)/n .
$$

Both real coordinate maps $(a,b)\mapsto(Q,R)$ and $(a,b)\mapsto(q,r)$ and their inverses are uniformly bounded. Thus the lattices are uniformly separated. Off zero $|qr|\ge1/\sqrt5$ by the quadratic norm. For $k\ge1$ and $m$ nearest to $\varphi k$, $|QR|\ge1/3$ by $|(m-\varphi k)(m-\psi k)|\ge1$. For any fixed $c>0$,

$$
\frac{\exp(-c R^2)}{Q^2}
\le C_c\frac{\exp(-c R^2/2)}{1+Q^2+R^2}
$$

on those pairs, and likewise for $q>0$ with $q,r$. Summing on unit squares, each holding boundedly many points, gives a tail $O(L^{-1})$ for $|a|+|b|>L$. Indeed either $|Q|\gg L$ or $|R|\gg L$ and the latter tail is exponentially small. The corresponding bound on the limiting sum makes $P_\lambda$ uniformly bounded, so the maximizing $u$ in $M_\lambda$ lies in a fixed compact interval.

For bounded $u$, retaining the first $|a|+|b|\le L$ terms gives a Lipschitz constant at most $CL^5$ in $(\lambda,\theta,u)$. There are $O(L^2)$ terms, $|q|^{-1}\le CL$, and the phase derivatives cost at most $CL$. Differentiating the Gaussian with respect to $\lambda$ introduces only a bounded factor times a weaker Gaussian. Taking $L$ of order $\rho^{-1/6}$ for distance $\rho$ proves uniform Hölder continuity of exponent $1/6$, also for $M_\lambda$ by taking maxima, and for $f$ including its shift variable.

### Cutoff expansion with a power saving

Let $S_n$ be the sum of $n$ independent copies of $X$, $\chi(t)=\mathbb E\exp(-it(X-e))$ and $\ell_n=nw-W_n$. For the uniform state on a subspace of rank $2^n$, minimizing the energy fills the lowest $2^n$ levels with multiplicities. The sum of their energies divided by $2^n$ equals the maximum of $a-2^{-n}\sum_s(a-s)_+$ over cutoffs $a$, summing all levels $s$. This follows by taking slopes on both sides of the last filled level. Using $\log Z+\beta e=\log2$ and $a=ne+y$, Fourier inversion of $t_+\exp(-\beta t)$ gives

$$
\ell_n=\max_y\{y-\exp(\beta y)H_n(y)\},\qquad
H_n(y)=\frac1{2\pi}\int_{\mathbb R}
\frac{\exp(ity)\chi(t)^n}{(\beta+it)^2}\,dt .
$$

The cutoff objective is concave. In $|t-2\pi k|\le\pi$ with $m$ nearest to $\varphi k$,

$$
|\chi(t)|^n\le\exp[-cn((t-2\pi k)^2+(m-\varphi k)^2)] .
$$

Indeed $1-|\chi|^2$ controls the squared distances of $t,\varphi t$ to $2\pi\mathbb Z$ through the two pairs involving the ground state. The triangle inequality controls $|m-\varphi k|$ by their sum of distances.

Take $y=d_n+u/\sqrt n$ with bounded $u$. Denote by $A$ the fixed quadratic in §2 of the original paper. For clarity, if $S$ is Gaussian of mean zero and variance $1/V$ and $\kappa_i$ are the cumulants of $X$,

$$
A(y)=\mathbb E\left[-S^2/\beta^2+\kappa_4 S^4/24
-\tfrac12\big((y-2/\beta)S+\kappa_3 S^3/6\big)^2\right].
$$

The $k=0$ cell of $\beta^2\sqrt{2\pi nV}H_n(y)$ is
$1+A(y)/n+O(n^{-3/2}\log^{12}n)$. In fact setting $t=s/\sqrt n$ and factoring out the Gaussian leaves, in the logarithm of the integrand after normalization, the terms

$$
\frac{i[(y-2/\beta)s+\kappa_3 s^3/6]}{\sqrt n}
+\frac{\kappa_4s^4/24-s^2/\beta^2}{n}
+O((|s|^3+|s|^5)n^{-3/2}).
$$

This Taylor expansion holds for $|s|\le\log n$, since $X$ is bounded. Expanding the exponential gives the stated error and the odd term integrates to zero. The remaining Gaussian tails are negligible.

For the other cells consider $n\beta^2\sqrt{2\pi nV}H_n(y)$. After $t=2\pi k+s/\sqrt n$, the absolute contribution for $k\ge1$ is bounded by $C\exp(-cR^2)/Q^2$, since $|t|\ge\pi k$. Use $L=\lfloor n^{1/100}\rfloor$. The omitted indices with $|a|+|b|>L$ cost $O(L^{-1})$ by the lattice estimate. For the retained nonzero indices, $q>0$ picks precisely the positive $k$ and $m$ is the nearest integer, by $|q|\ge c/L$, $|R|\le CL$ and the Binet estimates. The tails $|s|>L$ are exponentially small up to polynomial factors.

For $|s|\le L$ put $I=\mathbf1_{\{X=\varphi\}}$. The centered one-draw variable in the residual phase is $sX-2\pi R I$ minus its mean. It is bounded by $CL$. Taylor expansion of its characteristic function at $1/\sqrt n$ gives

$$
\begin{aligned}
\exp(ity)\chi(t)^n
&=\exp(2\pi i[ky+n(kp_1+mp_2)])
   \exp\big(-\operatorname{Var}(sX-2\pi R I)/2\big)\\
&\quad+O(L^3/\sqrt n).
\end{aligned}
$$

The factor $\exp(isy/\sqrt n)$ has been absorbed using $|y|=O(\log n)$. Replacing $R$ by $(-1)^j r$ in the variance and $Qu$ by $qu$ in the phase costs $O(L^2/n)$, since $ky+n(kp_1+mp_2)=(a,b)\cdot\theta_{j,n}+Qu$ modulo one. Also

$$
\frac{n}{(\beta+it)^2}=-\frac1{4\pi^2 q^2}+O(L^3/\sqrt n)
$$

by $|q|\ge c/L$. Thus the integrand error after normalization is $O(L^5/\sqrt n)$. Integrating over length $2L$ and summing $O(L^2)$ modes costs $O(L^8/\sqrt n)$. Extending the approximating Gaussian to the whole line costs exponentially little since the covariance of $(X,I)$ is positive definite. Its integral is $\sqrt{2\pi/V}\exp(-2\pi^2\tau r^2)$, using $\operatorname{Var}I-\operatorname{Cov}(X,I)^2/V=\tau$. Pairing conjugate cells and restoring the limiting tail proves

$$
\beta^2\sqrt{2\pi nV}H_n(y)
=1+\frac{A(y)-\beta P_\lambda(\theta_{j,n},u)}n
   +O(n^{-1-1/100}).
$$

Substitution into the cutoff objective gives its expansion with term of order $1/n$ equal to $-A(d_n)/\beta+P_\lambda(\theta_{j,n},u)-\beta u^2/2$. Choose a constant $U$ so large that $\beta U^2/2$ exceeds twice the uniform bound for $|P_\lambda|$ by one. The objective is lower at both $\pm U$ than at zero in the $u$ variable for all sufficiently large $n$. Concavity localizes the exact maximum. Hence

$$
\ell_n=d_n-\frac1\beta-\frac{A(d_n)}{\beta n}
           +\frac{M_\lambda(\theta_{j,n})}n+O(n^{-1-1/100}).
$$

For consecutive sizes in the block use the same $j$. The drift $(d_{n+1}-d_n)v_j$ is $O(n^{-1/2})$, and the smooth quadratic correction changes by $O(n^{-2}\log^2 n)$. Using the Hölder bound and $D_n=\ell_n-\ell_{n+1}$ gives

$$
n(D_n)_+= f(\lambda,\theta_{j,n},z_j)+O(n^{-1/100}).
$$

### Averaging the fast phase

Summing over the block introduces an error $O(T^{-1/100})$. Binet's formula allows the upper endpoint in $\lambda$ to be replaced by $9\varphi^2$ at cost $O(T^{-1})$ in the normalized sum, and $z_j$ by $x_j$ in the shift argument at cost $O(T^{-1/12})$, since $F_{j+1}-\varphi F_j=\psi^j$. Keep the original $z_j$ in $\theta_{j,n}$.

Approximate $f(\lambda,\theta,x_j)/\lambda$ by freezing $\lambda$ on $K=\lfloor T^{1/100}\rfloor$ equal subintervals and taking the product Fejér mean in the two $\theta$ variables of order $K$. The uniform error is $O(K^{-1/6})$ by the Hölder bound. Indeed the one-variable kernel is bounded by $C\min(K,1/(K\|t\|^2))$, whose moment of order $1/6$ is $O(K^{-1/6})$. The coefficients are uniformly bounded. The constant mode has normalized Riemann-sum error $O(K/T)$.

For each nonzero mode $|a|,|b|\le K$, we have $c\sqrt T/K\le |k|\le C K\sqrt T$ by the quadratic norm and Binet's formula. The phase in turns is $U(t)=t(a,b)\cdot z_j+k d_t$. Its derivative is monotone with total variation $O(K/\sqrt T)$ and $|U''|\ge c/(K T^{3/2})$. Removing unit steps intersecting $\|U'\|\le T^{-3/4}$ costs $O(KT^{3/4})$ terms. On each remaining interval, the phase increments are monotone in one integer gap and at least $T^{-3/4}$ from the endpoints. Summation by parts against the differences of $\exp(2\pi iU(n))$ costs $O(T^{3/4})$, since $(\exp(2\pi i v)-1)^{-1}$ has supremum and total variation $O(T^{3/4})$ there by the cotangent formula.

Summing over $O(K^2)$ modes and $K$ subintervals and dividing by $T$ gives a total error

$$
O(K^{-1/6}+K/T+K^4 T^{-1/4}+T^{-1/100})=O(T^{-1/600}).
$$

The integral is $B(x_j)$. Since $T=F_j^2$, this proves (6). The geometric growth of $F_j$ then gives (7).

## 6. Scope of the checks

The companion script uses Arb enclosures for the entropy root, the four coefficients and the nearest integers through the indices needed for $2\le j\le1152$. It finds 306 nonzero errors in that interval and checks (5) with integer coefficient arithmetic and real enclosures. It also tests six local comparison equations from (4). These finite checks give no asymptotic frequency claim. The proof of (3) supplies a quantitative barrier to long zero runs for this specific Gibbs state. Proving positive lower density and convergence of the weighted average for that state remains the unresolved part of PC-91086.
