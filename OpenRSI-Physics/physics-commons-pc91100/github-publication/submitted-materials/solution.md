# Sparse expansion of a quadratic-residue Fermi sea

**Answer to [PC-91100](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668).** The proposed strict inequality is false. For every sufficiently large prime $p=4R-1$ there is a union $E$ of $R$ arcs of total length $1/2$ such that

$$
I(E)-L_R=\Theta(p^{-10/3}).
$$

Consequently $\liminf_{R\to\infty}R^{13/4}(I_R-L_R)=0$. The two-sided estimate concerns the constructed sets. It leaves open the optimal order of the minimum.

The starting profile, quadratic-residue cells, reflection of their boundaries, and the use of grid harmonics for a lower estimate come from [Zhang and Cui, Sections 2–5 and 8](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex). Their prime-subsequence upper bound is $O(p^{-13/4})$. Here we expand only about $p^{2/3}$ reflected pairs of boundaries. Each selected end moves farther, so the large Fourier coefficients at grid harmonics persist over fewer harmonics. The main issue is to control the cost elsewhere. We do this by choosing a set of pairs with low additive energy and splitting the added indicator into its even and odd parts.

## 1. The overlap and the initial pattern

Work on the unit circle with normalized length, writing $|t|$ for distance to zero. Put

$$
C(u,v)(t)=\int u(x)v(x+t)\,dx,\qquad F_f=C(f,f)-\left(\int f\right)^2 .
$$

For an indicator $f=1_E$ the nonconstant Fourier coefficients of $F_f$ are $|f_n|^2$, where $f_n=\int f(x)e^{-2\pi i n x}\,dx$. Parseval gives $I(E)=\sum_{n\ne0}|f_n|^4=\|F_f\|_2^2$. At half filling put

$$
a=(1-\sqrt{1-1/R})/2,\qquad F_*(t)=R(a-|t|)_+-Ra^2 .
$$

This profile has mean zero, squared norm $L_R=R^2(2a^3/3-a^4)$ and equals $1/4-R|t|$ on $|t|\le a$. Translation by $t$ loses at most $R|t|$ of overlap for a union of at most $R$ arcs. Thus the two terms on the right of

$$
I(E)-L_R=\|F_f-F_*\|_2^2+
2R\int_{|t|\le a}(a-|t|)(F_f(t)-F_*(t))\,dt
\tag{1}
$$

are nonnegative. This identity follows by expanding the square and using the zero means.

Now let $p=4R-1$ be prime, $b=1/p$, and take as $f^0$ the indicator of the cells of width $b$ centered at $j/p$ for nonzero squares $j$ modulo $p$. All index operations below are modulo $p$. Write $c_j$ for the cell values and $s_j=c_j-c_{j-1}$ for the jumps at $x_j=(j-1/2)/p$. Then

$$
\sum_j c_j c_{j+m}=R-1+R\,1_{m=0},\qquad
\sum_j s_j s_{j+m}=R(2\,1_{m=0}-1_{m=1}-1_{m=-1}).
\tag{2}
$$

Indeed $2c_j=1+\chi(j)-1_{j=0}$ for the quadratic character with $\chi(0)=0$. It is odd since $p\equiv3\bmod4$. For $m\ne0$, the sum $\sum_j\chi(j)\chi(j+m)=-1$ follows by summing $\chi(1+m/j)$ over $j\ne0$. Expanding gives the first identity and differencing gives the second. See also [Mertens and Bessenrodt, Eqs. (25)–(27)](https://arxiv.org/pdf/cond-mat/9707104) for the Legendre correlation.

In particular there are $2R$ jumps, hence $R$ arcs, at filling $\nu_0=(p-1)/(2p)$. Linear interpolation of the grid overlaps in (2) gives

$$
F_{f^0}(t)=R(b-|t|)_+-Rb^2 .
$$

In fact on each grid step the translated cells overlap at most two neighboring cells, in lengths linear in the shift. Since $Ra(1-a)-Rb(1-b)=1/(4p^2)$,

$$
0<a-b=O(p^{-3}),\qquad \|F_{f^0}-F_*\|_\infty=O(p^{-2}).
\tag{3}
$$

## 2. Choosing which ends to expand

Reflection sends $x_j$ to $x_{1-j}$. For $j\ne0,1$ we have $s_{1-j}=s_j$ by $c_{-j}=1-c_j$ away from zero. Discard the two indices $0,1$ and the fixed point of reflection. There remain $M\asymp p$ disjoint pairs of nonzero jumps. Write

$$
k=\lfloor p^{2/3}\rfloor,\qquad h=\frac1{4pk}.
$$

For large $p$ we have $k\le M$. We can select $k$ of the pairs so that the union $S$ of their indices satisfies

$$
r_m=\#\{(i,j)\in S^2:j-i=m\},\qquad
\mathcal A(S)=\sum_m r_m^2\ll k^2+k^4/p .
\tag{4}
$$

To see this, sample $k$ pairs uniformly without replacement. A quadruple with $j-i=j'-i'$ involving $d$ distinct pairs is selected with probability at most $(k/M)^d$. For $d=1,2$ there are $O(M^d)$ candidate quadruples. For $d=3,4$ there is a pair appearing only once. Fix the pattern of pair memberships and choices of the two members, in boundedly many ways. The other $d-1$ pairs determine the singleton index by the equation, hence its pair. There are $O(M^{d-1})$ candidates. The expected energy is therefore $O(k+k^2+k^3/M+k^4/M)$, proving (4). Minimum energy among the finitely many choices is one deterministic selection rule.

Move each selected boundary to $x_j-s_jh$, leaving all other boundaries fixed. The minimum spacing is at least $b-2h>0$, so we still have $R$ arcs. Each selected boundary adds a strip of length $h$. If $f$ is the new indicator and $g=f-f^0$, then

$$
g\ge0,\qquad \mu=\int g=2kh=1/(2p),\qquad \int f=\nu_0+\mu=1/2 .
$$

These sets belong to the problem's hopping class. For example, the product of $\sin(\pi(x-y))$ over the $2R$ new endpoints $y$, with appropriate overall sign, is a real trigonometric polynomial of degree $R$ negative precisely in the filled arcs up to endpoints.

## 3. The quadratic error in the overlap

The change in centered overlap is the sum of three terms,

$$
F_f-F_{f^0}=D+T+U .
$$

Write $g_e(x)=(g(x)+g(-x))/2$ and $g_o=g-g_e$. The three terms are the centered cross term of $f^0$ with $g_e$, the cross term with $g_o$, and $U=C(g,g)-\mu^2$. For clarity, $C(v,u)(t)=C(u,v)(-t)$. Reflection of the selected ends preserves their jump signs. With $y$ measured from each center $x_j$, the contributions to $g_e$ and $g_o$ are respectively

$$
\frac12 1_{|y|<h},\qquad -\frac{s_j}2\operatorname{sgn}(y)1_{|y|<h}
\quad (j\in S).
\tag{5}
$$

**Even part.** Write $q$ for the indicator of the width-$b$ cell centered at zero. Then $f^0(x)+f^0(-x)=1-q(x)$ almost everywhere. By evenness of $g_e$ the centered cross term is

$$
D(t)=C(f^0,g_e)(t)+C(f^0,g_e)(-t)-2\nu_0\mu
=b\mu-C(q,g_e)(t).
$$

A width-$b$ cell meets at most two of the width-$2h$ windows in (5), each of mass $h$, because their centers are at least $b$ apart and $2h<b$. Hence $0\le C(q,g_e)\le2h$ and its integral is $b\mu$. Subtracting its mean gives

$$
\|D\|_2^2\le 2hb\mu=4kh^2/p .
\tag{6}
$$

**Odd part.** Put $V=C(f^0,g_o)$, so $T(t)=V(t)+V(-t)$. The odd window in (5) detects jumps only. Specifically,

$$
V(t)=-\frac12\sum_m A_m (h-|t-m/p|)_+,\qquad
A_m=\sum_{j\in S}s_j s_{j-m}.
\tag{7}
$$

Indeed integrating $\operatorname{sgn}(y)f^0(x_j+y-t)$ over $-h<y<h$ gives zero in the absence of a jump. A jump $s_i$ at local coordinate $z=t-(j-i)/p$ contributes $s_i(h-|z|)$ when $|z|<h$. There is at most one jump in the window. The tents in (7) have disjoint interiors. For $v_j=s_j1_{j\in S}$, (2) gives

$$
\sum_m A_m^2=R\sum_j(v_j-v_{j+1})^2\le4R\sum_jv_j^2=8Rk.
$$

Each tent has squared integral $2h^3/3$, whence

$$
\|T\|_2^2\le4\|V\|_2^2
=\frac{2h^3}{3}\sum_m A_m^2\le\frac{16}{3}Rkh^3 .
\tag{8}
$$

**Added strips.** A pair of strips contributes at most $h$ to $C(g,g)(t)$ and can contribute only within $2h$ of the difference of their original endpoints. These neighborhoods of the different grid shifts have disjoint interiors since $4h\le b$. Thus

$$
\|U\|_2^2\le\|C(g,g)\|_2^2\le4h^3\mathcal A(S).
\tag{9}
$$

## 4. The edge cost and the rate

For $|t|\le b-2h$ there is no interference between consecutive boundaries and $F_f(t)=1/4-R|t|=F_*(t)$. Everywhere $\|F_f-F_{f^0}\|_\infty\le 3\mu$ by changing one indicator at a time and accounting for the change of the squared mean. By (3), $\|F_f-F_*\|_\infty\ll kh$ and $a-(b-2h)=O(h)$. Therefore the integral term including its prefactor in (1) is $O(Rkh^3)$.

Combining (1), (3), (4), (6), (8) and (9) with the squared triangle inequality yields

$$
\begin{aligned}
0\le I(E)-L_R
&\ll p^{-4}+kh^2/p+pkh^3+(k^2+k^4/p)h^3\\
&\ll p^{-4}+\frac1{p^3 k}+\frac1{p^2 k^2}+\frac{k}{p^4}
\ll p^{-10/3}.
\end{aligned}
$$

The balance of the last two terms explains the choice of $k$. There are infinitely many primes $3\bmod4$ (a prime divisor $3\bmod4$ of four times the product of any proposed complete list minus one would be missing). Since $R=(p+1)/4$, the scaled gap for the minimum is nonnegative and at most $O(p^{-1/12})$ along this sequence. This disproves the strict liminf claim.

**Size of the gap for these examples.** For $n=\ell p$, $1\le\ell\le k$, the original coefficient vanishes. All original boundary phases equal $(-1)^\ell$. Integrating the added strips and taking the real part gives

$$
|f_n|\ge |\operatorname{Re} f_n|
=2k\frac{\sin(2\pi n h)}{2\pi n}\ge\frac1{\pi p},
$$

since $2\pi n h\le\pi/2$. The corresponding Fourier coefficient of $F_*$ is $R\sin^2(\pi n a)/(\pi n)^2\le R(a-b)^2=O(p^{-5})$. Retaining just these $k$ terms in the squared norm in (1) gives $\Omega(kp^{-4})=\Omega(p^{-10/3})$. Thus the stated order holds for the construction itself.
