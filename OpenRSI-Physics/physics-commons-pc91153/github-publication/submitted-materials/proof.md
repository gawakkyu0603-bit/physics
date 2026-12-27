# A certified enclosure for the angular gap

For the gap characterization of [PC-91153](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057), put
$$
 A=\tfrac85\sin(3\pi/10),\qquad \lambda=0.42 .
$$
Let $K_*$ be the supremum of $K$ for which $A+\lambda t w(t)$ has Fourier transform zero in $(-K,K)$ in the sense of distributions, with $w$ odd, $w'(0)=0$ and $\operatorname{Lip}w'\le0.1$. The Fourier kernel is $e^{-it\xi}$. We prove
$$
 \boxed{0.086973699<K_*/6<0.087058923.}                         \tag{1}
$$
The identification of the reactor limit with $K_*/6$ is the separate analytic step. With that identification (1) improves both bounds in [Zhang and Cui's proposal](https://github.com/DelicateNorman/reactor-trough/blob/08d6e07fe07ec20c9575fc8bacca2da9a89b829c/proof.md).

## 1. Normalization

Set $x=Kt$ and $u(x)=10K^2 w(x/K)$. Let $C_*$ be the supremum of $C$ for which an odd real $u$ with $u'(0)=0$ and $\operatorname{Lip}u'\le1$ satisfies
$$
       \widehat u(\xi)=i\pi C\operatorname{sgn}\xi
                   \quad\text{in }(-1,1).                          \tag{2}
$$
Then $C_*=AK_*^3/0.042$. Indeed the rescaled gap condition is that $C+xu(x)$ has a gap, which fixes the distributional derivative of $\widehat u$ on the interval. Oddness fixes the constant of integration. Conversely (2) gives the gap, and both changes of scale are reversible. For the upper estimate it suffices to treat (2) on an open interval containing $[-1,1]$, by using any strictly smaller $K$ than an available gap.

We use $n=1024$, $L=\pi n$ and the common window
$$
  Q(x)=\left(\frac{\sin(x/(2n))}{x/(2n)}\right)^2.
$$
Its Fourier transform is $2\pi n(1-n|\xi|)_+$ by convolution of two intervals. Multiplying an odd $2L$-periodic sine series with coefficients $a_j$ by $Q$ consequently gives a sine integral with density obtained by linear interpolation of the values $n a_j$ at $j/n$, including zero at the origin. Indeed a single sine gives two opposite translates of the triangle on the frequency line. The rule holds distributionally for bounded periodic functions since the translates are locally finite and periodic Fourier series converge in distributions. Also
$$
  0\le Q\le 1,\qquad
  |Q''|\le\frac1{6n^2},\qquad |Q'|^2\le\frac{1-Q}{3n^2}.
$$
These follow by viewing $Q$ as the cosine transform of a probability density of second moment $1/(6n^2)$, then using Cauchy–Schwarz and $\sin^2 y\le2(1-\cos y)$.

## 2. A feasible curvature

The [data file](proposal.txt) gives a positive decimal $c$ followed by $n-1$ pairs $t_j,w_j$. Set $t_0=0,t_n=L$. On $(t_k,t_{k+1})$ put $f=(-1)^{k+1}$ for $0\le k<n$ and extend by oddness and periodicity. There is an odd periodic $U$ with $U''=f$, $U(0)=U(L)=0$. Its initial slope and the sine coefficients of $f$ are
$$
 v_0=-\int_0^L (1-x/L)f(x)\,dx,\qquad
 a_j=\frac2{\pi j}\left[-1-(-1)^{j+n}
            +2\sum_{k=1}^{n-1}(-1)^{k+1}\cos(jt_k/n)\right].
$$
These identities follow by integrating twice and by summing over intervals, respectively. The checker integrates the piecewise linear derivative exactly up to interval rounding. It verifies $|U|,|U'|<2$ at the nodes and all spacings below four. Thus $\|U'\|_\infty\le2$ and $\|U\|_\infty\le4$ by the linear interpolation error on each quadratic piece.

For $1\le j<n$ put
$$
 r_j=c j^2/n^3-a_j,\qquad
 d=c/(6n^2)-v_0+\sum_{j=1}^{n-1}(n/j)r_j,\qquad
 E=|d|+\sum_{j=1}^{n-1}(n/j)^2|r_j|.
$$
The corrected spline plus trigonometric polynomial
$$
 V=U-\sum_{j=1}^{n-1}(n/j)^2r_j\sin(jx/n)+d\sin x
$$
has $V'(0)=c/(6n^2)$ and all its sine coefficients for $1\le j<n$ equal $-c/n$. Its difference from $U$ and the first two derivatives of that difference have norms at most $E$. Set
$$
 H(x)=Q(x)V(x)-c\int_0^{1/n}(1-n\xi)\sin(\xi x)\,d\xi .
$$
Then $H'(0)=0$. By the triangle interpolation rule, the sine density of $H$ is exactly $-c$ on $(0,r)$ with $r=1-1/n$. The integral corrects the first interpolation cell. The cell from $(n-1)/n$ to $1$ is excluded since the coefficient at $j=n$ is free.

The product rule gives the bound
$$
 \|H''\|_\infty\le
 B:=1+E+\frac{(2+E)^2/3+(4+E)/6}{n^2}+\frac{c}{12n^3}.
$$
Indeed the first product term is at most $(1+E)Q$, the mixed term at most $2(2+E)\sqrt{1-Q}/(\sqrt3\,n)$ and the indicated square follows by completing the square in $\sqrt{1-Q}$. The last term integrates $c\xi^2(1-n\xi)$. Thus $r^2H(x/r)/B$ satisfies (2) with
$$
                      C=r^3 c/B .                                  \tag{3}
$$

## 3. The dual pairing

Suppose an odd real $g\in L^1(\mathbb R)$ is represented by
$$
 g(x)=-\operatorname{sgn}x+\int_0^1\Lambda(\xi)\sin(\xi x)\,d\xi
$$
where $\xi^2\Lambda(\xi)$ is continuous and piecewise smooth with zero endpoints, with bounded one-sided derivatives through order two on a finite partition. For the functions below $\Lambda=O(1/\xi)$ at zero. Define
$$
 m=\frac\pi2\int_0^1\xi^2\Lambda(\xi)\,d\xi.
$$
For (2) valid on a neighborhood of the closed band, we have
$$
              C m=\int_0^\infty u''(x)g(x)\,dx
                 \le\int_0^\infty |g(x)|\,dx.                     \tag{4}
$$

Here are details to justify the pairing even for an initially unbounded admissible profile. First, $u,u'$ are bounded. Take an even Schwartz kernel of mass one with smooth Fourier transform supported inside the band. Its convolutions with $u,u'$ are bounded by (2), and the differences from $u,u'$ are bounded by the curvature estimate using the first absolute and second moments of the kernel. Distributionally $g''=-2\delta'_0+J$, where $J$ is the sine integral of $-\xi^2\Lambda$ on $[0,1]$. Integrating twice by parts gives $J=O((1+|x|)^{-2})$. Pair with $u(x)\chi(\epsilon x)$ for an even Schwartz $\chi$, $\chi(0)=1$, having smooth compactly supported Fourier transform. Integration by parts follows by mollifying the product, with uniformly bounded second derivatives converging almost everywhere. The jump term vanishes since $u'(0)=0$. Also $J(x)\chi(\epsilon x)$ is Schwartz with Fourier support inside the available gap for small $\epsilon$. Its Fourier transform converges in $L^1$ to $\widehat J$, by convolution with an approximate identity. Formula (2) gives
$$
 \int_{\mathbb R}uJ
    =\frac1{2\pi}\int_{\mathbb R}i\pi C\operatorname{sgn}\xi\,
                         \widehat J(-\xi)\,d\xi=2 C m
$$
since $\widehat J(\xi)=i\pi \xi^2\Lambda(\xi)$ for $0<\xi<1$. The same cutoff on the other side converges by dominated convergence against $g$. Evenness of the product gives (4).

## 4. An integrable test from the same grid

On $(0,L)$ define the odd periodic function
$$
 p(x)=x/L-1+\sum_{j=1}^{n-1} w_j\sin(jx/n).
$$
Its sine coefficients are $b_j=w_j-2/(\pi j)$, taking $w_j=0$ from $j=n$ onwards. Let $b(\xi)$ interpolate $n b_j$ at $j/n$ on the positive half-line, starting at zero. The sine density of $Qp$ is $b$. To obtain an exact frequency cutoff for the smooth part of the test, correct this density on the tail. Put
$$
 T(\xi)=
 \begin{cases}
 0&0<\xi<1,\\
 -2/(\pi\xi)-b(\xi)&\xi\ge1,
 \end{cases}
 \qquad
 g(x)=Q(x)p(x)+\int_1^\infty T(\xi)\sin(\xi x)\,d\xi.
$$
Since $-\operatorname{sgn}x$ has sine density $-2/(\pi\xi)$ by the Dirichlet integral, the preceding representation holds with $\Lambda=b+2/(\pi\xi)$ on $(0,1)$. The coefficient $w_n=0$ ensures the endpoint condition at one. Integrating the linear hat functions explicitly gives
$$
 m=\tfrac12+\frac{\pi}{2n^2}
 \left[\sum_{j=1}^{n-1} b_j(j^2+1/6)
            +b_n(n^2/2-n/3+1/12)\right].                          \tag{5}
$$

To bound the correction take $h=1/n$. On each mesh interval $[a,a+h]$ starting at $a\ge1$,
$$
 T(\xi)=\frac2\pi\frac{(\xi-a)(a+h-\xi)}{\xi a(a+h)} .
$$
Hence $T$ and $T'$ are bounded in absolute value by $(2/\pi)(1+h)\xi^{-3}$ times $h^2/4$ and $h(1+h/4)$ respectively. The derivative is weak since the values match at every grid point. For its sine integral $S$, Plancherel gives $\|S\|_2=\sqrt{\pi/2}\|T\|_2$ and $\|xS\|_2=\sqrt{\pi/2}\|T'\|_2$, with all norms on the positive half-line. Applying Cauchy–Schwarz with weight $1+\alpha^2 x^2$ and minimizing over $\alpha>0$ gives
$$
 \|S\|_1\le\sqrt{\pi\|S\|_2\|xS\|_2}
       \le(1+h)\sqrt{(1+h/4)/10}\,h^{3/2}<0.4 n^{-3/2}.
$$

The translates $Q(x+2kL)$ sum to one. Indeed the Fourier coefficients of the periodization are the samples of $\widehat Q$ divided by $2L$, vanishing at every nonzero index. Nonnegativity yields $\int_0^\infty Q|p|=\int_0^L |p|$. To evaluate this last integral, the checker proves $|p'|<1$ on $(0,L)$ and verifies the opposite signs matching $f$ at $t_j\pm e$ for every interior node, where $e=10^{-7}$. The brackets are disjoint. Since $p(L)=0$ and $p'$ is a nonzero polynomial of degree at most $n-1$ in $\cos(x/n)$, Rolle's theorem excludes any additional zero. Thus $p$ has the sign of $f$ outside the brackets. A zero within each bracket and the derivative bound give $\int|p|\le 2e^2$ on each bracket. Therefore
$$
 \int_0^\infty |g|\le N:=
 v_0+\frac L2\sum_{j=1}^{n-1}w_j a_j+4ne^2+0.4 n^{-3/2} .        \tag{6}
$$
Here the first two terms equal $\int_0^L f p$. This proves $C_*\le N/m$ when $m>0$ by (4).

## 5. Reproduction

Run the [checker](check.py) with Python, assertions enabled, python-flint and the accompanying [data](proposal.txt). All decimals in the data are treated as exact inputs enclosed by 144-bit Arb arithmetic. Sines and cosines of integer multiples use balanced addition formulas. The [optional proposal generator](propose.py) uses NumPy and SciPy for Newton iteration on the periodic moment equations and a linear solve to align the dual roots. Neither convergence of that iteration nor exact optimality of the periodic problem is assumed.

For orientation, $E$ is about $1.41\cdot10^{-8}$, $m$ about $0.503723304$ and $N$ about $2.212656499$. The checker verifies (1) by strict cubed comparisons using (3), (5) and (6).
