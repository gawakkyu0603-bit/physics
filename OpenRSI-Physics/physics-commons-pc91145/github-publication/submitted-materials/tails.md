# An exact small-loss law and the second term for large losses

This note refines both ends of the distribution in [the typical-loss supplement](typical.md) for [PC-91145](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150). We use (T1), the primitive-vector formula (T10), and the short-vector reduction in §6 there. All probabilities in this note concern the **limiting random variable** $X$. No rate of convergence in the physical parameter is claimed.

Put $b=\sqrt2/(3\pi)$, $A=4b/5$, and
$$
 \Omega_s=\{(x,t):0<x<s,\quad |t|<b x^{3/2}\}.
$$
Then
$$
 \begin{aligned}
 \Pr(X\le s)&=A s^{5/2}-C s^5 && (0<2b s^{5/2}\le1),\\
 0.004387794&<C<0.004387910,\\
 \Pr(X>s)&=\frac{s^{-5/2}}{4b\zeta(2)}
      +\frac{27(1-2^{-8/3})}{220b\,\zeta(2)(2b)^{2/3}}s^{-25/6}
      +o(s^{-25/6}) && (s\to\infty).
 \end{aligned}                                                       \tag{1}
$$
The small-loss coefficient $C$ is given exactly below by an absolutely convergent integral series. The correction at the large end comes from the tip at the origin.

## 1. Consecutive pairs at small area

Let $Z$ count hits of a random affine unimodular lattice in $\Omega_s$. Their enclosing open triangle has area $b s^{5/2}$. Three noncollinear hits would span a triangle of area at least $1/2$, since the determinant of two lattice differences is integral. Thus in the indicated range all hits are collinear. The count of ordered consecutive pairs along that line is $2(Z-1)_+$.

Write their displacement as $k v$ with $v$ primitive and $k\ge1$. Such a pair is consecutive exactly when every intermediate lattice point is outside. Averaging the first point over uniform translation and summing $v$ by (T10), then changing displacement to the second point with Jacobian $1/k^2$, gives
$$
 C=\frac1{2\zeta(2)}\sum_{k\ge1}\frac1{k^2}
 \int_{\Omega_1^2}
 \mathbf1\!\left\{(1-i/k)P+(i/k)Q\notin\Omega_1
                  \text{ for all }1\le i<k\right\}\,dP\,dQ.            \tag{2}
$$
Indeed scaling both points by $\operatorname{diag}(s,s^{3/2})$ multiplies this expression by $s^5$ and preserves every intermediate-point test. Now $\Pr(Z\ge1)=\mathbb EZ-\mathbb E(Z-1)_+$ proves the first equality in (1). For $k=1$ the integral is $A^2$. Nonconvexity allows strictly positive contributions for larger $k$.

### Evaluation by polygon areas

Order the two horizontal coordinates as $v y,y$ with $0<v<1$, $0<y<1$. Scale the vertical coordinates by $b y^{3/2}$. They now lie in $(-a,a)$ and $(-1,1)$ where $a=v^{3/2}$. Along the joining segment the allowed half-height is increasing and convex. If the vertical coordinate increases, only the upper boundary can be violated, and the parameters of violation form an interval by convexity. For decreasing vertical coordinate use reflection. Therefore for $k\ge2$ it suffices to test the first and last intermediate points against the same boundary.

For the upper boundary write the two vertical deficits from the endpoint maxima as $u,w$. Put $\lambda=1/k$ and
$$
 h_1=(1-\lambda)a+\lambda-((1-\lambda)v+\lambda)^{3/2},
 \qquad
 h_2=\lambda a+1-\lambda-(\lambda v+1-\lambda)^{3/2}.
$$
Let $G_k(v)$ be the area of
$$
 0<u<2a,\quad 0<w<2,\quad
 (k-1)u+w\le k h_1,\quad u+(k-1)w\le k h_2 .
$$
The two choices of horizontal order, reflection in the horizontal axis and the Jacobian $b^2 y^4$ give the integral in (2) as $(4b^2/5)\int_0^1G_k(v)\,dv$ for $k\ge2$. In particular
$$
 C=\frac2{3\pi^4}\left(\frac{16}{25}
        +\frac45\sum_{k=2}^\infty k^{-2}\int_0^1 G_k(v)\,dv\right).
$$
Both $h_i$ decrease in $v$ by differentiation. At zero $h_1\le\lambda$ and $h_2=(1-\lambda)(1-\sqrt{1-\lambda})\le\lambda/2$. Thus $G_k(v)\le 1/(2(k-1)^2)$, so the series after $k=K$ costs at most $1/[6(K-1)^3]$ inside the sum.

The accompanying [tails.py](tails.py) checks the decimal bounds using rational arithmetic. In each of 1024 equal bins in $v$, use the left value of $2a$ and the right values of both heights for a lower area, reversing these choices for an upper area. The area integrates the positive part of the smaller of two affine functions, splitting at their crossing if necessary. The constraint $w<2$ is redundant even with outward rounding. Powers $x^{3/2}$ use integer square roots at scale $2^{56}$, and $\pi$ uses the Machin formula with consecutive alternating partial sums. Run `python -I tails.py` with ordinary Python and assertions enabled. The check uses $K=32$ and includes the tail.

## 2. Loss through the tip at large area

Use the notation of §6 of the typical-loss supplement. The void probability for $\Omega_s$ equals that for $R\Omega_1$, $R=s^{5/4}$, by a determinant-one diagonal change. A void requires a unique pair of short primitive vectors $\pm v$ of length $z/R$ with $0<z\le C_0$ for a fixed sufficiently large $C_0$. In coordinates divided by $R$, the lattice lies on rows of transverse spacing $1/z$ and longitudinal spacing
$$
 h=z/R^2.
$$
Let $n=(\cos\theta,\sin\theta)$ be a unit normal to the rows and let $w=w(\theta)$ be the width of $\Omega_1$ along $n$. Here $w=\max\{|\cos\theta|+b|\sin\theta|,2b|\sin\theta|\}$. The uniform affine translation yields a uniform transverse offset. Conditioned on that offset, the shift of any one row is uniform modulo its longitudinal spacing. This follows by taking $v$ as the first basis vector and using independent uniform coefficients of the two basis columns.

Let $p_R$ be the conditional void probability at a fixed lattice. The event that no row crosses the projection gives the main term $(1-zw)_+$. Write $E_R=p_R-(1-zw)_+\ge0$. We first give a uniform majorant. With $\alpha=(6h/b)^{2/3}$, the connected open set
$$
 \alpha<x<1-\alpha,\qquad |t|<b x^{3/2}-3h
$$
has a disk of radius $h$ about each of its points contained in $\Omega_1$ for small $h$. This uses the slope bound $3b/2<1$ and $\alpha>h$. Its projection width is at least $w-O(h^{2/3})$, uniformly in the direction. Indeed, clipping $x$ to $[\alpha,1-\alpha]$ and clipping the height to the smaller permitted range moves a point by at most $O(\alpha+h)$. Every row crossing this smaller projection gives a hit. Consequently
$$
 0\le E_R\le C z h^{2/3}.                                             \tag{3}
$$
For fixed $z,\theta$ with $zw>1$, the excess is eventually zero.

Suppose $zw<1$. There is at most one row meeting the projection, so the void excess is $z$ times the integral, over the projected interval, of the conditional probability that that row misses. This expression depends only on the spacing and direction. For a slice consisting of one interval of length $\ell$, the miss probability is $(1-\ell/h)_+$. A subinterval of length $\ell$ gives the corresponding upper bound in all cases.

For almost every direction the two projection extrema are distinct exposed vertices of the enclosing triangle. Near either vertex $(1,\pm b)$ there is a fixed open interior cone with this vertex. For fixed direction a slice a small distance $\delta$ from such an extremum therefore contains an interval of length at least $c_\theta\delta$ with $c_\theta>0$. This follows by slicing a triangle in that cone with vertex at the extremum. The contribution to the integral is $O_\theta(h)$. On any compact interior part of the projection, a finite cover by projections of interior disks of half their radii gives a uniform positive lower bound for an interval length.

The tip at the origin is an exposed extremum exactly when $|\cos\theta|>b|\sin\theta|$, apart from ties. Reverse the normal if necessary so $a=\cos\theta>b|\sin\theta|$. A slice at small inward distance $\delta>0$ has equation $ax+t\sin\theta=\delta$. All of it satisfies $x\le\delta/(a-b|\sin\theta|)$. In this range $ax\pm b x^{3/2}\sin\theta$ are strictly increasing. Hence the slice is a single interval, with endpoint heights
$$
 t_\pm=\pm b(\delta/a)^{3/2}+O_\theta(\delta^2).
$$
The interval length is therefore
$$
 \ell(\delta)=2b\,a^{-5/2}\delta^{3/2}+O_\theta(\delta^2)
$$
because the height component of a unit vector along the row has magnitude $a$. Substituting $\delta=h^{2/3}u$ into the miss probability integral and using $\ell(\delta)\gg_\theta\delta^{3/2}$ shows that
$$
 \lim_{R\to\infty}R^{4/3} E_R
 =\mathbf1_{\{zw<1,\ |\cos\theta|>b|\sin\theta|\}}
   \frac35 (2b)^{-2/3} |\cos\theta|^{5/3} z^{5/3} .                 \tag{4}
$$
Here $\int_0^1(1-u^{3/2})du=3/5$. The formula holds away from a null set of directions and $zw=1$.

For clarity, (4) can be integrated using only (T10). On $zw<1$ the one-row calculation is independent of the companion basis column. On $zw>1$ the excess is at most $(1-z(w-Ch^{2/3}))_+$ by the smaller projection, in addition to (3). This upper bound becomes zero for each fixed $zw>1$. Thus (3) supplies domination in both regions, with no assumption on how the companion column is distributed. Count both signs and divide by two, as in (T11). The main term is $R^{-2}/(4b\zeta(2))$. The coefficient of $R^{-10/3}$ is
$$
 \frac{3(2b)^{-2/3}}{10\zeta(2)}
 \int_{|\cos\theta|>b|\sin\theta|} |\cos\theta|^{5/3}
              \int_0^{1/w} z^{8/3}\,dz\,d\theta .
$$
The radial integral gives $(3/11)w^{-11/3}$. Substitution $t=\tan\theta$ in the first quadrant yields
$$
 \int_{|\cos\theta|>b|\sin\theta|} |\cos\theta|^{5/3} w^{-11/3}\,d\theta
 =4\int_0^{1/b}(1+bt)^{-11/3}\,dt
 =\frac{3}{2b}(1-2^{-8/3}).
$$
This proves the second term in (1), since $R^{-10/3}=s^{-25/6}$.
