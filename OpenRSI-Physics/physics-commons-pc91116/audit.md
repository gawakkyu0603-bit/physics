The reviewed manuscript is distributed as `solution.md`. References to `proof.md` in the local work record and reports denote the manuscript at the indicated revision. The independent report is reproduced below.

# Independent mathematical audit of PC-91116

Reviewed 2026-12-27 UTC against [Issue 9818](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818), [the pinned proposal, Sections 3–9 and 12](https://github.com/DelicateNorman/capillary-gaps/blob/8a48c33bc42ca0ffeffb2b169abd19dbe7e02bc5/proof.md), and the draft *Rare clusters and the second-order void law for capillary detuning* (SHA-256 of the reviewed draft `5c6fb510bd21bf5bbadddc7c25b981fda129406af49b906342fba1e0a791cb1b`).

**Assessment.** I find the two stated theorems supported. They give a partial result. In particular there is no assertion or proof that the limiting arrangement has no triple concurrence, that its law is unique, or that its fixed-width void is exponential. I have checked the common-twist model, the tail argument, the passage of the second intensity through the limit, and the marked intersection calculation. The first and second factorial moments for fixed width and the underlying secant quadrature are already in the proposal. My independent numerical enclosure below is a check of normalization only.

## 1. Uniformity of the strip estimate

The two lifts of the same twist are related by integer offsets, even when a translation of the twist crosses many periods. The map from one lifted twist to $(x,z)$ has derivative matrix
$$
 \begin{pmatrix}1/N&0\\-Nh'(x)&N\end{pmatrix}.
$$
Thus its absolute determinant equals one. The second residual is
$v=u+Nb-Na S_{a/N}(x)$. For negative $a$ the sampling grid is reversed and the absolute Jacobian uses $|a|$. The quadrature error follows by giving each sample a cell of length $1/|a|$ and bounding the sum of cell oscillations by the total variation. The variation after inverse change of variable is bounded by two jumps of size at most $1/c_0$ plus the integral of $|S''|/c_0^2$ on the original interval. This remains true on arbitrarily short intersections. Shifting the grid by $(u-v)/(Na)$ does not affect the bound. Thus the bound is uniform for $2r<N$, including $r$ growing with $N$.

The omitted horizontal offset zero contributes at most $\ell/N$ to the continuum quadrature, with no actual distinct pair possible there. For the remaining triangle function $(\ell-|d|)_+$, the same cell argument gives an error at most $2\ell/N$. With two different rectangles replace the triangle by the length of $I_1\cap(I_2-d)$, a trapezoid of bounded variation. This verifies the variant used for the limiting second intensity.

The actual detuning band uses a different pair of variables, the levels $u,v$. Its two single-point weights are derivatives of inverse heights. In the initial determinant calculation one may equivalently use $N^2$ times planar area and then change to these two levels, with absolute Jacobian $N^4 |d S'|/(q_{u/N^2}q_{v/N^2})$ in the notation of the proposal. Uniformity at $a=\pm1$ follows since the divided perturbation of the secant in $C^2$ is at most $C_W/(N|a|)$. The weighted quadrature is integrated on a square of area $w^2$. For the mean, Taylor expansion of the inverse-height difference cancels all even terms through degree two, leaving error $O_W(w^3/N^4)$ after rescaling. These facts justify (9) also as $w$ decreases with $N$.

## 2. Attempts to break the large-count argument

* For fixed bounded width in the scaled lattice, the segment length $\eta N^{1/3}$ works uniformly. Twice every triangle area is an integer since its two edge vectors are integral. The Taylor error about a tangent over the segment is at most $C\eta^2N^{-1/3}$, with an additional $W/N$ in height. The area is then $O(\eta^3+W\eta N^{-2/3})$. For collinear points, comparison at a median with the chord of the graph gives a gap at least $c_0(t_2-t_1)(t_3-t_2)/(2N)$. Each of the two vertical errors in this comparison is at most $W/N$. This bounds the number per segment independently of $N$.
* The possibly narrow parent interval obeys $k\le C_W\ell N^{2/3}$ whenever it contributes and $k$ exceeds the fixed threshold. The ratio of maximal horizontal displacement to $\ell$ is $\tau k/(\ell^3N^2)\le \tau C_W^3/k^2$. The slope approximation on the enlarged interval costs at most $C\ell |t|$, hence at most $CR$. One may first fix the enlargement and a bound for the enlarged strip factor $A$, then take $\tau$ small, then raise $k_0$ to ensure $R\ge W$ and the displacement condition. The upper bound on the enlarged width is $O_W(N^{2/3})$, compatible with the distinct-column restriction.
* Once the new twist and a pair of its lifts are fixed, reverse the translation on those lifts in the plane. No extra factor counting wraparounds is needed. For each $(t,r)$ a lifted new point gives exactly one lifted old point. The translated square is reduced modulo one together with the corresponding index change. The allowed $t$ values from the two abscissas form an interval. On it the derivative of the old residual difference is $h'(x'_1-t/N^2)-h'(x'_2-t/N^2)$, of constant sign and absolute value at least $c_0\ell/M$. Thus the area fraction is at most $2Mw^2/(c_0R^2)$. The old large count forces a large enlarged count at the new twist, independent of which pair is chosen. For a nonnegative count $Z$ of mean at most $k/2$, $Z^2\mathbf1_{Z\ge k}\le4(Z-\mathbb E Z)^2$ pointwise. Inserting the variance and $R=\tau k/\ell$ gives the asserted $\ell^2/k$ term.
* The complementary case uses ordered separated pairs. Fewer than $Z^2/2$ such pairs leave a point with at least $Z/2$ close neighbors including itself. Its open $2\ell/M$ interval meets at most three children away from endpoints. Passing to one child costs $36$ and divides the threshold by six. At level $j$, summing the main and error terms separately costs factors $(216/M)^j$ and $(36M)^j$. The latter sum stops at $(M/6)^j\le C_W N^{2/3}/k$ for every nonzero node, including terminal nodes if $k_0/6$ is sufficiently large. For $M=6^8$ the total error divided by $w^2/k$ is at most $C_W k^{-3/7}N^{-1/21}\log(2N)$, uniformly bounded. This checks the exponent without assuming the children independent.

The void lower bound now follows by retaining, for a fixed large $k$, at least $\lambda^2w^2/2$ of the second factorial moment on $2\le X_N<k$. Its contribution to $\mathbb E(X_N-1)_+$ is at least $\lambda^2w^2/(2k)$. The mean error is $o_W(w^2)$ uniformly. The tail also shows uniform integrability for each positive power strictly below three. At power three the same dyadic summation would diverge.

## 3. On the limiting law and the marked formula

Tightness uses the first intensity alone, by an increasing compact exhaustion with summably small failure probabilities. Convergence of factorial second moments of compactly supported continuous tests uses the tail bound. Specifically, the second factorial measure evaluated on a test is a product-measure integral minus its diagonal integral. Both are continuous on vaguely convergent locally bounded configurations, by product approximation on a compact neighborhood. Their absolute values are bounded by a constant times the square of a compact count. This is where (1) prevents loss of the second intensity to rare clusters. The limiting factorial second intensity charges no pair with identical abscissas. Applying this on a countable exhaustion rules out repeated atoms as well as distinct parallel lines.

Invariance follows for each fixed twist-plane displacement from a Taylor remainder at most $C t^2/N^2$, with expected endpoint loss on bounded residual ranges of order $O_{t,r}(N^{-2})$. Thus the law is stationary. A compact set in the plane meets only lines whose intercepts are in a fixed compact interval, since slopes are bounded. The limiting void at fixed width is a continuity event, and the intensity bound gives a Lipschitz limit. Monotonicity of the finite-width void functions then gives local uniform convergence.

The Jacobian from an intersection $P=(t,r)$ to an intercept pair $(s_i t-r,s_jt-r)$ has absolute determinant $|s_i-s_j|$. Restricting to $x_i<x_j$ counts each unordered pair exactly once. Marking each pair separately at a multiple intersection is essential. Translation invariance of each marked intensity in the location variable then gives the product intensity. The reciprocal slope difference in the area of the parallelogram cancels this determinant, so almost parallel lines cause no failure of domination.

Two checks of (12) are useful.

* For three concurrent lines with slopes $-1,0,1$ and all widths one, the pair parallelogram areas are $1,1,1/2$. The triple region $|r|+|t|\le1/2$ has area $1/2$. The weights $2/n$ subtract exactly this area from the sum of the three pair contributions, giving $2$ in total, as required by $(n-1)_+$. This is a local algebraic check.
* In a Poisson model the distinguished pair sees an additional Poisson count of mean $\mu=\lambda w$. The expected weight is $2\int_0^1 y\exp(\mu(y-1))\,dy=2(e^{-\mu}-1+\mu)/\mu^2$. Multiplying by $\lambda^2/2$ in (12) gives the exponential void. This diagnostic illustrates the additional distributional information needed at fixed width.

For each fixed marked arrangement and fixed $u$ the lines that can contribute for $0<w\le1$ lie in a bounded intercept range depending on $u$. All with nonzero intercept ultimately disappear. Dominated convergence uses the integrated pair area, without requiring uniform control over $u$ for increasingly parallel pairs. A concurrent third line reduces the limiting integrand on a neighborhood of the marked origin. Conversely, any concurrence somewhere with positive probability is seen by a marked pair with positive intensity on a unit square, by countable translates and local finiteness. Finally substituting $2/\lambda$ in the global upper majorant gives $C\ge\lambda^2/4$. These arguments give both directions of the stated criterion. They supply no distribution of unrelated lines seen from the marked pair at a fixed nonzero width.

## 4. Independent interval calculation

Introduce $t=(x^2+h^2)^{3/4}$ on the arc. The other daughter contributes $1-t$. Subtracting the squared radii gives
$$
 x(t)=\tfrac12(1+t^{4/3}-(1-t)^{4/3}),\qquad
 h=\sqrt{t^{4/3}-x(t)^2},\qquad
 q\,dx=\frac{4[t(1-t)]^{1/3}}{9h}\,dt .
$$
The parametrization is strictly increasing in $x$. With $a,b$ the endpoints of $J$, integration by parts gives the total intersection intensity
$$
 \nu(\text{all marks})=\int_a^b(a+b-2x)h'(x)\,dx
 =2\int_a^b h(x)\,dx -(b-a)(h(a)+h(b)).
$$
By reflection the final subtraction is $h(a)$. A separate calculation with python-flint 0.9.0 follows. It uses bisection of the parameter at one endpoint and ball integration with branch checks. The other endpoint is supplied by symmetry.

```python
from flint import acb, arb, ctx
ctx.prec = 160
def geom(t,a=False):
    f = t.pow(acb("1/3"),analytic=a)
    g = (1-t).pow(acb("1/3"),analytic=a)
    x = (1+t*f-(1-t)*g)/2
    h = (t*f-x*x).sqrt(analytic=a)
    return x,h,(f+g)*2/3,4*f*g/(9*h)
lo,hi=arb(1)/8,arb(1)/2
assert geom(acb(lo))[0].real < 0.25 < geom(acb(hi))[0].real
for _ in range(116):
    m=(lo+hi)/2
    x=geom(acb(m))[0].real
    if x < 0.25: lo=m
    else:
        assert x > 0.25
        hi=m
t0=lo.union(hi)
L=2*acb.integral(lambda t,a:geom(t,a)[3],t0,0.5,abs_tol=1e-29,rel_tol=1e-29).real
def hd(t,a):
    x,y,d,q=geom(t,a)
    return y*d
M=4*acb.integral(hd,t0,0.5,abs_tol=1e-29,rel_tol=1e-29).real-geom(acb(t0))[1].real
for v in (t0,L,M,L*L/4,L*L/2):
    print(v)
```

The resulting verified balls imply
$$
 \begin{aligned}
 \lambda &=0.35760510949524361999893845574969\ \pm 10^{-32},\\
 \nu(\text{all marks})&=0.04010523372003788940618523477341\ \pm 10^{-32},\\
 \lambda^2/4&=0.03197035358427629466695404396374\ \pm 10^{-32},\\
 \lambda^2/2&=0.06394070716855258933390808792749\ \pm 10^{-32}.
 \end{aligned}
$$
The density agrees with the proposers' enclosure. The two constants are endpoints of the proved range for the coefficient. This calculation does not select a value in that range.

## 5. Further review of the arithmetic supplement

I reviewed the narrow-window supplement at SHA-256 `b1324f9a9d8570613d994826add44a595ecab6c108efd87c21345b04ec65e417`. The theorem applies for $0<w\le N^{-8000}$ and sufficiently large $N$. It fixes the second-order coefficient with the shrinking-width limit first. The uniform residue weight and the determinant bound were contributed during this review. I describe the checks of those refinements separately below.

**Irreducibility.** The double cover above the affine Fermat cubic is integral. At $R^2+S^2=-1$ put $u=R+S$, so $RS=(u^2+1)/2$ and $u^3+3u+2=0$. These equations exclude $u^2=-1,-2$ and give $RS(R-S)\ne0$. The two gradients are independent, and the factor $1-(R^2-S^2)^2$ is $4R^2S^2\ne0$. This supplies a simple zero and excludes a square. The inverse map from a common quartic root has no unhandled cases at zero or one. A physical point makes only one of the four factors vanish, with nonzero vertical derivative. This excludes a repeated irreducible factor of the resultant. The irrationality argument uses the equality case in the triangle inequality and the rational-point statement for the Fermat cubic recorded in [Jarvis and Meekin, proof of Lemma 2.1](https://www.afjarvis.org.uk/maths/jarvismeekin08-fermat-jnt3079.pdf#page=3).

**Generic fibers.** A regular pair of distinct physical abscissas has unequal slopes, so the difference map is dominant and generically finite. Its restriction above a nonempty open remains geometrically integral. At a place at infinity the order of a translated polynomial restricted to the normalization is at least the minimum order of its finitely many coefficients in the translation parameters. Equality only fails on a proper algebraic locus of translations, obtained by vanishing of the leading coefficient. This simultaneous generic choice at all places is essential. A transverse affine fiber then has simple zeros away from singularities and the quotient in the draft has no poles. The degree $d-1$ terms of the resulting polynomial identity give $v=bu$ by injectivity of the directional derivative on the leading form. The degree $d-2$ terms leave precisely $(b^2-b)D_u^2f_d/2$. Thus even a single extra rational displacement forces a failure of transitivity or an algebraic exception.

**Exceptional vectors at a fixed denominator.** The finite étale proper-subset space has no geometric degree-one component. Such a component would select a proper invariant subset of a connected geometric cover. Components are disjoint and a rational point can meet only one defined over the base field. The finite-model and reduction conditions agree with [Serre, proof of Proposition 3.5.2 and Theorem 3.6.2](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=46). The dyadic prime count uses **natural** density of split primes together with the prime number theorem, as justified for number fields by [Sutherland, Remark 28.12](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf#page=8). At most four primes at least $N^{1/4}$ can divide $N$. The triangle Fourier weight has mass $1/D_0$ at zero and total mass one. Its characteristic function vanishes at every nonzero residue frequency of any modulus at most $D_0$, including a product of two testing primes. Thus the tests have zero covariance even though they all use a single numerator pair. Each pair in the box has mass bounded below by a positive constant times $H^{-2}$. This proves the stated count by Chebyshev. The separate weight on all integers is a counting device. It leaves the common physical twist and the denominator unchanged.

**Homogeneous separation.** The perturbation $\delta I$ makes the determinant nonzero as a polynomial even in the presence of common points at infinity. For each fixed $N$ the physical pair is transverse, so the perturbed local intersection exists and gives a continuously varying root of the third equation in $T$. There is no requirement of a uniform perturbation radius in $N$. The lowest nonzero coefficient in $\delta$ gives a nonzero integer polynomial in $T$ evaluated at the desired limiting root. In a determinant product, its weight in powers of $N$ depends only on the number of rows assigned to the third form, since column and row $Z$-degrees have equal sums. This gives exponent $20\cdot400=8000$. A nonzero root of absolute value at most one is separated from zero by the reciprocal of the sum of absolute nonconstant coefficients after removal of powers of $T$. The added factor $1/N$ in (16) makes the separation strict for the full stated range. The nonrationality of $P$ gives a different conjugate. The difference of the two translated equations has degree below $d$ and is nonzero, giving the deterministic bound $d(d-1)$ by Bézout.

**Final sum.** The small horizontal displacements contribute $O(w^2/\sqrt N)$ by bounded slope. Each larger dyadic shell contributes at most $O(w^2 H^{1/2}\log(2H)/N)$. The sum is dominated by the last scale. Every ordered pair on a triple event has an exceptional displacement, so this controls the factorial moment restricted to the triple event. This justifies the void estimate and the higher-moment bound with the deterministic cap. The proof does not rule out near-incidences at fixed positive width.

### Reproducible polynomial checks

The following python-flint 0.9.0 calculation checks the capillary resultant and the assignment of rows at degree 20. For an independent small test of the determinant procedure, use the unit circle with $N=5$, $u=(-6,0)/5$, $v=(0,-3)/5$. Its two affine intersections with the first translate are $P=(3,\pm4)/5$. The expected $25f(P+v)$ are $-15,33$. The parameter in this test is $25T$ to keep integer entries. Only four rows use the third form, so five sample values suffice to test identically vanishing coefficients. The determinant is computed as the characteristic polynomial of the negative unperturbed matrix.

```python
from flint import fmpz_mat, fmpz_mpoly_ctx
x,y,T=fmpz_mpoly_ctx.get(["x","y","T"]).gens()
f=(T**4-(x*x+y*y)**3).resultant((1-T)**4-((1-x)**2+y*y)**3,"T")
assert f.total_degree()==20
assert (f-6**4*x**4*(x*x+y*y)**8).total_degree()<20
print(f.total_degree(), len(f), f.degrees())

def rows(d):
    L=3*d-2
    return {(p,q,L-p-q): 0 if p>=d else 1 if q>=d else 2
            for p in range(L+1) for q in range(L-p+1)}

for d in (2,20):
    counts=[list(rows(d).values()).count(i) for i in range(3)]
    assert d*counts[2]==d**3
    print(d, counts, d*counts[2])

def delta_poly(t25):
    # T=t25/25 for the circle, P=(3,4)/5, u=(-6,0)/5, v=(0,-3)/5.
    r=rows(2)
    data=[]
    for m,i in r.items():
        a,b=[(0,0),(-6,0),(0,-3)][i]
        c={(2,0,0):1,(0,2,0):1,(1,0,1):2*a,(0,1,1):2*b,
           (0,0,2):a*a+b*b-25-(t25 if i==2 else 0)}
        data.append([c.get(tuple(n[j]-m[j]+2*(j==i) for j in range(3)),0)
                     for n in r])
    return (-fmpz_mat(data)).charpoly()
polys=[delta_poly(t) for t in range(5)]
k=next(j for j in range(16) if any(p[j] for p in polys))
print(k,[p[k] for p in polys],delta_poly(-15)[k],delta_poly(33)[k])
assert delta_poly(-15)[k]==delta_poly(33)[k]==0
```

I obtained degree 20, 109 terms and bidegree $(20,18)$ for the capillary resultant, with row counts $780,590,400$. For the test conic the first nonzero determinant coefficient is that of $\delta^3$. It vanishes at both predicted values. These polynomial checks supplement the algebraic argument.

## 6. Stationary examples and the effect of intercept perturbations

Reviewed the auxiliary manuscript with SHA-256 `f06f9064c1f3a8af6734e711623537888061cb9848937de8c5d574d7a2bb680f`. I find both examples valid for abstract stationary processes with the specified intensities. Neither is proved to arise from the capillary sequence.

For the first construction, choose a uniform random shift **conditional on the lattice**, equivalently using independent uniform coordinates in a chosen basis. The affine shear in intercept coordinates preserves area and the horizontal parameter. It therefore preserves the lattice law with its shift and the subsequent independent retention. In the reduced-basis calculation the inequality $y^2+t^2\ge1$ implies $y^2\ge3/4$. Combinations with second coefficient of magnitude at least two then have squared length at least three times that of the first vector. Those with second coefficient of magnitude one are handled by $|t|\le1/2$. This confirms the shortest-vector domain up to null ties. Its volume is $\tfrac{\pi}{2}\int_{-1/2}^{1/2}(1-t^2)^{-1/2}\,dt=\pi^2/6$. Unfolding the stabilizer of one oriented primitive vector leaves a unit interval in the shear parameter. Positive multiples thus give the claimed unmarked density. Unfolding the first point by the shift and the difference by this density gives the product second factorial measure. Retention by $g(s)/c$ converts this measure to the required one.

For the upper tail, small area forces any three retained points in the window to be collinear. The extreme points of $k$ such points differ by at least $k-1$ primitive steps. This puts a primitive vector in a box of area $O(w/k^2)$, and the conditional Markov bound under the independent shift contributes $O(w/k)$. For the reverse bound the narrow vector box contains at most one eligible primitive vector by the determinant lower bound and positive orientation. Conditional on its existence, two points in the shift box would have a difference parallel to it and shorter in horizontal extent than one step, an impossibility. The two probabilities therefore equal their respective expected counts, of orders $w/n^2$ and $w/n$. The selected $n$ points fit since the horizontal excursion including the starting tolerance is at most $(2-3/(2n))a$, and the absolute vertical position is at most $(2-1/n)aw$. Their retained count has mean at least $2k$ and is bounded by $n$. Hence the probability of retaining at least $k$ is at least $k/n$, uniformly positive. Taking $k=3$ gives a positive probability of concurrence.

For the second construction one may use independent uniform perturbations of the intercepts on $[-\delta,\delta]$. The shear commutes with these shifts, the first and factorial second measures are unchanged by convolution, and the perturbed family remains locally finite by bounded displacement. For any triple of distinct slopes, after conditioning on the first two perturbed intercepts there is at most one value of the third producing concurrence. A countable union gives almost sure absence of all such triples. Let the original discrepancy at the chosen $w_*$ be $\Delta=e^{-\lambda w_*}-p(w_*)>0$. A change of void requires an original point in one of the two edge bands, each of vertical thickness $2\delta$. The probability of change is therefore at most $4\delta|J|$ by the first intensity. Any $0<\delta<\Delta/(4|J|)$ retains the strict discrepancy while (12) now gives the full quadratic coefficient. This does not require uniform small-width asymptotics in $\delta$.
