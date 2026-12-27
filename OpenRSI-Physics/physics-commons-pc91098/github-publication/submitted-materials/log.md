# PC-91098 technical milestones

2026-12-27 UTC. The entries distinguish prior results, the new argument and the separate numerical example.

**07:47.** Reviewed [Issue 9639](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639) and the [pinned proposal](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex). Searching the official issue tracker for 91098 returned just the proposal. The identification with the uniform attenuation exponent, the existing bounds and the radial calculation are prior results.

**07:48–07:50.** Candidate exact relaxation and two local estimates. For $t\in\mathbb C$ let $w=1+t^2$, $k=(\sqrt w,t\sqrt w)$ and $H=|\Im k|$. The proposal's symmetrization gives the upper relaxation by subharmonic functions $v\le H$, $v(\pm i)=0$ and $v|_{\mathbb R}\le-\xi$. For the converse, consider an unnormalized positive reference density $I_0(\epsilon\sqrt{R^2-|X|^2})$ on the disk. Its transform restricted to the curve is $2\pi R J_1(R\sqrt{w^2-\epsilon^2})/\sqrt{w^2-\epsilon^2}$. Its unnormalized growth is bounded by a polynomial times $\exp(R|\Im\sqrt{w^2-\epsilon^2}|)$. On every compact set avoiding $t=\pm i$ there is $\delta>0$ for which this growth exponent divided by $R$ is at most $(1-\delta)H$ at sufficiently small $\epsilon$. Indeed
$$
 H^2-(\Im w)^2=\frac{2|w|(\Im t)^2}{1+|t|^2+|w|},\qquad
 |\Im\sqrt{w^2-\epsilon^2}|\le(1+O(\epsilon^2/|w|^2))|\Im w|.
$$
The first identity follows from $k\cdot k=w^2$, and the second from the binomial expansion and $|\sin(n\theta)|\le n|\sin\theta|$.

For a fixed band of real $t$, replace $v$ by $\max(v,U(w))$ where $U(z)=|\Im z|-(P_{|\Im z|}*b)(\Re z)$, $P_y$ the Poisson kernel and $b=C\chi(\cdot/M)$ nonnegative and constant $C\ge\xi$ on the image band. For smooth cutoffs and large fixed $M$, the normal jump is positive because the Poisson derivative at the boundary is $O(C/M)$. Thus $U$ is subharmonic. For $|t|\asymp T\gg\sqrt M$ the Poisson term is at most $O(CM/T^4)|\Im w|$, whereas $H-|\Im w|\ge c T^{-2}|\Im w|$. Adding a small positive fraction of $H$ by convex combination, then scaling by a number slightly below one, gives a subharmonic weight strictly below $H$ off the real line, dominating the reference growth on this annulus for small $\epsilon$.

**07:50–07:52.** Established the small-circle estimate by adding $c e^{s/2}$ in logarithmic radius $s$, taking the positive part and using the first Dirichlet eigenvalue on angular length $2\pi$. The normalized $L^2$ mean obeys $m''+m'\ge c_1$ on any interval where all circles fail, contradicting boundedness on long intervals. Radial regularization on a fixed annulus handles general subharmonic input.

**07:55–07:57.** Verified the precise weighted estimate in [Hörmander, Theorem 4.4.2](https://www.math.ens.psl.eu/~benoist/refs/Hormander.pdf#page=103). A continuous upper obstacle follows from half-disk harmonic measure. Taking successive minima with circle averages at recurrent rational radii yields a decreasing continuous sequence with subharmonic limit. This gives upper certificates by detecting strict negativity at $i$. Positive rational atomic loads convolved with small boxes give lower certificates.

Checked the physical references [Tuck and Lazauskas](https://journal.austms.org.au/ojs/index.php/ANZIAMJ/article/download/467/309) on pressure optimization on rectangles and [Benzaquen, Darmon and Raphaël](https://arxiv.org/abs/1404.1699) on elliptical loads. Neither reference provides the disk limit in the question. This check is limited to the sources examined.

**07:57–07:59.** Completed the recovery argument. Use a second global subharmonic majorant as an outer collar after local smoothing. Solve first on the parameter plane with the right side divided by $1+t^2$. The data descend by evenness. Solve again with the defining polynomial of the dispersion curve on $\mathbb C^2$. The small additive loss $\eta$ in the global type bound can be fixed after the fractional radius saving and tilt are chosen. The resulting interior correction is absorbed by the positive projected spherical density. A second projected sphere, with large tilt on a small fraction of the radius, treats the infinite tail. Wrote the seven sections of the main proof.

**08:00–08:03.** Evaluated modified strip maps and found the smaller rate $17/20$ gives an upper bound near 3.25247. Explored lower tests $2XY-a+\sum b_jY/((X+j)^2+Y^2)$ in absolute real and imaginary coordinates. A trial near $a=3.03$ led to the larger basis of imaginary parts of powers of $(z-2)/(z+2)$ on the quadrant.

**08:03–08:06.** Searched for trial coefficients by floating point linear programs with successive sampled constraints. The sampled inequalities alone were insufficient. Adopted a degree-32 vector with rational rounding and a small shrink. Derived exact Bernstein control tests on the two axes and an interval proof on the quadrant with a separate bound at the critical node and at infinity.

**08:07.** Ran `python -B check.py` with python-flint 0.9.0, 128 bits. The axis polynomials used 1 and 11 leaves. The quadrant test used 50,140 squares, depth 23. The lower test gave $a=3.248050469909323941499$ to the indicated rounding. The strip test including its tail gave an upper bound below $3.252472$. Recorded the proof of these finite certificates in the numerical supplement. The central arbitrary-accuracy procedure has a termination proof without any practical running-time claim.

**08:08–08:10.** Independently reviewed the refined upper certificate in upper.md and upper.py. Its polynomial strip map gave an upper bound below 3.249981. A separate 224-bit calculation with a second exponential substitution and a factored modulus reproduced the integral. See the third section of audit.md for the review and the independent computation. The combined numerical range is $3.24805<\Xi<3.249981$.

**Additional check.** The refined upper bound uses the 30-term strip map in upper.md. Run python -B upper.py with python-flint 0.9.0 at the supplied 144-bit precision. The bound 3.249981 excludes 13/4. See audit.md for independent reviews of the main proof and both supplements.
