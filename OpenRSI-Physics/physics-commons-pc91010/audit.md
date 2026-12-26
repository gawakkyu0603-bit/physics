# PC-91010 independent checks

The first internal AI review refers to the initial, smaller window. Its proposed intermediate strengthening is superseded by the appendix. The next two reviews address the larger range. We retained the restriction to a fixed exponent and constant and clarified the square root, the derivative allocation and the change of base point. No external expert decision is implied.

# Independent review of the expanding-window Fermi-trap bound

**PC-91010 · Mathematical review · 27 December 2026**

I checked the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025), the [proposal note by Zhang and Cui](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.tex) and the manuscript *A uniform finite-shear threshold on expanding windows*. Equation numbers below refer to the manuscript as reviewed, with SHA-256 digest

    d63edbd2a7a8e232c9926218c5cdbf12934483ebf0c3cf9a5a296a9994ba4968

## Assessment and priorities

**The restricted theorem is supported by the proof.** I found no counterexample or missing estimate under the stated hypotheses \(R\to\infty\) and \(\beta R^4\to0\). The proof allows arbitrary profile dependence on \((\beta,z)\), including vanishing amplitudes, rapid oscillations and slopes approaching one in absolute value. The strict improvement set need not be monotone in \(z\).

1. **Essential scope.** Keep the support restriction in the theorem and any summary. Section 6 below gives a counterexample to uniform use of (2) at arbitrary radii. The sign required to settle unrestricted PC-91010 remains open.
2. **Minor correction.** In the Mehler formula take the analytic square root continued from \(t>0\) on \(\Re t>0\). Taking the principal square root of the ratio pointwise can give the wrong sign. At \(t=s+2\pi i\), \(s>0\), the oscillator heat operator is \(-e^{-sH_U}\) by the half-integer levels. The estimates at large imaginary times use only moduli. This clarification leaves the proof intact.
3. **Useful strengthening.** Section 5 gives a separate two-step argument allowing \(R=O(\beta^{-1/4})\) with any fixed prefactor. It uses a weaker error estimate before compactness. The original uniform little-oh claim in (2) is only needed in its original range.

Zhang and Cui already provide the scalar zero, infinitesimal result, fixed-profile result, optimal Gaussian and paired slope inequality in Sections 2–10 of their note. The contribution examined here is uniform control of finite shears in growing windows, including passage through a potentially singular limiting inverse. This comparison concerns the supplied texts. It makes no claim of literature-wide priority.

## 1. Uniform error in (2)

Write \(N^2=D\), \(J=\|F'\|_2\) and \(A=\|W\|_\infty\). Here \(W=V-U\), \(U=x^2/2\), \(F\) is the low-frequency projection in the manuscript, \(A\le R^2\), \(J\le N\) and \(R\ge1\) eventually. For complex heat time \(t=\beta\xi\) write \(P_\xi\) for a polynomial bound in \(1+|\xi|\) whose degree may change.

**Subtractions and trace bounds.** The map fixes the support endpoints. The identity \(\int [f(V)-f(U)]=0\) follows on that interval because \(c'\) is odd. Taylor's integral remainder applies there, in particular to a primitive of any diagonal error as a function of \(U\). This step controls the linear term by \(\|W\|_2^2\) even for arbitrarily small shears.

For the \(n\)-th Duhamel term, cyclicity combines the outer gaps. Integration over their splitting contributes the length of the combined gap. Averaging cyclically contributes \(1/n\), giving the coefficient \((-1)^{n+1}t^{n-1}/n!\) in \(E\) after conversion to a probability simplex. The diagonal average in (3) is exact by the semigroup identity. For a remainder of degree \(n\ge3\), use two interior factors with

\[
\|W e^{-utH_P}\|_{\rm HS}^2
=\int |W(x)|^2 K_{2u\Re t}^{P}(x,x)\,dx
\le C(u\beta)^{-1/2}\|W\|_2^2 .
\]

The remaining propagators are contractions and the two gap powers \(-1/4\) are integrable. Including \(1/(tp_t)\) gives \(C P_\xi\beta^{n-1}A^{n-2}N^2\). The local Taylor remainder obeys the same bound by positivity along the interpolation. For \(n=6\) this gives \(\beta^5 R^8 N^2\), exactly the claimed scale. For individual cyclic traces of degree two one can use both cyclic gaps.

On the full strip, \(|\sinh t|\ge \sinh(\Re t)\), \(\Re\tanh(t/2)>0\) and \(|\tanh(t/2)|\le\coth(\Re t/2)\). These estimates control the derivative of the linear diagonal term by a polynomial in \(\beta^{-1},1+|\xi|\). Mellin tails thus keep the factor \(N^2\). For \(z<1\) move the full contour to \(\Re\xi=3/2\) before truncation, retaining the residue at one. Both contributions have a factor \(O(z)\). For \(1\le z\le4\), \(z^{1/2}\le z\). The exponential contour decay absorbs every polynomial, so there is no power of \(\log(1/\beta)\) in the final error bound.

**Diagonal and bridge coefficients.** On the central part of the contour, \(|t|R^2=o(1)\). The diagonal difference has Taylor coefficients

\[
L_t=-t^2/12+t^3U/6+t^4(1/160-U^2/8)+\cdots .
\]

After degree three, the remainder and its \(U\)-derivative are bounded by \(C P_\xi\beta^4(1+U^2)\) and \(C P_\xi\beta^4(1+U)\), respectively, by expanding the scalar exponential and prefactor. Thus \(\int UW=-\|W\|_2^2/2\) gives \(-t^3\|W\|_2^2/12\) at degree one. Degree two returns \(t^3\|W\|_2^2/24\). The sum has the required negative sign.

The absolute free cyclic measure at a fixed site is a real bridge at time \(\beta|\xi|^2/\Re\xi\) times \((|\xi|/\Re\xi)^{(n-1)/2}\). A maximum \(d\) of finitely many displacements therefore has moments \(O(P_\xi\beta^{j/2})\) of order \(j\), uniformly in all gaps. In the Mehler ratio the higher odd powers obey \(|\Re b^{2j+1}|\le(2j+1)|b|^{2j}\Re b\) for \(\Re b\ge0\), by comparison with \(i\Im b\). This justifies the real-part sign even as the angle approaches \(\pi/2\).

For a difference \(\delta W=W(x+h_i)-W(x+h_j)\), put \(l=h_i-h_j\). Plancherel and the integral Taylor formula give

\[
\|\delta W\|_2\le C(\beta N+dJ),\qquad
\|\delta W-lF'\|_2\le C(\beta+d^2)N .
\tag{A}
\]

Consequently the integrated absolute error in the replacement of a square is \(O(P_\xi(\beta^2N^2+\beta^{3/2}NJ))\). The free two-site term retains its full multiplier. The remaining two-site coefficient is \(-t^3/24\) times \(\int B|F'|^2\). The cubic identity has nine choices of site and pair, a coefficient \(-t^2/36\), and average pair variance \(t/6\) because \(\int_0^1 2u(1-u)^2\,du=1/6\). This yields \(-t^3/24\) times \(\int W|F'|^2\).

Here are bounds after division by \(\beta^3N^2\) in \(E\), suppressing \(C P_\xi\). They use \(J\le N\).

| Source | Bound |
|---|---|
| Diagonal terms after (4) | \(\beta(1+R^2)\) |
| Remainder of the two-site ratio | \(\sqrt\beta R+\beta(1+R^4)\) |
| Two-site weighted square replacement | \(\sqrt\beta R^2\) |
| Three-site ratio and square replacement | \(\beta R^4+\sqrt\beta R^2\) |
| Degrees four and five off the diagonal | \(\beta R^4+\beta^2 R^6\) |
| Degree-six remainder | \(\beta^2R^8\) |

For instance, the second row follows by multiplying (5) by \(C\beta^{-2}(\beta+d)^2\) and taking the absolute bridge moments. Higher cyclic polynomials have zero value and gradient on the diagonal. Their Hessians on the range of \(W\) are \(O(A^{n-2})\). The last three rows require no derivative bounds on \(W\).

Mellin inversion of \(\log(1+w)\) cancels the factor \(t=\beta\xi\) in the definition of \(E\). In the free term use \(1-e^{-\xi l}=\int_0^l \xi e^{-\xi s}\,ds\) for \(l=\beta k^2u(1-u)/2\). The factor in (2) is \(12/(z\beta^2)\), and the remaining terms have coefficient \(-\dot S(z)/z\). The table gives the following uniform bound for the error in (2), with the negligible contour tails included,

\[
C\big[\sqrt\beta R^2+\beta R^4+(\beta R^4)^2\big]D .
\tag{B}
\]

## 2. Compactness and passage to (11)

The convex series in Zhang and Cui, Section 2, has its index shifted by one in the manuscript. The 64-term enclosure suffices. Strict convexity and opposite signs at \(3,4\) place the first root there with negative derivative. Below \(z_*-\epsilon\), positivity of \(S(w)/w\) on the compact interval including zero gives \(M\gtrsim_\epsilon m/\beta\). The support bound on \(\widehat W\) excludes at least half the mass from \(|k|\le c/R\) for fixed small \(c\). Hence

\[
D\le (C R^2+\beta^{-1})\int m|\widehat W|^2,\qquad
\int(B+W)|F'|^2\le C R^2\int m|\widehat W|^2 .
\]

Since \(\beta R^2\to0\), these inequalities and (B) exclude improvements in that region.

Near the root, \(b=\beta^{-1}\log(z/z_*)\le a\) can initially be unbounded below. The simple zero gives a positive lower bound proportional to \(s+\beta\max(-b,0)\), up to \(O(\beta)\), for \(0\le s\le1\) in \(S(ze^{-s})/z\). Integrating on the clipped interval gives (8). With \(w=W/N\), \(f=F/N\), the positive \(\|w\|_2^2\) term and the \(m^2\) term together control one. The other positive terms in (9) follow. Thus \(b\) stays bounded and \(\int m|\widehat w|^2\) stays above a positive constant. Its part above the cutoff is at most \(\beta\). This proves that \(\|f'\|_2\) cannot vanish.

The lower potential bound about \(h=c(0)\) and the cap imply a derivative tail of squared norm \(O(L^{-2}+R^{-2})\) outside \(|x-h|\le L\). Translating by \(h\), the \(H^2\) bound gives local \(C^1\) compactness, then global \(L^2\) compactness of the derivatives. Identity (10) gives the explicit estimate

\[
|h|^5/15=2\int_0^{|h|}X^2(|h|-X)^2\,dX\le\|W\|_2^2\le N^2 .
\]

If \(N\to\infty\), \(U(x+h)/N\to0\) locally uniformly. Also \(|h|\le R\), so the cap is inactive on every fixed translated compact set eventually. For the translated limit \(g\), almost-everywhere convergence and Fatou give \(g\ge0\) and \(\int g|g'|^2=0\) by dividing the weighted bound by \(N\). The derivative vanishes on the zero set by differentiability at a minimum, and on the positive set by continuity. This contradicts its nonzero norm. Both \(N\) and \(h\) are therefore bounded.

In the original coordinates the derivative converges strongly and the profiles converge weakly in \(L^2\). The multiplier limit is obtained from \(12\int_0^1(l_0^2/2-b_0l_0)\,du=k^4/20-b_0 k^2\) with \(l_0=k^2u(1-u)/2\). The added \(Cm\) in (8) has convergent integral since its high-frequency part is \(O(\beta)\). Weak lower semicontinuity on bounded frequency sets and Fatou for the nonnegative physical weight prove (11). No strong global convergence of \(w\) is required.

## 3. Sharp inequality and the central boundary in (14)

When \(\lambda=\lim N=0\), put \(v=k\widehat f_0\) and \(H=k/\sqrt{10}-2/k\). Then \(v',kv,v/k\) lie in \(L^2\). Both \((H|v|^2)'\) and \(H|v|^2/k\) are integrable on the open half-lines. This forces the endpoint terms to vanish. The coefficient \(k^2(H^2-H')/2\) is \(1+k^4/20-\sqrt{10}\,k^2/4\), as required.

When \(\lambda>0\), locally uniform compactness of the even Lipschitz shifts and almost-everywhere convergence of the potentials give (12) by testing the interiors and exteriors of the limiting sublevel intervals. One can first use positive rational radii and then continuity. A plateau of the limiting coordinate map would force \(X^2\) to be constant on a nontrivial interval. The map is therefore strictly increasing. Difference quotients in (12) and the Lipschitz constant two give \(|V_0'|\ge |X|/2\) off the center. The local inverse theorem and the one-dimensional chain rule then justify \(q>0\) and \(q\in H^1\) on compact annuli. Reflection gives \(q<2\) there.

For (13), the derivative terms after pairing are exactly \((Xc_0^4/4)'\), \((Xc_0^2)'\) and \((X^3c_0^2/2)'\). The weighted integrability \(\int X^2c_0^2<\infty\) gives a sequence with \(T^3c_0(T)^2\to0\) by integrating against \(dT/T\). The same sequence handles all three terms. At zero boundedness of \(c_0\) suffices.

For (14), set \(A_j=\operatorname{av}(q^{-j})\). The exact paired density of \((V_0''^2-1)\,dx\) in \(X\) is

\[
A_3-1+\tfrac23 X A_3'+X^2u'^2 A_5
=\tfrac13(A_3-1)+X^2u'^2 A_5+\tfrac23[X(A_3-1)]'.
\]

Both halves together give \(4/3\) at the boundaries. Replacing \(V_0''^2-1\) by \(W_0''^2\) adds \(-2W_0''\). Its integrated boundary contributions tend to zero because \(W_0'\in H^1(\mathbb R)\) is continuous and vanishes at infinity. The outer \(A_3-1\) term has the favorable sign.

At an inner endpoint \(x=X+c_0(X)\) let \(p=|V_0'(x)|>0\) and \(K^2=\int_I|V_0''|^2\) on the segment \(I\) to the minimum. The derivative at that minimum is zero, so \(|I|\ge p^2/K^2\). On the subsegment of length \(p^2/(4K^2)\) from \(x\) inward, Cauchy–Schwarz keeps the derivative within \(p/2\) of its endpoint value. The potential is nonnegative and monotone on this branch. Hence

\[
\frac{X^2}{2}=V_0(x)\ge \frac{p^3}{8K^2},\qquad
|X|q^{-3}=\frac{p^3}{X^2}\le 4K^2\longrightarrow0 .
\]

The last limit uses local square integrability and shrinking segments. It allows \(q\to0\) and does not require a trace of \(q\) at zero.

With \(s=u^2\), the paired surpluses are \(s^2(9-5s)/(1-s)^3\) for \(A_3-1-6Y^2\) and \(4s(3+s)/(1-s)^5\) for \(A_5-(1-s)^{-3}\). Dropping the outer boundary and exhausting the annuli gives the claimed lower bound. Finally with \(P=\sqrt{10}X^2-1\),

\[
\frac{P^2-(XP)'}{20}=\frac{X^4}{2}-\frac{\sqrt{10}}4 X^2+\frac1{10}.
\]

The endpoint terms \(XPY^2\) vanish because their derivatives and their quotients by \(X\) are integrable, using \(Y,X^2Y,XY'\in L^2\). Both cases contradict \(b_0<\sqrt{5/8}\).

## 4. Upper witness and quantifiers

Fix \(a>\sqrt{5/8}\). For \(c=\varepsilon G\), \(G=e^{-\sqrt{5/2}X^2}\), the paired formulas of Zhang and Cui, Section 10, give \(Y/\varepsilon\to G'\) and \(Y'/\varepsilon\to G''\) in the required polynomially weighted norms. The paired surpluses just computed contribute \(O(\varepsilon^4)\) to the numerator. Since \(XG''+(\sqrt{10}X^2-1)G'=0\), the quotient tends to \(\sqrt{5/8}\). Choose a fixed small nonzero \(\varepsilon\) first. Then multiply by an even smooth cutoff \(\chi(X/L)\) equal to one near zero and zero for \(|X|>2L\). The convergence is Schwartz as \(L\to\infty\) and the strict slope margin persists. Choose a fixed \(L\) giving quotient below \(a\).

This one compact profile fits every sufficiently late window. Its Fourier tail decays faster than every power and \(|M|\le C_a(k^2+k^4)\) follows by integrating \(|S(ze^{-s})|/z\le C_a(\beta+s)\). For compact profiles the quotient in (11) agrees with the fixed-profile quotient by (13), \(\int W''=0\), and the paired formulas. Hence (2) gives strictly negative \(\Delta\) at \(z_*e^{a\beta}\). The lower exclusion for every fixed \(a<\sqrt{5/8}\) and this single upper witness for every fixed \(a>\sqrt{5/8}\) squeeze the infimum. No uniformity as \(a\) approaches the threshold is assumed.

## 5. Additional result from this review: the bounded critical scale

The same restricted threshold holds if \(R\to\infty\) and \(K=\sup_{\beta\ {\rm small}}\beta R^4<\infty\). Here is a proof of the extra step. Write \(\mathcal E\) for the error in (2) after its displayed normalization.

**First estimate.** Iterate Duhamel and the local subtraction through degree six. The degree-seven remainder is bounded after normalization by \(C\beta^3R^{10}N^2=o(N^2)\). The diagonal estimates are unchanged. By (A), the absolute bridge integral of a squared difference is bounded by \(C P_\xi(\beta^2N^2+\beta J^2)\). The two weighted replacements therefore cost at most

\[
C R^2(\beta N^2+\sqrt\beta NJ).
\]

The two-site ratio error costs at most \(C(\sqrt\beta R+\beta(1+R^4))(\beta N^2+J^2)\). The three-site ratio error costs at most \(C\beta A(1+R^2)(\beta N^2+J^2)\). The off-diagonal terms of degrees \(n=4,5,6\) cost \(C\beta^{n-3}A^{n-2}(\beta N^2+J^2)\). All estimates include contour integration as in Section 1. Consequently

\[
|\mathcal E|\le o(N^2)+C_K(J^2+NJ)
\le \epsilon N^2+C_{K,\epsilon}J^2
\tag{C}
\]

eventually for every fixed \(\epsilon>0\). Since \(J^2\le\int m|\widehat W|^2\), the second term is dominated away from the root by \(c_\delta\beta^{-1}\int m|\widehat W|^2\). Choose \(\epsilon\) small for each fixed separation \(\delta>0\) using the first inequality in Section 2. Near the root choose it smaller than half the joint coercivity constant for the squared norm and \(m^2\). The \(J^2\) term only changes the constant on the right of (9). This proves (9) and boundedness of \(N\) along any putative improving sequence.

**Second estimate.** On this sequence, \(\int X^2c^2\) is bounded. For \(r\ge0\) integrate from \(r\) to \(r+|c(r)|/2\), where \(|c|\ge |c(r)|/2\). This gives \(r^2|c(r)|^3\le C\), and the bound on \(h\) controls \(c\) on \([0,1]\). Hence \(A\le C(1+R^{1/3})\) by \(W(X+c)=-Xc-c^2/2\). Also

\[
\int B|F'|^2\le C N^2+\|W\|_2\|F'\|_2\|F'\|_\infty\le C' N^2
\]

by (9), Sobolev embedding and bounded \(N\). The improved \(A\) makes every degree-three and higher error \(o(N^2)\), including the cubic replacement with \(A\) in place of \(R^2\).

For the two-site term take the base point \(x\) and write \(\delta W=lF'(x)+e\). By (A) the absolute bridge average of \(\int B e^2\) is \(O(P_\xi\beta^2 R^2N^2)\). That of \(\int B l^2|F'|^2\) is \(O(P_\xi\beta N^2)\). Cauchy–Schwarz and the normalized coefficient \(O(P_\xi/\beta)\) make the replacement cost \(O((\sqrt\beta R+\beta R^2)N^2)\).

In (5) one may replace \(R^4\) inside the quadratic error by \(C B(x)^2\), retaining the \(d^4\) term. Indeed, before bounding the exponent its square costs \(O(P_\xi\beta^2(x^4+d^4))\). If \(|x|>2R\) and the difference is nonzero, \(d\ge |x|/2\). Otherwise \(x^4=4B(x)^2\). Using \(B^2\le 2R^2 B\), the preceding two weighted estimates bound this part of the normalized ratio error by \(C(\beta R^2+\beta^2 R^4)N^2\). All other parts vanish directly. Thus \(\mathcal E=o(N^2)\) along the improving sequence, precisely what is needed to pass to (11). The fixed upper witness already lies in a smaller window. This proves the additional result.

## 6. An obstruction to unrestricted use of (2)

Choose a fixed nonzero smooth even bump \(\phi\) supported in \([-1,1]\) with \(\|\phi'\|_\infty<1/2\), put \(\rho=\beta^{-1}\), and take

\[
c(X)=\phi(X-\rho)+\phi(X+\rho),\qquad R=\rho+2,\qquad z=z_* .
\]

These are admissible compact profiles. Their center is zero. The two displaced intervals have fixed endpoints, and \(W\) vanishes elsewhere. The formulas for \(W\), \(W'\), \(V''\) and the fixed slope margin give \(\|W\|_{H^2}=O(\rho)\), \(\|W'\|_2\asymp \rho\) by (13), and \(D=O(\rho^2)\). Also \(\|F'-W'\|_2\le\sqrt\beta\|W''\|_2=o(\rho)\). On the two intervals \(V\ge(\rho-1)^2/2\), so

\[
\int(B+W)|F'|^2\gtrsim \rho^4 .
\]

At the first zero the multiplier is nonnegative and \(-\dot S(z_*)/z_*>0\). Thus the proposed main terms in (2) are at least a positive constant times \(\rho^4\).

In contrast, \(P_\theta=U+\theta W\ge x^2/8\) for \(0\le\theta\le1\). Differentiate the trace along this bounded perturbation as in Zhang and Cui, Section 8. The scalar occupation is at most \(z e^{-\beta E}\), so

\[
|\Delta|\le z\int_0^1\operatorname{Tr}(|W|e^{-\beta H_{P_\theta}})\,d\theta
\le C z\beta^{-1/2}\rho\,e^{-\gamma\beta\rho^2}
\]

for a constant \(\gamma>0\), by the real heat kernel comparison with the oscillator of frequency \(1/2\) and its diagonal Mehler formula. The exact normalized left side tends to zero. An \(o(D)\) error cannot reconcile these estimates. The calculation rules out this uniform expansion at arbitrary radii. It gives no sign for the exponentially small exact difference.

## Reproducibility

I reran the manuscript's Python checker for the coarse scalar enclosure, bridge coefficients and paired identities. I also used SymPy 1.13.1 to expand \(L_t\) through degree four, integrate the limiting multiplier, differentiate \(W=-Xc-c^2/2\) with \(d/dx=q^{-1}d/dX\), pair the two branches, and simplify the four residuals for (10), (13) and (14). Each residual reduced to zero. The two completed squares gave the coefficients displayed above. These are algebraic checks. The estimates, compactness and scope limitation are analytic arguments. I did not run a formal proof assistant or infer the sign from a numerical trace cutoff.

---

# Review of the expanding-window addendum to PC-91010

**Recommendation.** Retain the extension for fixed $0<\epsilon<1/2$ and $R\to\infty$ with $R\le C\beta^{-1/2+\epsilon}$ for fixed $C$. I found no gap in (15)–(18) or in their use in Sections 3–5 of the accompanying proof.

**Finite expansion.** The two Hilbert–Schmidt factors cancel the power of $\beta$ from $p_t^{-1}$. For $j\ge2$ the kernel remainder contributes $\beta^{L-j+1}R^{2(L-j+1)}$ after bridge moments, multiplied by $\beta^{j-1}R^{2j-4}D$ up to contour polynomials. One detail worth making explicit for $j=1$ is the case where no coupling derivative hits the factor supplied by differentiation in $U$. The bound is then $O(P_\xi\beta^{L+1}R^{2L})$, absorbed by $\beta R^2\le1$. If $l\ge1$ derivatives hit that factor, the time power is at least $2l-1+L-l\ge L$ and at most $L-1$ powers of $U$ remain. Equation (1) restores the quadratic factor in $W$. Cyclic averaging gives the fraction $j/n$ of marked starting positions, including for periodic words. The remainder divided by $\beta^3D$ is bounded by $O(P_\xi\beta^{2\epsilon(L-1)-2})$.

**Weighted and cubic terms.** The cap discrepancy costs $O(d^2)$ on the support of the difference. Cauchy–Schwarz against $B+W$ gives the mixed error in (16), whose bridge average costs $O(P_\xi\beta\rho\sqrt{JD})$. The other errors cost $O(P_\xi\beta(\beta+\rho^2)D)$. In $T_3$ the linear term, the weighted square and the translated mixed term contribute respectively $-t\|W\|_2^2/2$, $-tJ/4$ and $+t\|W\|_2^2/4$ at leading order. This confirms the sign and normalization of (17).

**Higher orders.** With two centered $W$ factors one can reserve a further factor bounded by $K_n(\sum_l V_l+L_1)$ for a constant $K_n$. With two centered $U$ factors the saving is $L_1^2/H=d^2$. In the remaining mixed term, taking site $i$ as the origin of the displacements leaves $W_i^{p+1}$ independent of them. Reflection then cancels the term linear in $\mu$ before absolute values are taken. The remaining power is $2m+2p-2=2n-6$ as required.

**Contour integration.** For $n\ge4$ the relative cost from (18) is $O(P_\xi(\beta R^2)^{n-3})$. The original large-time bounds grow at most polynomially in $\beta^{-1}$ after factoring out $D$, since $L$ is fixed. The exponential contour weight suppresses these tails even after normalization, using the shifted contour and the residue at one for $z<1$.

**Use in the theorem.** Below the zero by a fixed margin, $D+J\le C'(\beta^{-1}+R^2)\int m|\widehat W|^2$. Near the zero the positive coefficients of the squared norm, $m^2$ and $J$ absorb $o(D+J)$, giving (9) and $J=O(D)$. For a fixed smooth compact witness, rapid Fourier decay gives $R\|F'-W'\|_2\to0$. These checks preserve both bounds. The review is analytic and limited to the addendum. It gives no uniform estimate as $\epsilon\downarrow0$ or at the thermal radius.

---

# Independent error audit of the Fermi trap addendum

**Verdict.** I found no blocking error in (15)–(18) or in the use of the modified (2) in Sections 3–5 of the companion proof. The conclusion is for each fixed $0<\epsilon<1/2$ and $R\to\infty$ with $R=O(\beta^{-1/2+\epsilon})$. The estimates allow the shear to change with $\beta$. They give no uniform control as $\epsilon\downarrow0$.

Reviewed [extension.md](fermitrap/extension.md) against [solution.md](fermitrap/solution.md). This is an analytical audit of the change to the window condition. I did not independently verify the external references or formally check the proof.

## The most delicate cancellation

In the last case of (18), apply the power expansion to **all** indices before changing the base. For $p\ge1$ the difference between $w^p\delta W_i$ and $\delta(W^{p+1})_i/(p+1)$ is bounded by $C H^{p-1}\sum_{j<l}(\Delta_{jl} W)^2$. This follows by subtracting the site average of Taylor's formula at $w$. The bound is valid for either sign of $W$. With $A^m\delta U_i$ restored the exponent of $H$ is $m+p-1=n-3$. The average term drops exactly since $\sum_i\delta U_i=0$.

Now fix $x=x_i$, so the remaining $W(x)^{p+1}$ is independent of all displacements. Write $s=x\mu+\nu$. The exact identity
$$
A^m\delta U_i+x\mu U^m
=-\nu U^m-s^2\sum_{k=0}^{m-1}A^{m-1-k}U^k
$$
also covers $m=0$ with an empty sum. The right side is $O(d^2 H^m)$ on $|x|\le R$. At each fixed simplex point the free density depends on squared differences alone. Reversing every displacement about site $i$ kills $x\mu U^m$ even at complex time. There is no other support restriction on the remaining sites. In particular no parity or derivative bound on $W$ has entered. Taking absolute values before this reflection would lose the cancellation. The integrated bound is $C P_\xi\beta R^{2m+2p-2}D$ as claimed. The displayed identity is an optional clarification for lines 123–125.

## Cross-checks on the remaining estimates

- **Higher degrees.** The degree-two centered part of $C_n$ is exactly $-(n/2)\bar P^{n-2}\sum_i(\delta P_i)^2$, by expanding both terms and using $\sum_i\delta P_i=0$. This exhausts $a=b=1$. For $b\ge2$, after reserving two differences of $W$, a remaining factor is bounded by $C(\sum V_l+L_1)$ using nonnegativity and $\delta W=\delta V-\delta U$. Keeping the remaining mean as $\bar V$ is essential. For $b\le1,\ a\ge2$, two separate factors of $W$ are available once the linear part has been removed. Then $H^{n-4}L_1^2=H^{n-3}d^2$. For the linear part the constant moment vanishes against $W$, and (1) differentiates each nonconstant $U^{n-1-l}$ once, giving at most $C P_\xi\beta R^{2n-6}D$.
- **Cubic sign and weight.** The marked-site covariance calculation gives $3(t/6+2t/12)\int UW=-t\|W\|_2^2/2$. Translation in the mixed term yields the second difference $2U(x)-U(x+h)-U(x-h)=-h^2$. Hence the three pairs restore $+t\|W\|_2^2/4$. The nine weighted contributions give $-tJ/4$, leading to (17). In (16) the cap error is applied only to the actual difference of $W$. The derivative of the projected function can have tails, but its weight is already capped. The cross error costs $O(P_\xi\beta\rho\sqrt{JD})$, which requires no advance bound on $J/D$.
- **Truncation.** For $j\ge2$ the product remainder uses $R^{2j-4}$ from the marked sites and $R^{2(L-j+1)}$ from the coupling expansion. The product is $R^{2L-2}$. For $j=1$ the scalar derivative of the diagonal remainder permits (1), retaining the second power of the perturbation even for arbitrarily small amplitudes. Among the $\binom nj$ words, $\binom{n-1}{j-1}$ start with a mark. Cyclic averaging gives the stated $1/n!$ after simplex normalization. The remainder divided by $\beta^3D$ is bounded up to a contour polynomial by $O(\beta^{2\epsilon(L-1)-2})$. Each retained order $n\ge4$ costs $O((\beta R^2)^{n-3})$ relative to $\beta^3(D+J)$.
- **Use of the error.** Away from the zero on the lower side, $D+J\le C(R^2+\beta^{-1})\int m|\widehat W|^2$. Near the zero the positive coefficients of the mass, $m^2$ and $J$ absorb $o(D+J)$ before normalizing. Equation (9) then implies $J=O(D)$ on an improving sequence. Fixed compact upper witnesses have bounded $J$ because the Fourier tail decays faster than any power and the cap grows at most polynomially.

As a finite arithmetic cross-check, I tested the cubic polarization after subtracting its linear part on all $5^6$ choices of the six site values in $\{-2,-1,0,1,2\}$. I also extracted the centered quadratic coefficient by exact rational interpolation for $4\le n\le20$, with mean 3 and deviations $2i-n-1$ for $1\le i\le n$. All cases agreed. The general estimates above use the polynomial identities directly.
