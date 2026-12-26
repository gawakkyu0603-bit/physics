# Independent checks of PC-90961

These are internal adversarial checks by separate AI agents, not external peer review. The first two reports concern the original main text, before the nonzero-flux argument. The third reviews the quadrupole case with the strong determinant argument. The fourth checks the higher degrees and the weaker hypothesis. The last reads the integrated proof.

## Revision record

We specified the hypotheses in Theorem 3, separated the prior zero-flux result, added the centered end calculations and replaced the compact-level argument by a Wronskian proof at fixed angular label. Angular differentiation in the field-line flow is at fixed inverse radius. The exclusion of all nonaxial shapes uses the harmonic residual, with the freedom in a function of one coordinate explicitly removed. The final scope statement and literature comparisons reflect the extended result.

# Review of the three continuation results for PC-90961

**Verdict.** I found no gap in Theorems 1–3 under the stated continuation and growth assumptions. They rule out the proposed example in those classes. The [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551) allows an arbitrary ball. In particular, the argument leaves open a purely decaying exterior field with nonzero flux and no accessible finite pole. This is an AI-assisted mathematical review. It gives no certification of priority, formal verification or acceptance.

## Hypotheses and conclusion

The local equations give $[u,B]=0$ and $u\Phi=C$, hence $uh=uJ=uL=0$. If $D\ne0$ then $u$ is proportional to $X$ and $C$ cannot vanish. The division by $D$ is confined to this open set. For $D\equiv0$ both equations (2) hold directly, including the branch $C=0$. Analyticity propagates the polynomial identities for $B$ without extending the generator or choosing a potential on the entire domain.

The punctured ball and the exterior each admit a single-valued potential. A bound on its gradient gives a power bound by integration along rays, with uniform initial data on a sphere. The [harmonic Laurent expansion, Theorem 10.1](https://www.axler.net/HFT.pdf) then has only finitely many growing terms at the specified end. For a Killing field, $[K,\nabla\Phi]=\nabla(K\Phi)$. The constructed rotations have $K\Phi=0$ and the translations allow a constant $K\Phi$. Either one violates the question's exclusion of nonzero rigid motions, even when the domain itself lacks that symmetry.

## Uniform limit

The Wronskian in (4) concerns homogeneous coefficients, so it holds along the full real line at each fixed nonzero transverse position. Analyticity gives a constant dependence **on that line**. No uniform choice of the coefficients across lines is needed. The numerator of $g$ is a nonzero harmonic polynomial. Division by $Q$ leaves a nonzero real linear or constant remainder in $z$. At generic transverse positions the remainder cannot vanish at either nonreal root. Evaluation of the cleared identity at both roots therefore forces the dependence vector to be azimuthal.

In (5), $g_z$ and $g_\rho$ have distinct leading powers $z^{d-1}$ and $z^{d-2}$ at fixed $\rho>0$, with nonzero coefficients. A transverse term of order $j\ge1$ in degree $k<m$ contributes at most $z^{k-1-j}$ to $q$. Equality with the slower of the two decays is impossible. Equality with the faster decay requires $k=m-1,\ j=1$. The transverse translation removes just this pair of coefficients since $m(m-1)\ne0$. Thus the only linear combination with the required decay is zero. Keeping the original center would have left a genuine exception.

## Isolated pole

For the simple pole, the angular contributions to $G$ and $M$ at order $2t$ are $a_t A$ and $(8+t)a_t A$ in addition to their radial products. I obtain
$$
 \det(v_{-1},v_t,w)=(3-2/t)\det(v_{-1},v_t,v_{2t}).
$$
At total order $3t$, a nonconstant radial column can contribute only with the angular pair $(t,t)$, whose wedge vanishes. Intervening angular differentials are parallel on the regular set by the descending comparisons. The term in $f^2$ also drops out. Under antipodal pullback the two remaining two-forms have signs $(-1)^{\ell+1}$ and $(-1)^\ell$, respectively. Orientation reversal causes no extra relative sign. Since $3-2/t\ne0$, each vanishes separately.

Where $df\ne0$, reparametrization by unit normal distance makes the geodesic curvature constant along each local level arc. Its parallel arcs have the same axis, and analyticity extends this axis across critical levels. At higher poles, the extremum bound gives $2a-m,2b-m\le -n<0$, excluding both degenerate quadratic factors. The fixed-potential variation in (8) uses only the shared quadratic data along the interpolation. Its only resonances for $|m|\ge2$ are $l=1$ and $k=m,m-1$. Neither occurs in a later degree at a finite pole.

## Polynomial growth and prior results

I checked [Zhang and Cui, §§5–12](https://github.com/DelicateNorman/vacuum-germ/blob/478dc8a5f2b61ed8ffee850824663f641cbfcc12/proof.md). For a planar leading term, an offending polynomial degree $2\le k<m$ comes before every decaying mode. Their rational quotient would have Laurent order $-(k-1)/m$, impossible. A remaining linear term $c_0x$ can give $D\ne0$, but its polynomial background has $XD=0$. Every mixed term containing both $c_0x$ and the first tail term has strictly lower degree than the leading tail comparison. In (9), only three differentiations of the denominator survive modulo $Q$. The resulting factor $-16\nu(\nu+1)(\nu+2)xm^2P^2H_n$ is nonzero modulo this irreducible quadratic. This excludes a tail in the planar case.

Zero flux removes the monopole. With decay to zero this gives $B=O(r^{-3})$, already covered by [Gadgil and Pingali, §1.1 and Theorem 2.2](https://hexagonmath.org/pdf/2612.04185v1#page=5). Subtracting a nonzero uniform limit would require reestablishing the nonlinear determinant identity. [Zhang's global theorem](https://arxiv.org/abs/2612.23286v1) assumes a solid torus and nested surfaces. These hypotheses do not follow from the local data.

## Independent arithmetic check

I reran the supplied rational checks and separately differentiated monomials in $x,y,z,r^{-1}$, retaining perturbation powers through three. At $(1,2,2)$ the cubic coefficients of (1) for $\Phi=z+\epsilon x/r^3$ and $\Phi=1/r+\epsilon(x^2-y^2)$ were $-9920/387420489$ and $-450560/387420489$. For $\Phi=z^2-y^2+\epsilon/r$ the linear coefficient of $XD$ was $-92274688/243$. Adding $3x$ changed that value but preserved its leading homogeneous part. These finite checks test signs and orders only.

---

# PC-90961 — Independent check of the exterior and pole arguments

**Verdict.** I found no fatal gap in the three conditional rigidity results. They exclude asymmetric examples admitting the stated continuations of $B$. The local existence question remains open under this analysis. Neither $u$ nor $\psi$ is continued. The proof uses the identities for $B$ on the original ball and analyticity on the connected continuation domain. The identities also hold when $D\equiv0$, including the $C=0$ branch.

## Scope and priority

I checked the public Physics Commons issues and comments on 26 December 2026 UTC using 90961, 090961, 8551, Chiba, vacuum-germ and variants of quasisymmetry and quasisymmetric. I found the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551) and its [acceptance as a problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551#issuecomment-8094037218), with no matching solution in the results. A search cannot certify priority.

- [Zhang and Cui, §§5–12](https://github.com/DelicateNorman/vacuum-germ/blob/478dc8a5f2b61ed8ffee850824663f641cbfcc12/proof.md) already handle exact polynomials and extension to a nondegenerate critical point. Their classification and variation formulas are substantive inputs here. The proof at the listed commit matched the version on the main branch when checked.
- [Gadgil and Pingali, §1.1 and Theorems 1.1, 2.2](https://hexagonmath.org/pdf/2612.04185v1) already obtain rotational rigidity under the weaker determinant hypothesis for $B=O(r^{-3})$ on an exterior end. This covers the vanishing-flux decaying case and the isolated higher multipole taken alone. Subtracting a uniform field or discarding regular terms from a pole need not preserve the determinant equation for the remainder.
- [Chiba, §12, p. 18](https://doi.org/10.5281/zenodo.25502019) distinguishes the two constant branches. [His shell paper, p. 130](https://doi.org/10.5281/zenodo.25574479) explicitly leaves the local vacuum question open. I also checked the [follow-up on toroidal shells, Remark 2.4 and p. 31](https://doi.org/10.5281/zenodo.25586361). Its local example has pressure gradient, nonzero curl and a translation symmetry along $z$. [Guangjian Zhang's abstract](https://arxiv.org/abs/2612.23286v1) requires a solid torus with nested flux surfaces. None of these statements supplies the uniform-limit theorem, the mixed growing and decaying case, or the treatment of a pole with arbitrary regular corrections.

## Proof checks

In §3 the vector of dependence may vary from one vertical line to another. The two complex roots on each generic line force that vector into its azimuthal direction, which suffices. The translation step is essential. The expansion of $z+|x-a e_x|^{-1}$ contains the transverse dipole $ax/r^3$ but is symmetric about the displaced axis. Removing that order makes the third function in (5) decay strictly faster than either independent leading function.

In §5 the signed-degree extension has the same two exceptional degrees $k=m,m-1$ for transverse order one. Neither occurs after the leading term at a finite pole. At infinity the second exception is exactly the removable displacement. In §6 the planar background $\Phi=z^2-y^2+c_0 x$ gives $X=512yz\,e_x$ and $D=512c_0 yz$. This tests why $D=0$ cannot be assumed. The full polynomial contribution to $XD$ vanishes, and replacing a leading polynomial factor by a lower one strictly decreases the order of the term linear in the tail. Modulo $Q$ the three derivatives of $Q^{-\nu}$ give the stated coefficient $-16\nu(\nu+1)(\nu+2)xm^2P^2H_n$.

## Independent stress test of §4

I recomputed $Y=\det(\nabla h,\nabla J,\nabla L)$ by Cartesian derivatives of $\Phi$ through order four, using the product rule and exact interpolation at $\epsilon=0,\ldots,18$ (degree at most 18). For $w=z+ix$, $v=z+iy$ I used
$$
\Phi=r^{-1}+\epsilon(\Re w^\ell+\Im w^\ell+\Im v^\ell)
       +b\epsilon^2\Im v^{2\ell+1}.
$$
At $(0,0,\sigma)$ with $\sigma=\pm1$, $b=0,1$, and $\ell=1,2,3,4,5,7,12,23$, all 32 cubic coefficients agreed with (6)–(7). With $t=-\ell-1$ the predicted coefficient is
$$
-4(2t-2)(t+1)(2t+1)t
\left[(4t-2)b\ell(2\ell+1)\sigma^\ell
 +(3-2/t)2\ell^3(\ell-1)\sigma^{\ell+1}\right].
$$
For $\ell=3,b=1$ the north value vanishes while the south value is $-2540160$. The antipodal comparison really does separate a potential cancellation. The manuscript's own finite checks also passed. Neither computation is a formal proof.

**Limit of that argument.** At infinity let $s=1/r$, $\omega=x/r$ and $\Phi=s+\epsilon s^3 f+\epsilon^2s^5g$, where
$$
f=\omega_1^2-\omega_2^2,\qquad
g=\tfrac73\big[f^2-\tfrac47(\omega_1^2+\omega_2^2)+\tfrac4{35}\big].
$$
These are spherical harmonics of degrees two and four. The three distinct eigenvalues of the quadratic form exclude an axis for $f$. Yet $6g+2|\nabla_S f|^2=6f^2+8/5$, so the analogue of (7) at $t=2$ holds. The truncated field fails the full test. Direct Cartesian calculation gives $[\epsilon^4]Y(1,2,2)=501760/50031545098999707$. This illustrates precisely why the simple-pole argument leaves a decaying exterior field with monopole flux unresolved.

---

# Review of the centered quadrupole obstruction for PC-90961

**Verdict.** I found no gap in the nonzero-flux proposition. The argument excludes a triaxial centered quadrupole and forces all subsequent modes to share the quadrupole axis in the remaining nonzero case. It uses only the necessary identity $XD=0$ from [Zhang and Cui, §2](https://github.com/DelicateNorman/vacuum-germ/blob/478dc8a5f2b61ed8ffee850824663f641cbfcc12/proof.md). A vanishing centered quadrupole followed by higher multipoles remains outside this proof. The [general local question](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551) also remains open.

## From the local test to an exterior determinant

Decay gives a sublinear potential on the exterior by integration along rays. The harmonic expansion therefore has only a constant and decaying terms. With outward flux $\mathcal F$, the coefficient of $1/r$ is $-\mathcal F/(4\pi)$. Once normalized, the dipole vector changes by $-a$ under $x_{\rm old}=x_{\rm new}+a$, fixing the center uniquely.

Choose a large inner sphere in the vacuum region with $h>0$ on and beyond it. Any positive level below the minimum of $h$ on the sphere stays away from the sphere, and its exterior part is bounded by decay. Each $X$-orbit starting on this compact part is complete, even if the level has critical points. A single-valued exterior potential along the orbit has derivative $D$, constant by $XD=0$. Boundedness forces $D=0$. These levels cover an open end. Analyticity extends $D=0$ across the connected domain.

## Coefficient comparison

The two angular columns start at $s^2$. A new $f_j$ in the radial column costs at least $s^{j+4}$ in the determinant. At $s^{j+2}$ the angular contribution has multiplier
$$
 2\big((j+1)(12+2j)-28\big)-20\big(2(j+1)-4\big)
 =4(j-1)(j-2).
$$
This removes the first possible nonaxial correction when the quadrupole is axial. For three distinct eigenvalues the squared direction cosines on any open octant map invertibly to $(1,x,y)$ by a Vandermonde matrix. Thus $y$ varies independently of $x$ locally. A degree $j>2$ harmonic depending only on $x$ must be affine by its sphere equation and hence zero by its eigenvalue. This proves uniqueness at each comparison and eliminates the odd modes without assuming any reflection symmetry.

I expanded the determinant directly in rational polynomials with independent $x,y,T,U$ and $\lambda=s^2$. For $G_2,G_3,G_4$ the multipliers of $\partial_y G_n$ were $24,80,168$. The respective remainders were $32$, $560x$ and $5096x^2-1568y+208T$. The proposed $G_2,G_3$ satisfy their harmonic equations. For $G_4=B+Z(x)$ the coefficient of $y$ in $(\Delta_S+72)G_4$ fixes $Z''$. After integrating twice I obtain the full residual
$$
 -\frac{104}{7}Tx^2+(66c_1-448U)x+72c_0-\frac{52}{21}T^2 .
$$
The affine freedom cannot cancel the quadratic term since $T>0$. The obstruction uses the $\lambda^5=s^{10}$ coefficient of the normalized determinant, which tests the fourth correction $G_4=f_8$.

## Cartesian cross-check

For an independent sign and normalization check I used $M=\operatorname{diag}(1,2,-3)$ and $\omega=(1,2,2)/3$. For each term $r^{-k}A(\omega)$ I took Cartesian derivatives using
$$
 \partial_i(r^{-k}A)=r^{-k-1}\big[\partial_{\omega_i}A-\omega_i(kA+\omega\cdot\nabla_\omega A)\big].
$$
Forming $D$ directly from the gradient, $h$ and $J$, I found the first nonzero terms of $r^{15}D$ for successive truncations of $\Phi/s$.

| Last term retained | First nonzero term |
|---|---|
| $\lambda x$ | $-10240\lambda^3/27$ |
| $\lambda^2G_2$ | $179200\lambda^4/81$ |
| $\lambda^3G_3$ | $16576000\lambda^5/243$ |

Each equals the corresponding angular remainder times $-\omega\cdot(\nabla_S x\times\nabla_S y)=-320/27$ at that direction. This AI-assisted review uses exact finite arithmetic as a cross-check. The contradiction for every real triaxial quadrupole follows from the symbolic trace term.

---

# Referee report on PC-90961 — the exterior monopole

**Recommendation.** Accept the mathematical argument of the two flux supplements with minor clarifications. I found no fatal gap in the reduction to three higher harmonics or in their exclusion. The result concerns a real vacuum field tending to zero on a full exterior end with nonzero flux. A determinant hypothesis alone suffices there. The unrestricted local problem remains open in this work.

## From the weak determinant to $D=0$

Write $h=|B|^2$, $J=Bh$, $L=BJ$ and $D=B\cdot(\nabla h\times\nabla J)$, where $B$ acting on a function denotes the directional derivative. Assume $dh\wedge dJ\wedge dL=0$. Normalize and center the potential as in the supplements, with $p=\Phi=sF$, $s=1/r$, $F=1+O(s^t)$, $t\ge2$, and $H=h/s^4$. The pure monopole is immediate. The convergent exterior expansion gives analytic functions at $s=0$ in each sphere chart. Invert $p=sF$ at fixed angle. Along $B=\nabla\Phi$ the angular equation is
$$
\frac{d\omega}{dp}=\frac{s^2\nabla_S\Phi|_s}{h}
 =\frac{\nabla_S F|_s}{sH}=O(p^{t-1}).
$$
Its right side extends analytically to zero. The solution with $\omega(0)=q$ is analytic and has identity angular Jacobian at zero. Thus $(p,q_1,q_2)$ give local coordinates for small positive $p$, with $B=h\partial_p$. Now
$$
 J=hh_p,\quad L=hh_p^2+h^2h_{pp},\qquad
 dh\wedge dJ\wedge dL=h^3\,dh\wedge dh_p\wedge dh_{pp}.
$$
The last wedge has coefficient equal to the $p$-Wronskian of $h_p,h_{q_1},h_{q_2}$. Its vanishing implies a constant linear relation for each fixed $q$. Indeed, independent analytic germs admit a basis of distinct leading orders, giving a nonzero Vandermonde leading coefficient. As $h=p^4(1+O(p^t))$, only $h_p$ has order three. The relation therefore involves just the angular pair. Differentiating it in $p$ gives the same relation for the angular derivatives of $h_p$, so $dp\wedge dh\wedge dJ=0$. This gives $D=0$ without choosing coefficients smoothly in $q$ or dividing by either angular derivative.

The end hypothesis matters. For $\Phi=a+b^2-c^2$, $h=1+4(b^2+c^2)$, $J=16(b^2-c^2)$ and $L=16(h-1)$. The weak determinant vanishes while $D=-512bc$. This field has a translation symmetry.

## Classification and low degrees

Centering removes the dipole. For $t=2$ the cone equation for $W$ has degree zero and supplies no exclusion. The separate triaxial calculation is necessary in this argument. For $t\ge3$, reality pairs antipodal roots before complex normalization and makes multiplicity $t$ axial. At a root of multiplicity $r<t$, the first contraction has exact order $2r-2$. Its disagreement with $(2-2/t)r$ forces $2\alpha=(8t-2)\beta$ in (4), justifying the second division. For $2\le r<t$ the Hessian contraction has exact order $2r-4$, inconsistent with $(2-4/t)r$. Simple roots force the fourth-order expression (6) to vanish unless $t=4$.

I checked the triangular recursion including its terminal equations. With the normalization of §3 the possible binary forms are
$$
\begin{array}{c|l|c}
t&u&M_2(n)\\ \hline
3&z+z^5&0\\
4&z+z^4-8z^7/49&-864u/35\\
6&z+z^6-z^{11}/121&0
\end{array}
$$
The resonance $p=7-6/t$ applies to the zero right side. At $t=4$ normalizing the fourth coefficient fixes the multiplier of $u$. Complex orthogonal equivalence suffices because the two model coordinates on the real patch are constant multiples of real coordinates and the contractions are bilinear.

## Independent arithmetic and remaining freedom

The supplied checker `flux_check.py` passed under Python 3.12.3 and SymPy 1.13.1. I also checked the printed candidates directly in Cartesian coordinates with exact polynomial arithmetic over $\mathbb Q(\sqrt5)$ under Python 3.14.11. For $t=2$ this second test used $\operatorname{diag}(1,2,-3)$. The supplied check retained symbolic invariants.

To reproduce the Cartesian calculation, homogenize each candidate $G_i$ to $A_i$ of degree $it$ using powers of $Q$, and set $\Phi_i=A_i Q^{-it-1/2}$. Differentiate $A Q^{-k/2}$ using numerator $Q\nabla A-kA(a,b,c)$ and denominator $Q^{(k+2)/2}$. Form $h,J,D$ by convolution in the index $i$. For every row, $D$ vanishes through index $n+1$, including the last candidate. Earlier numerators are harmonic. The last satisfies
$$
\Delta A_n=\rho X^2 Q^{((n-2)t-2)/2},\qquad
\begin{array}{c|rrrr}
t&2&3&4&6\\ \hline
n&4&4&3&3\\
\rho&-104T/7&-64288/1287&150255/572&1409100/323
\end{array}
$$
where $X$ is the homogeneous lift of $x$. Any correction preserving the determinant at this step differs by $Z(x)$. The equation $\mathcal L_n Z=-\rho x^2$ forces $Z''=0$ by the coefficient of $y$. An affine function cannot cancel the residual. This excludes arbitrary smooth local corrections, including those with no imposed discrete symmetry.

## Editorial corrections

Update the open-case sentence in §7 of the companion manuscript if the supplements are incorporated. State explicitly that the angular flow uses derivatives at fixed $s$ and that the Wronskian argument is pointwise in $q$. The coefficient obstruction works for formal series as well. For actual rotational symmetry one needs the convergent exterior expansion and analytic continuation on the connected domain. The finite checks certify polynomial identities only.

---

# Independent review of the exterior argument for PC-90961

**Assessment.** I found no counterexample or unresolved gap in the nonzero-flux part of Theorem 3. It establishes rotational symmetry under the single determinant identity on an open ball, provided the vacuum field continues to a connected domain containing a full decaying exterior end. The unrestricted local problem remains open in this analysis.

**Hypotheses.** The distinction in §6 matters. [Gadgil and Pingali, §1.1 and Theorem 2.2](https://hexagonmath.org/pdf/2612.04185v1#page=5) require cubic decay. This covers the zero-flux branch once the constant of the potential is removed. A monopole has quadratic field decay. The revised §6 correctly avoids using the strong identity \(XD=0\) from §5 to justify a claim under the determinant alone. The polynomial and critical-point results in [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551) do not supply the exterior monopole conclusion. This comparison does not establish priority.

**Wronskian.** With \(p=\Phi\) and angular labels fixed along field lines, \(B=h\partial_p\). Eliminating lower differentials in \(dh\wedge dJ\wedge dL\) gives exactly the factor \(h^3\) in A.1. The leading order of \(h_p\) is three, whereas the angular derivatives start at order at least \(4+t\). Analytic dependence therefore yields a constant relation along each line between the angular derivatives alone. Differentiating it kills their two-by-two minor with the \(p\)-derivatives, even when both angular derivatives vanish at a point. This gives \(D=0\) without extending the generator. The separate conclusion \(C=0\) uses the original strong equations and the nonzero coefficient \(8(t+1)(t-1)\,df_t\), with the pure monopole handled separately.

**All orders.** The multiplier \(4(t-1)(j-1)(j-t)\) never vanishes for \(j>t\ge2\). This covers the first possible departure from a common axis at any degree. For a nonaxial leading harmonic, earlier multiples of \(t\) cannot contribute at order \(t+j\) when \(t\nmid j\). The two cone divisions exclude repeated roots below multiplicity \(t\). The simple-root recurrence retains degrees three and six and the separate proportionality case at degree four. Complex orthogonal changes preserve the bilinear contractions. The scaled coordinates still vary independently on a real patch, so comparing coefficients in \(y\) exhausts even nonpolynomial integration freedom.

I reproduced the supplied checks with SymPy 1.13.1 and matched the reference output. Separately, extracting the \(x^2\) coefficient of the spherical eigenvalue residual from the final candidates gave \(-208\) at \(t=2,T=14\), then \(-64288/1287,\ 150255/572,\ 1409100/323\) for \(t=3,4,6\). These finite checks support the obstruction calculations. The unrestricted degree range follows from the analytic reduction and induction.
