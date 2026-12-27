# PC-91138 research and verification record

27 December 2026 UTC. Selected mathematical milestones.

## Prior work

- 10:03. Inspected [issue 10064](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064), its two intake comments including the [acceptance decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064#issuecomment-8117316357), and Zhang and Cui's [pinned proof](https://github.com/DelicateNorman/prism-waves/blob/c3a597187d8ebf2445ebddb3ba8c9b1a81acc5f8/proof.md). The latter fixes the Robin threshold before counting negative levels and proves the formula on the grid $\pi/(2q)$, including coincidences and a sharp unsmoothed lattice estimate. Its §§17–18 motivate the proposed coefficient by a regularized three-dimensional Neumann wedge calculation.
- 10:03–10:04 and 10:11–10:12. Searched the issue repository by number, identifier and sloshing or prism terms. Searched the literature for triangular prism sloshing, arbitrary beach angles, oblique incidence, Robin wedge spectra and two-term sloshing counts. I did not find another solution to this question in that search. This is a limited comparison.
- [Mayrand, Senécal and St-Amant](https://doi.org/10.1017/S0305004121000712) treat the special-angle prism and construct edge and surface waves. Their [open paper](https://arxiv.org/abs/2007.15160) describes the quasimode approach. [Levitin, Parnovski, Polterovich and Sher](https://arxiv.org/abs/1709.01891) address planar sloshing, which supplies the absolute index in the proposers' note. [Grebenkov, Levitin and Polterovich](https://arxiv.org/abs/2604.11526) give related context on the Helmholtz boundary operator. The [classical sloping-beach lectures](https://mathweb.tifr.res.in/Documents/Publications/Lectures/tifr61.pdf), §§7.5–7.7, discuss oblique waves and edge modes.
- For the sector kernel I checked [Nursultanov, Rowlett and Sher](https://doi.org/10.1007/s40316-024-00237-4), §2, and [the Weber integral in the DLMF](https://dlmf.nist.gov/10.22.E67). The normalization needed in the proof is that of the volume heat kernel with both evaluation points on a Neumann side. The spectral comparison in the proof uses a two-dimensional flux-to-value trace difference.

## Method and checks

- 10:04–10:07. A change of scale separates two tasks. In units of the Robin threshold the natural spectral parameter is the longitudinal mass $t$. Cutting at depth of order $(\log T)/t$ leaves just one mode in the middle that can propagate. On dyadic bands the cut can be fixed, so all auxiliary side forms depend linearly on $t^2$. Cutting off in depth and replacing the decaying interval modes by half-strip modes can both be bounded by small mass shifts.
- 10:07–10:10. Developed §§2–6 of [the proof](solution.md). The end indices differ by $O(\log T)$ from their area contributions. Only $O(\log T)$ poles or zeros per band must be removed. The real scalar end forms are differentiated using the resolvent on the space with fixed zero endpoint coefficient. Away from singularities this gives the phase curvature estimate needed in the sharp count. The length average in §6 is an auxiliary calculation of the phase integral. The claimed tank length stays fixed throughout the lattice estimate.
- 10:10–10:11. Completed §§7–8. A positive difference of flux operators makes the integrated count difference into a trace. The proof uses a cutoff between two solutions, so no boundary derivative of that cutoff needs to vanish. The positive heat kernel difference on the upper ray allows direct integration of the sector trace, giving the proposers' integral as an actual term in the counting function.
- 10:12. Ran `python -B check.py` with standard Python and assertions enabled. Of the 1,710 one-mode interval index tests, 270 use exact quarter phases, including 60 exact ties, and 1,440 are floating-point tests against elimination to the two endpoint values. Exact rational checks of the two-end matrix identities passed in 741 cases. There were 294 scalar form reduction and derivative checks with a finite diagonal auxiliary part. These finite tests exercise signs and conventions and are independent of the asymptotic proof.

## Independent integral check

For numerical comparison the script uses
$$
 C(\pi/p)=\frac1{2\pi}\int_0^\infty\tanh(v/2)
 \left(\frac1{e^{v/p}-1}-\frac1{e^v-1}\right)dv .
$$
For this identity expand $p\coth(pu)-\coth u$ by partial fractions. Each term is a difference of $2u/(u^2+a^2)$ at $a=\pi n/p,\pi n$. The individual integral against $1/\sinh u$ equals
$$
 \pi \int_0^\infty e^{-ax}\tanh(\pi x/2)\,dx .
$$
Indeed insert the Laplace integral for $u/(u^2+a^2)$ and use $\int_0^\infty\sin(ux)/\sinh u\,du=(\pi/2)\tanh(\pi x/2)$, obtained by expanding $1/\sinh u$ in odd exponentials and summing the partial fractions of the hyperbolic tangent. For fixed $a>0$ this interchange is absolutely integrable by $|\sin(ux)|\le ux$. Both series of differences are nonnegative for $p>1$. Summing and substituting $v=\pi x$ gives the formula.

The two midpoint quadratures at $p=2,2.1,2.5,3,3.7,4,5,6.23,8,11$ agreed within $2\cdot10^{-15}$ in the observed run. At integer $p$ the finite image sum was also checked. For example the observed $C(\pi/3.7)$ was $0.838575685114$. These are numerical consistency tests without a rigorous quadrature error estimate.

## Subsequent public solution and extension

The search above preceded #10618. The later comparison supersedes it for priority.

# Scope comparison with submission 10618

**27 December 2026 UTC.** I examined [the posted issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/10618), created at 10:13:44 UTC, together with its [README](https://github.com/sultan11th/physics-commons-research/blob/a1dc2bf6547af1999083d97128578b4c42974e10/pc-91138/README.md) and [proof](https://github.com/sultan11th/physics-commons-research/blob/a1dc2bf6547af1999083d97128578b4c42974e10/pc-91138/proof.md) at commit `a1dc2bf6547af1999083d97128578b4c42974e10`. The issue had no comments on this check. I read the mathematical source for scope and comparison. This is not an independent certification of every residue calculation or a rerun of its code.

## Priority and overlap

Y. Sultan Abylkairov's Theorem 1 states the full conclusion of [PC-91138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064). It also treats bounded simply connected Lipschitz planar sections with straight walls near the free segment's endpoints and angles in $(0,\pi/2]$. Credit that public claim explicitly. Our internal triangular argument in [the original note](solution.md) is a different proof of the original count. Its development times do not establish public priority. I found no reason to request a change in the public claim from this comparison.

Both arguments freeze the Steklov threshold and use a planar Robin form, as in [Zhang and Cui](https://github.com/DelicateNorman/prism-waves/blob/c3a597187d8ebf2445ebddb3ba8c9b1a81acc5f8/proof.md). Both estimate an oscillatory sum without smoothing and give the same corner integral. The coefficient and the special-angle result belong to the previous work.

| Step | Submission 10618 | Local note and extension |
|---|---|---|
| Planar reduction | §§1–5 construct explicit oblique waves and edge waves, glue them and impose a level condition with the sum of their phases. | §§2–4 cut off at a depth adapted to the longitudinal frequency, eliminate the decaying strip modes and take two scalar boundary responses. |
| Completeness | §6 uses the planar index of Levitin, Parnovski, Polterovich and Sher at a nearby threshold and monotonicity. Proposition 10 locates individual levels. | The negative index follows by a variational comparison of forms including the internal end indices. There is no assertion of comparable individual level asymptotics. |
| Summation | §§7–8 sum the longitudinal multiplicities at the predicted planar levels. | §5 sums the number of planar levels at each longitudinal frequency. |
| Second term | §9 identifies the explicit phase integral plus bound states and endpoint contributions by a contour shift and a Fourier identity. | §§6–8 identify an unknown integral of the end responses by an auxiliary length average and a localized Neumann resolvent trace. |

The limitations in §10 and the README matter. The proof of Proposition 2 for nonspecial angles uses $p=\pi/a>2$, a contour with $\cos a>0$ and separation by $|\sin(p\pi/2)|$. Its gluing uses exact straight walls, and the stated planar index theorem has a restricted angle range. The author lists obtuse angles, curved shores, uniformity in angles and the best remainder as open. The theorem gives no uniform estimate through the special slopes. The original acute-angle problem is already covered by that submission's stated result.

## Additional statement

The [extension](extension.md) treats arbitrary compact angle ranges in $(0,2\pi)$, with a uniform constant for a fixed local geometry class. It allows several separated free segments, holes, and walls described by a modulus of angular approach to their tangent rays. The sharp count with the requested $O(T^{2/3})$ remainder holds for $C^{1,\gamma}$ walls with $\gamma>1/2$, including smooth walls of nonzero curvature. It gives a quantitative two-term law for every positive Hölder exponent and an $o(T)$ error even for a general modulus tending to zero. Angles beyond $\pi$ concern the mathematical mixed boundary problem. We make no claim to improve the exponent in the original count.

I checked the scope of the public submission and searched for prior prism results on obtuse angles, curved shores and uniform estimates. [Mayrand, Senécal and St-Amant](https://doi.org/10.1017/S0305004121000712), §5.2, discuss arbitrary angles as a difficulty. [Levitin, Parnovski, Polterovich and Sher](https://arxiv.org/abs/1709.01891) treat a planar problem. I have not established exhaustive novelty in the wider literature.

10:17–10:23 UTC. Localized the negative-index comparisons to angular caps, allowing disjoint collars and general endpoint moduli. Checked the corner integral at fourteen further values, including reentrant sectors. These are numerical checks only. The audit of the extension is in audit.md.
