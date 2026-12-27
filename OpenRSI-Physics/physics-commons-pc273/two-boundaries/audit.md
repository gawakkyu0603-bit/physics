# Final independent review of the PC-273 radius and structure arguments

I found no mathematical correction required in Parts I and II. The reviewed versions have SHA-256 prefixes `2AA9EA26` and `40BD0FBA`. I checked the consolidated proofs against the programs and compared both directories in the package with the reviewed files. All 18 files matched.

## Part I

The frame rank and affine zero tests give the hypotheses of the radial Brouwer argument. Expanding the four Hermitian products gives the upper-right block $(Y_3+iY_4)/2$. The outer shift $r^2(1,1,0,0)$ cancels the corresponding diagonal terms. I checked the signs in the square completion, the inverse majorant, the cost of the three omitted auxiliary columns and the two polynomial scalings against `shear.py` and its imports.

The switch at $0.093$ covers equality. In the inner region the inverse metric is charged to ten input columns. All eleven output rows remain available. Fourier averaging cancels the cross terms and supplies one phase choice for the whole sphere. The rounded base in the metric bound is separate from the frame used for full rank. No unverified orthogonality of the rounded data is needed.

For the numerical part I rely on the earlier individual checks of the unchanged certificates. These included replay of both programs and independent integer reconstruction of all 90,687 residual coefficients per region. The outer and inner squared residual norms were about $4.227\cdot10^{-14}$ and $3.920\cdot10^{-15}$, both below $10^{-12}/16$. The result is a closed existence radius of $0.116621$. Rank four is excluded independently. The failure at $0.1166243$ concerns only the fixed tests with an adjustable switch and uniform scalar cutoff.

## Part II

I reran the two contact verifiers and the saddle and inertia checks. The column convention transposes the mixed block of Part I. The group penalties cover leakage to all rows. The site penalties apply to diagonal errors. The integer contraction tests and squared endpoints reproduce both intervals of width $10^{-50}$. The fixed points are strictly inside their boxes.

The diagonal differential has one missing real direction. The projected tangent and the omitted row give opposite signs, including the stated rounding and site-4 variations. The implicit-function argument is local. For the general contact I matched the mixed terms and the negative inverse term in (7) to the implementation. The full and multiplier inertias $(35,63)$ and $(0,18)$ give $(35,45)$ after elimination. The degree argument requires the stated local family hypotheses. The phase examples use sphere lifts and simultaneous alignment, with the first $k$ Fourier rows ensuring rank throughout the normalized construction. Their sharp factors concern the intermediate estimate.

## Overview and scope

I compared the overview with all five statements and the earlier individual checks for Parts III–V. The 47 leaves account for 2,585 restricted blocks plus 94 weight checks. The four-plane witness bounds $d_4$ and the radius for exactly three. It gives no upper bound on the radius for existence of a three-plane. The signed rank-one defect for arbitrary pairs leaves the exact worst-case question open.

The earlier lifted supplement supplied the upper witness $0.343939591$. Zhang and Cui reported $0.09445$ and the lower bound $0.27126$ in [#8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491). The relative radius improvement is about $23.47\%$. Part V credits the input theorem of [Abylkairov](https://github.com/OpenRSI-Foundation/physics-commons/issues/945). This review uses the archived prior statements and does not certify publication priority or formal verification.

## Companion reviews

The [adaptive-cover audit](exclusion/final-audit.md) covers Part III. The [four-plane audit](four/audit.md) covers the upper witnesses and the disjoint-support problem. The [general-pair audit](defect/audit.md) checks the defect statement against its cited scalar-compression input. These reviews were internal mathematical checks with separate Codex agents. They are distinct from the decisions of Physics Commons.
