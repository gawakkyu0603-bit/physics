# A sharp global bound for the six-gluon MHV color correction

Mathematical certificate, 3 December 2026. The four positive rational numbers below and the signed bracket lists in `sos-candidate.json` give a polynomial identity. Verification requires only exact integer operations and interpolation.

## Quantities

Let $v_i=(a_i,b_i)$ be six nonzero complex spinors. Write $[ij]=a_i b_j-b_i a_j$. For each unoriented Hamiltonian cycle $c$ of $K_6$ let $b_c$ be the product of the nine brackets of the complementary graph, with endpoints in increasing order. Put

$$
 S=\sum_{c}|b_c|^2,\qquad
 D=\det_{i=1}^6
 (a_i^2\bar a_i,a_i^2\bar b_i,a_i b_i\bar a_i,a_i b_i\bar b_i,
 b_i^2\bar a_i,b_i^2\bar b_i).
$$

There are $5!/2=60$ summands in $S$. In the six-gluon MHV normalization of the companion calculation, $C/L=(4/3)|D|^2/S$ for $S>0$. The result is

$$
                        S\ \geq\ 8|D|^2 .
$$

It holds for every complex sextuple. At directions $(0,1,-1,i,-i,\infty)$, direct evaluation gives $S=2048$ and $|D|^2=256$. Thus $1/6$ is the exact supremum of $C/L$; it is a maximum. In a center-of-momentum frame one can choose the opposite polar directions $0,\infty$ as incoming directions of energy 2 and the four equatorial directions as outgoing directions of energy 1. The maximum is attained by real massless $2\to4$ kinematics. The identity makes sense at coincident directions even when the ratio does not.

## The four-square-orbit identity

For a vertex multidegree $d$, let $W(d)$ list all multigraphs on the ordered vertices with that multidegree, without loops or crossings. A crossing is a pair of edges $i<j<k<l$ with edges $ik,jl$. Start with the first vertex of nonzero degree and choose its multiset of neighbors in increasing lexicographic order. Recurse, rejecting crossings. Parallel edges are allowed and repeated factors are retained. Let $w_h(v)$ be the signed bracket monomial of the graph in position $h$ of this list (positions begin at zero, edges are oriented by increasing label before applying any permutation).

Each record in the JSON specifies $\alpha=(\alpha_i)$ and an integer tensor $q_{hk}$. The integer key is $h\,|W(\alpha)|+k$; unlisted entries vanish. Define

$$
 f_q(v,\bar v)=\sum_{h,k} q_{hk}\,
 w_h(v)\overline{w_k(v)},\quad
 h\in W(3-\alpha),\ k\in W(\alpha),\qquad
 \Phi_q(v)=\sum_{\pi\in S_6}|f_q(v_{\pi(1)},\ldots,v_{\pi(6)})|^2 .
$$

The sum over all 720 permutations includes multiplicities. The four polynomials, in order of their record, satisfy

$$
S-8|D|^2=
\frac{294859}{939847680}\Phi_1+
\frac{1031}{78320640}\Phi_2+
\frac{39383}{52213760}\Phi_3+
\frac{853}{29370240}\Phi_4.
$$

Their antiholomorphic multidegrees are $001111,\ 011112,\ 111111,\ 111122$. Positivity follows termwise. At a distinct-point equality configuration every permuted covariant in every one of the four families vanishes. The [equality proof](equality.md) classifies these simultaneous zeros.

## Exact coefficient verification

Replace conjugate spinors by independent formal spinors. Each side is separately homogeneous of degree 3 in each of the two spinors at every vertex. Each bracket product transforms by a power of the determinant under a common change of basis. Each term of the displayed identity, including the determinant product, has weight $\det(g)^9\det(\tilde g)^9$ under independent basis changes. Thus on the dense open set where the marked points $1,2,6$ are distinct in both copies, simultaneous separate projective transformations and spinor rescalings can fix those points at $0,1,\infty$ in each copy. Polynomial continuation covers the complement.

Write three free coordinates as $z_a$ in the first copy and $u_a$ in the second. After fixing the gauge, row and column subtraction in the six-by-six determinant gives, up to a fixed sign,

$$
 d(z,u)=\sum_{(a,b,c)=(1,2,3),(2,3,1),(3,1,2)}
 (u_a-z_a)(u_b-z_b)(z_b-z_a)z_c(z_c-1).
$$

Indeed the rows for 0 and infinity remove the first and last columns; subtracting columns reduces the remaining determinant to three columns with entries $u-z,\ z(u-z),\ z(z-1)$. The complexified squared determinant is $d(z,u)d(u,z)$. Similarly a permuted covariant gives $f(z,u)f(u,z)$.

The residual after multiplication by $939847680$ has degree at most three in each of the six independent variables. At every point of $\{-1,0,1,2\}^6$ its exact integer value is zero. Successive univariate interpolation proves the identity. The executable `verify_sos.py` implements precisely these 4096 evaluations, checks intermediate integer bounds, and uses arbitrary-precision integers for the common-denominator combination. The bracket factors on this grid have modulus at most three; each individual bracket monomial has at most nine factors. The script's outcome is stored in `sos-verification.json`.

Run from this directory with `python -B verify_sos.py`. NumPy is required for the exact grid computation.
