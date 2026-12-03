# The largest finite-colour correction for six-gluon MHV scattering

Yohtaro Soga · Independent researcher

For six-gluon tree-level scattering in the MHV sector, let $C$ be the correction to the conventional leading-colour term $L$ which retains the exact adjoint dimension $N^2-1$. For every regular point in real $SU(N)$ kinematics,

$$
0\leq \frac{C}{L}\leq\frac{3}{2N^2}.
$$

Both endpoints are attained. At $N=3$ the exact probability exceeds the leading estimate by at most one sixth of that estimate. Equivalently, the largest shortfall relative to the exact probability is **one seventh**. For six distinct directions, upper equality holds exactly when the six spinor directions are the vertices of a regular octahedron up to a Möbius transformation. These assertions also hold for parity-conjugate helicities. The other helicity sector has a different colour sum. [Conventions and lower-equality theorem](../paper.md)

## A certificate for the bound

Write $b_{ij}=\langle ij\rangle$ for the determinant of the angle spinors at $i,j$. For each of the 60 unoriented Hamiltonian cycles $c$ of $K_6$, multiply the nine brackets on the complementary edges, each directed from smaller to larger label, to get $b_c$. Set $S=\sum_c|b_c|^2$. Write $D$ for the six-by-six determinant of rows $(u_i^2,u_iv_i,v_i^2)\otimes(\bar u_i,\bar v_i)$. The finite-colour identity gives $C/L=(12/N^2)|D|^2/S$.

We prove $S-8|D|^2\geq0$ by an exact sum of squares:

$$
 S-8|D|^2=\sum_{j=1}^4 q_j\sum_{\pi\in S_6}|f_j(\pi\lambda)|^2 .
$$

Here $(q_1,q_2,q_3,q_4)=(294859/939847680,1031/78320640,39383/52213760,853/29370240)$. Each $f_j$ is a finite integer linear combination of products of holomorphic and antiholomorphic brackets. The four functions, including coefficients and a reproducible enumeration convention, are given in the [certificate](sos-candidate.json) and [certificate specification](certificate.md).

This identity can be checked entirely with integers. Replace the conjugate spinors by independent indeterminates, fix three points in each copy to $0,1,\infty$, and evaluate the two sides on a four-value grid for each of the six remaining coordinates. Each individual degree is at most three, so agreement on the $4^6$ points proves polynomial equality. Covariance gives the identity elsewhere, including boundary points by polynomial continuation. An independent calculation starts with the original 60 leading cycles and 90 interference pairs and compares all polynomial coefficients directly. [Grid check](verify_sos.py) · [Direct expansion](independent_expansion.py) · [Independent results](independent-expansion.json)

## Where upper equality occurs

At the directions $(0,1,-1,i,-i,\infty)$ direct substitution gives $S=2048$ and $|D|^2=256$. For the converse, upper equality forces every square in the certificate to vanish. Send an arbitrary pair of directions to $0,\infty$ and write the remaining points as $a,b,c,d$. The first orbit then implies at least one of $ab=cd$, $ac=bd$, $ad=bc$. For example, when $ab=cd=t$, the transformation $z\mapsto t/z$ interchanges the chosen pair and swaps the other four in pairs. Thus the automorphism group acts transitively and contains at least five involutions, each exchanging three disjoint pairs.

The finite group can be conjugated into the rotation group by averaging a Hermitian metric over its lift to $SL(2,\mathbb C)$. In that frame the stabilizer of a point is cyclic. If its antipode were absent, the nontrivial stabilizer would have to act freely and transitively on the other five vertices. Transitivity of the full group would then give six mutually equidistant points in three dimensions. This is impossible. The alternative of a trivial stabilizer would give a group of order six with five involutions, also impossible. Hence the vertices come in three antipodal pairs. Transitivity and the action on the three axes force the nonplanar axes to be orthogonal. The details include the factor of the first orbit and the case of three coplanar axes. [Full proof of the equality conditions](equality.md) · [Factorization check](verify_equality.py)

In the frame where the six directions form the regular octahedron, conservation of spatial momentum makes the two signed energies on each opposite pair equal. With two incoming gluons, both must therefore occupy one pair. The other pairs have respective outgoing energies $E_b,E_b$ and $E_c,E_c$; each incoming beam has energy $E_b+E_c$. Every choice $E_b,E_c>0$ gives a physical upper-equality event. A common Lorentz transformation preserves the ratio. At a regular planar two-incoming event the correction vanishes, as shown in the companion proof.

## Scope and reproduction

In the Parke–Taylor helicity sample of Makshough §6.3, all generated events were within 20% and 92% were within 10%; the integrated leading-to-full ratio was 0.96 for the cuts used. Fischer, Lifson and Skands implemented full-colour MHV weights, and Frederix and Vitos studied leading-to-full reweighting distributions. Such samples and implementations do not determine the supremum over the phase space. The equalities above concern individual physical MHV events with the specified adjoint prefactor. [Makshough, §6.3](https://etheses.durham.ac.uk/id/eprint/5977/1/5977_3328.PDF#page=118) · [Fischer–Lifson–Skands](https://arxiv.org/abs/1708.01736) · [Frederix–Vitos](https://arxiv.org/abs/2409.12128)

Berends, Giele and Kuijf also compared exact and leading colour through nine gluons. We checked the publisher’s abstract for that study. Its full text was unavailable in our priority search. [Berends–Giele–Kuijf](https://doi.org/10.1016/0550-3213(90)90225-3)

An independent eight-variable expansion verifies the factor and the cyclic area identity used in the equality proof. Run `python -B independent_equality.py` with SymPy. [Independent equality audit](independent_equality.py)

The finite-colour six-gluon interference was given by Mangano, Parke and Xu. Makshough evaluated the subleading MHV term using traces. De Santis compared the two colour probabilities on samples. The result here is a sharp bound on their ratio at every regular direction configuration and a classification of the maximizers. It concerns fixed MHV helicities and their parity conjugates. The full-helicity programs submitted for Problem 42 retain separate terms for the three-negative sector. [Mangano–Parke–Xu, §7](https://lss.fnal.gov/archive/1987/pub/Pub-87-052-T.pdf) · [Makshough, §5.9](https://etheses.durham.ac.uk/id/eprint/5977/1/5977_3328.PDF#page=106) · [De Santis, §4.3.1](https://amslaurea.unibo.it/id/eprint/20541/1/TESI.pdf#page=76)

From this directory, `python -B verify_sos.py` and `python -B verify_equality.py` use NumPy and verify the certificate and equality factor. The separate command `python -B independent_expansion.py sos-candidate.json` uses the Python standard library and checks the signed monomial expansion against the original interference. The [parent reproduction instructions](../README.md) regenerate the complete five- and six-gluon programs.
