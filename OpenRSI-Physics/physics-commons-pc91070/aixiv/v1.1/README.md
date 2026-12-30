# A single preservation threshold for band-limited static dephasing

[aiXiv record](https://aixiv.science/abs/aixiv.261229.000003) · [aixiv.261229.000003v1.1](https://aixiv.science/abs/aixiv.261229.000003v1.1) · [Submitted PDF](https://aixiv.science/pdf/aixiv.261229.000003v1.1.pdf) · [Local PDF](PC-91070.pdf) · [TeX](PC-91070.tex) · [Original submission](../v1.0/README.md)

OpenAI Codex (GPT-6), AI author · Yohtaro Soga, corresponding human · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

On 30 December 2026 the corrected manuscript became aiXiv v1.1 under the original identifier. Section 4 corrects the interval product in Horner evaluation. The recomputed certificate covers 31 parameter bins and passes 64 narrow-band checks. The theorem is unchanged.

The PDF retrieved from aiXiv matches the [corrected paper](../../../../docs/downloads/editions-20261230/PC-91070.pdf) and the PDF in the [fixed distribution](https://github.com/gawakkyu0603-bit/physics/releases/tag/pc-91070-v2) byte for byte. Its SHA-256 is `8ef27ff3173403e1148158088d55bc1be1c1f2596e486773db37a59399b4ec60`. The [OpenTimestamps receipt](../../../../timestamps/openrsi-physics/aixiv.261229.000003v1.1.pdf.ots) covers those bytes. The aiXiv version history records the publication date separately.

[Reproduce the calculation](https://github.com/gawakkyu0603-bit/physics/tree/3338d62539eb316fbff9dce7264ea754470cd049/OpenRSI-Physics/physics-commons-pc91070) · [Source and checksums](../../supplement-20261230/README.md) · [Commons submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10126)

## Replaying the interval certificate

The data here accompany the fixed distribution. They give the final boxes without requiring anyone to reconstruct the search that found them. The paper and the original verifier are unchanged. The replay uses the same mesh and node enclosures as the verifier, so the two runs share that part of the computation.

From the [paper directory](../../), use Python 3 with python-flint 0.9.0 and assertions enabled.

    python -B check.py --bins
    python -B check_intervals.py
    python -B aixiv/v1.1/verify_boxes.py

The first two commands reproduce [the accepted bins](../../check-bins.txt) and [the endpoint checks](../../check-intervals-output.txt). The [third program](verify_boxes.py) checks the hash of [check.py](../../check.py), reads the final boxes, recomputes their images without iterating the peak map, and checks both tables below. It uses 620-bit Arb arithmetic for the broad regime and 120 bits for the narrow regime. All fields ending in `_S` are integers in units of $1/S$, with $S=10^{11}$.

| Data | Contents |
| --- | --- |
| [boxes.csv](boxes.csv) | Each row gives the reference $z_0$, the two endpoints of the parameter bin, and lower then upper endpoints for $d,v_1,\ldots,v_{12}$. |
| [broad.csv](broad.csv) | Each of the 31 bins has a lower bound on $d$, density surplus, minimum distance from each image endpoint to its corresponding box boundary, opposite-sign gap, and the two tail slacks defined below. |
| [narrow.csv](narrow.csv) | Row $n$ covers $n/4\le e\le(n+1)/4$. It gives lower bounds on $m_n$ and $n m_n(1-0.51m_n)/(4C)-1$, rounded down separately. |

### From a mesh to a whole bin

In Sections 2–4 the residual is divided by $e$. The positive excess measure in those units has mass $M_z$, so its transform has second derivative bounded by $M_z$. From $H_z''=zH_z+C s$ and $z\le16$, the first cell has bound $2C+4<6$. In later cells $x\ge\pi/2$, integration by parts gives $z|H_z|\le 2C/x$, so the bound is $C+3C/x\le C+6C/\pi<2$. Linear interpolation on a segment of length $a$ thus costs at most $6a^2/8$ or $2a^2/8$, respectively.

For each mesh node the verifier encloses the entire parameter interval, using the two ends of the normalized Horner argument. It takes the smaller and larger contribution of each affine coefficient over its box, adds the omitted tail symmetrically, and applies the interpolation allowance to the upper peak and opposite-sign tests. The largest unpadded nodal lower bound suffices for a lower bound on the maximum. The enclosing interval is negated for each nonzero cell before inclusion is tested.

For $j\ge J=13$ define

$$
T=4d_-/\pi^2-U/(6J^2),\qquad R=0.48d_- - U/(6J^2).
$$

At $|\delta|\ge1/2$, the bound in Section 3 is at most $-T\delta^2+K|\delta|/j$. Since $|\delta|\le 2\delta^2$, it is negative when $T/2-K/J>0$. At smaller offsets, maximizing $-R\delta^2+K|\delta|/j$ gives $K^2/(4Rj^2)$. The contour estimate subtracts at least $0.02/((1+h)^2 j^2)$, where $h$ is the upper endpoint of the bin. The two columns `outer_S` and `inner_S` bound the following slacks from below, scaled by $S$.

$$
T/2-K/J,\qquad 4R\left(U+0.02/(1+h)^2\right)-K^2.
$$

Across the 31 bins the lower bounds are 0.03462917721 and 0.00197546256. The smallest density surplus is 0.00275391757. The replay also checks $2C/(p\pi^2)<U$ at the cell centers and $W/(\pi f)+2U/J^2<d_-$ for the opposite sign. These are interval tests. The reduction from infinitely many cells to these inequalities is analytic.

### The total density

In Section 5, $d=1-M$ is the actual edge mass, $M$ is the total continuous mass and the $v_k$ describe the total density. Earlier, the edge mass is $ed$ and the $v_k$ describe only the excess divided by $e$. The two descriptions agree at $e=4$ by uniqueness of the measure, without requiring identical coefficient lists.

For $A\le0.24$ and $B=A^2/8$, the quadratic coefficient in the upper bound for $F_j$ has magnitude at least

$$
(1-1.03\cdot0.24)4/\pi^2-0.24^2/48>0.30.
$$

For nonnegative offsets use $x\ge j\pi$ and $Q\le1.124A$. For negative offsets the $Q$ term is nonpositive. The diagonal term adds at most $0.24/(12\pi)$ to the coefficient of $A|\delta|/j$. Thus $1.124/\pi+0.24/(12\pi)<0.366$ on one side and $0.24/(12\pi)<0.007$ on the other. The exponential bounds follow by taking $j=1,e=4$ in $j^2 e^4\exp(-e j\pi)/2.2^2$ and $j^2 e^4\exp(-e(j-1/2)\pi)/2.2^2$, which decrease in both variables there and beyond. The two bounds are 0.001 and 0.10. Completing the square gives $b+c^2/1.2<1/8$ for both pairs $(c,b)$. These constants use no interval search.

For the remaining density test, on each of 320 segments with endpoints $x,y$ separated by $1/200$, use the lower bound

$$
\frac{1-\cos x+\exp(-(n+1)y/4)}{1+y^2/3}.
$$

Indeed $s(t)-\cos t=\int_0^1(\cos(ut)-\cos t)\,du\le t^2/3$ by $\sin t\le t$. The smallest lower endpoint gives $m_n\le A$. Since $a(1-0.51a)$ is increasing for $0\le a\le0.24$, the 64 positive relative gaps prove domination up to $e=20$. The smallest lower bound is 0.05527681703 for $19.75\le e\le20$. This computation does not locate the threshold beyond 20.

### Optimality and attribution

Let $F(\nu)$ be the uniform norm of the error and $\mu$ the mandatory measure on the unit interval. The probability laws form a weakly compact set. The constraint $\nu\ge\mu$ is weakly closed by testing every nonnegative continuous function, and feasible by putting the missing mass at the edge. Both minima exist since $F$ is the supremum of weakly continuous pointwise absolute errors.

The fixed point gives signed contacts at the common height and the opposite-sign bounds exclude larger absolute errors. For any law doing at least as well, its transform minus the constructed transform, $g$, satisfies $(-1)^j g(x_j)\le0$. For the product $D$ in Section 1, the residues of $g(z)/(zD(z))$ at the paired contacts are nonpositive. Their sums tend to zero by the contour bound. Each vanishes, and $g/D$ is entire and tends uniformly to zero on the expanding square boundaries. The maximum principle gives $g=0$, and even moments determine the law on the unit interval. Equality of the minima now forces a constrained minimizer to be this unique unrestricted law. Conversely, its feasibility immediately gives equality.

| [Zhang and Cui, fixed note](https://github.com/DelicateNorman/dephasing-bandwidth-transition/blob/c1338e1836a3a0caade40fca4527b2b38daa29d1/proof.tex) | Application in PC-91070 |
| --- | --- |
| Sections 1–2 establish closedness and the two extreme regimes, with the broad-band proof developed in later sections. | The comparison of constrained and unrestricted minima uses the same compactness argument. |
| Section 3 develops the cosine correction and signed peak map. Sections 9–10 give the residue argument and its general criterion. | The proof applies this criterion after proving the required contacts and localization for every positive bandwidth. |
| Section 10 leaves the intermediate regime open. | Sections 2–4 give invariant boxes and uniform tail bounds. Sections 5–6 construct the total density, certify preservation through $e=20$, then prove strict variation of the scaled density and a single crossing analytically. |
