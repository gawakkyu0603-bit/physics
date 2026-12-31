# Independent review of the logarithmic mirror bound

I checked [the proposed proof](proof.md), SHA-256 `DE8CCFAB85CDE96A203CB760C941300E17232CD0E8D24B2DB2645FD0A1ABA1B4`, against [PC-91611](https://github.com/OpenRSI-Foundation/physics-commons/issues/15814) and [Zhang and Cui's fixed analysis](https://github.com/DelicateNorman/quantum-mirror-static-detunings/blob/301a5cce6608af0b3127a33e230c4c9e04bfb9f4/proof.md). I find the affirmative conclusion supported for all allowed coupling profiles and all exact reflection times. The proof leaves the leading coefficient open. All checks below are analytic.

## Inputs and scope

Exact reflection forces commutation with reversal. Positivity of every bond makes the eigenvalue recurrence simple even with arbitrarily small bonds. The eigenvectors have reversal parity, and the phases put all energies on a translate of the lattice of spacing $\pi/T$. Consequently $T\ge (n-1)\pi/4$ by the norm bound. These arguments require no order, uniform lower bound or regularity of the bonds.

The return integral $TS$ follows by integrating each off-diagonal cosine over an integer number of half periods. For the noisy trace the first-order generator is the integral of the conjugated diagonal perturbation. The quadratic trace loss is its squared Hilbert–Schmidt norm divided by $n$, less its squared trace divided by $n^2$, in expectation. The trace subtraction is precisely $T^2/n$ for independent signs. The eigenbasis diagonal contribution is $T^2 S/n$, and the rest is nonnegative, including terms joining opposite parities. No expansion uniform in $n$ or choice of a retimed mirror enters the result.

I also checked the long-time input in ZC §2. The squared deviation sum of the rescaled eigenvector squares from one is $n^2(S-1)$. Five successive rows with the asserted small sum exist by averaging. On their good columns both signs of every two-row product must occur by orthogonality and the bound on the excluded norms. This forces the three recurrence products of adjacent bonds to agree within $O(hM^2)$ using ZC's notation. The squared-matrix recurrence with opposite outer signs then forces each product to be $O(hM^2)$, leaving an $O(h^2M^2)$ error in that recurrence. Taking square roots is valid because the centers are bounded below by $M^2/2$. The count in eight intervals of length $O(h^2M)$ gives $S-1\gtrsim n/T$ since $M\le1$. The case of non-small $h$ follows from the lower bound on $T$. This verifies the use of $W\gtrsim T$ for unrestricted times.

## Crossing and cutoff

* The number of sites discarded from the left half is at most $(2+4L)r=O(n^{3/4})$. Each discarded record after the first raises the running maximum by more than $1/L$, and all records lie in an interval of length four. The earlier maximizing block may itself have been discarded. It still provides a unit vector supported strictly to the left of the current block.
* The spectral weight of that vector at energies at least $M-1/L$ is at least $1/(1+L(2-M))$. One eigenmode therefore carries the claimed overlap. Both the mode and its energy may vary by block, but the same mode works across **every cut and scale within that block**.
* The variance of a prefix projection on the chosen eigenvector is $p(1-p)$. Its lower bound uses the overlap and reversal, with $p\le1/2$ even in odd length because the central site is outside the chosen half. The commutator has only two nonzero coordinates. It yields directly
$$
 v_j^2+v_{j+1}^2\ge \frac{\pi^2}{10 n L T^2}\ge\frac{\pi^2}{10n^6}
$$
for $T\le n^2$. This suffices for (4). Neither entry individually needs a positive lower bound.
* Multiplying the full eigenvalue equation by $\eta_i^2v_i$ and pairing the two directions of each bond gives exactly the cutoff identity. Negative products can be bounded in absolute value. The endpoint zeros eliminate both outside-bond errors and couplings between adjacent tests. At one length the lower bound holds on the entire span, so min-max counts at least $r/(2l)$ eigenvalues. The error $2/L$ from choosing the global energy fits inside $2/l^2$.

## Counting and overlap

The hierarchy stops at four sites, so all masses in the telescoping argument are positive by (4). The sampling distribution is uniform over sites. At each length the probability of a bad parent followed by its second child is exactly $b_l/4$, regardless of how little eigenvector mass lies there. No independence between levels is used. The number of levels with $b_l\le1/2$ is at least
$$
 \left(\frac{1}{8\log4}-\frac{56}{4096}\right)\log n-O(1).
$$
The coefficient is positive, and $2\lfloor m/4\rfloor\le\lfloor m/2\rfloor$ guarantees $l^2\le L$ at the last level.

The extra bin in $m_l$ covers the closed lower spectral endpoint even when $CL/l^2$ is an integer. Put $q$ equal to the number of successful lengths. The row sums of the Gram matrix are at most $1+2\sqrt2/3$ by spacing the lengths in powers of four. Cauchy–Schwarz with the sum of the $q$ tests gives the concrete inequality
$$
 L\sum_j z_j^2 \ge \frac{q}{4(C+1)(1+2\sqrt2/3)}.
$$
This addresses the possible repeated use of the same eigenvalues at many scales. No disjointness of the spectral windows is needed.

## Propagation and time ranges

The triangular kernel has nonnegative Fourier transform $L\,\mathrm{sinc}^2(Lu/2)$, so all cross-bin terms, including high frequencies, may be discarded. For within-bin pairs the kernel is bounded below by $L(23/24)^2$ using $\sin x/x\ge1-x^2/6$ on $|x|\le1/2$. The normalized block trace costs a factor of $r$ in the correct direction by Jensen.

At most $40L+2$ sites per block need be removed, losing $O(L^2)=O(r)$ after integration. For every remaining site walks of at most $20L$ steps agree in the full path and the principal restriction. The first omitted exponential term is at most $(e/10)^{20L+1}$, and later ratios are at most $1/10$. The integrated error for the block is therefore $O(rLe^{-L})$. These losses are lower order than $r\log n$, even with the very small fixed constant produced by $D=4096$. Summing over retained blocks needs no shared spectral edge. The comparison interval is contained in $[0,T]$. Finally the proof uses the speed bound when $T$ is large and the return estimate with $S\ge2$ otherwise. Both estimates are uniform before taking the infimum.

## Prior work check

The ZC text inspected locally agrees with the pinned source after newline normalization. ZC already proved the speed bound, the square-root benchmark and the logarithmic estimate under a short-shift variation hypothesis. The replacement of that hypothesis by the global cut estimate, mass telescoping and tests at a block's own spectral edge is the substantive additional argument here. Related sources treat [mirror construction](https://arxiv.org/abs/quant-ph/0405029), [transfer under disorder](https://arxiv.org/abs/1001.2444) and [spectral design](https://arxiv.org/abs/1110.6474). A GitHub search on 2026-12-31 for the identifier in titles, bodies and comments returned just the proposing issue. Related phrase and literature searches disclosed no competing proof of this register-wide asymptotic lower bound. Such searches cannot certify priority.
