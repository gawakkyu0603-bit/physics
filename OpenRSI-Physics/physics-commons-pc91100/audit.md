# Independent adversarial audit of the sparse-expansion construction

**Verdict, 27 December 2026.** The disproof of [PC-91100](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668) holds. I found no mathematical defect in the proposed construction, its rate or its application to the hopping class. The matching lower estimate concerns the displayed examples only. The optimal decay rate of the minimum remains open in this analysis.

I reviewed `proof.md`, `check.py` and `log.md`, compared the stored statement with the live issue and both comments, and read the pinned [manuscript](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex) and [development notes](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/log.md) of Zhang and Cui. Their Sections 2, 4, 5 and 8 supply the comparison profile, residue pattern, reflected pairs and grid-harmonic test. Their grouped displacements give an upper estimate of order $p^{-13/4}$. The sparse construction selects only $k=\lfloor p^{2/3}\rfloor$ pairs, moving each selected endpoint outward through $h=1/(4pk)$. The argument below checks the gain in exponent independently of the earlier grouped-displacement estimates.

This is an AI-assisted mathematical review performed with access to the candidate argument. The independent parts are the alternative derivations and computation below. The review does not establish global priority or verify the work log's historical timestamps.

## Checks on possible failure points

- **Exceptional indices.** The nonzero-square convention gives $s_0=0$ and $s_1=1$. At the fixed point $j=(p+1)/2$, the adjacent indices are nonzero opposites, so $|s_j|=1$. With $2R$ jumps the eligible pair count is exactly $M=R-1$. Thus $k\le M$ eventually. The identity $s_{1-j}=s_j$ away from $0,1$ is essential. It makes the added strip at the reflected jump point in the same direction, which yields the two half-windows in (5). The value at zero differs from the spin convention in [Mertens and Bessenrodt, Eq. (26)](https://arxiv.org/pdf/cond-mat/9707104#page=4). The explicit subtraction of the zero cell in the proof handles this difference.
- **Admissibility.** Each displaced end adds $h$ of previously empty length. All gaps and runs stay at least $1/p-2h$ long. The filling increases by $2kh=1/(2p)$ as required. The product of $2R$ sine factors is periodic with nonzero top harmonic, has simple sign changes at precisely the desired ends, and is real. Its Fourier coefficients therefore satisfy Hermitian reversal. No additional symmetry of the dispersion is required.
- **Real-space terms.** Reflection sends the even cross term to the convolution with the missing central cell after centering. A window of length $1/p$ can hit at most two of the short symmetric windows. In the odd term a rightward jump at local position $z$ gives $\int_z^h\operatorname{sgn}(y)\,dy=h-|z|$. This checks the sign and factor in (7). The jump autocorrelation acts as $R$ times the cyclic discrete Laplacian, which gives the claimed difference-square sum even when the selected jumps include neighbors. The short strips can shift a difference by up to $2h$. Using neighborhoods of total width $4h$ in (9) covers that case including wraparound.
- **Lower estimate.** At frequency $\ell p$ all original boundary phases agree, even if the counts of selected positive and negative jumps differ. The real part alone has modulus $2k\sin(2\pi\ell p h)/(2\pi\ell p)\ge1/(\pi p)$ for $1\le\ell\le k$. The profile coefficient is at most $R(a-1/p)^2=O(p^{-5})$. Squaring the difference of the overlap coefficients gives $\Omega(p^{-4})$ per retained frequency, hence $\Omega(kp^{-4})$ for this construction.

## A deterministic check on the energy estimate

The original sampling argument correctly counts distinct **pairs**. A pair occurring once in a quadruple is determined by the other three slots once its slot is fixed. Repeated pair occurrences in two or fewer pairs need no saving.

Alternatively, start empty and greedily add the pair minimizing the energy increase. After $r$ pairs have been chosen, a quadruple with precisely one new slot has at most $4(2r)^3$ possibilities **across all** remaining candidates. The equation determines the missing index and thus its unique candidate pair, if eligible. For each fixed candidate, two new slots give at most $\binom42 2^2(2r)=48r$ possibilities since the last old slot is determined. Three new slots give at most $4\cdot2^3=32$, and four give at most $16$. Taking the average over $M-r$ candidates bounds the smallest increase by

$$
\frac{32r^3}{M-r}+48r+48 .
$$

Summing this inequality produces

$$
\mathcal A(S)\le \frac{8k^2(k-1)^2}{M-k+1}+24k(k+1)
=O(k^2+k^4/p)
$$

for the specified $k=o(p)$. This construction also gives an explicit alternative to minimizing over all subsets.

## An independent Fourier upper bound

Write $u_n=(f^0)_n$, $g_n=f_n-u_n$, $\omega=2\pi n$ and

$$
B_n=\sum_{j\in S}e^{-i\omega x_j},\qquad H_n=\sum_{j\in S}s_j e^{-i\omega x_j}.
$$

Both sums are real by reflection. Direct integration gives

$$
g_n=\frac{\sin(\omega h)}{\omega}B_n+
i\frac{1-\cos(\omega h)}{\omega}H_n .
$$

On any block of $p$ consecutive frequencies the sums of $|B_n|^2$ and $|H_n|^2$ each equal $2pk$ by discrete orthogonality. The fourth-power sums are each at most $p\mathcal A(S)$ by expansion and taking absolute values of the signs. The half-cell origin changes the common phase only. For $n>0$, the initial cell transform gives $|\Re u_n|\ll(p+n)^{-1}$ and $|u_n|\ll\sqrt p/(p+n)$ as in the pinned manuscript's Section 4. Indeed the nontrivial character transform is imaginary and has modulus $\sqrt p$ by its autocorrelation, and multiples of $p$ have zero cell integral.

Set $W_n=\min(h^4,n^{-4})$. The sum of its maxima over successive blocks starting at $1$ is at most $h^4+p^{-1}\int_0^\infty\min(h^4,x^{-4})\,dx=O(h^3/p)$ since $ph\le1$. Hence

$$
\sum_{n>0}|g_n|^4\ll\mathcal A(S)h^3 .
$$

For the cross term use $|\Re g_n|\le h|B_n|$ and $|\Im g_n|\ll\min(nh^2,1/n)|H_n|$. Then

$$
\begin{aligned}
\sum_{n>0}|\Re(\overline{u_n}g_n)|^2
&\ll h^2\sum_{n>0}\frac{|B_n|^2}{(p+n)^2}
 +p\sum_{n>0}W_n|H_n|^2\\
&\ll kh^2/p+pkh^3.
\end{aligned}
$$

The first estimate uses the smaller real part of $u_n$. Losing that saving would change the order. Expanding $|u_n+g_n|^2-|u_n|^2$ and using Parseval gives the same upper bound for the squared overlap error as (6), (8) and (9) combined, up to absolute constants.

The edge term can be checked separately. Let $d_j$ run through all consecutive endpoint spacings of the expanded pattern, including empty gaps. For large $p$, $a<2(1/p-2h)$, so only consecutive ends contribute a nonzero directed distance at most $a$. The second derivative of the overlap places a unit positive mass at each such distance since adjacent jumps alternate. Starting with slope $-R$ gives $F_f(t)-F_*(t)=\sum_j(t-d_j)_+$ for $0\le t\le a$. Consequently the entire integral term in (1) equals

$$
\frac{2R}{3}\sum_j(a-d_j)_+^3=O(Rkh^3+p^{-7}).
$$

At most $4k$ spacings have changed and the remaining ones exceed or equal $1/p$. Here $a-1/p=O(p^{-3})$.

Adding $O(p^{-4})$ for the squared initial-profile mismatch, the total gap is bounded by a constant times

$$
p^{-4}+p^{-3}/k+p^{-2}/k^2+k/p^4=O(p^{-10/3}).
$$

The general profile bound ensures nonnegativity for all $R$. Infinitely many primes $p\equiv3\bmod4$ and $R=(p+1)/4$ now give an upper bound $O(p^{-1/12})$ on the scaled minimum along the subsequence. This suffices for a zero liminf.

## Exact numerical cross-check

Running `python -B check.py` under Python 3.14.11 reproduced the work log's seven rows and all assertions. The 3,247 subsets in that script test the sampling identity. The script compares the two overlap integrators in 21 cases.

I also computed the **full** frequency sum by a third method for every one of the 3,247 small subsets and the seven larger examples. On the grid of denominator $N=4pk$ let $a_i$ be the integer endpoints and $s_i$ their jumps. Form the signed counts $H_m=\sum_{a_i+a_j\equiv m\bmod N}s_i s_j$. Squaring the endpoint transform uses the **sums** of endpoints. Taking the modulus squared and applying [DLMF 24.8.3](https://dlmf.nist.gov/24.8.E3) with $B_4(x)=x^2(1-x)^2-1/30$ gives the exact identity

$$
I(E)=-\frac{1}{12N^4}
\sum_{0\le l<m<N}H_lH_m(m-l)^2(N-m+l)^2 .
$$

The constant cancels since $\sum H_m=0$ and the two orders give equal terms. Prefix moments through degree four evaluate the sum. The comparison with the endpoint sweep was exact in **3,254 cases**. For example at $p=4091$, $k=255$, I obtained $I(E)=1110177950939447/108988383901424652000$. These computations check finite instances. The asymptotic inference uses the estimates above.

The following code reproduces the additional test from the directory containing `check.py` with assertions enabled. The import supplies only the final comparison value. The calculations use Euler's criterion to generate cells and equal pair sums to evaluate the selection energy.

```python
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from random import Random
import check

def via_sums(ends, N):
    H = Counter()
    for a, sa in ends:
        for b, sb in ends:
            H[(a + b) % N] += sa * sb
    moments = [0] * 5
    total = 0
    for m, weight in sorted(H.items()):
        def poly(r):
            return sum(comb(r, j) * m**(r-j) * (-1)**j * moments[j]
                       for j in range(r+1))
        total += weight * (N*N*poly(2) - 2*N*poly(3) + poly(4))
        for j in range(5):
            moments[j] += weight * m**j
    assert moments[0] == 0
    return Fraction(-total, 12*N**4)

def energy_by_sums(p, S):
    return sum(c*c for c in Counter((i+j) % p for i in S for j in S).values())

tested = 0
for p in (7, 11, 19, 23, 31, 43, 47, 79, 127, 251, 503, 1019, 2039, 4091):
    c = [pow(j, (p-1)//2, p) == 1 for j in range(p)]
    s = [c[j] - c[j-1] for j in range(p)]
    A = [(j, p+1-j) for j in range(2, (p+1)//2) if s[j]]
    assert len(A) == (p-3)//4
    if p < 79:
        cases = [set(sum(L, ())) for k in range(1, len(A)+1)
                 for L in combinations(A, k)]
    else:
        k = next(t-1 for t in range(1, p) if t**3 > p*p)
        rng = Random(p)
        cases = [min((set(sum(rng.sample(A, k), ())) for t in range(4)),
                     key=lambda S: energy_by_sums(p, S))]
    for S in cases:
        k = len(S)//2
        N = 4*k*p
        ends = [((2*k*(2*j-1) - s[j]*(j in S)) % N, s[j])
                for j in range(p) if s[j]]
        assert sum(-x*sj for x, sj in ends) % N == N//2
        result = via_sums(ends, N)
        assert result == check.sweep(p, s, S, k)
        if p >= 79:
            print(p, k, energy_by_sums(p, S), result)
        tested += 1
print(tested, "exact matches")
```

## Publication note

The manuscript reviewed as proof.md appears as solution.md. There were no changes to its mathematical argument. The alternate proof and independent verification above are supplementary. The order estimate from below concerns the constructed examples, and the solution does not assert that the exponent is optimal for the minimum.
