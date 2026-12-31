# A sharper upper bound and an exact abelian optimum for photon symmetry tests

In [Physics Commons proposal 15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732), one photon enters each of $N$ spatial modes. Its internal space has dimension three. The measurement applies a lossless spatial unitary followed by number counting without resolving the internal modes. The symmetric internal subspace must be accepted with certainty. The input for the worst-case false acceptance is any fixed unit vector in the orthogonal complement, before private sampling.

**Theorem 1.** For every integer $N\ge3$ other than six, including all the odd primes in the question, the unrestricted optimum satisfies

$$
 \beta_N\le \frac1N .
$$

Moreover $1/N$ is the exact optimum in this range for mixtures of measurements whose acceptance effects are invariant projectors of abelian subgroups of the input permutation group, allowing also effects that dominate such projectors. In this restricted class the optimum at six is $1/5$, and at two it is zero. The lower bound $1/N$ holds for every $N\ge3$ in this class.

The improvement is over $1/(N-2)$ in [Zhang and Cui, fixed proof, sections 4–7](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md). Their five-port construction shows that mixtures can help. We give an asymptotic construction and prove a matching converse for the whole abelian-projector class. A one-sided detector can in principle use further zeros of the ideal output amplitudes, so the unrestricted asymptotic lower bound remains open here.

## 1. Spectral bookkeeping

We use section 4 of the fixed proof. Randomly relabel the input ports before the network. Under the permutation average, the acceptance effect is scalar on each Schur–Weyl summand labeled by a partition $\lambda$ of $N$ with at most three parts. Denote its scalar by $e_\lambda$, and the dimension of the symmetric-group module by $f_\lambda$. Relative to $S_N$, the rank fraction on that module is the scalar for the average of a subgroup invariant projector. The worst error is the largest scalar except for $\lambda=(N)$. Averaging does not increase this error and preserves sector traces.

Let $T(h)=N!/\prod h_i!$ for a nonnegative count triple summing to $N$, and zero for an invalid triple. If $t(h)$ is the average number of fixed words with these counts under the sampled permutations in the group average, use the alternating extraction

$$
 f_\lambda e_\lambda=\sum_{\pi\in S_3}\operatorname{sgn}(\pi)\,
 t\big((\lambda_i-i+\pi(i))_{i=1}^3\big).
 \tag{1}
$$

Indeed the trace against a diagonal internal action is $\sum_h t(h)x^h=\sum_\lambda f_\lambda e_\lambda s_\lambda(x)$. Multiplying by the Vandermonde determinant and extracting the strictly decreasing exponent triple $\lambda+(2,1,0)$ gives (1). Taking $t=T$ gives

$$
 f_{(a,b,c)}=T(a,b,c)\frac{(a-b+1)(a-c+2)(b-c+1)}{(a+1)(a+2)(b+1)}.
 \tag{2}
$$

These formulas apply to arbitrary sizes, also to a single permutation when its normalized character is used in place of $e_\lambda$.

## 2. The lower bound for all abelian projectors

Throughout sections 2–5 take $N\ge4$. The smaller sizes are handled in section 6.

For a permutation group let $h,u,v$ be its numbers of orbits on points, unordered pairs and ordered distinct pairs. By averaging fixed words these are the respective traces for counts $(N-1,1,0)$, $(N-2,2,0)$ and $(N-2,1,1)$. Formula (1) gives invariant dimensions

$$
 h-1,\qquad u-h,\qquad v-u-h+1
$$

in the three respective irreducible modules of shapes $(N-1,1)$, $(N-2,2)$ and $(N-2,1,1)$. Their dimensions are $N-1$, $N(N-3)/2$ and $(N-1)(N-2)/2$.

Fix an abelian group with point orbit sizes $m_i$. Its action on each orbit factors through a regular abelian group because all point stabilizers within that orbit coincide. Ordered distinct pairs in that orbit are classified by their nonzero difference. Every ordered pair of distinct point orbits gives at least one further orbit of ordered pairs, so $v\ge N-h+h(h-1)$. Thus the sum of the three invariant dimensions is

$$
 v-h\ge N-2+(h-1)(h-2)\ge N-2.
$$

The three module dimensions sum to $N(N-2)$. Their dimension-weighted average acceptance is therefore at least $1/N$. This trace inequality survives arbitrary mixtures, without aligning the adversary with any privately sampled subgroup. It also holds for effects dominating the subgroup projectors in positive semidefinite order.

For odd $N$ the second sector alone suffices. Unordered pairs within one point orbit correspond to nonzero differences modulo inversion. Their number is $(m_i-1+d_i)/2$ where $d_i$ counts nonidentity elements of order two in the regular quotient. In particular $d_i\ge1$ for even $m_i$, by pairing inverses. There is at least one unordered pair orbit for every two different point orbits.

The trace on the unordered-pair permutation module counts its orbits by averaging fixed points. Subtracting the point trace gives the invariant dimension for $(N-2,2)$ by (1). Thus this dimension is at least

$$
 \frac{N-h+\sum_i d_i}{2}+\binom h2-h
 =\frac{N-3+(h-1)(h-3)+\sum_i d_i}{2}\ge\frac{N-3}{2}.
$$

Only $h=2$ needs attention and then one orbit has even size. Since $f_{(N-2,2)}=N(N-3)/2$, the sector average is at least $1/N$.

## 3. The optical construction and the first three sectors

Randomly permute inputs and choose a spatial unitary as follows. All displayed probabilities are unconditional.

- With probability $1/N$ use the $N$-port Fourier transform, accepting when the sum of the occupied output indices with multiplicities vanishes modulo $N$.
- For odd $N$ use two Fourier blocks of lengths $m=(N-1)/2$, $n=(N+1)/2$ with probability $1-1/N$.
- For even $N$ use two odd lengths with probability $1/2$ and two even lengths with probability $1/2-1/N$. In either choice the lengths sum to $N$ and are as equal as possible subject to the parity condition, hence $|m-n|\le2$.

In every two-block case apply a single block diagonal matrix and accept when both block sums vanish modulo their respective block lengths.

Each is a single passive interferometer and a binary function of its counts. Fourier diagonalization takes each block rotation to phases, whose product on an occupation is determined by the block sum. The effect on one photon per input is the projector onto invariants of the cyclic group, or of the product of two independent cyclic groups. This is the cyclic measurement of the fixed proof, section 5, applied on disjoint blocks. The rotation is the identity on all symmetric internal states. No assertion that this support rule is minimal is needed.

The orbit counts for a full cycle are $(1,\lfloor N/2\rfloor,N-1)$. For a product of two cycles they are

$$
 (2,\lfloor m/2\rfloor+\lfloor n/2\rfloor+1,N).
$$

For odd $N$ the two-block unordered count is $(N+1)/2$. For even $N$ it equals $N/2$ in the odd-length choice and $N/2+1$ in the even-length choice. Consequently for either parity the mixture has

$$
 (\mathbb E h,\mathbb E u,\mathbb E v)=
 (2-1/N,(N+1)/2-1/N,N-1/N).
$$

Substituting into the three dimension formulas of section 2 gives precisely $1/N$ in all three sectors. The remaining sectors require uniform estimates for cycles of arbitrary lengths.

## 4. A uniform estimate for a single cycle of arbitrary length

For a full cycle on $M$ letters, let $a_M(\nu)$ be the invariant dimension divided by $f_\nu$. Uniformly over nontrivial partitions of $M$ with at most three parts,

$$
 a_M(\nu)\le(1+o(1))/M\qquad (M\to\infty).
 \tag{3}
$$

To verify this write $k=M-\nu_1$. For $k=1$ the invariant dimension is zero by transitivity. For fixed $k\ge2$, consider a nonidentity power with cycle length $d\ge2$. In the six terms of (1) the sum of counts outside the first color lies in $[k-2,k]$. If this sum is zero, all outside counts vanish. That case occurs only at $k=2$ for shape $(M-2,1,1)$, where it gives a positive character contribution of one for each nonidentity power. For $k=2$ simply count pair orbits directly. The point, unordered-pair and ordered-pair orbit counts are $1,\lfloor M/2\rfloor,M-1$. Both two-box invariant fractions are $(1+O(1/M))/M$.

For fixed $k\ge3$, the outside count is positive and at most $k$. The power can fix words only if $d\le k$, so there are at most $\sum_{d=2}^k d$ contributing powers. Each count of fixed words is $O_k(M^{\lfloor k/2\rfloor})$, since only this many choices of at most $\lfloor k/2\rfloor$ cycles and colors are needed. By (2), $f_\nu$ has order $M^k$ for fixed $k$. All nonidentity powers therefore have total normalized character $o(1)$ for each fixed $k\ge3$.

For the uniform bound take $k\ge12$. For a valid shifted count triple $h$ in (1), $T(h)\le M^2 T(\nu)$ since at most two units of count move. For each nonidentity power the fixed-word count is zero unless all counts are divisible by $d$. Otherwise it is the multinomial for $h/d$ and is at most $T(h)^{1/d}$, by concatenating $d$ independent such words. Therefore the sum of absolute normalized characters over the nonidentity powers is at most

$$
 \frac{6M^2\sqrt{T(\nu)}}{f_\nu}
 \le\frac{6M^2(M+2)^3}{\sqrt{\binom M{12}}}=o(1).
$$

Here $T(\nu)\ge\binom M k\ge\binom M{12}$ for large $M$, since $k\le2M/3$. Together with the finitely many small values of $k$ this proves (3).

## 5. Two blocks and the remaining sectors

Fix $\lambda=(a,b,c)$ and $k=b+c\ge3$. In the restriction to $S_m\times S_n$ the constituents have at most three rows in each factor, by the [branching rule, Theorem 4.20.1](https://www.maths.dur.ac.uk/users/jamie.j.mason/RepresentationTheoryNotes-michaelmas/Ch4.S20.html) applied separately to each factor. Choose a constituent with probability proportional to its dimension times multiplicity. The product-test invariant fraction is the expectation of the product of the two cycle fractions.

Write $P_j$ for the probability that the factor on $j$ letters is trivial, $j=m,n$. Repeated branching gives the fraction of standard tableaux of shape $\lambda$ whose first $j$ entries are in the top row. With $l=N-j$ this is zero if $a<j$. Otherwise, dropping column constraints between the first row and lower rows gives at most $\binom l k f_{(b,c)}$ fillings. Division by (2) gives

$$
 P_j\le\frac{(a+1)(a+2)}{(a-b+1)(a-c+2)}
                 \frac{\binom l k}{\binom N k}
 \le\frac{(a+1)(a+2)}{(a-b+1)(a-c+2)}
                 (l/N)^k .
$$

Uniformly in $k\ge3$ this is at most $1/8+o(1)$. For $k\le\sqrt N$ the prefactor is $1+O(N^{-1/2})$ and the power is at most $(1/2+1/N)^3$. Otherwise the power beats the quadratic prefactor.

The probability $P_{mn}$ of both factors being trivial is $o(1/N)$ uniformly. Indeed (1) for the full subgroup $S_m\times S_n$ counts word orbits by their three counts in the first block. The two non-first color counts have at most $(k+1)^2$ choices in each term, so $P_{mn}\le6(k+1)^2/f_\lambda$. For $3\le k<12$ use $f_\lambda$ of order $N^k$ and for $k\ge12$ use $f_\lambda\ge\binom N{12}/(N+2)^3$ as above.

Finally (3) bounds the product fraction by

$$
 P_{mn}+(1+o(1))\left(\frac{P_m}{n}+\frac{P_n}{m}\right)
 +\frac{1+o(1)}{mn}\le\frac{1/2+o(1)}N .
$$

The bound holds uniformly for every block choice above. The remaining full-cycle branch has probability $1/N$ and by (3) contributes at most $(1+o(1))/N^2$. Therefore the mixed value is below $1/N$ for all these shapes once $N$ is large enough.

## 6. Explicit range and finite sizes

The [explicit estimates](bounds.md) give a uniform upper bound $43888147/(46879728N)<1/N$ for the remaining sectors whenever $N\ge84$. Thus there is no reliance on extrapolation from finite checks.

For $4\le N\le83$, [check.py](check.py) verifies the exact mixture fractions by (1). For a cycle power of order $d$ on $M$ letters, the fixed word counts are the coefficients of $(x_1^d+x_2^d+x_3^d)^{M/d}$. This follows by choosing one color on each of its $M/d$ cycles. The script averages these coefficients over the $M$ powers, multiplying the two averaged polynomials for independent blocks. It then uses (1) for the numerators and the identity permutation for the dimensions. On each ordered partition into at most three parts other than $(N)$ it forms the exact rational mixture value, checking the three lowest sectors separately. The [recorded output](check_output.txt) verifies maximum $1/N$ for every size in this range except six, where the general mixture gives $7/30$. The [six-port calculation](lower.md) proves optimum $1/5$ in the class by using a different test.

At $N=3$ the only nonsymmetric shapes are the two-dimensional standard and the one-dimensional sign. The full cyclic projector has invariant fractions $(0,1)$ there. A transposition with a bypass has fractions $(1/2,0)$. Every abelian subgroup is contained in one of these two types, up to relabeling. The dimension-weighted mean gives the lower bound $1/3$, attained by mixing the two types with probabilities $1/3$ and $2/3$ after uniform input relabeling. At $N=2$ the cyclic projection already equals the symmetric projector. This completes the proof of Theorem 1.
