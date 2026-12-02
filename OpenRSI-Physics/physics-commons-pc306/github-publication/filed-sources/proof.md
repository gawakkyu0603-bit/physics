# Conditions for positive coherent information in the dephrasure gap

**Yohtaro Soga · 2 December 2026 · PC-306**

One use of the qubit channel $\mathcal N_{p,q}$ erases the input with probability $q$. Otherwise it applies a phase flip $Z$ with probability $p$. Let $0<p<1/2$, $c=1-2p$, and define

$$
g(p)=\frac{c^2}{1+c^2},\qquad k(p)=\frac{c}{1+c}.
$$

Earlier work established quantum transmission below $g(p)$ and antidegradability at $q\ge k(p)$. PC-306 asks about unassisted quantum capacity for $g(p)\le q<k(p)$. A positive coherent information for any finite block and physical input would yield a positive asymptotic rate. The converse requires considering all blocklengths and all inputs. [Official problem](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-306) · [Leditzky, Leung and Smith](https://arxiv.org/abs/1806.08327)

For $n$ independent uses, let $B=\mathcal N_{p,q}^{\otimes n}$ and $E$ be its complement. Write $I_c(\rho)=S(B\rho)-S(E\rho)$ for the coherent information of the reduced signal state, and $P_\rho$ for its support projector. The base of every logarithm agrees with that of the corresponding entropy.

## Theorem 1. Diagonal signals and the exact boundary

At every finite $n$, for all $q\ge g(p)$ and every computational-basis diagonal $\rho$,
$$
 I_c(\rho)\le0,\qquad I_c(\rho)=0\ \Longleftrightarrow\
 \rho=|x\rangle\langle x|\text{ for one binary word }x.
$$
A biased single bit already gives positivity for $q<g(p)$. Thus the entire diagonal family has exactly the same positivity threshold as the previously studied weighted two-word code, even though more general diagonal inputs can achieve higher positive rates below that threshold. The proof replaces one Bob output at a time by its complementary output, retaining all other outputs as quantum side information. [Proof with the boundary equality case](diagonal.md) · [Original diagonal family, Appendix E, Eq. (E3)](https://arxiv.org/pdf/1806.08327)

## Theorem 2. Sharp logarithmic obstruction at any anchor

For arbitrary density operators $\rho,\sigma$ on the $n$ signals, define
$$
 w_F=\operatorname{Tr}[(I-P_{F\rho})F\sigma]\quad(F=B,E),
 \qquad K_n=q^n-[(1-q)c^2]^n.
$$
For $q\ge g(p)$ the following inequality holds.
$$
 w_E-w_B\ \ge\ K_n\,\operatorname{Tr}[(I-P_\rho)\sigma].
$$
The closed-form coefficient $K_n$ is best possible for every $n$. Opposite computational repetition words give equality. For a fixed affine mixture $\rho_a=(1-a)\rho+a\sigma$ the coherent-information change is $(w_B-w_E)a\log(1/a)+O(a)$, where $a\downarrow0$. In the open interval $q>g(p)$ the leading coefficient is strictly negative whenever the direction leaves the support. At $q=g(p)$ the sharp uniform coefficient vanishes. A first-order term can survive cancellation of the logarithm. Neither a uniform finite mixing interval nor a sign for arbitrary finite-amplitude coherent encodings follows from the expansion. [Support comparison, optimal constant and saturation](logarithmic.md)

Testing against every $\sigma$ yields an operator inequality. Its specialization to pure anchors satisfies the necessary zero-capacity condition from Singh and Datta at every tensor length. For $g(p)\le q<k(p)$, the normalized Choi state has a negative partial-transpose eigenvalue $-(1-q)c/2$, and the input phase states $|+\rangle,|-\rangle$ rule out antidegradability. This gives explicit examples for the authors’ question about further channels satisfying that condition. The condition alone leaves the capacity undecided. [Proof, §3](logarithmic.md) · [Singh and Datta, Theorem II.14 and Discussion](https://doi.org/10.1038/s41534-022-00550-2)

## Corollary. Coherence required for a finite-amplitude witness

Let $\Delta$ completely dephase the signal in the computational basis and $C_Z(\rho)=S(\Delta\rho)-S(\rho)$. For every $p,q,n$ in the channel’s range considered here,
$$
 I_c(\rho)-I_c(\Delta\rho)\le q\,C_Z(\rho).
$$
In particular, for a sequence with $C_Z(\rho_n)=o(n)$ and $q\ge g(p)$, the per-use coherent information has nonpositive limit superior. A strictly positive limiting rate from this sequence requires coherence proportional to blocklength. This bound follows from the erasure pattern and relative-entropy data processing. [Proof](diagonal.md)

The included [checker input](witness.json) uses a known positive parameter point below $g(p)$. It reproduces the registered A/L1 control, with no record improvement. The results proved above are analytical. No positive gap witness was obtained. [Verification record](log.md)
