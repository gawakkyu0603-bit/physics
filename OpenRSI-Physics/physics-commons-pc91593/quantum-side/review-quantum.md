# Independent review of the one-shot decoder and quantum fidelity window

I reviewed the two local manuscripts against [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) and the [original classical window](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593/window.md).

| File | SHA-256 |
|---|---|
| decoder.md | 7CE74C2660563B8FF618CF6039B7025ED5B111CE817574FF13D407DA19307012 |
| quantum-window.md | 84663F7D192FBC7323E0320CD2B076EFDD023B68000648C183D4B054932CDA41 |
| check-decoder.py | F84419F88827F8F8DFBF5DC046237A9EEB36557E00852ADBB2E739EED3F033E5 |
| check-quantum.py | D3892EEF483E1FBF3D8F61EDF3DC8E17ABF74EF8D14F668B23AB37823E3C81A2 |

**Verdict.** I found no gap in the one-shot comparison, the adjustable threshold or the second-order limit under the stated hypotheses. Both arguments require a classical reference jointly with mutually orthogonal output supports. They permit mixed outputs and noncommuting input states. The second-order theorem assumes positive total variance. These results leave the unrestricted question open.

## One-shot comparison

1. The input purification with a local coherent copy of the reference label follows by tracing out $C$ from the assumed output marginal and using local equivalence of purifications with ancillas. Orthogonality of the output supports gives a measurement with a remainder outcome. The adaptive CP converse in [George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883v1), Lemma 6.2 and Theorem 6.1, gives a single sub-POVM $T_x$ on Bob's input. The squared conditional norm is bounded using the two operator upper bounds on $L_x$. Inverting after regularization is valid without commuting the upper bounds with $L_x$.
2. For the variable parameter $t>0$, the inverse average on the support of $T_x$ is $(tI+T_x^{-1})/(M+t)$. Its inverse gives exactly the factor $1+M/t$ multiplying $tT_x(I+tT_x)^{-1}$. The regularized limit is zero on the excluded kernel. The maximization in $H(t)$ is over a compact set with continuous objective.
3. For the finite array, conditioning on the designated row and column rules out $x$ in **every** earlier row. Those entries remain independent uniform draws from the remaining labels. The calculation averages the joint probability of earlier failures and the designated success. Conditioning on actual quantum failures instead would bias the average. In the stated calculation the ordered Kraus product has mean $A_x^k$ by independence, with no commutativity assumption. Padding to a scalar sum of deficits makes $A_x$ commute with $E_x$, precisely where that fact is needed.
4. In §4 the stipulated size and number of dummies suffice for positive contractions and $0\le r<1$. The strict inequality $h/(1-h)>(M/t)(1-r^2)$ is equivalent to a limiting geometric coefficient strictly greater than $M/(M+t)$. A common finite truncation therefore works for all labels. At $t=M$ the two factors give the claimed ratio $1/4$. At $M=1$ Bob can apply the direct sub-POVM and assign the remainder freely, giving the exact equality.
5. The controlled additive index copy costs exactly $m$ forward bits. Every corrected transcript is independent of the input. Retaining all histories and returning all auxiliaries except $Y$ by backward teleportation ensures that tracing Alice gives the claimed mixture. For mixed orthogonal outputs its root fidelity is $\sum_xp_x\sqrt{P(x|x)}$, with the random code averaged **before** the square root. Uhlmann's theorem applies on Alice's purifying system, allowing ancillas and discarding. This step needs the free feedback in the stated protocol.

## Quantum fidelity window

I separately derived the bin measurement used in (Q2). Each $P_x$ commutes with $\omega$ and $\sum_x P_x\le 2^t I$ follows by conjugating the summed threshold inequality by $\omega^{-1/2}$ on its support. The projections need not commute with one another. For $a$ a unit vector in $\operatorname{ran}P_x$, the bin sum $S$ has $a$ in its support. The success effect has expectation at least $|\langle a,S^{-1/2}a\rangle|^2$, then at least $1/\langle a,Sa\rangle$ by scalar Jensen. A second Jensen step over assignments uses collision probability $1/M$. Since the success effect commutes with $\omega$, its probability is unchanged by pinching. Summing over the accepted eigenvectors of the pinched input is justified. This proves the conditional multiplicative lower bound. A coherent shared function register is essential for the averaging order used here.

The upper bound splits the conditional purification on **Bob's input**, as required. The rejected substate is $Q_x\rho_xQ_x$. Using a transposed projector on Alice instead would generally give a different substate. Pinching gives the factor $d$, and summing the rejection estimate against $T_x$ costs at most $\operatorname{Tr}\omega\sum_x T_x\le1$. Jensen thus gives exactly the square-root remainder in (Q2).

Within degenerate eigenspaces the grouped overlap distribution depends only on the two spectral projections. The wordwise law of the unpinched surprise therefore factors in product eigenbases. The sign of the shift is correct, since replacing $\lambda_i$ by $\widehat\lambda_j$ adds $\log_2(\lambda_i/\widehat\lambda_j)$. The adapted $j$ marginal is $\widehat\lambda_j$ and zero denominators have zero weight. Integrating $\Pr[L<-a]\le2^{-a}$ bounds the negative part by $1/\ln2$. Together with the relative-entropy estimate this gives the uniform absolute moment bound, sufficient even after taking square roots of probabilities.

The two threshold displacements are $O(n^{1/4})$ in addition to the prescribed budget displacement. Finitely supported single-use values give uniform conditional Berry–Esseen control on the event of variance at least $nv/2$ when $v>0$. For $v=0<u$ the indicator argument applies after comparison to the unpinched law, whose normalized conditional means have a continuous normal limit. The proof handles $u=0<v$ as well. It makes no assertion about an exact zero-variance window.

## Comparison and replay

[Tomamichel and Hayashi](https://arxiv.org/abs/1208.1478) establish second-order bounds for classical compression with quantum side information. Average decoding success does not directly determine the coherent fidelity functional here. [Oufkir and Berta](https://arxiv.org/abs/2410.21124) study NS-to-EA rounding for channel coding. The comparison with [#16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) is the extension of the classical window to noncommuting side information and mixed orthogonal outputs. Its classical one-shot theorem has a stronger constant where both apply. I also checked the statements of [#2868](https://github.com/OpenRSI-Foundation/physics-commons/issues/2868), [#3202](https://github.com/OpenRSI-Foundation/physics-commons/issues/3202) and [#13368](https://github.com/OpenRSI-Foundation/physics-commons/issues/13368). Their communication model has one quantum message and no free feedback. This is a limited comparison.

I reran the rational decoder checks on 20 parameter triples, 5,408 ordered failure paths and complete arrays of sizes 4,096 and 256 per real label. My independent NumPy check uses two copies of three qubit input states, including a rank-deficient member and complex coherences. It tests pinching, both spectral moments, the converse operator estimate, and all collision patterns for each positive threshold test. These finite tests supplement the proofs.

```text
python -I -B check-decoder.py
parameter triples 20
ordered failure paths 5408
M=2, t= 1 full arrays per real label 4096
M=2, t= 2 full arrays per real label 256

python -I -B check-quantum.py
spectral checks 9
positive conditional tests 25
collision patterns 6400
largest commutator norm 0.70710678
smallest success / acceptance 0.82763672
```
