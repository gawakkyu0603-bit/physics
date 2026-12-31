# Independent audit and an unrestricted application

I reviewed the following versions for [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778).

| File | SHA-256 |
|---|---|
| [commuting.md](commuting.md) | `A49005B37BCD8F18B5EEDF751DBA8708161BCFAA9FDFFA67C523CAF73B1CCEDE` |
| [limits.md](limits.md) | `0E77B26A4E5DCEFE32603AF884EA4F5F6890142AA7E1EEB7EF5631A483AD8CD8` |

I found no defect in either proof.

## Checks

**Commuting comparator.** The compressed comparator has diagonal blocks $T_b$ and zero cross blocks. Trace preservation makes the Choi factors orthonormal in the Hilbert–Schmidt inner product. In the separation argument deleting negative weights preserves the support function of the downward-closed feasible set and can only raise the minimum over the norm arrays. For $K<M$ the selected interval includes its lower endpoint and excludes its upper one, including when the $d_b$ have ties. At $K=M$ the exceptional fallback uses (5) directly and needs no upper threshold on $c_{My}$. At each dyadic size the blocks are disjoint and each row involves at most two blocks. This gives the stated $4Ls^2$ even for $M=1$. The phase estimate uses conditional Golden–Thompson with a scalar upper bound on the mean exponential, so the summands need not commute. The steering map uses the rows of the positive square root. Their Gram identity yields orthogonal images and the Bob marginal has entries $(\tau_{x,j})_{yy'}$ also for complex matrices. Both copies of the communicated indices end on Alice's side after the backward transfers, as required for the final purification.

**Limits.** In Section 1 the Fourier outcome correction implements the stated coherent Choi blocks on the matched support. Averaging an independent guess includes the true branch with weight $1/M$ in every instrument outcome. In Section 2, writing $s=(2t-1)^2$ gives $u^2=1-s+s^2<1$. The two leading eigenvectors have overlap $c/u$, and the bit-flip symmetry saturates Jensen for the unrestricted zero-bit protocol. In Section 3 the two exponents needed for the projection estimates are $2(\beta-\gamma)^2-H_2(\gamma)\ln 2$ in natural units and $-H_2(\gamma)-(\rho-2\gamma)\log_2 d$ in bits. Both are positive for sufficiently small $\gamma$. The rank count and the separated-family bound each cost one factor $1/w$, giving the claimed exponent uniformly over collective bases, including vectors outside the tensor product of the two-dimensional planes. This is a loss from the comparator restriction alone.

## A pure family with no comparator loss

Take two independent uniform bits $g,h$, put $a_0=2/3$, $a_1=3/4$, and define
$$
 |\Psi\rangle=\frac12\sum_{g,h}|g,h\rangle_R|g,h\rangle_A
 |\phi_{g,h}\rangle_{BC},\qquad
 |\phi_{g,h}\rangle=\sqrt{a_g}|00\rangle+(-1)^h\sqrt{1-a_g}|11\rangle .
$$
The input $RB$ is classical, with $\Pr[B=0\mid g,h]=a_g$. At fixed $g$ the two conditional target vectors have overlap $2a_g-1\in(0,1)$. Their projectors neither commute nor have orthogonal supports. Even changing the basis of $R$ cannot give a product-basis diagonal marginal on $RY$, since that would make all its partial matrix elements on $R$ commute on $Y$.

For every $n,m$ this family satisfies $f_{\rm com}=f_{\rm NS}$. To see this, let $X_R,X_A$ flip the $h$ bit on the indicated register, and let $Z_B,Z_C$ be computational phase flips. The state is fixed by $X_R X_A Z_C$ and by $Z_B Z_C$. Start with any NS protocol $\Lambda$ and comparator $\Omega$. Choose independent uniform bits $u,v$ by shared randomness. Before the protocol Alice applies $(X_A Z_C)^u$ to her input. Afterwards Alice applies $X_A^u$ and Bob applies $Z_C^u(Z_B Z_C)^v$ to $Y$. This uses the same forward budget.

On the initial state the preprocessing is equivalent to $X_R^u$ alone. This reference operation commutes through the protocol, so the transformed output on the actual input differs from the original by the target symmetry $(X_R X_A Z_C)^u(Z_B Z_C)^v$. The squared fidelity with the pure target is therefore unchanged in every branch and hence under averaging. Apply the identical pre- and postprocessing to the comparator in each branch. Domination in CP order and absence of signalling from Alice to Bob survive averaging. Bob's comparator on basis input $b$ is now
$$
 \frac14\sum_{u,v} Z_C^u(Z_B Z_C)^v T_b (Z_B Z_C)^v Z_C^u .
$$
This is complete computational dephasing because the four operators are the entire group of products of $Z_B$ and $Z_C$. Independent choices at all $n$ sites dephase every $T_{b^n}$ in a common basis even for a collective protocol. This proves the equality of suprema without assuming an optimizer.

Consequently (2) in the commuting-comparator note yields equality of the unrestricted EA and NS **exponents** at every rate. This application lies outside both the simultaneously diagonal and orthogonal-output hypotheses. The side information also changes the information threshold. Indeed $I(R:C\mid B)=\tfrac12\sum_g H_2(a_g)>0$, whereas $I(R:BC)=H_2((a_0+a_1)/2)$ is strictly larger by concavity. The example establishes no general reduction to commuting comparators.
