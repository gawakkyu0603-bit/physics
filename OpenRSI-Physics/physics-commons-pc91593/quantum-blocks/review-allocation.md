# Independent audit of allocation and mixed blocks

I checked the following versions against Sections 1–3 of the lifting proof and [George, Berta and Tomamichel](https://arxiv.org/pdf/2612.34883v1), Proposition 3.8 and Appendix A.

| File | SHA-256 |
|---|---|
| allocation.md | `8F35CBA63E3938C12BE0F7406BC6CFE70ED6D11B0CFDA5DC062DDF40FD9A1458` |
| mixed.md | `DEA02E79CCB0D50F38925CC7FD34818EC07847A08649864A78CA3917EFE66E73` |
| lifting.md | `50ECC8F7D9E1B002EE4ED50D847F9C4784FC01243ABC2099B08827396EA85ED4` |

I found no defect.

**Allocation.** The unit ball of the infimum over decompositions is the convex hull of the $a^*$ unit ball and the $b^*$ ball of radius $1/t_i$. Its polar is precisely the intersection used in $H_i$. The two bounds on $D_i$ use $t_i/t_{i-1}=\sqrt2$ and monotonicity. GBT (107) and (108) give the required products in the same register order. In particular, the dual estimate on $D_i\otimes E$ costs $(1+\sqrt2)t_{m-i}H_i(F)b^*(E)$ because $t_m/t_i=t_{m-i}$. The $B_m$ term contributes the coefficient one, including at $m=0$. The resulting amplitude loss is squared once. Tensoring the two CP comparisons gives $1/27^2$ even for a subnormalized input with a different reference marginal from the target.

**Mixed blocks.** The filtered first factor may involve the complete collective $B$ register for a string of flags. It leaves the second test unchanged and the test functional factors, even if the optimizing joint operator does not. There is one application of the allocation estimate per flag string. The protocol strings can be padded to the same length and the parties may use fresh pre-shared resources for each possibility. The resulting overlap on a chosen purification suffices for (7) of the lifting proof by monotonicity under partial trace. The factors $4$, $27^2$ and the two squared amplitude losses in (2) agree.

**Example and a stronger obstruction.** The partial-transpose eigenvalue $1/16-\sqrt2/4$ is negative. The original density matrix has eigenvalues $13/16,1/16,1/16,1/16$, and its Bob marginal has eigenvalues $5/8,3/8$. The Hadamard rotation gives a noncommuting Bob marginal. The stated rank and separability obstructions are valid.

In fact, even a different flag decomposition mixing pure-target and product-input blocks cannot cover the example. Any reference projection $P$ for a direct-sum decomposition must commute with every coefficient $\operatorname{Tr}_Y[(I\otimes Z)\rho_{RY}]$. Taking $Z$ supported on output flag $g$ spans the full matrix algebra on $R_{gL}R_{gS}$, extended by zero elsewhere. Indeed the coefficients of the pure first factor span all matrices on $R_{gL}$ by full Schmidt rank. The two off-diagonal $C_S$ blocks of $\omega_g$ are nonzero multiples of opposite matrix units. Its diagonal blocks are $\operatorname{diag}(9,1)/16$ and $\operatorname{diag}(1,5)/16$, which span the diagonal matrices. Product choices of $Z$ give the assertion. Consequently $P$ is a sum of whole original flag projections. Every nonempty such block is mixed and has entangled input, since one can locally select an original flag and trace out $R_S$ to recover the corresponding entangled $\eta_g$. The same coefficient argument tensorizes for strings of flags.
