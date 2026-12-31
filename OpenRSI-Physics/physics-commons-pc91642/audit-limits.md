# Independent review of the exterior and limit tests

I checked the [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978) drafts against the Cauchy identity and the extreme sheet-count arguments in [#16181, §§2–4](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181).

| File | SHA-256 |
|---|---|
| exterior.md | CB8D488A36D4AA86A8663DBD8453571DB41F3F6C28FC53E892A993A6CA6CA373 |
| limits.md | E912E06D65DA5FAF1BEB92EB938C6D0F57C91A34CB5F92DAC53BE9A7493C7AAF |

**Verdict.** I found no mathematical defect. The first test uses the exterior component and the second makes a statement about every pole under the strict spread condition. Neither assumes a finite number of determinations of the Cauchy integral.

The sign in (E) follows by substituting $f=w-C$ in the boundary identity. The nonzero finite value term is $(1-\lambda)b\mu c\,s^{-\mu-1}$. At $b=0$ the log derivative contributes $-\mu M/s$. These give the stated necessary bounds, which need strict inequalities to yield an obstruction. Properness holds because a connected component of the preimage of the open exterior is relatively closed there. Degree one fills the entire exterior collar by the distinguished sheet. Any additional boundary point would give a sequence in the component contradicting that collar description. The cited extreme-count argument then applies. The polynomial lemniscate example has a simple zero and a simple pole on opposite sides, whose local cyclic permutations give connected lifts on both sides. The closed distinguished branch and regular cyclic action give trivial monodromy along the boundary itself.

For the global test, the error in $f-\lambda w$ along an end of order ratio $\mu_p$ is bounded by a constant times $|s|+|s|^{1+\mu_p-\mu_{\max}}$, which tends to zero. A loop through the thickened interior preserves the germ of $f$. A loop through the thickened exterior preserves that of $f-w$. The latter comparison therefore uses $\lambda-1$. Prepending either loop to every continuation to infinity preserves the distinguished equivalence class. Deleting finitely many points leaves the common collar connected, so these two subgroups generate the full based group. Transitivity does not require a larger permutation hypothesis.

In the rational-level application the different inverse polar parts have a common analytic factor and distinct leading coefficients obtained from the local $k$-th roots. Along the chosen exterior path a branch acquired at a crossing cannot be the distinguished branch at the endpoint, since reversing the lift would identify that crossing with a point on the actual distinguished path, which misses the oval. The leading term is $(\lambda+(1-\lambda)\mu)z$. In the next comparison the $w^{-1}$ coefficient of $-\mu z-wz'$ is $(1-\mu)a_{-1}$, giving the asserted negative sign when $\mu>1$ is integral. This review concerns the two files above. The subsequent argument in rational.md is separate.
