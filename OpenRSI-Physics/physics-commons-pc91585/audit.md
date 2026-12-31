# Independent review of the PC-91585 drift proof

**Finding.** I found no remaining gap in the proof of $\mathbb E C_n=n/12+O_A(\sqrt n)$ and $\mathrm{Var} C_n=n/18+O_A(\sqrt n)$ for every fixed positive even $A$. I checked manuscript SHA-256 prefix AAB7D93F6E9B and verifier prefix 861C81376679.

**Prior inputs.** [The question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763) counts individual crossing edges. At $A=2$ the first mean is $16/7$. [Lefevere and Tasaki, v5, pp. 3–4 and 7](https://arxiv.org/pdf/2602.07988v5#page=3) distinguish their Gaussian prediction from the upper bound. [Lefevere and Madrid, v1, p. 6](https://arxiv.org/pdf/2612.17868v1#page=6) explicitly extend their size-bias domination and its finite-generation consequences to dimension two. I checked their induction on pp. 10–13 and moment inequalities on pp. 14–15. The geometric-growth argument in their Lemma 4.7 is unnecessary here. Their p. 13 already contains the same-color deletion argument.

**Stochastic order.** A deletion reducing $N$ endpoints to $N-2$ has $N-1$ preimages per resulting matching. One preimage pairs the deleted labels, and every surviving edge admits two insertions. Deleting two labels from the same side loses either zero or two crossings. Thus quantile coupling is legitimate both for the four inputs and after pooling. Rounding down nonincreasing tails gives a dominated distribution, including the discarded mass above 70 half-crossings. Iterating from the smallest start $A=2$ gives a uniform lower bound.

**Computation.** I reproduced all 16 output lines of the corrected standard-library verifier. The initial checker had an extra factor four in one denominator. The correct comparison $1/(100\cdot 2.4^2)=1/576<0.002$ holds and is now checked. Each packed digit sum is at most $2^{60}$, below its base $2^{61}$.

My [independent implementation](audit585.py) uses Python and NumPy. Run it with the command below.

```text
python -I -B audit585.py
```

I used binomial coefficients and factorials for every matching mass, checked both factorial moments for all 19,881 ordered pool pairs, and multiplied a dense matrix of unpacked tails by the joint mass vector. The nonnegative sums fit signed 64-bit arithmetic by the same $2^{60}$ bound. The script checks all seven reported checkpoints. In an additional side-by-side run all 71 masses agreed with the packed verifier after each of 1,300 steps. The final mean lower bound in crossing units is $116282590/1048576>110$.

**Continuation.** The small-pool estimate includes $K=0,2$. The fourth-moment bound controls $\mathbb E H^2$ uniformly, and $\mathbb E(KH)=v$ fixes the loss to leading order. I verified the variance formula and polynomial majorant, the decreasing drift bound and the increasing ratio bound. The five transitions from $r=2$ to $r\le0.82$ keep the mean above 108, within the domain $\mu\ge100$. The invariant interval then gives linear growth. The error in $W-K/8$ is uniformly $O(1+H)$ including empty or highly unequal pools. The remaining variance error is $O(\sqrt\mu)$ by Cauchy–Schwarz. Geometric summation with multiplier $1/4$ and the two linear bounds on the mean justify the stated errors without a Gaussian assumption.

The proof hash refers to the reviewed version before the explicit page-13 attribution and a typesetting change to the variance symbol. These are the only changes in the distributed proof.
