# The marginal hierarchical mirror recursion has drift one twelfth

**Theorem.** For every fixed positive even starting count $A$ in [Physics Commons PC-91585, issue 15763](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763), let $\mu_n=\mathbb E C_n$ and $v_n=\mathrm{Var} C_n$. Then
$$
 \mu_n=\frac{n}{12}+O_A(\sqrt n),\qquad
 v_n=\frac{n}{18}+O_A(\sqrt n).
$$
In particular the answer is yes. The count here is the number of individual pairs running between the two pools.

**Prior work and method.** [Lefevere and Tasaki, Eq. (10)](https://arxiv.org/pdf/2602.07988#page=3) predict the drift and the limiting ratio $v_n/\mu_n=2/3+o(1)$ by Gaussian closure. [Lefevere and Madrid, Section 2, p. 6](https://arxiv.org/pdf/2612.17868#page=6) distinguish the marginal case from their results with geometric growth. We use their size-bias bound, including its moment and exponential consequences, which they explicitly establish for the marginal recursion. The issue is to prove that the mean gets large and stays large. We do this by an integer lower approximation for a finite initial segment, followed by a uniform estimate for the next five steps and a positive drift thereafter. This is a computer-assisted proof with a [standalone integer and rational checker](check.py). No Gaussian approximation is used.

## 1. One generation

Suppress the generation index and use primes for the next generation. Set $\mu=\mathbb E C$, $v=\mathrm{Var} C$, $r=v/\mu$. The mean is positive at every finite generation, since the event of a positive crossing count propagates with positive probability. The following three bounds are from [Lefevere and Madrid, Theorem 4.5, Corollaries 4.6 and 4.8 and Proposition 4.9](https://arxiv.org/pdf/2612.17868#page=11).
$$
 v\le 2\mu,\qquad
 \mathbb E(C-\mu)^4\le12\mu^2+8\mu,\qquad
 \log\mathbb E e^{tC}\le\frac{\mu}{2}(e^{2t}-1).
 \tag{1}
$$
To recall why these follow from their size-biased domination $C^s\preceq_{\rm st} C+2$, test it with $x$ and $(x-\mu)^3$, using $\mathbb E[C f(C)]=\mu\mathbb E f(C^s)$. This gives $v\le2\mu$ and fourth moment at most $\mu(6v+8)$. The logarithmic derivative of the moment generating function is at most $\mu e^{2t}$ for $t\ge0$ and at least this for $t\le0$. Integrating from zero yields (1). Only finite-generation estimates are used.

Let $L,R$ be the independent sums of two copies each. Set $K=L+R$, $D=L-R$, and
$$
 H=\frac{D^2}{4K},\qquad B=\frac{LR}{K(K-1)},
$$
both taken as zero when $K=0$. From the matching probabilities,
$$
 M:=\mathbb E(C'\mid L,R)=\frac{LR}{K-1}=\frac K4+B-H,
 \qquad 0\le B\le\frac13.
 \tag{2}
$$
Indeed if $K=2$ one pool is empty, and for $K\ge4$ use $LR\le K^2/4$. For $K\ge4$ the conditional variance is
$$
 W:=\mathrm{Var}(C'\mid L,R)
 =\frac{2LR(L-1)(R-1)}{(K-1)^2(K-3)}
 \le \frac K8+\frac12.
 \tag{3}
$$
The second factorial moment counts ordered pairs of disjoint crossing edges and equals $L(L-1)R(R-1)/[(K-1)(K-3)]$, giving the formula. The maximum at fixed $K$ is at equal pools, since $LR$ and $(L-1)(R-1)=LR-K+1$ then are maximal, with empty pools giving zero variance. After substitution the inequality is equivalent to $3w^3+19w^2+33w+8\ge0$ for $w=K-4$. For $K=0,2$ the variance is zero.

## 2. A large-mean estimate with explicit constants

Assume $\mu\ge100$. All terminating decimals in this proof are exact rationals. Independence and (1) imply
$$
 \mathbb E K=4\mu,\qquad \mathrm{Var} K=\mathbb E D^2=4v,\qquad
 \mathbb E D^4\le48\mu^2+32\mu+36v^2.
$$
The last coefficient is $6\binom42$ by expanding the fourth power of a sum of independent centered variables with signs. Also
$$
 \Pr(K<2.4\mu)\le e^{-0.16\mu}.
 \tag{4}
$$
Use Markov's inequality with $e^{-K/5}$ and the third bound of (1) for the four copies, noting $e^{-2/5}\le1-2/5+(2/5)^2/2$.

Write $h(r)=0.53+0.40r^2$ and $s(r)=h(r)+0.12$. On the small-$K$ event use $H\le K/4$ and on the complement use the denominator in $H$. Thus
$$
 \mathbb E H^2
 \le 0.36\mu^2 e^{-0.16\mu}
      +\frac{48+32/\mu+36r^2}{16(2.4)^2}\le h(r).
 \tag{5}
$$
Here $\mu^2 e^{-0.16\mu}$ decreases on this range and $e^{16}>8\,000\,000$ by its Taylor sum through degree 40. Since $H,B\ge0$ and $B\le1/3$, $\mathbb E(B-H)^2\le s(r)$.

The exact identity $\mathbb E(KH)=v$ yields by Cauchy–Schwarz
$$
 \left|\mathbb E H-\frac r4\right|
 \le\frac{\sqrt{v\,\mathbb E H^2}}{2\mu}
 \le\frac{\sqrt{r h(r)}}{2\sqrt\mu}.
 \tag{6}
$$
On $K\ge2.4\mu$, $B\ge LR/K^2=1/4-D^2/(4K^2)$. Consequently
$$
 \mathbb E B\ge\frac14-\frac14 e^{-0.16\mu}
                      -\frac{v}{(2.4\mu)^2}
 \ge0.24999-0.002r .
$$
Equations (2) and (6) give the lower drift
$$
 \mu'-\mu\ge d(r):=0.24999-0.002r-r/4-\sqrt{r h(r)}/20.
 \tag{7}
$$
This is decreasing on $[0,2]$. We have $d(2)>-0.4$ and $d(0.82)>0.002$. In particular $\mu'\ge0.996\mu$.

The total variance identity, (2), (3), and the triangle inequality for standard deviations now imply
$$
 v'\le\mu/2+1/2+\left(\sqrt v/2+\sqrt{s(r)}\right)^2,
$$
hence
$$
 r'=\frac{v'}{\mu'}\le
 \frac{0.505+r/4+\sqrt{r s(r)}/10+s(r)/100}{0.996}.
 \tag{8}
$$
The right side increases with $r$. Substitution at the following rational bounds maps each strictly below the next:
$$
 2\ \longrightarrow\ 1.25\ \longrightarrow\ 1\ \longrightarrow\
 0.9\ \longrightarrow\ 0.84\ \longrightarrow\ 0.82\
 \longrightarrow\ 0.82 .
$$
All inequalities (5)–(8) involving numerical constants are checked by squaring positive rationals in the function named bootstrap in [check.py](check.py). Thus from any generation with $\mu\ge110$ we may take five steps, losing less than $5(0.4)=2$ in the mean, and reach $r\le0.82$. From then on this bound persists and the mean increases by at least $0.002$ per generation.

## 3. Reaching the required mean from the minimal input

We give a finite certificate that
$$
 \mu_{1300}\ge\frac{116282590}{1048576}>110
 \tag{9}
$$
for every allowed $A$. This is a one-sided computation. In particular errors accumulated over the 1,300 generations do not need a stability estimate.

**Order preservation.** We use the same-color deletion argument of [Lefevere and Madrid, p. 13](https://arxiv.org/pdf/2612.17868v1#page=13). Increasing either even pool size by two can only increase the matching count in stochastic order. In a uniform matching of the enlarged pools remove the two new same-side endpoints. If they were paired to one another, just remove their edge. Otherwise join their former partners to one another. The remaining matching is uniform by permutation symmetry of the remaining labels. In this removal the number of crossings decreases by two if both former partners were on the opposite side, and is unchanged otherwise. This proves the order claim. Independent copies of a stochastically smaller input can be coupled coordinatewise with the four true inputs, so the whole distributional recursion preserves stochastic order. We may start the lower calculation at $A=2$.

**Integer recursion.** In this section only, count half-crossings, $X=C/2$. Store a probability law on $0,\ldots,70$ as integer masses $w_i$ divided by $P=2^{20}$. Start with $w_1=P$. For any nonnegative integer random variable, rounding each probability $\Pr(X\ge k)$ down to a multiple of $1/P$ for positive $k$, and setting tails above any chosen cap to zero, gives a stochastically smaller law. The rounded tails are nonincreasing. Their successive differences, starting with tail one at zero, give the new probabilities.

1. Convolve $w$ with itself. At each $k=1,\ldots,140$ replace the upper tail of the sum by its downward rounding. Write $p_i/P$ for the resulting pooled probabilities. Use two independent copies.
2. For pooled values $i,j$ the actual pools have $2i,2j$ endpoints. There are $T=(2i+2j-1)!!$ perfect matchings. Write $N_k$ for the number with $2k$ crossings. The formulas
$$
 N_0=(2i-1)!!(2j-1)!!,\qquad
 N_k=N_{k-1}\frac{4(i-k+1)(j-k+1)}{2k(2k-1)}
$$
follow by choosing $2k$ endpoints on each side, bijecting them, and matching the remaining endpoints separately. Here $(-1)!!=1$. For $k=1,\ldots,70$ take
$$
 t_{ijk}=\left\lfloor \frac P T\sum_{\ell\ge k}N_\ell\right\rfloor.
$$
3. The next law has integer upper tails
$$
 b_k=\left\lfloor P^{-2}\sum_{i,j}p_i p_j t_{ijk}\right\rfloor
 \quad(1\le k\le70),
$$
and zero beyond the cap. Convert to integer masses by differences and repeat.

All three operations preserve a stochastic lower bound by the coupling and the downward roundings. The lower mean in physical units is $2\sum_k b_k/P$. The [verifier](check.py) implements these steps using unbounded integers. To sum the 70 numerators at once, it stores each vector $(t_{ijk})_k$ as digits in base $2^{61}$. At every digit the sum is at most $P^3=2^{60}$, so there is no carry. The two off-diagonal symmetric contributions are added together. It verifies the divisibility in the matching counts, total masses and nonnegativity. The [recorded output](check_output.txt) gives (9). Run the script with Python 3.9 or newer, with no external packages.

## 4. Asymptotic drift

By (9) and Section 2, $\mu_n\to\infty$ and $\mu_n$ is bounded below by a positive multiple of $n$ for large $n$. Equation (2) also gives $\mu_n\le A+n/3$.

Since $r\le2$, (5) gives a bounded second moment for $B-H$. Both the lower estimate on $\mathbb E B$ before numerical relaxation and the upper estimate $B\le K/[4(K-1)]$ on $K\ge2.4\mu$, together with (4), give $\mathbb E B=1/4+O(1/\mu)$. From (6) we have
$$
 \mu'-\mu=\frac14-\frac{v}{4\mu}+O(\mu^{-1/2}).
 \tag{10}
$$
For the conditional variance there is a uniform estimate
$$
 W=\frac K8+O(1+H).
$$
Indeed for $K\ge4$ the exact expression (3) equals
$$
 \frac K8\left(1-\frac{D^2}{K^2}\right)^2
       \frac{K^3}{(K-1)^2(K-3)}
       -\frac{2LR}{(K-1)(K-3)}.
$$
The rational factor is $1+O(1/K)$, the last term is bounded, and the loss from the squared factor is $O(D^2/K)$. The cases $K=0,2$ satisfy the estimate directly. Therefore $\mathbb E W=\mu/2+O(1)$. In (2) the covariance of $K/4$ with $B-H$ is $O(\sqrt\mu)$, while $\mathrm{Var}(K/4)=v/4$. We obtain
$$
 v'=\mu/2+v/4+O(\sqrt\mu).
$$
Subtracting $2\mu'/3$ and using (10) shows that $v-2\mu/3$ obeys a recursion with multiplier $1/4$ and error $O(\sqrt\mu)$. Summing the geometric weights, using $\mu_n=O_A(n)$, gives $v_n-2\mu_n/3=O_A(\sqrt n)$. The linear lower bound on $\mu_n$ now turns (10) into $\mu_{n+1}-\mu_n=1/12+O_A(n^{-1/2})$. Summation proves both claims.
