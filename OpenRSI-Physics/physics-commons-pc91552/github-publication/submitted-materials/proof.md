# The unrestricted grating floor from ordered correlations

**PC-91552, [question 15692](https://github.com/OpenRSI-Foundation/physics-commons/issues/15692).** Take the normalized circle measure $dx/(2\pi)$, write $\langle f,g\rangle=\int f\overline g\,dx/(2\pi)$, and let $Tf(x)=e^{-ix}f(x)$. All logarithms are natural.

**Theorem.** For any ordered list of $N\ge2$ measurable unimodular functions $v_0,\ldots,v_{N-1}$ on this circle,
$$
 m^2:=\min_{i>j}|\langle Tv_i,v_j\rangle|^2
 \le\frac1{\pi^2}+\frac{330000^2}{(\log N)^2}.                     \tag{1}
$$
The constant is deliberately loose. Taking $N=\lfloor R\rfloor+1$ and $v_j(x)=e^{ijh(x)}$ gives $\langle Tv_i,v_j\rangle=A_h(i-j)$ for the question's amplitude. These positive integer differences belong to $[1,R]$, and $\log N\ge\log R$. Hence for every $R>1$,
$$
 E(R)=\sup_h\min_{1\le u\le R}|A_h(u)|^2
 \le\frac1{\pi^2}+\frac{330000^2}{(\log R)^2}.
$$
The upper bound does not require the delay range restriction or any condition on the output phase. Together with the one-wave continuous-band lower construction of Xinglang Zhang and Zhiqing Cui in [their fixed note, §§1–2](https://github.com/DelicateNorman/broadband-relief-grating-floor/blob/ecdc6fcdf96745c3bd45617cf062783f4609d1a9/proof.md), this gives $E(R)-1/\pi^2=\Theta((\log R)^{-2})$. Their §§3–4 establish the unrestricted limit and an upper rate for the affine-phase projection. Only the last sharpness implication here uses a previous bound.

The proof increases the squared norm of a subset mean. Pairing an upper half with a lower half respects the order, while a scalar partition controls the bias this creates in a squared modulus. The cost in log cardinality depends on the entropy of that partition. Its scalar functional varies slowly when the subset mean changes little, allowing the cost of successive partitions to be added without a logarithmic loss.

## 1. A deficit determined by a mean

Assume $\delta=m^2-1/\pi^2>0$, so $\delta<1$. On a nonempty ordered subset $S$ of size $n$ write
$$
 \alpha=\mathbb E_S v_i,\qquad P=P(S)=\|\alpha\|^2,\qquad
 \beta=\langle T\alpha,\alpha\rangle,\qquad
 \nu(S)=\sup_{\|z\|=1}\mathbb E_S|\langle v_i-\alpha,z\rangle|^2.
$$
Here $\mathbb E_S$ uses the uniform index distribution. Subscripts on $\alpha,\beta$ will indicate the subset if needed. A maximizing direction for $\nu$ exists by finite rank. If $\nu=0$, use any unit vector.

Pointwise $|\alpha|^2\in[0,1]$ with integral $P$. Rotate $\beta$ to its absolute value, so the integrand for the real part is a translated cosine times $|\alpha|^2$. Replacing the weight by the indicator of the arc of measure $P$ centered at the cosine maximum increases the integral weakly, as seen by first subtracting $\cos(\pi P)$ from the cosine. Thus $|\beta|\le\sin(\pi P)/\pi$. Using $\sin(\pi t)\ge2t$ on $[0,1/2]$ yields
$$
 m^2-|\beta|^2\ge\delta+\frac4{\pi^2}(P-1/2)^2.                     \tag{2}
$$

## 2. A partition forcing an increase on average

Suppose $0<d\le1$, $m^2-|\beta|^2\ge d$ and $n\ge272/d^2$. Put $u_i=v_i-\alpha$ and
$$
 B_i=\langle Tu_i,\alpha\rangle,\quad C_i=\langle T\alpha,u_i\rangle,\quad
 g_S(i)=\operatorname{Re}[\overline\beta(B_i-C_i)].
$$
Replacing $u_i$ by $v_i$ in the difference changes nothing, so $|g_S(i)|\le2$.

* Bin the values of $g_S$ by intervals of width $d/8$, using the floor of the value divided by the width. There are at most $34/d$ occupied bins. In each bin form an upper and a lower half of equal size in index order, setting aside the middle singleton for an odd size. Call all resulting nonempty sets, including these singletons, cells $H$.
* In each $H$ take a maximizing unit direction $z_H$ for $\nu(H)$. Bin the real and imaginary coordinates of $\langle v_i,z_H\rangle$ separately at width $\sqrt d/32$. The resulting nonempty subsets of each cell are the children $J$ of $S$.

Each coordinate lies in $[-1,1]$, hence there are at most $3(34/d)(66/\sqrt d)^2<2^{19}/d^2$ children. Write $q_H=|H|/n$, $p_J=|J|/n$ and
$$
 G_0=\sum_H q_H\|\alpha_H-\alpha\|^2,\qquad
 G=\sum_J p_J\|\alpha_J-\alpha\|^2=\sum_Jp_J P(J)-P,\qquad
 V=G_0+\sum_H q_H\nu(H).
$$
Variance decomposition first bounds $\nu(S)\le V$. In each cell decompose the variance along $z_H$ a second time. The squared diameter of a grid square is $d/512$, and the between-child variance in this direction is at most the full between-child variance within $H$. Consequently
$$
 G_0\le G,\qquad \nu(S)\le V\le G+d/512.                           \tag{3}
$$

We claim
$$
 G\ge d/64.                                                       \tag{4}
$$
Within each bin give its pair of nonempty halves their combined probability mass, drawing $i$ uniformly from the upper half and $j$ independently from the lower half. Give each leftover singleton mass $1/n$ and take $i=j$ there. Then $i\ge j$ with tie probability at most $34/(nd)\le d/8$. The average of the two marginals is uniform on $S$, so either marginal is dominated by twice the uniform law.

Write $Z_{ij}=\langle Tu_i,u_j\rangle$. The correlation expands as $\beta+B_i+C_j+Z_{ij}$. The identity
$$
 2\operatorname{Re}[\overline\beta(B_i+C_j)]
 =\operatorname{Re}[\overline\beta(B_i+C_i+B_j+C_j)]+g_S(i)-g_S(j)
$$
bounds the expected linear term on the left by $d/8$. The first term on the right averages to zero, and $i,j$ are in the same bin. Conditional independence within each cell pair gives $|\mathbb E Z_{ij}|\le G_0$ by bounding a product of norms by the mean of their squares. Also
$$
 \mathbb E(|B_i|^2+|C_j|^2)\le4\nu(S),\qquad
 \mathbb E|Z_{ij}|^2\le8V.
$$
Indeed, given the cell pair and $j$, averaging over $i$ in its cell $H$ gives at most $\|u_j\|^2(\nu(H)+\|\alpha_H-\alpha\|^2)$ for the last second moment. Use $\|u_j\|\le2$ and the doubled marginal bound.

Squaring the expansion, bounding $|\beta|\le1$ and using $|a+b+c|^2\le3(|a|^2+|b|^2+|c|^2)$ now give
$$
 \begin{aligned}
 m^2-d/8
 &\le\mathbb E|\langle Tv_i,v_j\rangle|^2\\
 &\le|\beta|^2+d/8+2G_0+3(4\nu(S)+8V)\\
 &\le|\beta|^2+d/8+38G+36d/512 .
 \end{aligned}
$$
The first line uses $m^2\le1$ and the tie probability. Since $1-1/4-36/512>38/64$, this proves (4).

## 3. Entropy of a repeated refinement

Suppose $S$ itself was a child of $S_0$ using the same $d$. Write $\alpha_0,\beta_0$ for its parent's means and $e=\|\alpha-\alpha_0\|^2$. Let $\mathcal H=-\sum_J p_J\log p_J$ be the entropy of the children of $S$. We prove
$$
 \mathcal H\le40+e/d+3G/d.                                       \tag{5}
$$
For a finite-valued real variable $Y$ and width $h>0$,
$$
 H(\lfloor Y/h\rfloor)\le\log[15(1+\operatorname{Var}(Y)/h^2)].
$$
Indeed, compare its bin probabilities to the distribution proportional to $(1+(k-k_0)^2)^{-1}$ on the integers with $k_0=\lfloor\mathbb EY/h\rfloor$. Its normalizing sum is at most $1+\pi<5$ by integral comparison. Jensen's inequality for the log of the ratio of comparison probability to actual probability bounds entropy by cross entropy. Apply Jensen again and use $|k-k_0|\le1+|Y-\mathbb E Y|/h$.

All of $S$ lies in one bin of $g_{S_0}$. Moreover $g_S-g_{S_0}$ is a real linear functional of $v_i$ of norm at most
$2(|\beta-\beta_0|+\|\alpha-\alpha_0\|)\le6\sqrt e$,
by expanding the two terms with $v_i$ in place of $u_i$. A real linear functional is the real part of a complex inner product with a vector of the same norm. Hence the variance of the difference on $S$ is at most $36e\nu(S)$. It follows that
$$
 \operatorname{Var}_S g_S\le d^2/32+72 e V.
$$
The scalar bin entropy is at most $\log[15(3+4608(e/d)(V/d))]$, which by (3) is at most $\log[15\cdot4608(1+e/d)(1+G/d)]$. The ordered split adds at most $\log 3$. Conditionally on $H$, the coordinate entropies together are at most $2\log[15(1+1024\nu(H)/d)]$. Averaging these bounds and using concavity of the logarithm gives at most $2\log[15\cdot1024(1+G/d)]$ by (3). The entropy chain rule and $\log(1+x)\le x$ give (5), since $15\cdot4608\cdot3\cdot(15\cdot1024)^2<\exp(40)$.

## 4. Selecting a child

During repeated partitions at fixed $d$, use $Q=P-e/4$ and set $e=0$ for the first set. For a child $J$ use $e_J=\|\alpha_J-\alpha\|^2$ and $Q_J=P(J)-e_J/4$. Always $-1\le Q\le1$. The mean increase is $3G/4+e/4$. Except at the first step, (4) and (5) give
$$
 d(1+\mathcal H)\le2627G+e.
$$
Thus the mean of
$$
 Q_J-Q-\frac d{8192}(1+\log(1/p_J))
$$
is greater than $G/3$. Discard children with $p_J<2^{-30}d^3$. Their total mass is at most $2^{-11}d$ by the child count. Since the displayed expression is at most 2, the loss in this mean is at most $2^{-10}d\le G/16$. We may choose a remaining child with
$$
 Q_J-Q\ge\frac d{8192}(1+\log(1/p_J)).                            \tag{6}
$$
For the first step, the same argument with the logarithmic penalty omitted gives a remaining child with $Q_J\ge Q$. Every chosen child satisfies
$$
 \log(1/p_J)\le30\log2+3\log(1/d).                                \tag{7}
$$

## 5. Traversing the range of the mean

Process successive intervals $[a,b]$ from left to right covering $[0,1]$. Start with all indices. At the start of each interval $P\ge a$. Skip it if $P\ge b$. Otherwise reset $Q=P$ and use a fixed $d$ no greater than the right side of (2) throughout $[a,b]$. Keep selecting children until $P\ge b$ or the size falls below $272/d^2$. Before exit, $P\ge Q\ge a$, so this choice of $d$ remains valid. Each step strictly reduces the set size by the ordered split.

If the size is too small to take a required step, charge the remaining log size at most $\log272+2\log(1/d)$ and end the whole process. If all intervals are crossed, $P=1$. Then all remaining vectors agree by zero variance, forcing size one because $\langle Tv_i,v_i\rangle=0$ and $m^2>0$.

The sum of log size losses, with the terminal log size included, equals $\log N$. In a given interval the first and last steps cost at most twice (7). All other steps cost at most $8192(b-a)/d$ together by (6), since $Q$ is nondecreasing and below $b$ before the last step. Including the possible terminal charge, the interval therefore costs at most
$$
 8192(b-a)/d+60\log2+\log272+8\log(1/d).                           \tag{8}
$$

Let $s_j=2^{-j}$ for $j\ge1$ and let $L$ be the first index with $s_L\le\sqrt\delta$. Use a central interval $|P-1/2|\le s_L$ with $d=s_L^2$. On each side use the intervals with distances $[s_{j+1},s_j]$ from $1/2$, $1\le j<L$, taking $d=s_{j+1}^2/4$ since $4/\pi^2>1/4$. These choices obey (2). With $s=s_L$ at the center and $s=s_{j+1}$ elsewhere, (8) is less than $33000/s$ in either case, using $\log(1/s)\le1/s$. Summing the geometric series yields
$$
 \log N\le33000\left(\frac1{s_L}+2\sum_{j=1}^{L-1}\frac1{s_{j+1}}\right)
 \le\frac{165000}{s_L}\le\frac{330000}{\sqrt\delta}.
$$
Here $s_L\ge\sqrt\delta/2$ also when $L=1$. This proves (1).

