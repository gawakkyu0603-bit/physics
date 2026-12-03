# PC-277. A one-party neighborhood where general POVMs cannot improve CGLMP

**Yohtaro Soga · Independent researcher · 3 December 2026**

Fix $d\ge2$, all four measurements with $d$ labeled outcomes on $\mathbb C^d$, and the state $\Phi_d=d^{-1/2}\sum_j|jj\rangle$. Use the four residue costs in the official statement, with the shift $-1$ in $B_0-A_1-1$. Smaller values of their sum $S$ give stronger violation. Let $S_F$ denote the standard Fourier-phase value. For measurements $E,P$ define
$$
 D(E,P)=\max_{\rho}\tfrac12\sum_i|\operatorname{Tr}\rho(E_i-P_i)|
       =\max_{T\subseteq[d]}\left\|\sum_{i\in T}(E_i-P_i)\right\|_\infty .
$$
The second equality follows by maximizing classical total variation over subsets and using the complementary subset to switch the sign.

**Theorem.** Suppose, in a common local frame preserving $\Phi_d$, the two settings of just one party are individually at distance at most
$$
 r_d=\frac{\sqrt d}{128(d-1)^2}
$$
from that party's two standard Fourier-phase measurements. Then $S\ge S_F$ for every pair of $d$-outcome POVMs of the other party. Equality holds only for a standard Fourier-phase strategy up to the joint unitary freedom in the known projective classification. The same conclusions hold if the pair of settings of that one party lies in the convex hull of those neighborhoods over all common frames.

The premise involves the **two settings of only one party**. No assumption on ranks, invertibility, projective simulability, or proximity to the Fourier bases is made about the opposite party. The radius is sufficient; it is not claimed sharp. For example, $r_9=3/8192$. The global unrestricted-POVM problem in general dimension remains open.

## 1. Exact one-sided dual certificate

Transpose Bob's effects when working in one common copy of $\mathbb C^d$, so $p(a,b|x,y)=d^{-1}\operatorname{Tr}(A^x_a(B^y_b)^T)$. For $s\in\mathbb R$ let $v_s(j)=d^{-1/2}e^{2\pi ijs/d}$, $W_s=\operatorname{diag}(e^{2\pi ijs/d})_{j=0}^{d-1}$, $P_s=|v_s\rangle\langle v_s|$. In the order $A_0,B_0^T,A_1,B_1^T$, the four standard phases are $s=0,-1/4,1/2,1/4$; effect $a$ is $P_{a+s}$.

Fix the opposite party in the standard frame. For each setting being optimized let $C_a$ be its Hermitian cost so its contribution to $dS$ is $\sum_a\operatorname{Tr} C_a E_a$. For example $C_a=\sum_b([a-b]_dP_{b-1/4}+[b-a]_dP_{b+1/4})$ for Alice's first setting. All four one-setting cost lists are
$$
 C_a=W_{a+s}H W_{a+s}^\dagger,\quad H_{jj}=d-1,\qquad
 H_{jk}=-h_{jk},\quad h_{jk}=\frac1{2\cos(\pi(j-k)/(2d))}\quad(j\ne k).
$$
For verification, set $\theta=2\pi(j-k)/d,\ z=e^{i\theta}\ne1$. The identity $\sum_{b=0}^{d-1}b z^b=-d/(1-z)$ gives the following numerators after factoring the outcome phase $e^{ia\theta}$ and the common denominator $1-z$. The powers in this table mean $e^{it\theta}$, with the signed difference $j-k$.

| Setting | Numerator |
|---|---|
| $A_0$ | $z^{3/4}-z^{1/4}$ |
| $B_0^T$ | $z^{1/2}-1$ |
| $A_1$ | $z^{5/4}-z^{3/4}$ |
| $B_1^T$ | $z-z^{1/2}$ |

Let $Y_0$ be diagonal with entries the row sums of $H$. Then $L_a=C_a-Y_0$ is a unitary conjugate of the complete-graph Laplacian weighted by $h_{jk}$. In particular, with $g=d/2,\ M=d(d-1)$,
$$
 g(I-P_{a+s})\ \preceq\ L_a\ \preceq\ M(I-P_{a+s}),\qquad L_aP_{a+s}=0. \tag{1}
$$
Indeed $h_{jk}\ge1/2$, giving the lower bound using the unit-weight complete graph. The bound $\sin(\pi/(2d))\ge1/d$ yields $h_{jk}\le d/2$; twice the maximum weighted row degree is at most $M$. Thus any POVM incurs one-setting cost excess at least $g\sum_a\operatorname{Tr}[(I-P_{a+s})E_a]$ in the unnormalized objective. This gives the unique best response to the standard opposite settings even at unrestricted rank.

## 2. The best response remains projective under finite cost perturbations

Abbreviate $P_{a+s}$ by $P_a$ for one setting. Let $C'_a=C_a+\Delta_a$ with $\max_a\|\Delta_a\|_\infty\le\epsilon\le1/8$. The minimizing POVM is a unique rank-one projective measurement $\Pi=(\Pi_a)$ and
$$
 D(\Pi,P)\le4\epsilon/\sqrt d . \tag{2}
$$

First minimize over ordered rank-one PVMs. This compact problem attains a minimum at some $\Pi_a=|v_a\rangle\langle v_a|$. Put $\ell_a=1-\operatorname{Tr}P_a\Pi_a,\ \ell=\sum_a\ell_a$. By comparison with $P$, the gap (1), and $\|\Pi_a-P_a\|_1=2\sqrt{\ell_a}$,
$$
 g\ell\le R:=\sum_a\operatorname{Tr}L_a\Pi_a
   \le 2\epsilon\sum_a\sqrt{\ell_a}\le2\epsilon\sqrt{d\ell}.
$$
Hence $\sqrt\ell\le4\epsilon/\sqrt d$ and $R\le8\epsilon^2$, also when $\ell=0$. For a subset of outcomes $T$, the two subset projectors have equal rank. The norm of their difference is the sine of the largest principal angle, bounded by $\sqrt{\operatorname{Tr}[(I-P_T)\Pi_T]}\le\sqrt{\ell}$. Here $P_T=\sum_{a\in T}P_a$, with the same convention for $\Pi_T$. This proves the claimed measurement distance.

It remains to compare against arbitrary POVMs. Stationarity under simultaneous unitary variations of the ordered PVM yields $\sum_a[\Pi_a,C'_a]=0$. Thus $Y=\sum_a C'_a\Pi_a$ is Hermitian and $(C'_a-Y)\Pi_a=0$. In the orthonormal basis $(v_a)$, column $a$ of $Y-Y_0$ is $(\Delta_a+L_a)v_a$. The operator norm is bounded by the Frobenius norm, and (1) gives $L_a^2\preceq M L_a$. Therefore
$$
 \|Y-Y_0\|_\infty\le \sqrt d\,\epsilon+\sqrt{M R}
 \le (\sqrt d+\sqrt{8M})\epsilon .
$$
Each $C'_a-Y$ differs from $L_a$ by at most $(1+\sqrt d+\sqrt{8d(d-1)})\epsilon<d/2$. For $d\ge3$ use $1+\sqrt d\le d$ and $\sqrt{8d(d-1)}<3d$; for $d=2$ the coefficient is $1+\sqrt2+4<8$. The second eigenvalue in increasing order is consequently strictly positive. Since $v_a$ lies in the kernel, $C'_a-Y$ is positive semidefinite with exactly this one-dimensional kernel. For any POVM the cost is bounded below by $\operatorname{Tr}Y$; $\Pi$ attains the bound. Any other minimizer must have each effect supported on the same labeled one-dimensional kernel. Completeness forces its effects to be exactly $\Pi_a$. This proves (2).

## 3. Two successive unilateral optimizations

If each of the fixed party's two measurements has distance at most $t$ from its standard counterpart, every cost $C_a$ on the opposite side changes by at most $2(d-1)t$ in operator norm. Indeed, on any state the shift of the expectation of a classical residue in $[0,d-1]$ is at most its range times the total-variation distance. Two terms occur in each cost. Transposition preserves this distance.

Suppose Bob is within $r_d$. Optimize Alice, one setting at a time. Now $\epsilon_A\le2(d-1) r_d\le1/8$, so both new Alice measurements are rank-one PVMs and each is within $4\epsilon_A/\sqrt d$ of the standard one. Holding these Alice settings fixed, the cost perturbation for Bob is bounded by
$$
 \epsilon_B\le 2(d-1)\frac{4\epsilon_A}{\sqrt d}
       \le \frac{16(d-1)^2r_d}{\sqrt d}=\frac18 .
$$
Bob's best responses too are unique rank-one PVMs, so the resulting joint strategy is projective. Each change can only decrease $S$, and the known all-dimensional projective theorem bounds the resulting $S$ below by $S_F$. If the starting value was $S_F$, neither change can improve it. Uniqueness of each best response forces the actual starting measurements to equal the resulting projectors. The existing projective equality classification then applies. The table in §1 ensures exactly the same proof if Alice is the only party assumed close to the standard pair.

Finally a convex mixture of permissible pairs of settings of the fixed party gives the same mixture of their joint scores against any fixed opposite strategy. At equality every positive-weight branch must give equality. Any one such branch fixes the opposite strategy to be projectively equivalent to the standard one. Its best responses are unique by §1 in that frame. This forces every positive-weight branch, and hence the mixture, to have that same standard response. Finite mixtures suffice in this finite-dimensional convex hull. This extends the conclusion to correlated classical randomization of the two settings on the fixed side.

The projective value and its equality classification used in §3, as well as the existing unrestricted small-dimensional results, are attributed in [the literature comparison](literature.md).
