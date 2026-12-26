# A fixed dimension prefactor for five-level catalytic work extraction

**Yohtaro Soga** (Independent researcher)

## Result

For [Physics Commons PC-90984 (PC-090984)](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850), **the correction converges**.
Use $H=\operatorname{diag}(0,1,1,1,1)$ and $\rho=\operatorname{diag}(1,1,1,1,0)/4$.
Let $G_D$ maximize the final ground probability under a joint unitary on the input $\rho\otimes\sigma$, with an arbitrary $D$-dimensional machine state $\sigma$ that is returned exactly as a marginal. The machine Hamiltonian vanishes. Correlations are allowed and there are no extra systems. The unitary need not commute with the total Hamiltonian.

**Theorem.** Put $\beta=\log 2$, $C=\pi^2\beta/4$, with natural logs. There is a real $b$ such that

$$
\sqrt{\frac{C}{1/2-G_D}}=\log D+b+o(1).
$$

Consequently $D_{\min}(\epsilon)\exp(-\sqrt{C/\epsilon})\to e^{-b}$.
Equation (18) below gives an integral characterization of $b$.

The starting points are the finite sorting argument and the oscillatory counting bound of Xinglang Zhang and Zhiqing Cui, [*The size of a catalyst for nearly optimal work extraction*](https://github.com/DelicateNorman/catalytic-work-dimension/blob/00a30ffb6bd9e676aab517c9411a2275cae191a8/proof.pdf), Sections 2–6 and 8. We include the needed arguments with the score normalized to $\pm1$. Their bound on the correction leaves open whether a lattice effect persists. We study the error made when groups of four slots are replaced by their averages. At each nonzero lattice frequency, two nearby complex zeros give separate constraints on the two ends of the sorted list. These determine the growth needed for a comparison argument on integer ranks.

## 1. Finite equations

Take $h=(1,-1,-1,-1,-1)$ and write $-\delta=2G_D-1$. Here $\beta=\log 2$ is half the inverse Gibbs temperature. The maximum exists by compactness. The identity unitary gives $\delta\le 1/2$. To see strict positivity, let $\tau$ be the system output and $q=\operatorname{diag}(1/2,1/8,1/8,1/8,1/8)$. With $p$ the ground probability, the sum of relative entropy $D(\tau\Vert q)$ and final mutual information is $\beta(1-2p)$, by entropy preservation and exact marginal return. Equality to zero requires output $q\otimes\sigma$, impossible by rank.

For a decreasing (weakly ordered) real vector $v$ of length $D$, sort the $5D$ slots $v_i+h_j$ in decreasing order. Write $Tv$ for the means of the first $D$ consecutive groups of four. Then

$$
\min_i((Tv)_i-v_i)\le -\delta\le \max_i((Tv)_i-v_i). \tag{1}
$$

Indeed, choose the machine eigenbasis in decreasing order of its eigenvalues $c_i$. Add the diagonal machine potential $v$ to the system score. Trace rearrangement bounds the joint expectation above by $\sum_i c_i(Tv)_i$ because the input eigenvalues are $c_i/4$ four times each, plus zeros. Subtract the unchanged machine expectation. For the other bound send the four occupied input slots of label $i$ to group $i$ by a permutation and extend to the remaining slots. Take the diagonal machine probabilities to be a stationary law for the stochastic matrix whose row $i$ counts the destination labels of group $i$ with weights $1/4$. This returns the entire marginal and the potential change averages to zero.

There exists a decreasing $v$ with $Tv=v-\delta\mathbf 1$. In fact $v=T(\alpha v)$ for $0<\alpha<1$ has a unique solution by contraction in the sup norm, since sorting and averaging are nonexpansive. It satisfies $\|v\|_\infty\le(1-\alpha)^{-1}$. For $D>1$, selecting four slots per label and replacing one slot of label $D$ by a fifth of label $1$ gives

$$
(1-\alpha)\bar v\ge -1+\alpha(v_1-v_D)/(4D),
$$

where $\bar v$ denotes the mean. Thus at fixed $D$ the span stays bounded as $\alpha\uparrow1$, also trivially for $D=1$. Subtract $v_1\mathbf1$ and take a convergent subsequence, including the scalar $(1-\alpha)v_1$. Translation equivariance gives an additive eigenvector and (1) identifies its eigenvalue.

Normalize $v_1=0$, write $x_i=-v_i$, $t=x_D$, and put $F(i)=-\sum_{a=1}^i x_a$, including $F(0)=0$. Summing the top $4i$ slots gives

$$
F(i)-i\delta=
\max_{\substack{0\le k_j\le D,\ k_j\in\mathbb Z\\ \sum_j k_j=4i}}
\frac14\sum_{j=1}^5\big(F(k_j)+h_j k_j\big).
\tag{2}
$$

Equivalently the increasing list of $x_i-h_j-\delta$, averaged in successive fours through rank $4D$, has group means $x_1,\ldots,x_D$.

## 2. A coarse bound fixing the first oscillation

We will only need the upper estimate

$$
\delta\le \frac{1+o(1)}{2\beta}
\left(\frac{2\pi\beta}{\log D}\right)^2 .
\tag{3}
$$

Define $K_d f(x)=\tfrac14 f(x+1+d)+f(x-1+d)$. Its exponential multiplier minus one is

$$
M_d(s)=e^{ds}\cosh(s-\beta)-1 .
\tag{4}
$$

For each fixed integer $n$ let $s_n=\beta+2\pi i n$. As $d\downarrow0$ there are two zeros

$$
s_{n,\pm}=s_n\pm i\sqrt{2s_n}\sqrt d+O_n(d).
\tag{5}
$$

Indeed set $d=u^2$, $s=s_n+uw$ and divide $M_{u^2}(s)$ by $u^2$. At $u=0$ the analytic extension is $s_n+w^2/2$, with two simple roots. The analytic implicit function theorem gives (5). For $n=0$ choose the upper root $a+ik$. The branches are conjugate and exchanged by $u\mapsto-u$, so

$$
a=\beta+O(d),\qquad k=\sqrt{2\beta d}+O(d^{3/2}).
\tag{6}
$$

In particular we can prescribe small $k>0$ and solve for $d$.

For (3) choose $L=(\log D)/(2\beta)$, $k=\pi/L$ and the corresponding $d$. Let $P(x)=c e^{ax}\sin(kx)/k$, so $K_dP=P$. Its first positive maximum is at $x_*=L-\arctan(k/a)/k$. Choose $c>0$ so $N=P+5$ satisfies $N(x_*)=D$. Since $x_*=L-1/\beta+o(1)$ and $aL=\beta L+o(1)$, $c\to\infty$. For large $D$, $N$ increases strictly from $-1/2$ to $x_*$, is negative on $[-5/2,-1/2]$, and stays at most $D$ on $[x_*,x_*+2]$. These follow from the derivative of $P$ and the local $C^1$ limit $P(x)/c\to x2^x$.

Take $y_i\in[-1/2,x_*]$ with $N(y_i)=i$, $1\le i\le D$. For $z\in[-5/2,x_*+2]$ at least $\lfloor N(z)\rfloor$ of the $y_i$ are at most $z$. Hence at least

$$
\sum_{j=1}^5\lfloor N(y_i+h_j+d)\rfloor
\ \ge\ 4(i-5)+25-5=4i
$$

slots for the potential $-y$ are at least $-y_i-d$. By (1), $\delta\le d$, proving (3) using (6).

## 3. A nonnegative error and its two ends

Return to the exact finite solution of Section 1 and set

$$
S_D(x)=\sum_{i=1}^D (x-x_i)_+,\qquad E_D=K_\delta S_D-S_D .
\tag{7}
$$

Then $E_D\ge0$. Indeed $K_\delta S_D$ is the sum of the hinge functions at all the sorted slot positions $x_i-h_j-\delta$, divided by four. Convexity gives the inequality group by group, and the last $D$ slots are extra.

The error has the following bounds, uniform in $D$.

* For $x\le t$, $E_D(x)\le3$, and $E_D(x)=0$ for $x<-2$. On $[-1/2,0]$, $E_D(x)\ge1/8$.
* For $z\ge0$, $E_D(t+z)/D$ is bounded by a constant times $1+z$, and is at least $(z-3)/4$.

To prove the first assertion, consecutive $x_i$ have gaps at most four. For $i<D$, at least $5i\ge4i+1$ slots are at most $x_i+1-\delta$, and at least $5(i+1)$ are at most $x_{i+1}+1-\delta$. Averaging group $i+1$ proves the gap bound. The sorted slots therefore have gaps at most four as well, since each pair of positions associated with the same $i$ is spaced by two, and the left positions have gaps at most four. For $x\le t$ the extra slots contribute zero, because their positions are at least the last group mean. At most one group straddles $x$ strictly. Its range is at most twelve, and the mean absolute deviation of its four hinges from the hinge at the mean is bounded by the range. More precisely the Jensen gap is at most one fourth of the range, by bounding the hinge by its secant between the extreme positions and maximizing the secant gap. This proves the upper bound. The lower bound on $[-1/2,0]$ uses $x_1=0$ and the slot $-1-\delta$.

For the second assertion use the slope bound $D$ and linearity to the right of $t$ to get, for $x\ge t$,

$$
E_D(x)\ge S_D(x)/4-3D/4 .
$$

Indeed the forward increment equals $(1+\delta)D$ and the backward decrement is at most $(1-\delta)D$. At $t$ the bound implies $S_D(t)\le 3D+12$, which gives the required upper bound as well since $S_D(t+z)=S_D(t)+Dz$ for $z\ge0$.

For $\operatorname{Re}s>0$, introduce

$$
A_D(s)=\int_{-\infty}^t e^{-sx} E_D(x)\,dx,\qquad
R_D(s)=\int_0^\infty e^{-sz} E_D(t+z)\,\frac{dz}{D}.
\tag{8}
$$

The bounds above give uniform bounds on these functions and their first two derivatives on compact subsets of this half-plane. Both $A_D(\beta)$ and $R_D(\beta)$ are bounded away from zero. For any zero $s$ of $M_\delta$ in that half-plane, the bilateral Laplace transform of (7) gives

$$
A_D(s)+D e^{-st}R_D(s)=0 ,
\tag{9}
$$

since the transform of $S_D$ is absolutely convergent and the multiplier of $K_\delta-I$ is (4).

From now on take $d=\delta$ in (5)–(6). Equation (3) ensures $\delta\to0$. At $s=a+ik$, (9) shows that $D e^{-at}$ is bounded above and away from zero, by the uniform bounds at $\beta$ and continuity estimates. Using (3) and (6) gives

$$
t=\frac{\log D}{\beta}+O(1),\qquad kt\longrightarrow\pi .
\tag{10}
$$

In detail $at=\log D+O(1)$ and $(a-\beta)t=o(1)$. The arguments of $A_D(a+ik)$ and $R_D(a+ik)$ tend to zero, so $e^{-ikt}\to-1$. The estimate $0\le kt\le2\pi+o(1)$ from (3) selects the first half-turn.

## 4. The split roots remove lattice ambiguity

Take any sequence $D\to\infty$. Pass to a subsequence along which

$$
S_D(x)\to S(x),\qquad S_D(t+z)/D\to Q(z)
\tag{11}
$$

locally uniformly. Here and below $t$ depends on $D$. For the right side this follows from the bound on $S_D(t)/D$ and the uniform Lipschitz constant one. On the left, monotonicity and (7) give $S_D(x+1)\le4(S_D(x)+3)$ for $x\le t$. Starting at $S_D(0)=0$ yields local bounds by (10). The number of $x_i\le x$ is at most $S_D(x+1)$, so the slopes are locally bounded as well. Since $0\le x_i\le4(i-1)$, a further diagonal subsequence has $x_i\to X_i$ for each fixed $i$. The local count bound gives $X_i\to\infty$ as $i\to\infty$, and

$$
S(x)=\sum_{i\ge1}(x-X_i)_+,\qquad X_1=0.
$$

Define $E_L=K_0 S-S$ and $E_R=K_0 Q-Q$. The limits are nonnegative, $E_L$ vanishes below $-2$ and is bounded by three, and $E_R$ vanishes on $(-\infty,0]$ by the first bound in Section 3 after dividing by $D$. For $z\ge0$, $Q(z)=q_0+z$, where $q_0=Q(0)$, and $E_R(z)=O(1+z)$. For $J=L,R$ write

$$
p_J=\int_{\mathbb R}2^{-x}E_J(x)\,dx,\qquad
\mu_J=\frac{1}{p_J}\int_{\mathbb R} x2^{-x}E_J(x)\,dx .
\tag{12}
$$

These integrals are finite, with $p_L,p_R>0$. Dominated convergence gives $A_D(\beta)\to p_L$, $R_D(\beta)\to p_R$ and convergence of the corresponding first moments. The same convergence of transforms holds at any fixed $s_n$, and also for arguments tending to $s_n$, by the bounds following (8).

We claim the two identities

$$
\sum_{m\in\mathbb Z}2^{-(x+m)}E_J(x+m)=p_J
\qquad (x\in\mathbb R,\ J=L,R).
\tag{13}
$$

For $n\ne0$, apply (9) to both roots in (5). The two factors $D e^{-s_{n,\pm}t}$ stay bounded above and away from zero in modulus since $D e^{-\beta t}$ does, and $\sqrt\delta\,t\to\pi/\sqrt{2\beta}$. Their ratio tends to

$$
\exp\!\left(-2\pi i\sqrt{s_n/\beta}\right),
$$

whose modulus differs from one because $s_n/\beta$ is nonreal. Thus their difference is bounded away from zero in modulus. The two $A_D$ values tend to the same limit and the two $R_D$ values likewise. Subtraction in (9) forces the common $R_D$ limit to be zero, then also the common $A_D$ limit. These are precisely the $n$-th Fourier coefficients of the two periodizations in (13). The sums converge uniformly for $x\in[0,1]$ by the support and growth bounds. They are continuous and have only their constant Fourier coefficient, proving (13).

## 5. The right end is unique

For $z\ge1$ all arguments in $K_0Q(z)$ lie on the linear part, so

$$
E_R(z)=(q_0+z-3)/4 .
$$

Use (13) on $0\le z\le1$. Since $E_R$ vanishes on $(-\infty,0]$, summing the geometric tail for $m\ge1$ yields

$$
E_R(z)=p_R 2^z-(q_0+z-1)/4 .
$$

At $z=0$, $q_0=1+4p_R$. Nonnegativity to the right gives $p_R\beta\ge1/4$. Substitution into $K_0 Q-Q=E_R$ on this interval gives

$$
Q(z-1)=(q_0+z)/2+p_R 2^z .
$$

Its left derivative at argument zero is $1/2+2\beta p_R$. The Lipschitz bound gives $p_R\beta\le1/4$. Therefore

$$
p_R=\frac{1}{4\beta},\qquad q_0=1+\frac1\beta .
\tag{14}
$$

This determines $E_R$ everywhere. Integrating the two displayed branches gives first moment $1/(8\beta)+1/(2\beta^2)$ and hence $\mu_R=1/2+2/\beta$. The equation $K_0Q=Q$ on $z<0$ then determines the rest of $Q$ successively on intervals of length one.

## 6. The left end is unique

Let $U(x)=2^{-x}S(x)$. Direct substitution gives

$$
U(x+1)-2U(x)+U(x-1)=2\cdot 2^{-x}E_L(x).
$$

Sum from the far left, where $U=0$. By (13) the backward difference $U(x)-U(x-1)$ equals $2p_L+O(2^{-x})$ as $x\to+\infty$, since the omitted tail starts at $x$ and $E_L$ is bounded. Summing again, uniformly in the fractional part of $x$, gives

$$
S(x)=2^x\big(2p_L x+O(1)\big).
\tag{15}
$$

The integer constraints still matter. Write

$$
F_S(i)=-\sum_{a=1}^i X_a=\min_{x\in\mathbb R}\big(S(x)-ix\big),\qquad i\ge0 .
$$

For fixed $i$ the feasible set of allocations in (2) stabilizes as soon as $D\ge4i$. Passing to the limit gives

$$
F_S(i)=
\max_{\substack{k_j\in\mathbb Z_{\ge0}\\ \sum_j k_j=4i}}
\frac14\sum_{j=1}^5\big(F_S(k_j)+h_j k_j\big).
\tag{16}
$$

The same holds after translating the argument of $S$ by any constant, since this adds a linear function of $i$ to $F_S$.

**Comparison.** Suppose $S_1,S_2$ are two such limits or translates, and the coefficient of $x2^x$ in (15) is strictly smaller for $S_1$. Then $S_1\le S_2$ everywhere.

Indeed $S_1<S_2$ for all sufficiently large $x$. A minimizer of $S_2(x)-ix$ may be taken to be its $i$-th hinge position, which tends to infinity. Thus $F_1(i)<F_2(i)$ eventually, where $F_j=F_{S_j}$. Suppose $(F_1(i)-F_2(i))/i$ has a positive value at a positive integer. Its maximum is then positive and attained on a finite nonempty set $I$. For any $i\in I$, take an allocation attaining (16) for $F_1$. By (16) for $F_2$, the normalized difference at $i$ is bounded above by the average of the normalized differences at the positive $k_j$ with weights $k_j/(4i)$. Hence every positive $k_j$ lies in $I$.

To exclude such a finite set put $H_*(i)=-i\log_2 i$ with $H_*(0)=0$. For every allocation,

$$
\frac14\sum_j\big(H_*(k_j)+h_j k_j\big)\le H_*(i),
\tag{17}
$$

with equality only for $k_j=i2^{h_j}$. Indeed the gap is $i$ times the relative entropy in bits of $(k_j/(4i))_j$ with respect to $(2^{h_j}/4)_j$. Choose the **largest** $i\in I$ maximizing $(F_1(i)-H_*(i))/i$ on $I$. For the chosen allocation attaining (16), subtract (17). The resulting inequality bounds this maximum above by an average of values on $I$, so (17) must be tight and all positive successors must also maximize. In particular $k_1=2i$ is a larger maximizer, a contradiction. Thus $F_1\le F_2$. Taking $\sup_{i\ge0}(ix+F_j(i))=S_j(x)$ proves comparison.

Now take any two normalized subsequential limits. Translate the argument of one by $c$ so that the leading coefficients agree, possible since translation by $c$ multiplies that coefficient by $2^c$ and both are positive. Comparing with translations by $c-\eta$ and $c+\eta$, then sending $\eta\downarrow0$, proves equality up to translation. The zero sets of the normalized functions are both $(-\infty,0]$ since $X_1=0$. Hence $c=0$. This proves uniqueness of $S$, $E_L$, $p_L$ and $\mu_L$.

## 7. The constant term

Take moduli in (9) at $s=a+ik$. By (6), (10) and (12),

$$
\beta t=\log D+\log(p_R/p_L)+o(1).
$$

To extract the phase accurately, the derivative bounds in (8) and $a-\beta=O(k^2)$ give

$$
\arg A_D(a+ik)=k\frac{A_D'(\beta)}{A_D(\beta)}+O(k^2)
=-k\mu_L+o(k),
$$

and likewise $\arg R_D(a+ik)=-k\mu_R+o(k)$. Both arguments are taken near zero. By (9) and $kt\to\pi$, their difference is $\pi-kt$. Therefore $\pi/k=t+\mu_R-\mu_L+o(1)$. Finally (6) and $\delta=2(1/2-G_D)$ imply

$$
\sqrt{\frac{C}{1/2-G_D}}=\frac{\beta\pi}{k}+o(1),
\qquad
\boxed{\displaystyle b=\log(p_R/p_L)+\beta(\mu_R-\mu_L)} .
\tag{18}
$$

Every sequence of dimensions tending to infinity has a subsequence as in (11), and Sections 5 and 6 make the right side of (18) the same for all such subsequences. This proves convergence along the full sequence.

For the dimension formulation, padding the machine with zero probabilities preserves feasibility. Write $Y_D=\sqrt{C/(1/2-G_D)}$ and $x=\sqrt{C/\epsilon}$. At $D=D_{\min}(\epsilon)$, which diverges as $\epsilon\downarrow0$ by strict positivity of every finite deficit, we have $Y_{D-1}<x\le Y_D$ for small $\epsilon$. Both endpoints equal $\log D+b+o(1)$, giving $D e^{-x}\to e^{-b}$ as claimed.
