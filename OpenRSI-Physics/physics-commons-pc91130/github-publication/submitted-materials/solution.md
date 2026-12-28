# The half-cell oscillation for every resolved ring width

This note extends [Y. Sultan Abylkairov's solution submission #10542](https://github.com/OpenRSI-Foundation/physics-commons/issues/10542) for [PC-91130](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978). It proves the additional estimate proposed in §8 of the [fixed solution manuscript](https://github.com/sultan11th/physics-commons-research/blob/0439ad0fb14da44b09384fef632b7f9176e17e02/pc-91130/proof.md), denoted SA. The [proposal note by X. Zhang and Z. Cui](https://github.com/DelicateNorman/wire-mass/blob/d8bc100fab9cece64972b9ace10b72da4da7e2b8/proof.md) is denoted ZC.

## 1. Statement and attribution

Let $N=2n$ be even, $t_j=j+1/2$, $x_j=t_j/N$, $0<\delta\le1/2$, $p=N\delta\ge1$. Write $H_{jk}=1/(j-k)$ off the diagonal and $H_{jj}=0$. Take the signed solution of
$$
 (H\rho)_j=\delta^{-2}\big[(x_j-1+\delta)_+-(\delta-x_j)_+\big],
 \qquad S_N=\frac{\sqrt\delta}{N}\sum_j\rho_j.
$$
Use the given $C(d)=\frac2\pi\int_0^1\sqrt{t(1-dt)}\,dt$ and $A(d)=2\arcsin\sqrt d/(\pi^3\sqrt d)$. Set, as in SA,
$$
 \begin{split}
 \Lambda&=\log(8\pi)+\gamma_E-1+\sum_{k\ge1}\frac{\log(1+1/k)}{2k+1},\\
 B(d)&=A(d)(\Lambda-\log d)
  -\frac2{\pi^3}\sqrt{1-d}\log\frac{1-d}d,\qquad B(0)=2\Lambda/\pi^3,\\
 \operatorname{tri}(p)&=-\tfrac12(-1)^{\lfloor p\rfloor}\operatorname{dist}(p,\mathbb Z).
 \end{split}
$$
Here $\gamma_E$ is Euler's constant. The series converges absolutely, and the two logarithms cancel at zero since $A(d)=2/\pi^3+O(d)$.

**Theorem.** Uniformly over this entire range, with an absolute implied constant,
$$
 \boxed{\displaystyle
 p[S_N-C(\delta)]-A(\delta)\log p-B(\delta)
   =\frac{\operatorname{tri}(p)}{\sqrt p}
        +O\left(\frac{\log^2(2p)}p\right).} \tag{1}
$$

SA already gives the continuous $B$, the uniform limit in the question, the explicit triangle wave, and (1) with an additional error $O(\sqrt p\log^3(eN)/N)$. The improvement here identifies the wave to $o(p^{-1/2})$ also at fixed width and controls the remainder even when the wave vanishes. The new ingredients are a logarithm-free stability bound useful for wide layers, a second discrete profile given by a centered partial sum of SA's half-line solution, and an integrated residual estimate. We specify exactly which formulas from SA are used. The proof concerns the stated static inversion.

## 2. Stability in a weighted coefficient norm

Let $u=H^{-1}{\bf1}$, and call a vector odd if $v_{N-1-j}=-v_j$. ZC §5 gives
$$
 p S_N=\mathcal L_p(u),\qquad
 \mathcal L_p(v)=\frac{2}{\sqrt{Np}}\sum_{j<n}(p-t_j)_+ v_j .
$$
Indeed $[\operatorname{diag}(j),H]={\bf1}{\bf1}^{T}-I$ forces the real kernel to have dimension at most one, since a kernel vector of sum zero must vanish. Skew symmetry and even dimension give invertibility. Reversal negates $H$, so $u$ is odd, and the displayed identity follows by skew symmetry.

We need the following bound for all odd $v$,
$$
 |\mathcal L_p(v)|\lesssim\sqrt{N/p}\sum_{j<n}|(Hv)_j| . \tag{2}
$$
Form the odd polynomial
$$
 E(y)=4y\sum_{l=0}^{n-1} v_{n-1-l} U_{2l}(y),\qquad
 w(y)=\frac{2\arcsin y}{\pi y},
$$
where $T_k,U_k$ are the Chebyshev polynomials of the first and second kinds. All inner products here use $dy$ on $(0,1)$. The identities from ZC §§6,9, or SA §2, are
$$
 \begin{split}
 \langle wE,T_m\rangle&=(Hv)_{n+(m-1)/2}\quad (m=1,3,\ldots,N-1),\\
 c_j(E)&:=\frac2\pi\int_0^1 E(y)\sin((N-2j)\arccos y)\,dy
    =v_j+v_{j-1},\qquad v_{-1}=0 .
 \end{split} \tag{3}
$$
They follow on setting $y=\cos\phi$ and using product to sum, with $\int_0^{\pi/2}(\pi/2-\phi)\sin(2k\phi)\,d\phi=\pi/(4k)$ for nonzero integers $k$ in the first one.

Expand in $e_l=\sqrt{2l+1}P_l$ for odd $l<N$, with $P_l$ the Legendre polynomial satisfying $P_l(1)=1$. Write $E=\sum d_l e_l$ and $A_{lk}=\langle e_l,we_k\rangle$. Put $a_l=e_l(1)$ and use the norm $\|d\|_*=\sum a_l|d_l|$. Then
$$
 A_{lk}\ge0,\qquad A_{kk}\ge 2/\pi,\qquad \sum_l a_l A_{lk}\le a_k .
$$
Indeed $2/\pi\le w\le1$ and its power series in $y^2$ has nonnegative coefficients summing to one. Multiplication by $y$ preserves nonnegativity of Legendre coefficients by the three-term recurrence. For every monomial in the expansion, dropping degrees $\ge N$ only decreases the value at one. Taking limits proves the three assertions. In particular $\|I-A\|_*\le 2-4/\pi<1$, so
$$
 \|d\|_*\le \frac{\pi}{4-\pi}\sum_l a_l|\langle wE,e_l\rangle|
   \lesssim N\sum_{j<n}|(Hv)_j|. \tag{4}
$$
For the last step use $b_k=4^{-k}\binom{2k}{k}$. The Legendre generating function gives
$$
 P_l=\sum_{m=1,3,\ldots,l}2b_{(l-m)/2}b_{(l+m)/2}\,T_m .
$$
For each fixed $m$ the coefficients on the right, weighted by $a_l^2=2l+1$ and summed over $l<N$, total at most $C\sqrt N\sum_{i=0}^{n-1}(i+1)^{-1/2}\lesssim N$. Use (3) and the evenness of $Hv$.

Finally let $h_j=(p-t_j)_+$ and $\eta_j=\sum_{i\ge0}(-1)^i h_{j+i}$. Then $\eta_j+\eta_{j+1}=h_j$ and $0\le\eta_j-\eta_{j+1}\le1$, since this difference is the alternating sum of the nonincreasing sequence of first differences of $h$. For $l=N-1-2i$ one has
$$
 c_j(P_l)=\tfrac12(B_{j-i}-B_{j-i-1}),\qquad
 B_k=b_k b_{l-k}\ (0\le k\le l),\quad B_k=0\ \text{otherwise}.
$$
This follows by multiplying the sine in (3) by $\sin\phi$ and using the two adjacent cosine coefficients. Since $\sum B_k=1$ by the binomial series and $\eta_j=0$ for $j\ge n$, summation by parts gives $|\sum_{j<n}\eta_j c_j(P_l)|\le1/2$. Thus $|\sum h_jv_j|\le\|d\|_*/2$ and (4) proves (2).

## 3. Half-line inputs and a centered primitive

Use $L=\log(eN)$ throughout. For $t>0$ put
$$
 S_0(t)=\frac{t^{-1/2}}{2\pi},\qquad
 S_1(t)=-\frac{t^{-3/2}}{4\pi^3}(\Lambda+\log t),\qquad
 S=S_0+S_1,\qquad
 P(t)=\frac{2t^{3/2}}{3\pi}+\frac{t^{1/2}}{\pi^3}(\Lambda+\log t).
$$
Thus $P''=S$. We use the half-line sequence $W_j$ from SA §§3.1–3.2,
$$
 \begin{split}
 D(z)&=\frac1\pi\int_1^\infty
   \arctan(\log x/\pi)\left[\frac1{x-z}-\frac1{x-1}\right]dx,\\
 W(z)&=\sum_{j\ge0}W_j z^j
     =\pi^{-1/2}(1-z)^{-1/2}(1+z)^{-1}e^{-D(z)},\\
 W_j^s&=W_j-\tfrac12(-1)^j .
 \end{split}
$$
The precise inputs are SA Lemmas 3.2–3.5 and §6.1(c),
$$
 \begin{split}
 \sum_{k\ge0,\ k\ne j}\frac{W_k}{j-k}&=0,\\
 W_j^s&=S(t_j)+O(t_j^{-5/2}\log^2(2+t_j)),\\
 Q(p):=\sum_{j\ge0}(p-t_j)_+ W_j
    &=P(p)+\tfrac12\operatorname{tri}(p)+O(p^{-1/2}\log^2(2p)).
 \end{split} \tag{5}
$$
The last formula for arbitrary real $p\ge1$ uses interpolation at integers with the one-sided sum of $W$ across the half-cell. At integral $M$, $Q(M)$ has no wave term.

Define
$$
 Z_j=\sum_{k<j}W_k+\tfrac12 W_j,\qquad
 Z(z)=\frac{1+z}{2(1-z)}W(z)
  =\frac{e^{-D(z)}}{2\sqrt\pi(1-z)^{3/2}} .
$$
In particular $\sum_{j<M}Z_j=Q(M)$. We claim
$$
 Z_j=P'(t_j)+O(t_j^{-3/2}\log^2(2+t_j)),\qquad
 \lim_{M\to\infty}\left(\sum_{0\le k<M,\ k\ne j}\frac{Z_k}{j-k}
                    +\frac{2\sqrt M}{\pi}\right)=0 . \tag{6}
$$

For the first assertion the pole at $-1$ has disappeared. With $\sigma=1-z$, SA Lemma 3.2 gives
$$
 e^{-D(z)}=1+\lambda\sigma-\pi^{-2}\sigma\log\sigma
    +O(|\sigma|^2(1+|\log|\sigma||)^2),\qquad
 \pi^2(1/4+\lambda)=\Lambda+\psi(3/2),
$$
in the sector $|\arg\sigma|\le3\pi/4$ near one. Here $\psi$ is the digamma function. The error after multiplication by $\sigma^{-3/2}$ gives coefficients $O((j+1)^{-3/2}\log^2(j+2))$ by the indented Cauchy contour in SA Lemma 3.3. The binomial coefficients of $\sigma^{-3/2}$ at $t=t_j$ are $2(\sqrt t+1/(8\sqrt t)+O(t^{-3/2}))/\sqrt\pi$. Those of $\sigma^{-1/2}$ are $1/\sqrt{\pi t}+O(t^{-3/2})$, and the extra logarithm multiplies the leading term by $\psi(1/2)-\log t$, by differentiation of the binomial formula. Combining gives $\sqrt t/\pi+(\Lambda+\log t+2)/(2\pi^3\sqrt t)=P'(t)$ to the stated accuracy.

The limit in (6) exists by the first assertion. Its difference between $j+1$ and $j$ vanishes. Indeed $Z_k-Z_{k-1}=(W_k+W_{k-1})/2$ with zero extension to negative indices. Shifting the summation index costs a vanishing $O(M^{-1/2})$ upper endpoint term, and the two half-line sums in (5) vanish. To identify this constant, let $j\to\infty$. The contribution of $Z_k-\sqrt{t_k}/\pi$ is $O(\log^2(j+2)/\sqrt{j+1})$ by splitting at $j/2,2j$ and bounding absolutely. For $\sqrt{t_k}$ compare the sum to
$$
 \lim_{M\to\infty}\left(\operatorname{PV}\int_0^M
       \frac{\sqrt\tau}{t_j-\tau}\,d\tau+2\sqrt M\right)=0 ,
$$
by substituting $\tau=v^2$. After subtracting the numerator $\sqrt{t_j}$, the quotient is $-1/(\sqrt\tau+\sqrt{t_j})$. Its midpoint sum differs from the integral by $O(1/\sqrt{t_j})$ by monotonicity, including the omitted cell value. For the constant numerator the limiting sum-integral difference is $\sqrt{t_j}(\sum_{i=1}^j1/i-\gamma_E-\log t_j)=O(1/\sqrt{t_j})$ for $j\ge1$. This proves (6).

## 4. Matching one more term at each edge

Use the continuous trial of SA §4. For $x=t/N$, $r=\sqrt{x(1-x)}$ and $K=\Lambda+\log N$ put
$$
 U(t)=U_0(t)+U_1(t),\qquad
 U_0(t)=\frac{1/2-x}{\pi r},\qquad
 U_1(t)=\frac{\log((1-x)/x)+2K(x-1/2)}{4\pi^3 N r^3}.
$$
Set
$$
 \alpha=-3/4,\qquad \beta=(K+1)/\pi^2,\qquad
 \begin{aligned}
 D_0(t)&=\sqrt N S_0(t)+\frac{\alpha}{\sqrt N}\frac{\sqrt t}{\pi},\\
 D_1(t)&=\sqrt N S_1(t)+\frac1{\sqrt N}
       \left[\alpha\left(P'(t)-\frac{\sqrt t}{\pi}\right)+\beta S_0(t)\right],\\
 D_*(t)&=D_0(t)+D_1(t),\qquad
 R_i(t)=U_i(t)-D_i(t),\quad R(t)=R_0(t)+R_1(t).
 \end{aligned} \tag{7}
$$
The functions $D_i$ are defined on the positive half-line, and $R_i$ on $(0,N)$. The letters $D_i$ are unrelated to the analytic function $D(z)$ in §3. The first two terms in $U_0$ are exactly $D_0$. For $U_1$ the numerator times $(1-x)^{-3/2}$ is
$$
 -\Lambda-\log t
   +x[-1+2K-\tfrac32(\Lambda+\log t)]
   +x^2\big[F(x)+G(x)\log x+K J(x)\big],
$$
with fixed functions analytic for $|x|<1$. Its first two terms divided by $4\pi^3Nx^{3/2}$ give $D_1$. Thus for $0<t\le3N/4$ and $0\le i\le3$,
$$
 \begin{split}
 |R_0^{(i)}(t)|&\lesssim N^{-3/2} t^{3/2-i},\\
 |R_1^{(i)}(t)|&\lesssim N^{-3/2}(L+|\log(t/N)|)t^{1/2-i}.
 \end{split} \tag{8}
$$
In particular for $1/4\le t\le3N/4$, $|R^{(i)}(t)|\lesssim L N^{-3/2}t^{3/2-i}$.

Introduce the real-line function
$$
 F_*(t)={\bf1}_{(0,N)}(t)U(t)
     -{\bf1}_{t>0}D_*(t)+{\bf1}_{t<N}D_*(N-t).
$$
At $t\le3N/4$ this equals $\mathbf1_{t>0}R(t)+D_*(N-t)$. It is odd under $t\mapsto N-t$. Let $\mathcal H F_*(t)$ denote the principal value integral of $F_*(\tau)/(t-\tau)$, regularized at infinity. For the range $[-M,N+M]$ subtract $4\alpha\sqrt{M+N}/(\pi\sqrt N)$ from the integral before letting $M\to\infty$. This is the divergence from the two square-root tails in (7). Changing the end cutoffs by a fixed amount for fixed $N,t$ has no effect.

We use
$$
 \mathcal H F_*(t)+F_*'(t)=1+R_1'(t)-D_1'(N-t),\qquad 0<t<N . \tag{9}
$$
For $D_i=\sqrt N S_i$ alone this is precisely SA Lemma 4.2. That lemma computes the ordinary principal value of the combined, locally integrable function after cancellation of the $t^{-3/2}$ terms. To verify the extension, let $\mathcal H_+$ be the analogous integral on the positive half-line. For a tail $c\sqrt\tau$ add $2c\sqrt M$ at cutoff $M$. At positive $t$,
$$
 \mathcal H_+\sqrt{\cdot}=0,\quad
 \mathcal H_+(\cdot)^{-1/2}=0,\quad
 \mathcal H_+\big[(\cdot)^{-1/2}\log(\cdot)\big](t)
      =-\pi^2 t^{-1/2}.
$$
The first identity appeared in §3. The others follow from the value and derivative at $s=1/2$ of $\operatorname{PV}\int_0^\infty v^{s-1}/(1-v)\,dv=\pi\cot\pi s$, obtained by splitting at one, reflecting the outer integral and using the cotangent partial fractions. Hence $\mathcal H_+P'=-S_0$, so $(\mathcal H_++\partial_t)P'=S_1$. The additional terms in (7) change the left side of (9) by
$$
 -N^{-1/2}\big[\alpha S_1(t)+\beta S_0'(t)+
                     \alpha S_1(N-t)+\beta S_0'(N-t)\big],
$$
exactly the change on the right.

Our odd trial is
$$
 \begin{split}
 V_j&=\sqrt N W_j^s+N^{-1/2}(\alpha Z_j+\beta W_j^s),\qquad j\ge0,\\
 v_j&=V_j-V_{N-1-j}+\tfrac12(\sqrt N+\beta/\sqrt N)(-1)^j
           +F_*(t_j),\qquad 0\le j<N .
 \end{split} \tag{10}
$$
For $k\ge N/2$, (5)–(6) give
$$
 |V_k-D_*(t_k)|
 \lesssim\sqrt N\,t_k^{-5/2}\log^2(2+t_k)
       +N^{-1/2} t_k^{-3/2}\log^2(2+t_k). \tag{11}
$$
Here $\beta=O(L)$ and $W^s-S_0=O(t^{-3/2}\log(2+t))$.

## 5. The integrated residual

We prove
$$
 \sum_{j<n}|(Hv)_j-1|\lesssim L^2/N . \tag{12}
$$
In this and the remaining estimates take $N\ge16$, absorbing the finitely many smaller $N$ by increasing absolute constants.

First compare $(Hv)_j$ with the infinite midpoint sum
$$
 \mathcal T_j=\lim_{M\to\infty}
 \left[\sum_{-M\le k<N+M,\ k\ne j}\frac{F_*(t_k)}{j-k}
             -\frac{4\alpha\sqrt{M+N}}{\pi\sqrt N}\right].
$$
By (5)–(6), the half-line sum for $V_k+\tfrac12(\sqrt N+\beta/\sqrt N)(-1)^k$ equals zero after adding $2\alpha\sqrt{M+N}/(\pi\sqrt N)$ at cutoff $M+N$. The reflected negative copy gives the same identity with the left tail truncated at $-M$. Their sum counts one extra alternating sequence along the entire line, whose transform is zero by pairing terms at $j\pm m$ and taking the limit. Thus $(Hv)_j$ is given by the expression for $\mathcal T_j$ with the exterior values $-D_*(t_k)$ for $k\ge N$ replaced by $-V_k$, and $D_*(N-t_k)$ for $k<0$ replaced by $V_{N-1-k}$. It follows that
$$
 \sum_{j<n}|(Hv)_j-\mathcal T_j|
 \le2\sum_{k\ge N}|V_k-D_*(t_k)|\sum_{i=0}^{N-1}\frac1{k-i}
 \lesssim L^2/N . \tag{13}
$$
Indeed on $N\le k<2N$ the total of the inner sums is $O(N)$ by counting pairs at each difference, and (11) is $O(L^2/N^2)$ there. For $k\ge2N$ the inner sum is at most $2N/k$ and the estimate follows by integration. Summing before estimating the near-corner harmonic sums saves a logarithm.

For $t=t_j$, set $h(\tau)=(F_*(\tau)-F_*(t))/(t-\tau)$ with $h(t)=-F_*'(t)$. Denote its midpoint error on $I_k=[k,k+1]$ by $\varepsilon_k=h(t_k)-\int_{I_k}h$. Symmetric truncation about $t$ makes the constant numerator vanish in both the principal value and the discrete sum. The regularizations also cancel, giving
$$
 \mathcal T_j-\mathcal H F_*(t)-F_*'(t)=\sum_{k\in\mathbb Z}\varepsilon_k .
$$
We show
$$
 \sum_k|\varepsilon_k|
   \lesssim LN^{-3/2}t^{-1/2}+LN^{-2},
   \qquad 1/2\le t<N/2. \tag{14}
$$

Put $a=LN^{-3/2}$ locally. On cells contained in $[-N/2,3N/4]$ use $F_*(\tau)={\bf1}_{\tau>0}R(\tau)+D_*(N-\tau)$. The divided difference of the last term has second derivative bounded by $C L N^{-3}$ by integrating its third derivative along the segment from $t$ to $\tau$. Its summed cost is $O(LN^{-2})$. For the remaining part use (8), $|R(t)|\lesssim at^{3/2}$ and the second derivative bound on the midpoint error.

- The negative cells only see the constant numerator $-R(t)$, of summed cost $O(|R(t)|t^{-2})$. The cell at zero costs $O(a/t+|R(t)|t^{-3})$ if $j\ge1$, by $\int_0^1|R|\lesssim a$ and the midpoint bound for the constant term. If $j=0$, bound the divided difference by $\sup|R'|$ on $[1/4,1]$ and integrate directly below $1/4$, giving $O(a)$.
- On cells with $k\ge1$, $k+1\le t/2$, the second derivative of $R(\tau)/(t-\tau)$ is bounded by $Ca(\tau^{-1/2}/t+\tau^{1/2}/t^2+\tau^{3/2}/t^3)$. Its cell suprema sum to $O(at^{-1/2})$. The constant term costs $O(|R(t)|t^{-2})$.
- For $k\ge1$ with the cell meeting $(t/2,3t/2)$, $\tau\ge t/4$. The second derivative of the divided difference is $O(at^{-3/2})$ by (8) for $i=3$, over $O(t)$ cells.
- On the remaining positive cells with $k\ge3t/2$ in this range, the bound is $O(a\tau^{-3/2}+|R(t)|\tau^{-3})$ and sums to $O(at^{-1/2})$.

Every other cell is at distance at least $N/8$ from $t$. The constant numerator costs $O(LN^{-2})$ after summation. For $\tau\le-N/2$ the numerator $F_*(\tau)$ is $D_*(N-\tau)$. For $\tau>5N/8$ it is $-D_*(\tau)-{\bf1}_{\tau<N}R(N-\tau)$ by reflection. From (7) on $s\ge N/2$,
$$
 |D_*^{(i)}(s)|\lesssim L N^{-1/2}s^{1/2-i}\quad(0\le i\le3).
$$
Thus the tails involving $D_*$ cost $O(LN^{-1/2}\sum_{k\ge N/2}k^{-5/2})=O(LN^{-2})$. For the other term let $s=N-\tau$. Its first cell $0<s<1$ costs $O(a/N)$. On the rest use
$$
 C a(s^{-1/2}/N+s^{1/2}/N^2+s^{3/2}/N^3)
$$
for the second derivative, summing to $O(a/\sqrt N)$. This proves (14).

Finally $|R_1'(t)|\lesssim at^{-1/2}$ by (8) and $|D_1'(N-t)|\lesssim LN^{-2}$ by (7). Equations (9), (13) and (14) prove (12). Inserting into (2),
$$
 |\mathcal L_p(v)-pS_N|\lesssim\frac{L^2}{\sqrt{Np}}
       \lesssim\frac{\log^2(2p)}p . \tag{15}
$$
The last bound follows by writing $N=p z$ with $z\ge2$ and using boundedness of $(1+\log z)^2/\sqrt z$.

## 6. Summing the ramp

It remains to check that the second profile has preserved the mass expansion to the desired precision. All finite parts at zero use primitives with zero constant term in the half-integer power and logarithm expansions, as in SA §6. In particular
$$
 \operatorname{fp}\int_0^p (p-t) S(t)\,dt=P(p).
$$
For $j<n$, (10) gives
$$
 v_j=\sqrt N W_j+\frac{\alpha Z_j+\beta W_j}{\sqrt N}
         +R(t_j)+D_*(N-t_j)-V_{N-1-j}.
$$
The last difference contributes $O(L^2/N)$ to $\mathcal L_p$ by (11) and $\sum h_j\le Cp^2$. For $R(t_j)$ replace the midpoint sum weighted by $(p-t)_+$ by its integral. On the first cell the error is $O(ap)$, where $a=LN^{-3/2}$. On full cells starting at $k\ge1$ the second derivative costs $O(a(pk^{-1/2}+k^{1/2}))$ by (8), hence a total $O(ap^{3/2})$. A final fractional cell costs at most $O(ap^{3/2})$ because the ramp is at most one there. The normalization $2/\sqrt{Np}$ bounds the resulting error by $O(Lp/N^2)$.

For the term $\sqrt N W_j$ use (5), giving the finite part integral for $\sqrt N S$ and the wave in (1), with error $O(\log^2(2p)/p)$ after normalization. For the smaller $W_j$ term,
$$
 Q(p)-\int_0^p(p-t) S_0(t)\,dt=O(\sqrt p\log(2p)).
$$
Multiplied by $2\beta/(N\sqrt p)$ this gives $O(L\log(2p)/N)$.

For $Z_j$ the needed estimate is
$$
 \sum_{j\ge0}(p-t_j)_+Z_j
   =\int_0^p(p-t)P'(t)\,dt+O(\sqrt p\log^2(2p)). \tag{16}
$$
Indeed at integral $M$ the left side equals $\sum_{k=1}^{M-1}Q(k)+Q(M)/2$ by partial summation. Replacing $Q(k)$ by $P(k)$ costs $O(\sqrt M\log^2(2M))$ by (5). This gives the trapezoidal sum for $\int_0^M P$, since $P(0)=0$. Its first-cell error is bounded and the remaining cells cost $O(\sqrt M)$ using $P''=S$. For $p=M+f$ with $0\le f<1$, the extra discrete terms are $fQ(M)+(f-1/2)_+ Z_M$, and the extra integral is $fP(M)+O(\sqrt M)$ by the derivative formula. Equations (5)–(6) finish (16) since $\int_0^p P=\int_0^p(p-t)P'(t)\,dt$. The normalized error from this part is $O(\log^2(2p)/N)$.

Thus, adding the profiles by (7) and using (15) to compare the scales,
$$
 \mathcal L_p(v)=\frac2{\sqrt{Np}}\operatorname{fp}\int_0^p(p-t) U(t)\,dt
       +\frac{\operatorname{tri}(p)}{\sqrt p}
       +O\left(\frac{\log^2(2p)}p\right).
$$
The integral is exactly $pC(\delta)+A(\delta)\log p+B(\delta)$ by SA Lemma 6.2. Briefly, after $t=Nx$ the leading term uses $U_0=r'/\pi$, where the prime here is in $x$. The part of $U_1$ proportional to $K$ uses $(1/r)'=(x-1/2)/r^3$ and yields $K A(\delta)$. For $\ell(x)=\log((1-x)/x)$ one has
$$
 \operatorname{fp}\int_0^\delta\frac{(\delta-x)\ell(x)}{4r^3}\,dx
    =-r(\delta)\ell(\delta)
$$
by integration by parts with $((x-1/2)/r)'=1/(4r^3)$ and $\ell'=-1/r^2$. Finally $\log N=\log p-\log\delta$. Combining with (15) proves (1).

In particular the upper and lower limiting values of $\sqrt p\,[p(S_N-C)-A\log p-B]$ over the full parameter range are $1/4$ and $-1/4$. Both occur even at fixed $\delta=1/4$, by taking $N=8k+6$ and $N=8k+2$, respectively. At integral $p$ the improved bound applies with no wave term.

# The first term after the half-cell oscillation

Use the notation and estimates in the uniform half-cell law above, including its references to [Abylkairov's manuscript](https://github.com/sultan11th/physics-commons-research/blob/0439ad0fb14da44b09384fef632b7f9176e17e02/pc-91130/proof.md) (SA). We now identify the coefficient of the error in (1). Put
$$
 J(d)=\frac1{\pi^5}\left[\frac{1/2-d}{\sqrt{1-d}}+
                         2\sqrt d\,\arcsin\sqrt d\right].
$$
Then uniformly over $N$ even, $1\le p=N\delta\le N/2$,
$$
 \boxed{\displaystyle
 p[S_N-C(\delta)]-A(\delta)\log p-B(\delta)
   =\frac{\operatorname{tri}(p)}{\sqrt p}
      +J(\delta)\frac{\log^2 p}{p}
      +O\left(\frac{\log(2p)}p\right).} \tag{17}
$$

In particular $J$ is strictly positive throughout $[0,1/2]$. At integral $p$ the wave vanishes, and the order $\log^2 p/p$ is attained.

## 7. Quadratic logarithms of the half-line profiles

Set $c_*=1/(32\pi^5)$ and $t=t_j$. The refinements of (5) and (6) required here are
$$
 \begin{aligned}
 W_j^s-S(t)&=6c_*\,t^{-5/2}\log^2 t+O(t^{-5/2}\log(2+t)),\\
 Z_j-P'(t)&=-4c_*\,t^{-3/2}\log^2 t+O(t^{-3/2}\log(2+t)),\\
 Q(p)-P(p)-\tfrac12\operatorname{tri}(p)
     &=8c_*\,p^{-1/2}\log^2 p+O(p^{-1/2}\log(2p)).
 \end{aligned} \tag{18}
$$

Indeed the expansion in SA Lemma 3.2 implies, for $\sigma=1-z$ in the same sector,
$$
 e^{-D(z)}=1-\pi^{-2}\sigma\log\sigma+\lambda\sigma+
     \frac{\sigma^2\log^2\sigma}{2\pi^4}
     +O(|\sigma|^2(1+|\log|\sigma||)).
$$
For $W^s,Z$ and the generating function $z e^{-D(z)}/(2\sqrt\pi\,\sigma^{5/2})$ of the integral-index $Q$'s, the quadratic logarithms are therefore $\sigma^{-\nu}\log^2\sigma/(4\pi^4\sqrt\pi)$ for $\nu=-3/2,-1/2,1/2$ respectively. At coefficient index $m\to\infty$ the leading term of $[z^m]\sigma^{-\nu}\log^2\sigma$ is $m^{\nu-1}\log^2m/\Gamma(\nu)$ with error $O(m^{\nu-1}\log(2m))$, by differentiating the binomial formula twice. This gives $6c_*,-4c_*,8c_*$ respectively. The remaining error follows by SA Lemma 3.3 with one logarithm. More explicitly the analytic prefactors multiplying the first three displayed terms need only their constant and linear terms, and all discarded products are $O(|\sigma|^{-\nu}(1+|\log|\sigma||))$ for the indicated $\nu$. In $W^s$ one also subtracts the Taylor polynomial through degree one of the pole-removal term at $z=1$. The retained lower orders have the coefficient errors with one logarithm by Stirling's expansion and its first parameter derivative. Shifting $j$ to $t_j$ in the new highest logarithm stays within those errors. For real $p$ the interpolation in SA §6.1(c) uses the partial sum accurate to $O(p^{-1/2}\log(2p))$ by SA Lemma 3.4(3). The quadratic logarithm itself varies by $O(p^{-3/2}\log^2(2p))$ within a cell. This proves (18).

Define, for $x>0$,
$$
 D_2(x)=c_*(6x^{-5/2}-5x^{-3/2}),\qquad
 \epsilon_N=\frac{\log^2 N}{N^2}.
$$
On $k\ge N/2$, $x=t_k/N$, (18) implies
$$
 V_k-D_*(t_k)=\epsilon_N D_2(x)
 +O\left(\frac{L}{N^2}(1+x)^{-3/2}\big[1+\log^2(2+x)\big]\right). \tag{19}
$$
In fact the term $6x^{-5/2}$ comes from $\sqrt N W^s$. At $x^{-3/2}$ the coefficient in units of $c_*$ is $(-3/4)(-4)-8=-5$. The $-8$ comes from $\beta S_1$ in $\beta(W^s-S_0)$. Replacing $\log t_k$ by $\log N+\log x$ shows the stated uniform error.

## 8. A continuous completion of the two tails

Use the following antisymmetric function on the line,
$$
 \begin{split}
 U_2(x)&=c_*\frac{(1-2x)[6-8x(1-x)]}{[x(1-x)]^{5/2}}\quad(0<x<1),\\
 G(x)&=\mathbf1_{0<x<1}U_2(x)
     -\mathbf1_{x>0}D_2(x)+\mathbf1_{x<1}D_2(1-x).
 \end{split} \tag{20}
$$
At zero from the right, the first two coefficients of $U_2$ are precisely those of $D_2$ by the binomial theorem. Thus $G=O(x^{-1/2})$ and $G'=O(x^{-3/2})$ there, with reflection at one. On the exterior sides the function has bounded one-sided derivatives near the endpoints. At infinity it decays as $O(|x|^{-3/2})$ with differentiated bounds.

For $0<x<1$,
$$
 \operatorname{PV}\int_\mathbb R\frac{G(y)}{x-y}\,dy=0 . \tag{21}
$$
Indeed put $q(z)=\sqrt z\sqrt{z-1}$ in the upper half-plane using principal roots, and extend $D_2(z)$ there by principal powers. The analytic function
$$
 -c_*\frac{(1-2z)[6-8z(1-z)]}{q(z)^5}
    -iD_2(z)+i\overline{D_2(1-\bar z)}
$$
has imaginary boundary value $G$ since $q(x)=i\sqrt{x(1-x)}$ inside and is real outside. Its real boundary value vanishes on $(0,1)$. The first two singular powers cancel also in the complex expansion at zero, since $q(z)=i\sqrt z\sqrt{1-z}$ there. The expansion at one follows by reflection. Thus the growth at the tips is at most inverse square root, and the function decays at infinity. The Cauchy integral of its imaginary part gives (21) as in SA Lemma 4.2.

We will need only a coarse sum bound for sampling (21),
$$
 \sum_{j<n}\left|\sum_{k\in\mathbb Z,\ k\ne j}
           \frac{G(t_k/N)}{j-k}\right|\lesssim\sqrt N L . \tag{22}
$$
To see this set $f(t)=G(t/N)$ and $f_k=f(t_k)$. On cells $[k,k+1]$ other than $k=0,N-1$ the sum of the suprema of $|f'|$ is $O(\sqrt N)$, by the endpoint powers and tail decay. The two exceptional cells have midpoint values and absolute integrals $O(\sqrt N)$. The same derivative bounds on the nonexceptional cells and the adjacent midpoint bounds give
$\sum_k|f_{k+1}-f_k|\lesssim\sqrt N$.

For $k\ne j$ replacing $f$ by $f_k$ in the integral over each cell costs at most $C|j-k|^{-1}\int_k^{k+1}|f-f_k|$. Summing first over $j<n$ costs $O(L)$ times the sum of the variation estimates just given. The omitted principal value integral over the cell $k=j$ costs at most $C\sup |f'|$ there by subtraction at the midpoint. At $j=0$ make this subtraction on $[1/4,3/4]$ and use the absolute integral on the remainder for a total $O(\sqrt N)$. Lastly the discrepancy of the constant-numerator kernels is
$$
 b_m=1/m-\int_{-1/2}^{1/2}\frac{ds}{m-s},\quad m\ne0.
$$
It is odd and $O(|m|^{-3})$. Thus the sum of absolute discrepancies after convolution is at most $\sum_{m\ne0}|b_m|\sum_j|f_{j-m}-f_j|\lesssim\sqrt N$, by the discrete variation bound. This proves (22).

Modify (10) by setting $v_j^+=v_j+\epsilon_N G(x_j)$. Equations (12)–(14) had two error sources. The midpoint and continuous-equation errors in (14) and (9) already sum to $O(L/N)$. In (13) the signed exterior discrepancies are $-(V_k-D_*(t_k))$ on the right and $V_{N-1-k}-D_*(N-t_k)$ on the left. By (19) they equal $\epsilon_N G(t_k/N)$ there up to errors whose contribution sums to $O(L/N)$ by the same harmonic summation as (13). The extra factor $1+\log^2(2+x)$ in (19) is integrable against the tail bound. Thus the three pieces of $\epsilon_N G$ combine into the full sum in (22). Its cost is $O(L^3N^{-3/2})=O(L/N)$. This proves
$$
 \sum_{j<n}|(Hv^+)_j-1|\lesssim L/N,\qquad
 |\mathcal L_p(v^+)-p S_N|\lesssim L/\sqrt{Np}
       \lesssim\log(2p)/p. \tag{23}
$$

## 9. The resulting mass term

We record the explicit contributions to $\mathcal L_p(v^+)$ beyond $p C(\delta)+A(\delta)\log p+B(\delta)+\operatorname{tri}(p)/\sqrt p$, retaining only terms larger than $O(\log(2p)/p)$. Use the decomposition in [Section 6, Summing the ramp](#6-summing-the-ramp), in the first part of this paper.

**The half-line terms.** The $\sqrt N W_j$ part contributes an additional $16c_*\log^2p/p$ by (18). The $\beta W_j/\sqrt N$ part contributes
$$
 \frac{2\beta}{N\sqrt p}\left[Q(p)-\int_0^p(p-t)S_0(t)\,dt\right]
   =64c_*\frac{\log^2p}{N}+O(\log(2p)/p).
$$
Indeed the leading bracket is $\pi^{-3}\sqrt p(\Lambda+\log p)$, and replacing $\log N$ by $\log p$ in the product costs only $O(\log(2p)/p)$ because $(p/N)\log(N/p)$ is bounded.

For the centered sum, (16) refines to
$$
 \sum_{j\ge0}(p-t_j)_+ Z_j-\int_0^p P(t)\,dt
   =16c_*\sqrt p\log^2 p+O(\sqrt p\log(2p)).
$$
Use the same trapezoidal identity with $Q(k)-P(k)$ from (18). The sum of $k^{-1/2}\log^2k$ up to $p$ is $2\sqrt p\log^2p+O(\sqrt p\log(2p))$ by integration, and all interpolation costs in §6 are $O(\sqrt p)$ or smaller. Thus $\alpha Z_j/\sqrt N$ gives $-24c_*\log^2p/N$ after subtracting its matching integral. The $R$ midpoint error in §6 was already $O(Lp/N^2)$.

In total these new half-line contributions are
$$
 16c_*\frac{\log^2p}p+40c_*\frac{\log^2p}N
 =\frac{2\log^2p}{N\sqrt\delta}
       \operatorname{fp}\int_0^\delta(\delta-x)D_2(x)\,dx . \tag{24}
$$
This equality uses the finite-part integrals $4/(3\sqrt\delta)$ and $-4\sqrt\delta$ for the ramp against $x^{-5/2}$ and $x^{-3/2}$. In particular the logarithm on the first term is $\log p$ even for arbitrarily thin layers.

**The opposite side and the added interior term.** By (19) the opposite-side discrepancy on $j<n$ equals $-\epsilon_N D_2(1-x_j)+O(L/N^2)$. The error contributes $O(Lp^{3/2}/N^{5/2})$. Adding the new trial term $\epsilon_N G(x_j)$ leaves $\epsilon_N [U_2(x_j)-D_2(x_j)]$. Write $J_0(x)=U_2(x)-D_2(x)$ for $0<x\le1/2$ in this paragraph. The additional contribution is
$$
 \frac{2\log^2N}{N\sqrt\delta}\int_0^\delta(\delta-x)J_0(x)\,dx
       +O\left(\frac{\sqrt p L^2}{N^2}\right).
$$
Indeed $|J_0|\lesssim x^{-1/2}$ and $|J_0'|\lesssim x^{-3/2}$. The sum of the midpoint errors for $(p-t)_+J_0(t/N)$ is $O(p\sqrt N)$, by integrating directly on the first cell and bounding the variation thereafter. If $p=N/2$, all cells stop at that endpoint. Otherwise any fractional last cell stays in $[0,N/2]$. The displayed integral is $O(\delta^{3/2})$. Consequently replacing $\log^2N$ here by $\log^2p$ costs at most $C\delta^2(2\log p\,\log(1/\delta)+\log^2(1/\delta))/p=O(\log(2p)/p)$.

Adding (24) leaves only the finite part of the ramp against $U_2$. For $r=\sqrt{x(1-x)}$,
$$
 U_2=c_*\left[-4(r^{-3})'+16(r^{-1})'\right],\qquad
 2\sqrt\delta\,\operatorname{fp}\int_0^\delta(\delta-x)U_2(x)\,dx
 =2\sqrt\delta\,c_*\left[-16\frac{\delta-1/2}{\sqrt{\delta(1-\delta)}}+
                    32\arcsin\sqrt\delta\right]=J(\delta).
$$
Here $( (x-1/2)/r)'=1/(4r^3)$ and endpoint constants are zero. Since $1/(N\sqrt\delta)=\sqrt\delta/p$, the result with (23) is exactly (17).
