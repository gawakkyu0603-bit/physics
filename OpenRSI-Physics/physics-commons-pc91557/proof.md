# Five stiff layers and a two-time heat bound for the damped chain

For [PC-91557, question 14382](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382), I obtain
$$
 \boxed{1.16638\ \le C_-\le C_+<1.339611.}                         \tag{1}
$$
These are **partial results**. They disprove convergence to one in the earlier formulation. The sharp constants and their equality remain open here.

Xinglang Zhang and Zhiqing Cui's [fixed note](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md), denoted ZC, gives $1\le C_-\le C_+\le\mathrm e/2$. I use their path representation, their endpoint comparison lemma for the upper bound, and their method of matching to a soft tail for the lower bound. The [reviewer's finite three-layer observation](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382#issuecomment-8212351693) motivated the search over multiple layers. The additions here are a general sufficient condition for finitely many layers that permits localized modes above the soft edge, a certified five-layer design, and a signed combination of heat bounds controlling where the losses on the two time scales occur.

## 1. Path representation

Put $h=\sqrt\epsilon$ and $N=2n$, so $h\to0$, $Nh\to\infty$, $Nh^2\to0$. Let $b_j=\sqrt{k_{\lceil j/2\rceil}}$ for $1\le j<N$. Let $J$ be the $N$-site symmetric path with those off-diagonals and diagonal zero. By ZC §1, interleaving velocities with scaled spring extensions and applying a diagonal change of phase gives the time generator $-i(J-i e_1 e_1^*)$. Write $z=E-i\delta$ for an eigenvalue of $J-i e_1e_1^*$ and normalize $v_1=1$ in its eigenvector. This normalization is possible by the recurrence. Then
$$
 \delta=1/\sum_{j=1}^N|v_j|^2,\qquad E\le2\sqrt{1+h^2}<2+h^2.
$$
The first identity follows by taking the imaginary part, the second by the row-sum bound on $J$. The least $\delta$ is $\gamma$. The spectrum is symmetric under $z\mapsto-\bar z$ by reality of the original dynamics.

## 2. Exact limit for a fixed stack

Choose finitely many widths $d_j>0$ in scaled path distance, with levels $a_j\in[0,1]$. Starting at the damper give successive groups of $\operatorname{round}(d_j/(2h))$ springs stiffness $1+h^2a_j$. Use stiffness 1 thereafter. Let $U(r),V(r)$ be the terminal value and derivative of the solution propagated through the continuous stack in order, satisfying
$$
 u''+(r+a_j)u=0\quad\text{on interval }j,\qquad u(0)=0,\quad u'(0)=1.
$$
Both functions are entire in $r$. Define
$$
 W(r)=U(r)^2+V(r)^2/r\quad(r>0).
$$
Along every sequence in the question,
$$
 \lim \frac{N\gamma}{h^2}\ =\ \frac1{\sup_{r>0} W(r)}.             \tag{2}
$$
The reciprocal is zero if $V(0)\ne0$. If $V(0)=0$, use the continuous extension $W(0)=U(0)^2$. Then $W$ is bounded and the rate in (2) is positive. Indeed $W(r)>0$ for $r>0$ by uniqueness, and $W(r)=O(1/r)$ at infinity since at each of the finitely many level changes the energy $u'^2+(r+a)u^2$ grows by at most a factor $1+1/r$, starting at one.

For the lower inequality we may assume $V(0)=0$ and consider modes with $E\ge0$ and $N\delta/h^2$ bounded above. We bound their normalized squared norm $h^2\sum|v_j|^2/N$ along subsequences. Set $Q=(z-2)/h^2$, $b_0=b_N=1$, $v_0=-i$, $v_{N+1}=0$. The recurrence gives the exact step
$$
 \binom{h v_{j+1}}{v_{j+1}-b_jv_j}
 =\frac1{b_j}
 \begin{pmatrix}1+h^2Q&h\\ h(Q-a)&1\end{pmatrix}
 \binom{h v_j}{v_j-b_{j-1}v_{j-1}},
 \quad b_j^2=1+h^2a .
$$
For bounded $Q$ this matrix is the identity plus $h$ times the continuous generator at $r=-Q$ with an $O(h^2)$ remainder. Over each group the product differs from the exact continuous transfer by $O(h)$, uniformly on compact sets of $Q$. Indeed, telescope against the exponential step, whose powers and the discrete powers are bounded by $(1+O(h))^{O(1/h)}$, then allow the $O(h)$ width error. Divide both state coordinates by $1+i$ so the initial state is $(h/(1+i),1)$. If the stack ends after $p$ path steps, its terminal state at site $p+1$ satisfies
$$
 U_h=U(-Q)+O(h),\qquad V_h=V(-Q)+O(h).
$$
The stack contributes $O(p/N)=o(1)$ to the normalized squared norm. With $D=N-p$ and $2\cos k=z$, the scaled soft-tail values are
$$
 Y_l=\frac{h v_{p+1+l}}{1+i}
 =U_h\cos(kl)+[(\cos k-1)U_h+h V_h]\frac{\sin(kl)}{\sin k},
 \qquad Y_D=0.                                                     \tag{3}
$$
Their contribution is $(2/N)\sum_{l=0}^{D-1}|Y_l|^2$.

Pass first to a bounded limit $Q\to q$, real since $\delta/h^2=O(1/N)$. Choose $k$ near zero with nonnegative imaginary part.

* For $q<0$, $k/h\to\sqrt{-q}$ and $N|\operatorname{Im} k|=O(N\delta/h)=o(1)$ by continuing inverse cosine along the short vertical segment. Thus (3) is a real-angle sine and cosine combination up to uniform $o(1)$, with limiting coefficients $U(-q),V(-q)/\sqrt{-q}$. The two mean squares tend to $1/2$ and the mixed mean tends to zero by a geometric sum since $D|\sin(\operatorname{Re} k)|\to\infty$. The norm limit is $W(-q)$.
* For $q>0$, $k/h\to i\sqrt q$. Here the wall condition gives the exact formula $Y_l=U_h\sin(k(D-l))/\sin(kD)$. Thus $|Y_l|\le K e^{-c h l}$ for some $c>0$. The contribution tends to zero. This covers any localized state without having to rule out its existence.
* For $q=0$, $k=o(h)$ and the bracket in (3) is $O(h^2+|k|^2/h)$, by $V(0)=0$ and $|Q|=O(|k|^2/h^2)$. If $D|k|$ stays bounded, the second term tends uniformly to zero since $Dh^2+1/(Dh)\to0$. Every subsequential limit of $Dk$ is a zero of cosine since $U(0)\ne0$ by uniqueness. These zeros are real odd multiples of $\pi/2$, giving mean square $1/2$ for the cosine by integration. If $D|k|\to\infty$, the bracket divided by $\sin k$ is $O(h^2/|k|+|k|/h)=o(1)$. Then (3) at $D$ forces $\operatorname{Im}(Dk)\to0$ by $|\cos w|\ge\sinh|\operatorname{Im} w|$ and $|\sin w|\le\cosh|\operatorname{Im} w|$. The geometric sum again applies. In both cases the norm limit is $W(0)$.

The remaining case is $\Delta=2-E$ with $\Delta/h^2\to\infty$. Use the state above with $\sqrt\Delta$ in place of $h$ in the first coordinate only. The step matrix becomes
$$
 M=b_j^{-1}\begin{pmatrix}z-1&\sqrt\Delta\\
 (z-1-b_j^2)/\sqrt\Delta&1\end{pmatrix}.
$$
It has determinant one and half-trace $\cos\theta=z/(2b_j)$. Uniformly, $|\sin\theta|\asymp\sqrt\Delta$, $N|\operatorname{Im}\theta|=O(N\delta/\sqrt\Delta)=o(1)$ by the same inverse cosine estimate, and $M-I\cos\theta=O(\sqrt\Delta)$. The power formula $M^l=I\cos(l\theta)+(M-I\cos\theta)\sin(l\theta)/\sin\theta$ bounds every partial transfer through a constant section. There are finitely many sections, so $v_j=O(1/\sqrt\Delta)$ throughout. The normalized squared norm tends to zero. This proves the lower inequality in (2).

For the reverse inequality, with no condition on $V(0)$, fix $r>0$ and take $m$ to be the nearest integer to $Dh\sqrt r/\pi$. Put $k=(m\pi+w)/D$, $z=2\cos k$ and propagate the recurrence from the left without imposing the wall. Locally uniformly in complex $w$, $k/h\to\sqrt r$ and $Q\to-r$. By the product estimate and (3), the analytic wall value satisfies
$$
 (-1)^mY_D\ \longrightarrow\ U(r)\cos w+\frac{V(r)}{\sqrt r}\sin w .
$$
The coefficients are real and cannot both vanish. Around a simple real zero of this sinusoid, Rouché's theorem gives a wall zero converging to it, hence an eigenvalue with $\operatorname{Im}(Dk)=o(1)$. The same geometric average as for $q<0$ applies directly because $D|\sin(\operatorname{Re} k)|\to\infty$. Thus $h^2\sum|v_j|^2/N\to W(r)$ for this mode, implying $\limsup N\gamma/h^2\le1/W(r)$. Taking the infimum over $r>0$ proves (2).

## 3. Five stiff layers

Use nine consecutive levels $1,0,1,0,1,0,1,0,1$. The first eight widths are $10^{-8}$ times
$$
 (173149333,\ 172425450,\ 265949729,\ 93637579,\
 19562937,\ 188328207,\ 1405829,\ 283368850).
$$
Choose the last width in $(0,2^{-10})$ to make $V(0)=0$. The signs are certified below. There is at most one such width because the terminal derivative at $r=0$ on the last layer is a nontrivial sinusoid of frequency one.

For $r\ge4$ consider $u'^2+r u^2$. It is conserved across a soft interval. On entry to a stiff interval the new conserved quantity increases by $u^2$, and on exit it decreases. The first increase is zero, and each subsequent one multiplies by at most $1+1/r$. Thus
$$
 W(r)\le (1+1/r)^4/r<50000/58319.
$$
On $0\le r\le4$ the accompanying checker proves $W(r)<50000/58319$. With (2) this implies the lower bound of (1).

### Reproducible finite check

Run `python -I -B check.py` in this directory. All enclosures use integers with denominator $2^{768}$, rounded outward, or exact rationals. Here is the mathematical justification.

For a width $d$ and level $a$ the transfer matrix has rows $(C,S)$ and $(-(a+r)S,C)$ with $C=\cos(d\sqrt{a+r})$ and $S=\sin(d\sqrt{a+r})/\sqrt{a+r}$. Expand these using their series in $a+r$ through index $M=128$. For $|r|\le1$ and $d\le3$ the omitted tail of either function is at most $6\cdot5^{258}/258!<2^{-768}$ by the term ratios. Thus every coefficient error in powers of $r$ is bounded by the same amount by Cauchy's estimate. The code pads each coefficient by one grid unit, so multiplication truncated at degree $M$ encloses the exact Taylor coefficients through that degree. The constant terms after eight layers bracket the final slope at both ends of the width interval. Bisection with 180 certified signs encloses the resonant width used for the last transfer.

For the complete stack, on $|r|=16$ the system on $(5u,u')$ has generator of maximum absolute row sum at most 5. The total width is below 13, so $|U|,|V|\le e^{65}<2^{104}$. On $[0,4]$ the remainders after truncating $U$ at degree 128 and $V/r$ at degree 127 are at most $2^{-153}$ by the geometric coefficient bound, using the exact zero of $V(0)$. Indeed the tail for $U$ is bounded by $2^{104}\sum_{j\ge129}4^{-j}$, and the corresponding bound for $V/r$ is a quarter as large. The two functions and their truncations have magnitude at most $2^{105}$. Hence $2^{-40}$ more than covers the error in $U^2+r(V/r)^2$.

Use the upper endpoints of the coefficients of this polynomial, add $2^{-40}$ to the constant and subtract a lower rounding of $50000/58319$. This bounds the desired difference from above on nonnegative arguments. For a polynomial $\sum p_j r^j$ of degree at most $m=256$ the Bernstein coefficients on $[0,4]$ are
$$
 B_i=\sum_{j=0}^i 4^j p_j \binom{i}{j}/\binom{m}{j}.
$$
The code rounds these upward and uses midpoint de Casteljau subdivision with upward rounding. Because all weights are nonnegative and sum to one, strict negativity of every upper coefficient on a subinterval proves the required inequality there. The run closes in eleven nodes through depth four. Unresolved signs or excessive subdivision raise errors.

## 4. A two-time test for arbitrary arrangements

Put $L=\sqrt{1+h^2}$. For the eigenvalues $\lambda_j$ of $J$ and their squared endpoint weights $w_j$ define
$$
 \mu_0(f)=\frac{1}{Nh}\sum_j f((\lambda_j-2)/h^2),\qquad
 \nu_0(f)=\frac1{h^3}\sum_j w_j f((\lambda_j-2)/h^2).
$$
For any fixed nonnegative continuous $f$ on $(-\infty,1]$ decaying exponentially at $-\infty$, ZC §2, equations (6) and (10), imply
$$
 \frac{N\gamma}{h^2}\big(\mu_0(f)+o(1)\big)\le\tfrac12\nu_0(f)+o(1).  \tag{4}
$$
We use this comparison along arbitrary admissible sequences. The signed combination below is nonnegative as a function, so no subtraction of inequalities in (4) is involved.

Write $f_t(y)=e^{ty}$ and choose
$$
 t=27/25,\quad s=9/5,\quad a=3/20,\qquad f=f_t-af_s .
$$
Since $as e^{s-t}<t$, this $f$ is nonnegative and increasing for $y\le1$. With $J_1$ the unit path, the quadratic form inequality
$$
 J\ \ge\ L J_1-2(L-1)I
$$
follows by bounding the form of $LJ_1-J$ by its maximum absolute row sum. By the min-max principle,
$$
 \liminf\mu_0(f)\ge\frac{1-a\sqrt{t/s}}{2\sqrt{\pi t}} .            \tag{5}
$$
Indeed the scaled eigenvalues of the lower matrix are $2L(\cos(\pi j/(N+1))-1)/h^2$. The Riemann sum in angle divided by $h$ converges to $\pi^{-1}\int_0^\infty f(-u^2)du$ by the Gaussian tail from $1-\cos\theta\ge2\theta^2/\pi^2$.

### Endpoint heat losses

Let $H_t^*$ be the endpoint heat value $h^{-3}[\exp(t(J_*-2I)/h^2)]_{11}$ on the half-line with all off-diagonals $L$. For an arbitrary finite arrangement extend it to the half-line with further off-diagonals $L$, including the missing edge $N$, and denote the corresponding value by $H_t$. Then
$$
 H_t^*\longrightarrow A_t=\frac{e^t}{2\sqrt\pi\, t^{3/2}},\qquad
 H_t=\nu_0(f_t)+o(1).
$$
The first limit follows from the sine transform below. The effect of extension is nonnegative and bounded by the same difference for the all-$L$ path, by expanding the exponential over walks which leave the finite path. The finite all-$L$ value tends to the same $A_t$ by ZC (11).

Let $W_l=\log(L/b_l)/\log L\in[0,1]$ for edge $l$ in this extension. Give each half-line walk from 1 back to 1 of length $m$ probability proportional to $(Lt/h^2)^m/m!$. If $Z$ is the sum of $W_l$ over all crossings, with repeats, put $X=(\log L)Z$ and $D_t=\mathbb E_t X$. Then
$$
 1-H_t/H_t^*=\mathbb E_t(1-e^{-X}),\qquad
 c_tD_t-o(1)\le 1-H_t/H_t^*\le D_t,\qquad
 c_t=(1-e^{-t})/t.                                                 \tag{6}
$$
Indeed $0\le X\le m\log L$ and $m\log L\to t$ in mean absolute deviation. To see this, regard the walk as a fair nearest-neighbor walk with Poisson length of mean $2Lt/h^2$, conditioned to stay positive and end at 1. The conditioning probability is $h^3 H_t^* e^{-2(L-1)t/h^2}$, of order $h^3$. Deviations of $m\log L$ from $t$ by any fixed positive amount have exponentially small probability before conditioning by the Poisson generating function. Their first moments are exponentially small as well by Cauchy–Schwarz and the bounded unconditioned second moment of $m\log L$. Thus conditioning preserves convergence in mean. The chord bound on $[0,t]$ and an error of at most $c_t(m\log L-t)_+$ prove (6). All statements hold at $s$ in place of $t$.

Write $D_t=\sum_{l\ge1}p_{t,l}W_l$. The coefficients have an explicit formula, where $K_j(t)=[\exp(t(J_*-2I)/h^2)]_{1j}$:
$$
 p_{t,l}=2\log L\, K_{2l+1}(t)/K_1(t).                            \tag{7}
$$
To verify (7), differentiate the endpoint exponential with respect to the log of the $l$th edge weight, at the constant path. This counts all crossings. For $X_0>2L$ the first row of the resolvent $(X_0-J_*)^{-1}$ is $\rho^j/L$ with $\rho+\rho^{-1}=X_0/L$, $0<\rho<1$, by the recurrence. Differentiating its first entry gives twice $L$ times the product at $l,l+1$, equal to twice the entry at $2l+1$. Comparing coefficients of the convergent power series in $1/X_0$ proves the identity for every matrix power and hence the exponential, giving (7).

The sine transform gives
$$
 K_j(t)=\frac2\pi\int_0^\pi\sin\theta\,\sin(j\theta)
                 e^{2t(L\cos\theta-1)/h^2}\,d\theta .
$$
Consequently uniformly for $lh$ in a fixed compact interval,
$$
 K_1(t)/h^3\to A_t,\qquad
 K_{2l+1}(t)/h^2=2lh\, A_t e^{-(lh)^2/t}+o(1).
$$
Scale $\theta=hu$ and use the same Gaussian tail as in (5). The second formula uses the sine integral obtained by differentiating the Fourier transform of $e^{-tu^2}$. Since $2\log L\sim h^2$, we have
$$
 p_{t,l}/h=2lh\,e^{-(lh)^2/t}+o(1).
$$
The coefficients sum to $\mathbb E_t(m\log L)\to t$, also the integral of $2x e^{-x^2/t}$ over the positive half-line. Nonnegativity therefore controls the tails uniformly in the limit.

### Combining the two times

Set $c=c_t$ and $B=aA_s/A_t=a e^{s-t}(t/s)^{3/2}$, with $0<B<c$. From (6) and $0\le W_l\le1$,
$$
 \begin{aligned}
 \limsup \nu_0(f)/A_t
 &\le1-B+\limsup\sum_{l\ge1}(Bp_{s,l}-cp_{t,l})_+\\
 &=1-B+\int_0^\infty 2x(B e^{-x^2/s}-c e^{-x^2/t})_+\,dx\\
 &=1-B+(s-t)c(B/c)^{s/(s-t)} .
 \end{aligned}
$$
The positive region starts at $x^2=st\log(c/B)/(s-t)$. This use of a common edge profile at both times is what improves the one-time bound. Combining with (4)–(5) and allowing an optimizer at each length gives
$$
 C_+\le\frac{e^t}{2t}\frac{1-B+(s-t)c(B/c)^{5/2}}{1-a\sqrt{t/s}}
 <\frac{1339611}{1000000}.
$$
The last inequality and all numerical parameter conditions are checked by rational interval arithmetic in the accompanying script. For $0<x<2$ the exponential after terms of degrees 0 through 23 has a positive remainder at most $2x^{24}/24!$. Square roots use integer square roots on a grid with spacing $2^{-80}$. This completes (1).

