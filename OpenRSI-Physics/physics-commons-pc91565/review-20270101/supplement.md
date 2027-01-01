# Recurrence, convergence and the small-radius estimate for the sharp sphere bound

Supplement to [PC-91565, #16008](https://github.com/OpenRSI-Foundation/physics-commons/issues/16008), expanding §§3–4 of the [fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/90aa295f19d1a0ceb0d568f1d4ccf083b4a2be85/OpenRSI-Physics/physics-commons-pc91565/sharp-constant/proof.md). The result remains computer-assisted. The compact interval uses the original §5 certificate. Here $u$ is reserved for the scalar integration variable. The normalized source vector is $v_x$.

## 1. Connection to the force and the boundary estimate

Use the fixed-charge instantaneous model of [Zhang and Cui, §§1–3](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md). For radii $a,b>0$ and separation $d>a+b$, set $r=a/d$, $s=b/d$. On the two blocks $n,m\ge1$ put
$$
 K_{nm}=\binom{n+m}n r^{n+1/2}s^{m+1/2},\quad
 L=\begin{pmatrix}0&K\\K^*&0\end{pmatrix},\quad
 H=I+L,\quad T=I-L,\quad D_n=2n+1 .
$$
With $f(x)_n=x^{n+1/2}$ and $g=(Q_2 f(r),Q_1 f(s))$, the electrostatic input is that $W=dU_{\rm int}$ is the minimum of $Q_1Q_2+\langle p,Hp\rangle/2+\langle g,p\rangle$. Here the isolated self energies are removed and the Coulomb constant is one. The positive-degree equipotential equations are $Hp=-g$ in the normalization of [#15806, §1](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md).

For clarity, the full contact matrix including degree zero has row and column sums $\sqrt{s/r},\sqrt{r/s}$ in its off-diagonal block by the binomial series, hence norm at most one. Scaling from contact gives the factor $(r+s)^{n+m+1}$ and $\|L\|\le(r+s)^3<1$. Polynomial factors in the indices are dominated by the geometric scaling locally, so $p=-g-Lp$ and its log-distance derivatives decay exponentially. With dots denoting differentiation in $\log d$, $\dot L=-(DL+LD)/2$, $\dot g=-Dg/2$ give
$$
 \dot p=Dp/2-H^{-1}Dp,\qquad \dot W=\langle p,Dp\rangle/2 .
$$
Thus for $F=-U_{\rm int}'$, one has $(d^3F)'=W-\ddot W=Q_1Q_2+(E-P)/2$, where
$$
 P=\langle g,H^{-1}g\rangle,\qquad E=\langle Dp,TH^{-1}Dp\rangle .
$$
Both vanish at infinity since $g,Dg,DL$ tend to zero in norm.

Write $v_{x,n}=\sqrt{1-x^2}\,x^{n-1}/D_n$ and let $U$ have columns $v_r,v_s$ supported on their respective blocks. Then $V=DU$ has orthonormal columns and $g=Vb_0$ for a positive coefficient vector $b_0$. Put $\kappa=(V^*LV)_{12}$ and $S=U^*(2T^{-1}-I)U$. Cauchy–Schwarz gives
$$
 P\ge \|b_0\|^2/(1+\kappa),\qquad
 P^2=|\langle Dp,Ub_0\rangle|^2\le E\, b_0^* S b_0
$$
since $(TH^{-1})^{-1}=2T^{-1}-I$. It therefore suffices to bound $\kappa\le1/2$ and $b_0^* S b_0<2\|b_0\|^2/3$.

At $r+s=1$ define $S$ by the Green form of §2 below. The binomial sum for $\kappa$ is
$$
 \sqrt{\frac{(1-r^2)(1-s^2)}{rs}}
 \left(\frac1{1-r^2-s^2}-\frac1{1-r^2}-\frac1{1-s^2}+1\right)
 =\frac{1+2rs}{2\sqrt{2+rs}}\le\frac12 .
$$
As in the original §2, shrink $x\le1/2$ to $\theta x$ in one block, $0<\theta\le1$. Every nonzero path of length $j\ge1$ has at least $x^{3j/2}$ and at most $\min(j,2)$ factors $\sqrt{1-x^2}$. After division by $x$ the remaining factor is increasing on this range, using monotonicity of $\sqrt{x(1-x^2)}$ and $x^2(1-x^2)$. Hence each path scales by at most $\theta$. The zero-length diagonal is $m(x)=\|v_x\|^2$. Its terms for $n\ge2$ also scale by at most $\theta$, and the first term exceeds $\theta(1-x^2)/9$ after shrinking by $(1-\theta)(1+\theta x^2)/9\le(1-\theta)/6$. The unchanged diagonal is at most $1/9$. Thus for any fixed nonnegative coefficients the new quadratic form is bounded by $\theta$ times the old one plus $(1-\theta)\|b_0\|^2/6$. Start at equal contact ratios if both targets are at most $1/2$, otherwise hold the larger target fixed and start its partner at the complementary ratio. This is a comparison of absolutely convergent sums, with no continuity assumption on an inverse at contact.

## 2. The full chain, killing and the Green form

Now $r+s=1$, with both ratios positive. Complete $L$ to $\widetilde L$ by including both indices zero. The vector $c$ with block values $1/\sqrt r,1/\sqrt s$ satisfies $\widetilde Lc=c$. Therefore $\widetilde L_{ij}c_j/c_i$ is a stochastic matrix. Every cross-block entry is positive. The two-step transition within block one is the unmodified product $\widetilde K\widetilde K^*$, since the conjugating factors cancel.

The following derivation of recurrence avoids a spectral completeness assumption. With $t=1/s$, the row generating function of that product is
$$
 \frac{r^{n+1}s(1-rz)^n}{(1-rz-s^2)^{n+1}}
 =D_t(z)^{-1}F_t(z)^n,\quad
 D_t(z)=1+t(1-z),\quad F_t(z)=1-\frac{1-z}{D_t(z)} .
$$
Indeed sum first in the final index using $\sum_m\binom{m+j}j(rz)^m=(1-rz)^{-j-1}$, then in the intermediate index $j$. Composing two such kernels substitutes $F_v$ for $z$ and divides by $D_v$. Since $D_t(F_v)D_v=D_{t+v}$ and $F_t(F_v)=F_{t+v}$, the return probability to the first zero state after $2j$ steps is $1/(1+jt)$. The sum diverges. If the eventual return probability were $p_0<1$, conditioning successively at return times would give expected total visits $1/(1-p_0)$ including the initial visit. This contradiction proves recurrence. From the first zero state any other state can be reached along a positive probability path with no intervening return. A positive probability of never hitting the first zero from that state would contradict recurrence. In particular the hitting time $\tau$ of either zero, starting from a positive degree, is finite almost surely.

On the positive degrees, $L$ corresponds to killing at that first hit. In particular
$$
 (L^N c)_i=c_i\,\Pr_i(\tau>N)\longrightarrow0,\qquad
 Tc=q=(f(r),f(s)).
$$
The latter equality follows from the removed zero column in each block. Summing $L^j q$ for $0\le j<N$ gives $c-L^N c$, so $Rq=c$ pointwise for $R=\sum_{j\ge0}L^j$. Similarly $RT e_i=e_i$ for each coordinate vector by $0\le L^Ne_i\le L^N c/c_i$. No $\ell^2$ membership of $c$ is needed.

### Absolute convergence, including signed data

Take $0<\rho<1$. The bounded positive definite $R_\rho=(I-\rho L)^{-1}$ satisfies $R_\rho\ge I/(1+\rho)$. Its first diagonal block is $(I-\rho^2KK^*)^{-1}$. Let $P_t$ denote the full two-step matrix above. Its compression to positive indices exceeds $KK^*$ by the positive rank-one contribution from the intermediate zero. For a finite test vector $w$ with $w_0=0$ and $W_0(u)=\sum w_n L_n(u)$ in ordinary Laguerre polynomials, this gives
$$
 \langle w,(I-\rho^2KK^*)w\rangle
 \ge\int_0^\infty |W_0(u)|^2(1-e^{-tu})e^{-u}\,du .
$$
Indeed $P_t(n,m)=\int_0^\infty L_n L_m e^{-(1+t)u}\,du$. Integrating the two generating functions $(1-z)^{-1}\exp(-uz/(1-z))$ gives the double series $1/[1-zw+t(1-z)(1-w)]$, agreeing with the row formula. At $t=0$ it gives orthonormality.

For finite $h$ on the positive indices put $Z_h(u)=\sum h_n(L_n(u)-1)$. Then $\int W_0 Z_h e^{-u}du=\langle w,h\rangle$ since $w_0=0$. Complete the square under the integral and take the supremum of $2\langle w,h\rangle-\langle w,(I-\rho^2KK^*)w\rangle$ over finite $w$. Density suffices for this discounted bounded inverse. With $y=1/t$ this yields
$$
 \langle h,(R_\rho)_{11}h\rangle\le
 \int_0^\infty\frac{|Z_h(u)|^2 e^{-u}}{1-e^{-u/y}}\,du
 \le B_y(h)=\sum h_n^2+\left(\sum h_n\right)^2
      +y\sum_{j\ge1}\frac1j\left(\sum_{n\ge j}h_n\right)^2 .
$$
Use $(1-e^{-v})^{-1}\le1+1/v$ and telescope $L_n-1$. The differences $L_j-L_{j-1}$ for $j\ge1$ have Gram matrix $\mathrm{diag}(1/j)$ for the weight $e^{-u}/u$. Indeed integrating the product of their generating functions $\exp(-uz/(1-z))-1$ gives $-\log(1-zw)$ by the exponential difference integral. The generating functions may be integrated near zero by exponential domination, with the subtractions removing the singularity at $u=0$. These calculations recover the Laguerre inputs of [#15806, §§2–3](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md).

For exponentially decaying $h$, its omitted tails tend to zero in $B_y$ by geometric domination. Thus the finite sums converge in both weighted norms, hence also in the integral with the reciprocal weight. Apply the same reasoning on block two, interchanging $r,s$. Cauchy–Schwarz for $R_\rho$ gives
$$
 \langle e,R_\rho e\rangle\le 2[B_s(e_1)+B_r(e_2)] .
$$
For two exponentially decaying sources $e,h$, apply this bound to $|e|+|h|$. All matrix entries in the Neumann expansion are nonnegative. Monotone convergence as $\rho\uparrow1$ gives $\sum_{i,j,k}|e_i|(L^k)_{ij}|h_j|<\infty$, proving absolute convergence for signed pairings, also with a coordinate vector as one input. The lower bound passes to $R\ge I/2$ on this form domain. In the original §5, $Y=TC$ has exponentially decaying columns and $RY=C$ follows from the telescoping identities. Thus $Y^*RY=C^*Y$ is well defined and positive definite on the three independent columns. This justifies the projection used by the compact certificate.

## 3. Endpoint estimates with distinct scalar and vector notation

Suppose $0<r\le1/64$, $s=1-r$. On block one, $v_{r,n}=\sqrt{1-r^2}\,r^{n-1}/(2n+1)$. Insert $1/(2n+1)=\int_0^1 z^{2n}\,dz$ in $Z_{v_r}$. With $w=rz^2$, the generating function for $L_n(u)-1$ is $(\exp(-uw/(1-w))-1)/(1-w)$. It converges absolutely and uniformly in $w\in[0,r]$ for each $u$. The bound $1-e^{-x}\le x$ therefore gives
$$
 |Z_{v_r}(u)|\le u\sum_{n\ge1}n v_{r,n}\le u/(3s^2),\qquad
 \sum_n v_{r,n}\le1/(3s).
$$
Use $(1-e^{-v})^{-1}=1+e^{-v/2}/(2\sinh(v/2))\le1+e^{-v/2}/v$. In the single-block integral the part after $1$ contributes at most
$$
 \frac{s}{9s^4}\int_0^\infty u e^{-(1+1/(2s))u}\,du
 =\frac{s}{9s^4(1+1/(2s))^2}\le\frac4{81s^4}.
$$
Since $S_{11}=2\langle v_r,R_{11}v_r\rangle-m(r)$, this gives
$$
 S_{11}\le\frac19+\frac{2}{9s^2}+\frac8{81s^4}<.446,\qquad
 m(r)\ge(1-r^2)/9>.111 .
$$

On block two, $\sum_{n\ge1}(2n+1)^{-2}<1/4$ by comparison with the telescoping $1/[4n(n+1)]$. Hence $m(s)<r/2<.008$. Let $\ell=\sum_n v_{s,n}$ and $A=\log(4/r)$. Summing the inverse hyperbolic tangent series gives
$$
 \ell=\frac{\sqrt{1-s^2}}s
       \left(\frac{\mathrm{arctanh}\sqrt s}{\sqrt s}-1\right)
 \le\frac{\sqrt{2r}}s\left(\frac A{2\sqrt s}-1\right)<.324
$$
because $2\mathrm{arctanh}\sqrt s=\log((1+\sqrt s)^2/r)$. The upper bound increases in $r$. Indeed $1/s$ increases and $2\sqrt r$ times the derivative of $\sqrt r(A/(2\sqrt s)-1)$ equals
$$
 \frac{A/2-1}{\sqrt s}-1+\frac{rA}{2s^{3/2}}>0
$$
since $A\ge8\log 2>4$. At $r=1/64$ use $\sqrt{2r}<.177$, $\sqrt s>.992$, $\log2<.694$. For the last inequality, in $\log 2=2\sum_{j\ge0}3^{-2j-1}/(2j+1)$ retain $j=0,1,2$ and bound the remainder by the geometric sum with denominator $7$.

Since $v_{s,n+j-1}\le s^{j-1}v_{s,n}$, the sum of the weighted squared tails in $B_r$ is bounded by $-\ell^2\log(1-s^2)/s^2$ before multiplication by $r$. Thus
$$
 S_{22}\le m(s)+2\ell^2(1-r\log(1-s^2)/s^2)<.235 .
$$
Here $1-s^2\ge r$ and $r\log(1/r)$ increases up to $1/64$.

Finally $(R_\rho)_{12}=\rho K(R_\rho)_{22}$ and $(R_\rho)_{11}-I=\rho^2K(R_\rho)_{22}K^*$. Apply Cauchy–Schwarz in $(R_\rho)_{22}$ to $\rho K^*v_r,v_s$, then take $\rho\uparrow1$ in the three scalar pairings. With $S_{12}=2\langle v_r,R_{12}v_s\rangle$ this gives
$$
 S_{12}^2\le(S_{11}-m(r))(S_{22}+m(s))
 <(.446-.111)(.235+.008)
 <(2/3-.446)(2/3-.235).
$$
Both diagonal gaps are positive, so $S<(2/3)I$ on this interval. The remaining interval $[1/64,1/2]$ is covered by [the original §5 program](https://github.com/gawakkyu0603-bit/physics/blob/90aa295f19d1a0ceb0d568f1d4ccf083b4a2be85/OpenRSI-Physics/physics-commons-pc91565/sharp-constant/contact.py). Exchange the blocks for $r>1/2$. Returning to §1 gives $E>P$ for every finite strict separation with positive charges. The limiting ratio at infinity is one. Contact is used only for comparison.
