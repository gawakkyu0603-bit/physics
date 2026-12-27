# A closed qutrit radius of 0.116621 for PC-273

**Theorem.** For the unscaled diagonal pair $A_1,A_2$ of [Soga, issue 943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), every pair $C_i=A_i+E_i$ of arbitrary complex $11\times11$ matrices satisfying
$$
 \boxed{\max_i\|E_i\|_{\rm op}\le r=.116621}
$$
admits an exact three-dimensional Knill–Laflamme code for the two errors. The maximum dimension is three by the [rank-four exclusion of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491), whose earlier existence radius was $.09445$. The optimal radius remains open. In order, the real and imaginary parts of the two diagonal labels are

~~~text
-1 -1  0 -2
 3  1 -1  0
-2  3  3  3
-3 -2  1 -2
-3  1  0  2
 3  3 -2 -3
 1 -1  0  1
-2  3  1  1
 0 -1  2  1
-3  1 -3 -3
 0 -3 -1  2
~~~

The proof uses two families of trial frames. An auxiliary linear functional of the errors makes the first test effective except near a particular diagonal perturbation on ten input columns. The same functional sets a weighted distance budget for the second test. A phase is chosen once in each argument, before testing the entire sphere. The code may depend on the errors.

## 1. Boundary principle

Use real Frobenius inner products, added over tuples, and Frobenius norms unless marked otherwise. Define
$$
 \mathcal H(X,Z)=(X^*X,Z^*Z,\Re(X^*Z),\Im(X^*Z)),\quad
 R_Y=Y_3+iY_4,\quad
 \Xi(Y)=\begin{pmatrix}Y_1&R_Y/2\\ R_Y^*/2&Y_2\end{pmatrix}
$$
with Hermitian real and imaginary parts. Then $\langle Y,\mathcal H(X,Z)\rangle=\operatorname{tr}(\Xi(Y)[X,Z]^*[X,Z])$.

Use affine maps $W,L,Y$ on the closed unit ball in $\mathbb R^{36}$, with $W$ a full-rank three-column frame, $L\in\mathbb R^4$ and $Y$ an invertible affine map onto its image in $\operatorname{Herm}(3)^4$ with zero in the interior. For the actual error pair $C$ and a continuous real scalar tuple $\lambda$ put
$$
 Q=W^*W,\qquad f=\mathcal H(C_1W,C_2W)-\lambda Q .
$$
If $\langle Y,f\rangle>0$ on the sphere then $f$ vanishes in the ball. Otherwise projecting $-f$ radially to the boundary of the ellipsoid $Y(\mathrm{ball})$ and applying $Y^{-1}$ gives a continuous self-map. Its Brouwer fixed point contradicts positivity. At a zero, $WQ^{-1/2}$ compresses all four $C_i^*C_j$ to scalars. Keeping the four scalar values independent gives the 36 real coordinates.

For reference matrices $A_i'$ write $K=\mathcal H(A_1'W,A_2'W)$, $P=[A_1'W,A_2'W]\Xi(Y)$ and $N=[(C_i-A_i')W]_{i=1,2}$ in block-row notation. The exact radial expression is
$$
 \langle Y,K-\lambda Q\rangle+2\langle P,N\rangle+\langle N\Xi(Y),N\rangle .
$$

## 2. The switch and outer test

Use $I=(1,6,8,3,7,10,11,2,5,9)$ in that order. Let $b_{ji}$ be the reference label in field `C` of `shear-b.json` minus $(A_i)_{jj}$ for $j\in I$. Take $w_{ji}$ from `rates` in `shear.py` in this order, two columns divided by $10^{10}$. Put
$$
 \Delta_i e_j=E_ie_j-b_{ji}e_j,\qquad
 d_w^2=10\sum_{j\in I,i}w_{ji}\|\Delta_i e_j\|^2,\qquad s=.093 .
$$
Here $\Delta_i$ has ten input columns and retains all eleven output rows.

For $d_w\ge s$ use `weighted-a.json` and the first three columns of each auxiliary $F_i,G_i,Z_i$. Let $S$ be diagonal unitary, one on site four, with the ten entries on $I$ taken from a row of the unnormalized order-ten Fourier matrix. Averaging over the rows kills every off-diagonal entry of $SF_iG_i^*S^*$, since the fourth row and column of $F_iG_i^*$ vanish. Its surviving diagonal differs from $w_{ji}b_{ji}$ by errors of total absolute sum at most $\xi$, computed using absolute real and imaginary parts. Thus for some $S$
$$
 \beta_S=2\sum_i\langle F_i,S^*E_i S G_i\rangle
 \le \sum_{ji}w_{ji}(r^2+|b_{ji}|^2)-s^2/10+2r\xi\le\tau .
$$
Indeed the average follows by expanding the weighted distance and using $\|E_ie_j\|\le r$. The checker verifies the last inequality with slack above $9.9\cdot10^{-10}$ for
$$
 \tau=.074963742492+\sum_i(\|F_{i,\rm tail}\|^2+r^2\|G_{i,\rm tail}\|^2),
$$
where the tails are the last three stored columns. We may use the conjugated pair throughout because the center commutes with $S$ and codes transfer back by $S$.

Use $A_i'=A_i$, $\lambda=L+r^2(1,1,0,0)$, affine $U,\sigma$ with $\sigma$ real, and
$$
 G=\begin{pmatrix}D_1&R_Y/2\\R_Y^*/2&D_2\end{pmatrix},\quad
 T=\operatorname{diag}(T_1,T_2),\quad
 P'=P-\sigma^2[F_1Z_1^*,F_2Z_2^*],\qquad J=P'-UG .
$$
For $D_i\succeq Y_i$, $G\succ0$, $T\succeq G^{-1}$ the radial expression is bounded below by
$$
 \begin{aligned}
 B_{\rm out}={}&\langle Y,K-LQ\rangle-r^2\operatorname{tr}(Q(D_1+D_2))
 -\langle P'+J,U\rangle-\langle JT,J\rangle\\
 &-\sigma^2\left(\tau+\sum_i(\|F_i\|^2+r^2\|G_i+WZ_i\|^2)\right).
 \end{aligned}
$$
Indeed add $\sigma^2(\beta_S-\tau)\le0$ and split $G_i=(G_i+WZ_i)-WZ_i$ in the scalar. The first term costs at most $\|F_i\|^2+r^2\|G_i+WZ_i\|^2$ by Young's inequality, and the second shifts $P$. Subtract $\sum_i\langle D_i-Y_i,r^2Q-N_i^*N_i\rangle\ge0$. Minimizing $2\langle P',N\rangle+\langle NG,N\rangle$ gives $-\langle P'G^{-1},P'\rangle=-\langle P'+J,U\rangle-\langle JG^{-1},J\rangle$. The stored tails of $Z_i$ vanish. Thus the identical polynomial uses all six stored columns with the net cutoff $.074963742492$. Only the three-column scalar is used for phase selection.

## 3. Inner test and shear

For $d_w\le s$, restrict to the ten inputs, with rectangular diagonal reference $A_i'$ given by the labels in `C`. Let $R\succ0$ be the stored inverse metric, $M=R^{-1}$, $M_{jj}\le10\min_i w_{ji}$. Averaging over the same Fourier rows on $I$ gives a phase $S$ with
$$
 \sum_i\|\widetilde S^*\Delta_i S M^{1/2}\|^2\le s^2,
$$
where $\widetilde S$ extends $S$ by one on the unused site. This follows by averaging $SMS^*$ to its diagonal. The references intertwine the phases. For the conjugated pair $\|N\|^2\le s^2\|W^*RW\|_{\rm op}$ by inserting $M^{1/2}M^{-1/2}$. The code transfers back by phase multiplication and zero extension.

Write $V=W-B_0$ with $B_0$ the field `B`. The tests below ensure $\|W^*RW\|_{\rm op}\le c+\operatorname{tr}(V^*RV)$ and $\|\Xi(Y)\|_{\rm op}\le1$. With $\lambda=L$, Young's inequality gives the radial lower bound
$$
 B_{\rm in}=\langle Y,K-LQ\rangle-\|P\|^2/d
 -(d+1)s^2(c+\operatorname{tr}(V^*RV)),\qquad
 d=33,\quad c=.359034293160 .
$$

The shift has a general design principle. In orthonormal coordinates $[X,U_0]$, suppose $W=X+U_0F$. Every positive definite $M$ has a unique block factorization
$$
 M=B_0 A_0 B_0^*+U_0\Lambda U_0^*,\qquad B_0=X+U_0Z,
$$
by taking $A_0=X^*MX$, $Z=U_0^*MXA_0^{-1}$ and the Schur complement $\Lambda$. Thus $W^*M^{-1}W=A_0^{-1}+(F-Z)^*\Lambda^{-1}(F-Z)$. Bound the first term by its operator norm $c$ and the second by its trace. Replacing $A_0$ by $I/c$ preserves this bound and only decreases the diagonal budgets used. The resulting row costs $\|B_0(j,:)\|^2/c+(U_0\Lambda U_0^*)_{jj}$ and the envelope $c+\operatorname{tr}((F-Z)^*\Lambda^{-1}(F-Z))$ are jointly convex in $c,Z,\Lambda$ for fixed $F$, by completing squares in the inverse terms. The shear $Z$ reallocates budget between rows while keeping the envelope quadratic on the sphere. The actual rounded matrices are checked directly.

## 4. Exact verification

Run `python -B shear.py` with Python and NumPy. Place these ten files together.

~~~text
shear.py        weighted.py   push.py       gain.py       verify.py
contact.py      shear-a.csv   shear-b.csv   shear-b.json  weighted-a.json
~~~

No other data or search are needed. All decimals are exact. Divide stored matrix and affine coefficients by $a=10^{12}$. Complex arrays start with real and imaginary parts. The 37 affine slices multiply $(1,u_1,\ldots,u_{36})$. The radius and net cutoff above supersede older values in the outer JSON.

* In both charts the real Gram matrix $H$ of the linear columns of $Y$ is positive definite. If $v$ consists of their products with the constant term, $H^2-vv^T\succ0$ gives $\|H^{-1}v\|<1$ and hence the interior zero. Positive definiteness uses realification and fraction-free elimination.
* For outer $W=W_0+\sum u_jW_j$, $Q_0=W_0^*W_0\succ0$. The Gram matrix of $Q_0^{-1/2}(W_0^*W_j+W_j^*W_0)Q_0^{-1/2}$ is below $4I$, checked using the adjugate. Thus the Hermitian part of $W_0^*W$ is positive. Also $\|Y\|\le .2+.9$, $D_i\succ1.1I$ and $D_i\succeq T_i^{-1}/.77$ by block tests. The constant and linear bounds on $T_1^{1/2}R_Y T_2^{1/2}$ are $.08,.512$. Since $.296<1/.77-1$, conjugation by $T^{1/2}$ gives $G\succeq T^{-1}\succ0$.
* For inner $W$, the field `X` gives $\|X^*X-I\|<10^{-4}$ and the sum of squared coefficient norms of $X^*(W-X)$ is below $10^{-8}$. Thus $X^*W$ is invertible by Cauchy–Schwarz. The constant and linear bounds for $\Xi(Y)$ are $.02,.98$. Ten Schur tests with diagonal blocks $R,10\min_i w_{ji}$ and coupling $e_j$ verify the metric budget. We have $B_0^*R B_0\prec(c-10^{-4})I$ and the coefficient squared norms of $B_0^*RV$ sum to less than $1/(8\cdot10^8)$. Hence $2\|B_0^*RV\|\le10^{-4}$ using $\|(1,u)\|\le\sqrt2$, proving the envelope.
* Each polynomial has degree at most four. Use the 702 entries $w=(u_i u_j)_{0\le i\le j\le36,\ j>0}$ in lexicographic order, $u_0=1$. Replace constants by $\sum u_j^2$ over positive indices and expand products by integer arithmetic. The checks subtract $10^{-6}+\|\mathcal F^Tw\|^2$, where $\mathcal F$ is the lower triangle in the corresponding CSV divided by $10^9$. The outer routines `verify.polynomial`, `gain.correction` and `push.outer` successively form the unshifted expression, shift $P$ and replace the temporary margin by $10^{-6}$, then subtract the net cutoff term. The inner expansion is in `shear.inner`. Integer Gram denominators before the CSV subtraction are $4a^9\,10^6$ and $4da^6$, respectively. The signed 64-bit CSV products are safe by the verified row squared norms below $2^{63}$ and Cauchy–Schwarz applied also to absolute sums. Other coefficient operations use arbitrary precision.
* Collect like terms, replacing quadratic terms by their product with $\sum u_j^2$ on the sphere. The squared coefficient norm of the 90,687 cubic and quartic residuals is below $4226661\cdot10^{-20}$ outside and $392000\cdot10^{-20}$ inside. The monomial vector has squared norm at most $(\sum u_j^2)^3+(\sum u_j^2)^4=2$. Thus each residual is smaller than the margin, proving strict positivity in both regions. The boundary principle completes the proof.

**Scope of the numerical limit.** Optionally run `python -B shear_upper.py` with `push_upper.py` added to the files above. For the fixed tests, changing just the switch and uniform cutoff cannot reach $.1166243$. At $s_+=.09347$ the inner polynomial is negative at the supplied rational sphere point, so the switch must be smaller. At $r_+=.1166243$ diagonal shifts of modulus $r_+$ at a common angle relative to $b_{ji}$ attain $d_w=s_+$ by continuity, since all target moduli lie in $(.11652,.11653)$ and angles zero and $\pi$ straddle this distance. Every phase then gives the same scalar, bounded below by the outer cutoff estimate with $s_+,r_+$ and the rounding allowance subtracted. Even at that lower cutoff the outer polynomial is negative at $u=e_1$. Both signs are checked rationally. The obstructions persist at larger radii by monotonicity. This concerns these fixed sufficient conditions and leaves the unrestricted radius open.
