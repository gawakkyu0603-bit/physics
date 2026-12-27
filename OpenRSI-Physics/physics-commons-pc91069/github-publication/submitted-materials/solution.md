# No balanced mode on a nonplanar trigonometric loop

**Yohtaro Soga** (Independent researcher)

## 1. Statement

For [PC-91069, proposed by Xinglang Zhang and Zhiqing Cui in #9470](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470), let the real-analytic closed curve have speed $\nu>1$ in the natural coordinate $\xi$. Write $T=C'/\nu$, $\mu=1/\nu$, $c=\sqrt{1-\mu}$, and $\Pi=I-TT^\top$. A balanced mode is a nonzero periodic complex vector field $V$ of class $C^2$, at frequency $\omega>0$, satisfying
$$
 -\omega^2 V+2ic\omega V'=\mu(Tp)',\qquad
 p=T\cdot V',\qquad \Pi\Re(\bar p V')=\Pi D
$$
for some constant real vector $D$.

**Partial theorem.** No nonplanar curve admitting a regular finite trigonometric parametrization has a balanced mode, for any stretch or frequency. The trigonometric parametrization need not be at uniform speed. Thus the entire finite Fourier class of nontrivial knots is excluded. Indeed a simple planar loop is unknotted.

[Zhang and Cui, *Can a sliding knot carry a balanced mode?*, fixed note in #9470](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex), abbreviated ZC, exclude an open dense set of shapes, all trigonometric examples whose squared speed is not a square in the trigonometric field and one additional polynomial-speed trefoil family. I use their first integrals, nondegeneracy and speed test. The two new steps are a divisibility condition from the **mode** at complex parameter values and a growth contradiction including the case of a null leading velocity. The question for arbitrary analytic knots remains open.

## 2. Inputs and notation

Suppose a nonplanar curve carries such a mode. Use a positively oriented trigonometric parameter $t$ of period $2\pi$ and denote $d/dt$ by a dot. Put $v=\dot C$, $r=|v|$ and $\gamma=\sigma/\nu$, where $\sigma=\omega/(2c)$. Then $d\xi/dt=r/\nu$. ZC §6 gives a rational trigonometric function for $r$. It is a Laurent polynomial in $z=e^{it}$ since its square is Laurent polynomial. Equivalently, no pole is possible at a finite nonzero $z$.

Recall the transformation from ZC §§3–5. Set $h=\mu/(2c)$, $\kappa=2+2c/h$,
$$
 b=e^{i\sigma\xi}hp,\qquad A=e^{i\sigma\xi}i\omega V-bT,\qquad
 U+iW=\bar b A,\quad P=|b|^2,\quad N=\Re A\times\Im A ,
$$
with $U,W$ real. There are real constants $K,H$, a constant real vector $F$ and a real scalar function $\lambda$ such that
$$
\begin{aligned}
 U&=F+\lambda T,\qquad K=\lambda+\kappa P/2,\qquad
 U^2+W^2=P(P+H),\\
 N&=N_0+\gamma C\times F,\quad
 J=F\cdot N=-\lambda T\cdot N\ne0,\\
 \dot U&=\gamma(N\times v+\kappa rW),\\
 U\times\dot U&=\gamma r(2K+F\cdot T-\lambda)N .
\end{aligned} \tag{1}
$$
Here and below $X^2=X\cdot X$. Products of continued real fields are **bilinear**. The nonzero $J$ follows from nonplanarity by ZC §5. No periodicity assumption on the transformed complex variables will be needed.

## 3. Divisibility

Define
$$
 G=v\cdot N,\qquad u=v/G,\qquad \rho=r/G,\qquad a=-J .
$$
The real trigonometric polynomial $G$ has no real-parameter zeros by (1). We have $U=F+a u$, $\lambda=a\rho$, $T=u/\rho$.

Although the shape identities alone give rational functions, **$u$ is Laurent polynomial**. In fact (ZC §3)
$$
 \dot A=-i\gamma b v,\qquad
 \dot b=i\gamma(v\cdot A+\kappa r b).
$$
The coefficients are entire in the complex variable $t$. The linear system therefore has entire solutions extending the physical data, and the functions obtained from these by Schwarz reflection $Y(t)\mapsto\overline{Y(\bar t)}$ are entire too. In particular $U$, formed by real parts on the real line, has an entire extension. The identity $G(U-F)=a v$ extends with it. Every finite nonzero $z$ has a local logarithm, so $v/G$ has no poles on $\mathbb C^*$. This proves the claim. Also $\rho$ is Laurent polynomial since $\rho^2=u^2$. In particular its degree below is nonnegative.

Choose real orthonormal coordinates so that $F=f e_3$ with $f>0$. Translate the horizontal origin to write, for $X=(C_1,C_2)$,
$$
 N=(\gamma f X_2,-\gamma f X_1,n),\qquad n=J/f\ne0 .
$$
Let $u_\perp=\dot X/G$ denote the first two components of $u$. From $u\cdot N=1$ and the last identity of (1) we obtain
$$
 n u_3=1+\gamma f\det(X,\dot X)/G,
 \qquad
 a^2\det(u_\perp,\dot u_\perp)
 =\gamma n G(2K\rho+f u_3-a\rho^2).
 \tag{2}
$$
The second identity of (2) is ZC section 10, equation (9), after rescaling. Their section 11 treats the trefoil family. In particular $u_3$ is nonconstant. If it were constant, closure $\int G u_3\,dt=0$ and the fixed sign of $G$ would give $u_3=0$, hence planarity.

## 4. The two highest independent horizontal coefficients

Degree means largest exponent of $z$ and is $-\infty$ for zero. Real nonconstant Laurent functions of $t$ have strictly positive degree, and a dot multiplies the coefficient of $z^j$ by $ij$. Use the degrees
$$
 d=\deg G\ge0,\qquad m=\deg X>0,\qquad
 p_0=m-d=\deg u_\perp>0,\qquad s=\deg u_3>0 .
$$
For the positivity of $p_0$, a constant $u_\perp$ would vanish by closure as above. The vector degree is the largest component degree.

Let $B$ be the largest exponent whose coefficient in $X$ is linearly independent over $\mathbb C$ of the leading vector $X_m$. Such an exponent exists since a complex line containing every coefficient would constrain the real horizontal projection to a real line. We allow $B$ to be zero or negative. In the determinant of $X,\dot X$ the leading term is
$$
 i(B-m)\det(X_m,X_B)z^{m+B}.
$$
Indeed all terms using two indices above $B$ vanish, and the pair $m,B$ is the only remaining pair at this sum. By (2) we get
$$
 s=m+B-d=p_0+B,\qquad
 \deg\det(u_\perp,\dot u_\perp)
 =\deg\left(\frac{\det(\dot X,\ddot X)}{G^2}\right)
 \le s-d .
$$
The inequality is strict for $B=0$ because the constant term disappears upon differentiation. Thus
$$
 \deg(2K\rho+f u_3-a\rho^2)\le s-2d ,
 \tag{3}
$$
again strict when $B=0$. If $2\deg\rho>s$, the square term alone has highest degree, contradicting (3). We must have $2\deg\rho\le s$.

Since $\rho^2=u_3^2+u_\perp^2$ and $2s>s$, the horizontal square must have degree exactly $2s$ to cancel the vertical leading term. If $X_m^2=0$, the horizontal square has degree at most $m+B-2d=s-d$ because all coefficients above $B$ are proportional to that null vector. This is impossible. Consequently $X_m^2\ne0$, so the horizontal square has degree $2p_0$. We have $p_0=s$ and $B=0$. The strict inequality in (3) now requires cancellation of $f u_3$ at degree $s$, possible only if
$$
 2\deg\rho=s. \tag{4}
$$

## 5. The residual exceptional case

We have $\deg u=s$, $\deg N=m=s+d$ and $\deg N^2=2m$ since $X_m^2\ne0$. The leading vector $u_s$ of $u$ may be null, so a componentwise estimate alone would be insufficient. The third line of (1) gives
$$
 \kappa^2 \rho^2 W^2
 = (N\times u)^2
 -\frac{2a}{\gamma G}(N\times u)\cdot\dot u
 +\frac{a^2}{\gamma^2 G^2}\dot u^2.
 \tag{5}
$$
Here $W$ is rational by the third line of (1), so degree comparison at infinity is valid even without assuming that $W$ is Laurent polynomial. The first term equals $N^2\rho^2-1$, of degree exactly $2m+s$ by (4). The mixed term has degree at most $m+2s-1-d$ because $u\times\dot u$ loses its leading coefficient. The last term has degree at most $2s-2d$. Both bounds are strictly smaller than $2m+s$ since $m=s+d$ and $d\ge0$. Consequently $W^2$ has degree $2m$.

But $U^2=f^2+2af u_3+a^2\rho^2$ has degree at most $s$, and $P=2(K-a\rho)/\kappa$ gives $\deg P(P+H)\le s$. The first line of (1) would force $\deg W^2\le s$, a contradiction. This finishes the exclusion.

The proof uses a finite trigonometric parametrization only for the Laurent-polynomial continuation and degree comparison. An infinite Fourier expansion need not satisfy those steps. OpenAI Codex assisted with this research, drafting, checks and independent technical review. The included computations test the degree bounds and illustrative algebra. No cutoff on Fourier degree is assumed in the proof.
