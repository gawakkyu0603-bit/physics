# Independent mathematical review of PC-91007

**Assessment.** I found no blocking error. The proposed Lyapunov inequality proves that every bounded complete trajectory in the question is uniform. I reproduced the rational certificate and obtained a second certificate with the explicit constant $\eta=1/32$. The proof allows the field to reverse direction, rotate and pass through zero.

## Scope and prior results

I compared the manuscript and its checker with [the original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008) and [the fixed supporting note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/cosine-memory/blob/55f47506de51e5547331fc7386e9a2f6ab39ddb5/proof.md). The diffusion coefficient, drift sign, cubic feedback, positivity, regularity, mass and two-sided uniform bounds agree. With the normalized angular average $E$, the memory forcing is $(2\pi/3)E(eu^3)$. The factor $2\pi$ matters throughout the scalar comparison.

Sections 8–10 of the supporting note treat a fixed ray, rigid rotation and fields bounded by $1/4$. Section 13 leaves changing shape and direction open. The proposed proof works directly on a complete solution of the two equations. It uses neither those special cases nor the forward compactness argument of Section 11. My assessment concerns the stated rigidity question, with no claim about general kernels or the growth of unbounded forward solutions.

## Differential identity and orientation

Using $e''=-e$, periodic integration by parts gives $E(e'u_x)=p$, $p'=-p/2+MA$ and $H'=-I/2+A\cdot p$. The $A$-dependent part of $L'$ is minimized at
$$
 A_*=\tfrac74 M^{-1}p-\tfrac52p.
$$
Expanding the square independently gives
$$
 L'=(A-A_*)^TM(A-A_*)+krC+I-
 \left(\tfrac{49}{16}-\tfrac{25}{4}\det M\right)B.
$$
Here $M$ has trace one, so $r^2-p^TMp=(\det M)B$. Strict spatial positivity implies $M>0$ and $r<1$ at each time. Differentiating $|p|^2$ in fixed coordinates avoids differentiating a phase at $p=0$.

For a unit eigenvector $(\cos\theta,\sin\theta)$ of the smaller eigenvalue, $q=\sin^2(x-\theta)$ indeed has $E(qu)=s$. Squaring $E(\sin(2x-2\theta)u_x)=-2(1-2s)$ and using $E(q^2u)\ge s^2$ gives (3). The other Cauchy–Schwarz bound follows by testing $E(e'u_x)$ against $M^{-1}p$. Neither computation aligns $p$ with an eigenvector of $M$.

## Sign changes and degenerating weights

The sign issue in Section 2 is genuine. For a smooth, strictly positive test density take
$$
 K_n(x)=\frac1n\left|\sum_{j=0}^{n-1} e^{ijx}\right|^2,\qquad
 v=1+\cos x+\tfrac14 K_{16}(x+\pi),\qquad u=v^2/E(v^2).
$$
At the only zero of $1+\cos x$ the kernel equals $16$. Convolving the finite Fourier coefficients $(-1)^j(1-|j|/16)$ of the shifted kernel for $|j|<16$, I obtained
$$
 r=\frac{86}{563},\qquad
 C=-\frac{190057084875}{22842054016},\qquad
 I=\frac{4E(v_x^2)}{E(v^2)}=\frac{17508}{563}.
$$
Here $M$ is diagonal and $M_{11}=s=5309/18016$. Substituting $B=r^2/s$ and replacing $k$ by $21/10$ in the negative term gives $sL'>8$ for every $A$. This is a test at one time only.

In the first mass coordinate, $wx_y=1$ makes the phase contribution to the squared derivative exactly $1/4$. The endpoint traces have opposite signs after multiplication by the phase. The antiperiodic spectral gap is therefore applicable. Also
$E(u^3-3u+2)=Eu^3-1\le4I$, so multiplication of this nonnegative remainder by $\cos x\ge-1$ gives (4).

In the weighted coordinate, write $\rho$ for distance to the nearest endpoint in $x$. For fixed time, $f\asymp\rho^2$, the corresponding endpoint distance in $y$ is of order $\rho^3$, and $w_y=mf_x/f=O(\rho^{-1})$. Thus $|w_y|^2$ grows at most as the inverse two-thirds power of distance in $y$, which is integrable. The continuous zero traces and this estimate give $w\in H^1_0(0,2\pi)$. The two Jacobian factors yield $E f^3=m E_y w^2$ and $E_y w_y^2=m E(f_x^2/f)$. The cross term contributes $-2E(h_{xx}u)$, and $h_x^2/h=1+\cos x$ in the interior. These checks recover the sign and the full $m^2$ factor in (5). No uniform control of the inverse transformation as $m\downarrow0$ is needed.

For the Hölder estimate, $W=g^2(4-\cos x)/3$ and $(g-aq)_+\le g_+(1-aq)_+$. The quotient in $D(a)$ consequently vanishes continuously at the zeros of $W$. The assumption $b-as>0$ guarantees $D(a)>0$. I recovered the denominator $1-t^2/4-3t^4/8$ under the square root in the transformed integral for $D(0)$. The series tail and the three semicircle moments give the rational upper bound $708997129/3221225472<2/9$ for $D(0)^2$.

In the antipodal pairing, $q$ has period $\pi$ for every $\theta$. Both sides of the final radical comparison are nonnegative when $|z|\le1/2$, and the difference of their squares is $180z^2+9z^4$. For $a\ge1$ the transformed integrand is bounded by $1-t^2$, including the integrable endpoint limit at $a=1$. For $0<a\le1$, $\sqrt a(1-a/2)$ peaks at $a=2/3$. Together these estimates give $D(a)^2\le2/(27a)$. The substitution $a=b/(4s)$ yields $729/512>4/3$ even as $s$ tends to zero through positive values.

## Certificate and independent comparison

The change from $(X,Z)$ to $(Y,r^2)$ is safe since $0\le Y-X\le r^2-Z$ and increasing the argument of either line can add at most $Y-X$. I checked the signs of the interval bounds in Section 4. When $b_1<0<b_2$ and the first line dominates at the left endpoint, the value at the intersection minus $T$ is
$$
 \frac{(a_1-T)b_2-(a_2-T)b_1}{b_2-b_1}.
$$
The denominator is positive. The checker tests the numerator with the correct strict sign. Its four closed children cover each parent. Running **check.py** with Python 3.14.11 and assertions enabled reproduced the counts $1,18,64,262,512,311,339,324$ at depths 2 through 9, totaling 1,831 leaves. The recursion terminates without using a fallback approximation.

I also checked (7) by a separate rational binary subdivision. The following details specify the calculation. For $r\ge1/10$ divide by $r^2$ and put $U=Y/r^2$. On each box $[l,h]\times[d,e]$ use
$$
 U\ge U_0=\max\{1,(1-2e)^2/((1-e)h^2)\}.
$$
The first lower line has intercept $3k_0d$ and slope $1-4k_1h$. For the second line let $x$ and $y$ be the projections of $1/6$ and $1/3$ onto $[l,h]$, respectively. Define
$$
 \begin{aligned}
 P_*&=-\frac{23}{54l}+\frac{25}{9}+\frac{2l}{9}+\frac{52l^2}{27},\\
 Q_*&=\frac{4(1+2x)^4}{243x}-\frac{16(1-l)^3 e}{27l},\\
 R_*&=\max\{\min(dP_*,eP_*),Q_*\}.
 \end{aligned}
$$
Use intercept $\min(k_0R_*,k_1R_*)$ and slope $1-(32/27)k_1y(1-y)^2$. Indeed the expression for $P_*$ is the increasing function $[(9/2)b^3-(16/27)m^3]/r$ evaluated at $l$. The minimum of $(1+2r)^4/r$ is attained at $x$, and the maximum of $r(1-r)^2$ at $y$. The second slope is strictly positive.

Minimize the maximum of these two lines on $[U_0,\infty)$ by evaluating at $U_0$ if the first slope is nonnegative, and otherwise at the larger of $U_0$ and the intersection abscissa. Accept if this value exceeds $c(d)+1/32$. Bisect failed boxes in $r$ at even depths, starting at zero, and in $s$ at odd depths. For the same initial rectangle this took 281 leaves, maximum depth 17, with total area $9/20$. For $r\le1/10$ both hand estimates remain valid on replacing the cost coefficient by $c(s)+1/32$. Thus the second calculation gives a uniform admissible $\eta$ without dividing by $r$ near zero.

## The two infinite time directions

On compact time intervals strict positivity and classical regularity suffice to differentiate $H$. Its boundedness on the entire time axis uses the continuous extension of $u\log u$ at zero. The two uniform bounds make $L$ bounded, hence its continuous nonnegative derivative has finite integral on both half-lines. Choosing points of small derivative on successive unit intervals works separately at each end.

The decisive estimate is $B\le r^2/s\le L'/\eta$ at those points. It survives a possible degeneration of $M$. Also $r\to0$, so $1-4kr$ is eventually bounded away from zero and (1), (4) force $I\to0$. The spatial oscillation is at most $2\pi\sqrt I$. Thus $H\to0$ and $A\cdot p\to0$ along each sequence, which pins both monotone limits of $L$ to zero. The identity at $p=0$ then forces $I=A^TMA=0$ at every time. This argument requires no convergence assumption on the field and leaves room for the nonuniform forward example in the question.

This AI-assisted review includes exact arithmetic checks and a mathematical audit of the continuum argument. The result has not been formalized in a proof assistant.

## Author response

The proof retains the 1,831-box certificate with a positive, unspecified uniform margin. The explicit alternative margin in the review is unnecessary. Both time directions and the normalization of the memory equation are essential.
