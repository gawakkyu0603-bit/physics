# Equal currents attain the critical dipole error scale

**Answer to [PC-91102, issue 9701](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701).** Yes. With $\Lambda=(2\pi^2N)^{1/3}$, take $M$ to be the largest even integer at most $\Lambda-1$. For all sufficiently large $N$ there is an equal-weight rule on the unit circle of degree at least $M-2$ for the probability measure
$$
(1-\cos\theta)\frac{d\theta}{2\pi}.
$$
In particular $d_N>\Lambda-5$. For the RMS error in the question, $|m_k|\le1$ then gives
$$
E_N(a)\le \frac{a^{M-2}}{\sqrt{1-a^2}}
\le \frac{a^{-5}}{\sqrt{1-a^2}}\,a^\Lambda,\qquad 0<a<1 .
$$
The remaining finitely many sizes only change the constant for each fixed $a$.

The starting weighted grid, cumulative counts, use of the first two displacement moments and the fixed-point method come from [Zhang and Cui, Sections 3 and 8–14](https://github.com/DelicateNorman/critical-dipole/blob/15223f65d5f77796b17f4e9f61821c28742d1f21/proof.md). Their construction leaves a growing number of harmonics unused. Here we deliberately round the counts differently near the density zero. The resulting cubic discrepancy has a Hilbert transform whose remainder after subtracting the constant and quadratic terms is positive. We realize the subtraction with just the constant and first periodic harmonic. This leaves enough room for integer rounding farther away and for all higher displacement moments.

## 1. Counts with a prescribed discrepancy

All grid indices are modulo $M$, and $|j|$ in estimates denotes distance to zero modulo $M$. Set
$$
h=2\pi/M,\quad w_j=\frac NM(1-\cos hj),\quad
R=M^{2/5},\quad \kappa=\frac{(\Lambda/M)^3-1}{3},\quad
H=\kappa R^3,\quad \sigma=\kappa R .
$$
Here $w_j$ is measured in wires. The grid with these real counts integrates every harmonic of order at most $M-2$ exactly since multiplication by $1-\cos\theta$ raises degree by at most one. We have $\kappa\asymp M^{-1}$, $H\asymp M^{1/5}\to\infty$ and $\sigma\asymp M^{-3/5}\to0$.

Fix an even smooth cutoff $\phi$ equal to one on $[-1,1]$, zero outside $[-2,2]$, and nonincreasing on the positive axis. Define
$$
A(x)=\frac{x^3-x/4}{3}-\frac NM
\left(x-\frac{\sin(hx)}{2\sin(h/2)}\right),\qquad
a_j^*=\phi((j+1/2)/R)\,A(j+1/2)
$$
using the representative of $j+1/2$ nearest zero. For $0\le j<M/2$ the formula for $A(j+1/2)$ is the sum of $l^2-w_l$ from $l=1$ through $j$. For these $j$ choose $a_j$ so that
$$
a_j+\sum_{l=1}^j w_l
$$
is the nearest integer to $a_j^*+\sum_{l=1}^j w_l$, using either choice at ties. Extend by $a_{-j-1}=-a_j$. Thus $a=a^*+b$ with $|b_j|\le1/2$ and $b_j=0$ for $|j+1/2|\le R$ in the centered convention. Put
$$
c_j=w_j+a_j-a_{j-1}.
$$
These symmetric counts are integers away from $M/2$, hence also at $M/2$ by total mass $N$. We have $c_0=0$, $c_{\pm1}=1$ and $c_j=j^2$ for $|j|\le R-1$.

We will use the smooth convergence on the real line
$$
B_M(y)=\phi(y)A(Ry)/H\ \longrightarrow\ B(y)=-y^3\phi(y)
\quad\text{in every fixed }C^k.                                      \tag{1}
$$
Indeed the leading term of the second summand subtracted in $A(x)$ is $(\Lambda/M)^3(x^3-x/4)/3$. The rest at $x=Ry$ on $|y|\le2$ is $O_k(R^5/M^2)$ including derivatives in $y$, by the convergent sine series and $R/M\to0$. After division by $H$ this is $O_k(R^2/M)=o(1)$. In particular the smooth count correction is $O(H/R)$ per step. As $w_j\asymp j^2$ for $1\le |j|\le M/2$, this proves $c_j\asymp j^2$ off zero and $c_j\ge2$ for $|j|\ge2$ for large $M$. We also have $|a_j^*|\le C\kappa(1+|j|)^3$ by the same Taylor bound with $1+|j|$ in place of $R$.

## 2. An inverse with only the first harmonic free

At grid site $j$ use offsets $u_{jr}$ in grid steps. Write $p_{m,j}=\sum_r u_{jr}^m$, with $d=p_1$ and $s=p_2$. We work with symmetric designs, so $p_{m,-j}=(-1)^m p_{m,j}$. The transform convention is $\widehat y_k=\sum_j y_j e^{2\pi i kj/M}$. With $t=k/M$, exact matching for $0<|k|\le M-2$ becomes
$$
\widehat d_k+i\pi t\widehat s_k
=f_*(t)\widehat a_k+\sum_{m\ge3} f_m(t)\widehat p_{m,k},\qquad
f_*(t)=\frac{e^{2\pi it}-1}{2\pi it},\quad
f_m(t)=-\frac{(2\pi it)^{m-1}}{m!}.                                  \tag{2}
$$
This follows by expanding the displaced exponentials, subtracting the grid and dividing by $2\pi it$. The zero mode is already exact.

For a source $f(t)\widehat y_k$ first solve both copies, even at the extra frequencies $\pm(M-1)$. At $0<t<1$ use the periodic multipliers
$$
S_f(t)=\frac{f(t)-f(t-1)}{i\pi},\qquad
D_f(t)=f(t)-i\pi tS_f(t).
$$
At zero prescribe $S_f(0)=0$, $D_f(0)=f(0)$ with removable values understood. The two equations use $t$ and $t-1$. Denote the resulting sequences by $S(y),D(y)$, summing over sources when appropriate. They are real with $S$ even and $D$ odd for each of our sources. For the moments this follows from the parity of $p_m$ and the powers of $i$. For a discrepancy $y_{-j-1}=-y_j$, the centered transform $e^{i\pi t}\widehat y_k$ is imaginary and odd. On $0<t<1$,
$$
e^{-i\pi t}S_{f_*}(t)=\frac{-i\sin(\pi t)}{\pi^2t(1-t)},\qquad
e^{-i\pi t}D_{f_*}(t)=\frac{(1-2t)\sin(\pi t)}{\pi t(1-t)} .
$$
These give the required parity, including $D=0$ in frequency $M/2$.

For the period-$M$ function
$$
J(x)=\frac{\sin^2(\pi x/M)}{\sin^2(\pi/M)}
$$
define corrected outputs, writing $S_j,D_j$ for the uncorrected ones,
$$
\mathcal S_j=S_j-S_0-J(j)(S_1-S_0),\qquad
\mathcal D_j=D_j-\tfrac12J'(j)(S_1-S_0).                              \tag{3}
$$
Indeed adding $(G'/2,G)$ to $(d,s)$ preserves (2) for every constant plus first harmonic $G$. At frequencies $\pm1$ only the low copy is required, and our sign convention gives derivative multiplier $-2\pi it$. Thus (3) retains all required equations and $\mathcal S_0=\mathcal S_{\pm1}=0$. We will add back the single wire's squared displacement at the end.

Write
$$
V_j=|j|^2\min\{(|j|/R)^2,1\},\qquad U_j=|j|^2\min\{|j|/R,1\}.
$$
For some absolute $c,C>0$ the two estimates we need are
$$
\begin{aligned}
c\sigma V_j\le\mathcal S_j(a^*)\le C\sigma V_j\quad (|j|\ge2),
&\qquad |\mathcal D_j(a^*)|\le C\sigma U_j,                            \tag{4}\\
|\mathcal S_j(y)|\le C_f L\log M\, V_j,
&\qquad |\mathcal D_j(y)|\le C_f L\log M\, U_j
\quad\text{if } |y_j|\le L V_j.                                      \tag{5}
\end{aligned}
$$
In (5) use the parity of the designated source. The constants $C_f$ can be taken bounded for $f_*$ and at most $C_0^m/m!$ for $f_m$.

## 3. Why the inverse controls rough errors

Choose an even smooth frequency cutoff $\chi$ supported in $(-1/2,1/2)$ and equal to one near zero. In the signed frequency coordinate $t$ let $S_{\rm low}(x)$ be the continuous period-$M$ trigonometric sum obtained using $\chi S_f$, with the inverse phases $e^{-2\pi itx}$ and normalization $1/M$. It is even. The remaining two multipliers
$$
(1-\chi)S_f,\qquad D_f+i\pi t\chi S_f
$$
are smooth on the frequency circle, since near zero the second is just $f(t)$ on both sides. In particular for $-1/2<t<0$ we have $D_f(1+t)+i\pi t S_f(1+t)=f(t)$. Thus on integer sites $S=S_{\rm low}+S_{\rm fast}$ and $D=S_{\rm low}'/2+D_{\rm fast}$, with both fast kernels bounded by $C_f(1+|j|)^{-8}$ by Fourier coefficient decay and summing aliases.

The low kernel
$$
K(x)=M^{-1}\sum_{|k|<M/2}\chi(t) S_f(t)e^{-2\pi itx}
$$
satisfies
$$
|K^{(r)}(x)|\le C_f(1+|x|_M)^{-1-r}\quad(0\le r\le4)                  \tag{6}
$$
with $|x|_M$ the real distance modulo $M$. To see this, multiply the sampled symbol by $(-2\pi it)^r$. Its $(r+1)$st finite differences have absolute sum $O(C_f M^{-r})$. Away from zero use ordinary derivatives on each half, while the bounded number of stencils crossing zero only see values $O(C_f M^{-r})$. The samples vanish near the outer edges. Summation by parts $r+1$ times gives (6) since $|1-e^{2\pi ix/M}|\ge4|x|_M/M$. The trivial sum bound suffices near zero. All kernel constants here use only finitely many derivatives on the two halves, giving the stated factorial bound.

For the fast kernels, convolution with $|y_l|\le L V_l$ gives $O(C_f L V_j)$ at $j\ne0$ and $O(C_f L/R^2)$ at $j=0$. Indeed one may use both $V_l\le |l|^2$ and $V_l\le |l|^4/R^2$. The corrections from $S_{\rm fast}(1)-S_{\rm fast}(0)$ are harmless since $J(j)=O(j^2)$ and $J'(j)=O(|j|)$. The outputs vanish at zero by construction and parity.

For the low part put $n=|j|\ge1$ and work at $j=n$ by symmetry. In the sum over $l$ use the even kernel in the evaluation variable
$$
K_l(x)=\tfrac12(K(x-l)+K(-x-l)).
$$
This is legitimate because $S_{\rm low}$ is even. For $|l|\le2n$ the values at $n,0$ and derivative at $n$ after summation are bounded by $C_f L V_n\log M$ by (6) and $V_l\le16V_n$. The coefficient of the correction from this part is bounded by
$$
C_f L\sum_{|l|\le2n}\frac{V_l}{(1+|l|)^3}
\le C_f L\log M\,\min(n^2/R^2,1)
$$
by the second derivative estimate and evenness. This suffices for both outputs since $V_n\le U_n$.

For $|l|>2n$ use an even Taylor expansion through degree three at zero. Replacing $J(n)$ by $n^2$ and $J'(n)$ by $2n$ for the moment, the corrected kernel and its derivative are bounded respectively by $C_f n^4/|l|^5$ and $C_f n^3/|l|^5$ by (6). The substitutions cost at most the same, since $J(n)-n^2=O(n^4/M^2)$, $J'(n)-2n=O(n^3/M^2)$ and $K_l(1)-K_l(0)=O(C_f/|l|^3)$. Finally
$$
\sum_{|l|>2n} V_l/|l|^5\le C\log M/\max(n,R)^2
$$
by splitting at $R$. This proves (5).

## 4. Positive squared widths from the cubic discrepancy

Apply the low-frequency operator to $a^*$. On every compact interval in $y$ we claim
$$
L_M(y):=S_{\rm low}(Ry)/H\ \longrightarrow
L(y)=\frac{1}{\pi^2}\operatorname{pv}\int_{\mathbb R}
                  \frac{v^3\phi(v)}{y-v}\,dv
\quad\text{in }C^4.                                                   \tag{7}
$$
Also $L_M$ and its first four derivatives are bounded uniformly on the entire line.

Here are details including the sign. In the Fourier convention $\widehat B(\xi)=\int B(v)e^{2\pi i\xi v}\,dv$, set $\xi=Rk/M$. The centered input samples are
$$
b_M(\xi)=\frac1R\sum_j B_M((j+1/2)/R)e^{2\pi i\xi(j+1/2)/R}
$$
using centered grid representatives. They converge uniformly on each compact frequency interval to $\widehat B(\xi)$ by (1) and Riemann summation. For $|\xi|\le R/2$ they are bounded by $C_l(1+|\xi|)^{-l}$ for any fixed $l$ by $l$ summations by parts on the smooth compactly supported samples. The expression for $L_M$ is a Riemann sum with mesh $R/M$ and factors
$$
\chi(t)e^{-i\pi t}S_{f_*}(t)\, b_M(\xi)e^{-2\pi i\xi y},
\qquad t=\xi/R.
$$
The first factor tends to $-i\,\operatorname{sgn}(\xi)/\pi$ off zero. Boundedness at the jump and the rapid tails justify the stated convergence and bounds also after up to four derivatives in $y$. The inverse transform of this limiting multiplier is $-1/(\pi^2 y)$ in the principal value sense. For example, inserting $e^{-2\pi\eta|\xi|}$ gives $-y/[\pi^2(y^2+\eta^2)]$ and one may subtract the value of the smooth input at the pole before taking $\eta\downarrow0$. As $B(v)=-v^3\phi(v)$ this proves (7). The same sample decay gives $\sup_j |S_{\rm fast}(j)|=O_l(H R^{-l})$ for every fixed $l$.

Polynomial division in (7) gives
$$
L(y)=-\frac1{\pi^2}\int(v^2+y^2)\phi(v)\,dv
      +\frac{y^3}{\pi^2}\operatorname{pv}\int\frac{\phi(v)}{y-v}\,dv.
$$
In particular $L''(0)<0$. For $y>0$ the last integral equals
$$
\int_1^2[-\phi'(r)]\log\left|\frac{r+y}{r-y}\right|\,dr>0              \tag{8}
$$
by integration by parts across the principal value, with the logarithmic singularity integrable. Near zero it is $2y\int_1^2[-\phi'(r)]\,dr/r+O(y^3)$. Thus $L(y)-L(0)-y^2 L''(0)/2$ is strictly positive for $y\ne0$ and has a strictly positive quartic leading term at zero.

We now keep the interpolation at the integer 1 rather than replacing it by a derivative. Write $S(x)=S_{\rm low}(x)$ in the next estimates. Then $S(1)-S(0)\sim H L''(0)/(2R^2)$. For any fixed $0<\epsilon<B_0<\infty$, the corrected low value divided by $H$ on $\epsilon\le j/R\le B_0$ converges uniformly to the positive remainder in (8), including its factor $y^3/\pi^2$. For $B_0R\le j\le M/2$, use $|S(j)-S(0)|\le CH$ globally, $J(j)\asymp j^2$ and the negative sign of $S(1)-S(0)$. Choosing $B_0$ large gives two-sided bounds by positive multiples of $\sigma j^2$ there.

At $2\le j\le\epsilon R$, Taylor expansion using (7) and evenness gives
$$
S(j)-S(0)-j^2(S(1)-S(0))
=\frac H{R^4}\left[\frac{L^{(4)}(0)}{24}(j^4-j^2)
                     +O(\nu_{\epsilon,M}(j^4+j^2))\right],
$$
where $\lim_{\epsilon\downarrow0}\limsup_{M\to\infty}\nu_{\epsilon,M}=0$. Indeed one can take a constant times the supremum of $|L_M^{(4)}(y)-L^{(4)}(0)|$ for $|y|\le\epsilon$. Replacing $j^2$ by $J(j)$ costs $O(Hj^4/(R^2 M^2))$. These estimates with $\epsilon$ small establish the positive lower and upper bounds in (4), since the corrected fast term is $O_l((1+j^2)H R^{-l})$ and $j^4-j^2\ge3j^4/4$ here.

For $\mathcal D$ the corrected low derivative is $O(Hj^3/R^4)$ for $1\le j\le R$ by even Taylor expansion and the bound on $J'(j)-2j$. For $j\ge R$ it is $O(H/R+\sigma j)$. The smooth multiplier giving $D_{\rm fast}$ has a rapidly decaying kernel, hence
$$
|D_{\rm fast}(j)|\le C\min\{H,\kappa(1+|j|)^3\}
$$
from the bounds on $a^*$ in Section 1. Together with the negligible correction from $S_{\rm fast}$ this gives the other assertion of (4), since $\sigma/R=\kappa$.

## 5. Closing the nonlinear equations

The rounding remainder $b$ obeys (5) with $L=O(R^{-2})$ by its support and size. Its corrected outputs are therefore $o(\sigma)V_j$ and $o(\sigma)U_j$ since $R^{-2}\log M=o(\sigma)$.

Work on a finite closed box of real controls with $d$ odd, $s$ even, $d_0=s_0=0$. For $|j|\ge2$ impose
$$
c_{\rm lo}\sigma V_j\le s_j\le C_1\sigma V_j,\qquad
|d_j|\le C_1\sigma U_j,
$$
where $c_{\rm lo}$ is smaller than half the lower constant in (4) and $C_1$ is larger than twice its upper constants. At $j=1$ take only the independent variable $d_1$ with the same bound and set $s_1=d_1^2$ when realizing the offsets. The same convention applies by reflection at $-1$. The box is in the independent coordinates. At $M/2$ oddness simply fixes $d=0$.

For $|j|\ge2$, $d_j^2/c_j=O(\sigma^2 V_j)$ since $U_j^2=j^2 V_j$. Use a symmetric list $v_{jr}$ with mean zero, mean square one and magnitude at most two, obtained from opposite unit pairs with one extra zero for odd counts, then normalized. Take
$$
u_{jr}=\frac{d_j}{c_j}+
\sqrt{\frac{s_j}{c_j}-\left(\frac{d_j}{c_j}\right)^2}\ v_{jr}.
$$
At $|j|=1$ take the single offset $d_j$. All lists respect reflection as multisets. The square roots are real, and the offsets are bounded by $C\sqrt\sigma\min(|j|/R,1)$. The higher moment sums are continuous in the controls and satisfy
$$
|p_{m,j}|\le C(C_2\sqrt\sigma)^m V_j\qquad(m\ge3).
$$
Thus the total correction from these sources by (5) has size at most $O(\sigma^{3/2}\log M)$ times $V_j,U_j$ respectively. It is $o(\sigma)$ on those scales.

Compute the outputs of (3) for the entire right side of (2), and add $J(j)d_1^2$ to the squared widths and $J'(j)d_1^2/2$ to the first moments, using the **input** value of $d_1$. This is a homogeneous solution. The added terms are $o(\sigma)V_j$ and $o(\sigma)U_j$ at nonzero sites since $d_1^2=O(\sigma^2/R^2)$. Keep the resulting first moments and the resulting squared widths only at $|j|\ge2$ as independent outputs, with the first moment at $1$ included separately. By (4) and the small error estimates this continuous map takes the box into itself. Continuity of the infinite sums follows from the factorial bounds. Brouwer's theorem gives a fixed point.

At that point the omitted squared width at 1 is exactly $d_1^2$, because (3) makes its particular value zero and $J(1)=1$. The same holds at $-1$. At zero both outputs vanish. Consequently all controls agree with the actual displacement moments and solve (2) through $M-2$. There are exactly $N$ equal filaments at angles $h(j+u_{jr})$ counted with multiplicity. This proves the theorem.

## Scope and sources

The proof is asymptotic and supplies no efficient threshold in $N$. It does not require distinct angles or claim to determine the exact best degree at each size. The [doubling-weight theorem of Gilboa and Peled](https://arxiv.org/abs/1507.01505) gives the order of the exact matching degree. The [proposers' note](https://github.com/DelicateNorman/critical-dipole/blob/15223f65d5f77796b17f4e9f61821c28742d1f21/proof.md) gives a sharp leading scale, the lower obstruction, necessary clustering and finite certificates. The bounded additive loss proved here uses the sign in (8), the two corrections in (3) and the weighted estimate (5). No numerical evidence is needed in the existence argument.
