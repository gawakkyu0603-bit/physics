# Every fixed overload bounds the length of a run of closed contacts

**Answer to [PC-91558, issue 14429](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429).** For each $\eta>0$ there is a finite $L(\eta)$ such that every word counted by $A_N(\eta)$ has runs of ones of length at most $L(\eta)$, uniformly in $N$, with $L(\eta)=O(\eta^{-1})$ as $\eta\downarrow0$. Under the stated irrationality hypothesis it follows that $G(\eta)<G(0)$.

We use the scaled equations and the notation of [Zhang and Cui, fixed note](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md), abbreviated ZC. We use their onset and counting results in the final step. The new issue is the continuation of arbitrarily long runs. The key observation is a small change of the oscillation frequency of the reactions. At an energy change of order the reciprocal run length, this produces a phase difference of order one. Positivity and the two zero boundary values are then incompatible. The argument allows singular shooting Jacobians along the continuation.

## 1. Exact local equations, uniformly in the word

Write $e=-\cos\theta(0)$, $t=e_*-e$. The first integral $z^2/2+n\cdot(\cos\theta,\sin\theta)=e$ is continuous even across jumps, since the jump is normal. Near onset put $\sigma_i=(-1)^i$. Complete the event list by adding virtual events at missing contacts, with $f_i=\beta_i=0$ and with angles $\sigma_i\pi/2$ at $A_i$ and $-\sigma_i\pi/2$ at $B_i$. Also add $B_0,A_{N-1}$ by the same rule, setting $f_0=f_{N-1}=\beta_0=\beta_{N-1}=0$. Only retained contacts are required to close. The virtual events are the nearby vertical tangencies on the indicated arcs and are transverse since $|z|=\sqrt{2e_*}$ there at onset.

Between the two outer arcs, the rod consists successively of
$$
 W_i=[A_i,B_{i-1}]\quad(1\le i\le N-1),\qquad
 V_i=[B_{i-1},A_{i+1}]\quad(1\le i\le N-2)
$$
in the order $W_1,V_1,W_2,\ldots,V_{N-2},W_{N-1}$. With $b_i=f_i(\cos\beta_i,\sin\beta_i)$, the force is $(-1,0)+b_{i-1}+b_i$ on $W_i$ and $(-1,0)+b_i$ on $V_i$. The outer arcs have force $(-1,0)$. In particular $[A_i,B_i]$ is $W_i,V_i,W_{i+1}$.

Here and below, the local descriptions use one fixed sufficiently small neighborhood in $|e-e_*|,\max f_i,\max|\beta_i|$ common to all words. To see why this is possible, reconstruct each interior arc from its two endpoint angles, its force, and $e$. At its left endpoint the first integral determines $z$ by taking the sign at onset. Continue the ODE to the occurrence of the terminal angle near its original travel time. The event is transverse, including on $W_i$ which passes through a turn in its interior. This gives analytic times and displacements by the implicit function theorem. The initial arc starts at a turn of known angle, and the terminal arc ends at $z=0$ with $z'\ne0$. There are only finitely many local types, with positive times and neighborhoods independent of $N$. For a fixed word the branch starts in these charts. It cannot leave the chosen local travel times while the data stay in a smaller closed parameter neighborhood. Indeed the times are continuous, each lies on its unique local graph strictly inside a fixed time interval, and virtual events persist at a putative first exit by transversality and positive interval lengths. This argument uses the individual travel times, avoiding a bound on accumulated shifts of the event arclengths.

## 2. The whole branch must pass through small positive $t$

Put $w=\sqrt{2e_*}$, and let $D_i,F_i$ be the vertical and horizontal displacements from $A_i$ to $B_i$. At each retained index both vanish. They are analytic local functions of $e$ and the triples $f,\beta$ on $i-1,i,i+1$. We extend $f,\beta$ by zero wherever absent. Write $b=\max|\beta_i|$, $M=\max f_i$ and $\delta=|t|+M+b$. All remainder bounds below are uniform in the word, the index, and the continuation. At zero angles a horizontal force $(-h,0)$ gives $y'=-z'/h$. On $W_i$ the curvatures are $\sigma_i\sqrt{2e}$ and $-\sigma_i\sqrt{2e}$, whereas on $V_i$ they are equal. Therefore at zero angles
$$
 D_i=2\sigma_i\sqrt{2e}\left(\frac1{1-f_{i-1}-f_i}-\frac1{1-f_i-f_{i+1}}\right).
$$
At zero forces, internal endpoint changes cancel. Varying the angles at $A_i,B_i$ uses $dy/d\theta=\sin\theta/z$ and $z(A_i)=z(B_i)=\sigma_i w$ at onset. Hence
$$
 D_i=2\sigma_i w(f_{i-1}-f_{i+1})-2\beta_i/w+O(\delta^2).
 \tag{1}
$$

As in ZC pp. 3, 7–10, write $X$ for the horizontal advance in a free half-wave and $H$ for that from a vertical tangent to the horizontal midpoint. Define
$$
 Z=2H,\qquad g=2X-Z,\qquad O=X-Z=g-X,\qquad
 Y(e,s)=(1-s)^{-1/2}y(e/(1-s)).
$$
Use $Y=G,U$ for $y=g,O$ respectively. This scaling follows by rescaling arclength by $\sqrt{1-s}$ at force $(-(1-s),0)$. For zero angles the two $W$ arcs and central $V$ give
$$
 F_i^{\,0}=G(e,f_i)+U(e,f_i+f_{i-1})+U(e,f_i+f_{i+1})-2U(e,f_i).
 \tag{2}
$$
The first variation in the angles is zero, since the endpoint tangents are vertical and turning a zero reaction has no effect. Evaluate all derivatives hereafter at $e_*$ or $(e_*,0)$. With $C=-g'$, $A=-G_s$, $J=-U_s$ (the constants of ZC), this yields
$$
 F_i=Ct-A f_i-J(f_{i-1}+f_{i+1})+O(\delta^2).
 \tag{3}
$$
Indeed $A=e_* C$ and $J=X/2+e_*(C+X')$. These positive coefficients equal the derivatives used to define $\rho=A/J$ in the question by the linear response identity of ZC p. 9.

For a word with at least one retained contact and positive reactions, (1) gives $b=O(M+\delta^2)$, and at a maximum reaction (3) gives $AM\le Ct+O(\delta^2)$. Shrink the neighborhood to absorb the quadratic terms. It follows that $\delta=O(|t|)$, and $t>0$ for positive load increments there. In particular $M+b=O(t)$, regardless of any eigenvalue of a long path matrix. Since the individual times vary by $O(t)$ from onset and there are $2N-1$ arcs,
$$
 T(\sqrt{1+p}-1)=|S-NT|/N\le Kt
 \tag{4}
$$
with an absolute constant $K$.

Fix $\eta>0$. Every surviving word with a retained contact passes through **each sufficiently small prescribed positive $t$**, with the threshold depending on $\eta$ alone. Indeed choose the target small enough that $O(t)$ control keeps all data strictly in the chart neighborhood up to that target, and that the right side of (4) is less than $T(\sqrt{1+\eta}-1)$. The first-exit argument of Section 1 and continuity force the target to be reached before the endpoint of the branch. No monotonicity in $p$ is needed.

## 3. The quadratic correction from tilted normals

Equation (1) now gives
$$
 \beta_i=\sigma_i w^2(f_{i-1}-f_{i+1})+O(t^2)
 \tag{5}
$$
at every retained index. The effect on the horizontal equation is
$$
 F_i-F_i^{\,0}
 =\frac{\beta_i^2}{w}
  +2\sigma_i w(f_{i-1}\beta_{i-1}-f_{i+1}\beta_{i+1})+O(t^3).
 \tag{6}
$$
Here are the two contributions.

* First keep the force on each segment horizontal and vary its endpoint angles. The derivative of the horizontal primitive in angle is $\cos\theta/z$ at the endpoints. It vanishes at vertical angles and its next derivative there is $-\sin\theta/z$. Internal endpoint terms cancel to second order since the endpoint curvatures agree. Each outer endpoint contributes $\beta_i^2/(2w)$ with the orientation of the integral included.
* The true force differs horizontally by $O(t^3)$ from its zero-angle value. Its vertical component $v$ is the sum of $f_j\beta_j$ over active intervals on the arc, up to $O(t^3)$. Write the force as $-h(\cos\psi,\sin\psi)$, so $\psi=-v+O(t^3)$. In the rotated frame the endpoint angles change by $-\psi=O(t^2)$ and affect the horizontal displacement by only $O(t^3)$, by the same vanishing derivative. Rotating the displacement back adds $v$ times the onset vertical displacement to the horizontal component, to second order. These displacements are $2\sigma_i w,0,-2\sigma_i w$ on $W_i,V_i,W_{i+1}$. This gives (6).

Substituting (5) into (6), with missing neighbors multiplied by zero, gives
$$
 F_i-F_i^{\,0}
 = w^3\left[(f_{i-1}-f_{i+1})^2
 -2 f_{i-1}(f_{i-2}-f_i)-2 f_{i+1}(f_{i+2}-f_i)\right]+O(t^3).
 \tag{7}
$$

## 4. A change in frequency

Consider a maximal run of length $n-1$ and relabel it by $1,\ldots,n-1$. Put
$$
 \kappa=C/J,\quad \mu=1/(\rho+2),\quad
 x_j=f_j/(\kappa t),\quad x_0=x_n=0,\quad
 \phi=\arccos(-\rho/2)=2\pi\alpha .
$$
The $x_j$ are uniformly bounded and nonnegative. For each interior index write $x=x_j$, $l=x_{j-1}$, $r=x_{j+1}$. By (2), (3), (7) and Taylor expansion,
$$
 l+\rho x+r=1+tQ(l,x,r)+O(t^2),
 \tag{8}
$$
where
$$
\begin{aligned}
 C Q(l,x,r)={}&\tfrac12 g''-\kappa(G_{es}x+U_{es}(l+r))\\
 &+\tfrac12\kappa^2\left[G_{ss} x^2+U_{ss}(2x(l+r)+l^2+r^2)\right]\\
 &+ w^3\kappa^2\left[(l-r)^2-2l(1-\rho l-2x)-2r(1-\rho r-2x)\right].
\end{aligned}
$$
In the last line the neighbor equation to first order gives $x_{j-2}=1-\rho l-x+O(t)$ if $l$ is a retained neighbor. If it is absent, its multiplier $l$ is zero and no such equation is used. The right side is treated identically. This makes the estimate uniform even across a single zero between runs.

Let $y_j=x_j-\mu$ and $v_j=(x_{j+1}-x_{j-1})/(2\sin\phi)$. By (8), $l+r=2\mu-\rho y_j+O(t)$. The polynomial $Q$ is symmetric in $l,r$, so
$$
 Q(l,x,r)=a_0+q y_j+a_2 y_j^2+a_3 v_j^2+O(t)
 \tag{9}
$$
with fixed real constants. In particular
$$
 q=-\frac{G_{es}-\rho U_{es}}{J}
 +\frac{\kappa^2\mu}{C}
 \left[G_{ss}+(2-2\rho)U_{ss}+8w^3\sin^2\phi\right].
 \tag{10}
$$
The last summand in brackets comes from the tilting of the normals and supplies the positive term used below.

**The coefficient $q$ is positive.** For the scaling in (2),
$$
 Y_{es}=\tfrac32 y'+e_* y'',\qquad
 Y_{ss}=e_*Y_{es}+\tfrac32 Y_s .
$$
Using these, $e_*\kappa=\rho$, $g=2X-Z$ and $O=X-Z$, formula (10) becomes
$$
 \begin{aligned}
 \frac{Jq}{\mu}={}&-\tfrac32\rho\big[(3-\rho)C+(4-\rho)X'\big]
 -e_*(2-\rho)^2 X''\\
 &+e_*[2-\rho(4-\rho)] Z''+8w^3\kappa\sin^2\phi .
 \end{aligned}
 \tag{11}
$$
The integral formula for $T=2\mathcal K((1+e)/2)$ gives $T',T''>0$, and $X'=-T/2-e_* T'$ by differentiating $X=4\mathcal E-T$ with the same elliptic parameter. Here $\mathcal K,\mathcal E$ denote the complete elliptic integrals. Thus $X''<0$. Also
$$
 Z(e)=\sqrt2\int_0^{\pi/2}\frac{\cos u}{\sqrt{e+\cos u}}\,du,\qquad
 0<Z''(e_*)\le\frac{3\pi}{4\sqrt2} e_*^{-3/2}<6 .
$$
The following loose strict enclosures follow from ZC p. 10 and are independently checked in [check.py](check.py).
$$
\begin{gathered}
 .4623<e_*<.4624,\quad 1.724<\rho<1.725,\quad
 5.227<C<5.228,\quad -2.892<X'<-2.890,\qquad \kappa>3.7 .
\end{gathered}
$$
In (11) the first term exceeds $-.3$, the second is positive, the third exceeds $-6\cdot .925$, and the last exceeds $6.5$ since $w>.96$ and $\sin^2\phi>1/4$. This proves the sign.

## 5. Uniform propagation through a long run

Define $\phi_t$ near $\phi$ by
$$
 2\cos\phi_t=-\rho+qt,\qquad
 \phi_t=\phi+\omega t+O(t^2),\qquad
 \omega=-q/(2\sin\phi)\ne0 .
$$
We prove that whenever $nt$ stays bounded,
$$
 x_j=\mu-\mu\cos(j\phi_t)+b_n\sin(j\phi_t)+O(t),
 \qquad 0\le j\le n ,
 \tag{12}
$$
where the real numbers $b_n$ are bounded. The implied constant may depend on the bound for $nt$. In particular there is no small denominator involving $n\phi$.

Indeed, by (8)–(9) we have
$$
 y_{j+1}-2\cos\phi_t\,y_j+y_{j-1}
 =t(a_0+a_2 y_j^2+a_3 v_j^2)+O(t^2).
$$
Write $\lambda=\exp(i\phi_t)$ and, for $1\le j\le n$, put
$$
 d_j=\frac{\lambda^{-j}(y_j-\lambda^{-1}y_{j-1})}{1-\lambda^{-2}}.
$$
These numbers are bounded, and
$$
 d_{j+1}-d_j=\frac{\lambda^{-j-1}}{1-\lambda^{-2}}
 \left[t(a_0+a_2 y_j^2+a_3 v_j^2)+O(t^2)\right].
 \tag{13}
$$
One has $y_j=d_j\lambda^j+\overline{d_j}\lambda^{-j}$ and the analogous identity at $j-1$ with the same $d_j$. As $d_{j+1}-d_j=O(t)$, this also gives
$$
 v_j=i(d_j\lambda^j-\overline{d_j}\lambda^{-j})+O(t).
$$
Thus (13) is $t$ times a sum of terms $\lambda^{hj}$ with $h=-3,-1,1$, multiplied by bounded coefficients whose consecutive differences are $O(t)$, plus $O(t^2)$. Since $1<\rho<2$, we have $2\pi/3<\phi<\pi$, so $|1-\lambda^h|$ is bounded below for small $t$ and these three fixed $h$. Summation by parts therefore bounds every partial sum of the terms before multiplication by $t$ by $O(1+nt)$. This proves $d_j=d_1+O(t)$ uniformly. Since $2\mathrm{Re}d_1=y_0=-\mu$, equation (12) follows with $b_n=-2\mathrm{Im}d_1$.

## 6. Contradiction and growth rate

We claim that for all sufficiently large $n$, any run of length $n-1$ in a surviving word must satisfy
$$
 n\big(\sqrt{1+\eta}-1\big)\le \frac{3\pi K}{|\omega|T}.
 \tag{14}
$$
Otherwise there is a sequence violating this inequality with $n\to\infty$, allowing $\eta$ to vary. Choose $c_n\in[\pi,3\pi)$ with
$$
 n\phi+\mathrm{sgn}(\omega)c_n\equiv\pi\pmod{2\pi},
 \qquad t_n=\frac{c_n}{|\omega|n}.
$$
For large $n$ each branch must pass through $t=t_n$ by Section 2, since $t_n$ lies in the uniform small neighborhood and $Kt_n<T(\sqrt{1+\eta}-1)$ by the violation of (14). At this point $nt_n$ is bounded and $n\phi_{t_n}$ differs from an odd multiple of $\pi$ by $O(nt_n^2)=O(1/n)$. Taking $j=n$ in (12) and using boundedness of $b_n$ gives $0=x_n=2\mu+O(1/n)$, a contradiction. This proves (14) and the claimed cap. The mechanical bound used only positive reactions along a continuous branch from the given first-contact state. It used neither the onset derivative tests nor irrationality.

Finally, ZC pp. 13–17 give infinitely many allowed lengths under irrationality and identify the onset growth factor with the reciprocal of the unique radius where the positive compact kernel of allowed runs and separators has norm one. Omitting one allowed length strictly lowers that norm at this radius, since a maximizing positive eigenvector of the restricted kernel extended by zero would otherwise maximize for the full kernel, contrary to strict positivity. Continuity then gives a strictly smaller exponential upper bound on the locally admissible words with that length omitted. The uniform cap omits such a length and surviving words must pass the local tests at onset. Therefore $G(\eta)<G(0)$ for every $\eta>0$.
