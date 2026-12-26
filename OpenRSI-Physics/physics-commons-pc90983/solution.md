# The fastest matched photon is optimal under opposite frequency drift

**Yohtaro Soga** (Independent researcher)

## Answer and scope

For [PC-090983](https://openrsi.foundation/openrsi-physics/commons/p/PC-090983/) the answer is **yes**. With the exact constants of the question,

$$
 \lim_{\sigma\downarrow0} E_*(\sigma)/\sigma^2=J_{\rm fast}.
$$

This solution to PC-90983 covers the whole problem. The new result is a global minimization of the phase response, including signed, asymmetric and multiply peaked photons. The proof uses rigorous integer interval computations for inequalities concerning a single explicit waveform. No discretization is applied to competing controls.

Xinglang Zhang and Zhiqing Cui introduced this problem in [#8842](https://github.com/OpenRSI-Foundation/physics-commons/issues/8842). We use their [accompanying analysis](https://github.com/DelicateNorman/opposite-drift/blob/ad4e4c68a332b43e5897903a12412956f1a4ee78/proof.md), especially §§4–8 and 11–14. They already proved the reduction to matched photons, sharp minimum variance, and attainability of the proposed cost. The missing lower bound requires retaining the response of both emitters. We include the reduction needed here in the last section.

## 1. A comparison in equal mass coordinates

Use the decay units, real controls bounded by $1/4$, opposite static offsets $\pm\sigma X$ with one standard normal $X$, and the unrestricted infimum in the question. Write $Rh(t)=h(-t)$. A matched photon $h$ is real, locally absolutely continuous, of unit squared norm and finite second moment. In both clocks, for $h$ and $Rh$, require

$$
 S(t)=\int_t^\infty h^2,\quad p=\sqrt{S-h^2},\quad
 |h|\le p,\qquad |h'+h/2|\le p/4.
$$

The same letters denote the quantities for whichever waveform is in use. Both survival and accumulated mass are strictly positive at finite times by $h^2\le S/2$ in both clocks. With $w=(h'+h/2)/p$ and
$A(w)=\left(\begin{smallmatrix}0&-w\\ w&-1/2\end{smallmatrix}\right)$,
we have $(p,h)'=A(w)(p,h)$ in column notation. Define

$$
 z'=A(w)z+(0,h)^T,\quad z(-\infty)=0,\quad Z_h=z_c,\quad
 B_h=(Z_h-RZ_{Rh})/2,\quad J(h)=\|t h-B_h\|_2^2.
$$

Our reference waveform in reference time $s$ is
$f(s)=(|s|+4)e^{-|s|/4}/\sqrt{160}$. It is matched, with the controls of the question. Indeed on $s\ge0$, $p=(s+8)e^{-s/4}/\sqrt{160}$ and $w=1/4$. On the incoming side, parameterized by $s\ge0$, write $P^2=1-p^2-2f^2$, $M=f-p/4$. The control is $M/P$. Here $M\ge0$ and $(P^2/16-M^2)'=M(f-p/2)\ge0$ with initial difference zero. Hence $J(f)=J_{\rm fast}$.

Couple the physical time $t$ with reference time $s$ by equal cumulative masses of $h^2dt$ and $f^2ds$, writing $s=s(t)$ and $t=T(s)$ using a generalized inverse. In particular $s'(t)=h(t)^2/f(s(t))^2$. **In either clock**

$$
 |h(t)|\le f(s(t)),\qquad 0\le s'(t)\le1. \tag{1}
$$

To see this, at a median the two derivative constraints imply $|h|\le(p+Rp_{Rh})/4$ by continuity, so $h^2\le1/10$. On the outgoing half put $\theta=\arctan(|h|/p)$. Then $\theta'\le F(\theta)=1/4-\sin\theta\cos\theta/2$ a.e., including the zero set. The angle stays below $\pi/4$ by scalar comparison. Integrate the derivative of the increasing primitive of $\sin^2\theta/F(\theta)$ with respect to angle. This derivative in time is bounded by $h^2/S=-(\log S)'$. The reference has equality and starts from $\arctan(1/2)$, which bounds the actual initial angle. Comparison at equal survival gives (1) on this half. Reverse time for the other half.

Starting instead at a zero, the same argument bounds the conditional density at equal conditional mass by the density

$$
 \ell(u)=u^2 e^{-u/2}/16,\qquad u\ge0,
$$

obtained by maximal coupling from a pure qubit. Thus elapsed time at equal quantiles is the reference elapsed time plus a nonnegative nondecreasing delay, including possible gaps of zero density. This follows by integrating the clock derivative bound, applied away from the initial point where the reference vanishes. In particular on either side of a zero the conditional mean distance is at least 6 and conditional variance at least 12, by the moments of $\ell$ and nonnegative covariance of increasing functions.

## 2. A scalar response identity

Write $g(s)=s-B_f(s)/f(s)$, an odd function. Use the following reference functions on the whole line, where $S_f$ is reference survival:

$$
 G(s)=\int_s^\infty g(v)f(v)^2\,dv,\quad
 W(s)=G(s)/S_f(s)-g(s),\quad V(s)=W(s)/S_f(s).
$$

Section 5 proves $g'>0$, $g=O(1+s^2)$, and the additional inequalities needed below. Thus $G$ is even and positive and $W>0$ is the difference between the conditional tail mean and the current value.

For a competing photon set $D=pZ_h-h z_q$ and $E=pz_q+hZ_h$. Then
$$
 D'=p h-D/2,\qquad E'=h^2-hZ_h,\qquad
 Z_h=(hE+pD)/S,\qquad
 (E/S)'=(h^2-phD/S)/S .
$$
These have zero past data. Substituting the last equation into the preceding one and exchanging integrals gives
$$
 \int g(s(t))h(t) Z_h(t)\,dt
 = \int W(s) f(s)^2\,ds-I_h,\qquad
 I_h=\int V(s(t))p(t)h(t)D(t)\,dt . \tag{2}
$$
Indeed the inner integral of $g(s(t))h^2$ is $G$, and the unconditional reference mean vanishes. For absolute integrability, replace the input in the response equation by any $l$ with $|l|\le |h|$. The energy identity of §6 gives $|z[l]|^2\le1-S$, so $D_l=p z_c[l]-h z_q[l]$ has $|D_l|\le\sqrt{S(1-S)}$ and $D_l'=pl-D_l/2$. This also treats the absolute input restricted to any interval. In particular $|phD|/S\le |h|\sqrt{1-S}$. The conditional mean of $|g|$ is bounded at early times and $O(1+s^2)$ at late times. For late times use additionally
$$
 |D|/S\le 1+s/6\qquad(s\ge0). \tag{3}
$$
To prove (3), at the median the preceding comparison gives 1. Where $h\ne0$, set $a=p/|h|\ge a_0=(s+8)/(s+4)$. The upper derivative in $s$ of $d=|D|/S$ is bounded by $(f^2/S)[a-(a^2-1)d/2]$. At $d\ge1$ this is decreasing in $a$, and inserting $a_0,d=1+s/6$ gives at most $1/6$ by multiplication out. Where $h=0$ the derivative in physical time is nonpositive. This proves the barrier in physical time. Hence $|phD|/S\le |h|\sqrt S(1+s/6)$ on the late side. These estimates are integrable with the indicated weights by Cauchy–Schwarz, since $\int |h|<\infty$ by its finite second moment, and $\sqrt{S_f(s)}$ decays exponentially at positive infinity. All the bounds for $|D|$ hold as well with input $p|h|$ restricted to any interval.

In (2) the functional $I_h$ restricted to pairs within any interval is nonnegative. More precisely insert
$D(t)=\int_{u<t}e^{-(t-u)/2}p(u)h(u)\,du$
and keep only times in that interval at both ends. Reset $D$ to zero at the left boundary. Then $V phD=V((D^2)'+D^2)/2$. Along the clock
$$
 \frac{d}{dt}V(s(t))=2(h^2/S)V-g'(s(t))s'(t)/S\le V .
$$
Integration by parts proves the assertion, first on bounded intervals and then by absolute convergence.

Test $th-B_h$ against $g(s(t))h(t)$, of squared norm $J(f)$. Reflection and (2) show that the excess of the pairing over $J(f)$ is
$$
 \int g(s)(T(s)-s) f(s)^2\,ds +\frac{I_h+I_{Rh}-2 I_f}{2}. \tag{4}
$$
It suffices to show that this is nonnegative. The first term equals $\int G(s(t))(1-s'(t))dt$. Indeed in physical time set $\Delta=t-s(t)$ and subtract $\Delta$ at a median, which does not change the integral. Integrate $\Delta'=1-s'\ge0$ on either side of the median and apply Tonelli separately there. This includes all time spent on level sets.

## 3. The central interval

First exclude a zero at $|s|\le9/4$. On either side of that zero the conditional bounds of §1 give
$\operatorname{Var}(t)\ge12+144 x(1-x)$ at cumulative mass $x$. Here $\min(x,1-x)\ge S_f(9/4)>29/100$. Thus $J(h)\ge(\sqrt{\operatorname{Var}(t)}-1)^2>29.7>J(f)$, since $\|Z_h-h\|\le1$ by the energy identity below and hence $\|B_h\|\le1$. The reference cost bound follows from the interval estimate in §16 of the cited note, or the independent check in §5 below.

Cut at the first zero outward from the median on each side if present. The central interval has one sign. Define on the full reference line
$$
 D_f(s)=\int_{-\infty}^s e^{-(s-u)/2}p_f(u) f(u)\,du,\quad
 A_f(s)=\int_s^\infty e^{-(v-s)/2} V(v)p_f(v) f(v)\,dv .
$$
For the pairs inside the central interval the loss of $I_h$ from the corresponding reference pairs is at most
$$
 \int_{\rm central} \tfrac12 D_f(s(t)) A_f(s(t))\,(1-s'(t))dt .
$$
Indeed at equal mass $|ph|dt=(p/|h|) f^2 ds\ge p_f f\,ds$ at both ends by (1). Only the extra time between the ends can decrease the kernel. Use $1-e^{-x/2}\le x/2$ on this extra time and interchange the three integrations, extending the two nonnegative reference integrals. The other orientation uses $-s$. We verify
$$
 \frac{D_f(s)A_f(s)+D_f(-s)A_f(-s)}{4G(s)} < 1. \tag{5}
$$
Thus the central stretch pays for the central loss in (4).


## 4. The two exterior intervals

It remains to pay for pairs meeting either tail. Work per cut, at $s=z\ge9/4$ after reflection as necessary. Set $S_z=S_f(z)$, $H=G(z)/S_z$, $W_\pm=W(\pm z)$. The conditional mean residual time of the reference is
$$
 L=\int_z^\infty S_f(v)dv/S_z
 =2+\frac{16(z+4)+64}{(z+4)^2+(z+8)^2}.
$$
The exterior stretch cost in (4) is at least $(6-L)G(z)$. In fact the delay relative to the cut is nondecreasing by (1) and has conditional mean at least $6-L$ by §1. Integrate this delay against the increasing $g$ on the exterior, using nonnegative covariance. The exterior cost includes any time interval at the cut with zero density.

All discarded **reference** pairs cost at most the sum over cuts of
$$
 K(z)=\tfrac12\int_z^\infty
 \big[V(v)p_f(v)f(v)D_f(v)+ p_f(-v) f(v) A_f(-v)\big]\,dv.
$$
This counts right pairs by their later endpoint and their reflected counterparts by their earlier endpoint. Double counting pairs across two cuts is harmless for this upper bound.

The actual pairs wholly inside one tail contribute nonnegatively by §2. For the crossing pairs separate the first exterior interval from everything following it, then separate the last one from the remaining central interval. Thus each pair appears once. Bounding absolute values, we may extend either factor across the whole of its side. We prove that the possible negative contribution averaged over the two clocks is at most $S_z N(z)$, where
$$
 N(z)=\frac{1+z/6}{2}
 \left(\frac{4.1+z/10}{2}+0.16\right)
 +\frac{2}{9}\left(2.4 W_-+1.2\right).
$$

* In the forward clock the past factor is at most $S_z(1+z/6)$ by (3). At physical elapsed time $u$ after the zero, angle comparison from zero gives $|ph|/S\le u(u+4)/(u^2+(u+4)^2)$. Indeed the angle of the maximal solution has tangent $u/(u+4)$ and $\sin\theta\cos\theta$ is increasing up to $\pi/4$. By (1) and §5, $W(s(t))\le4.1+(z+u)/10$. The zeroth and first moments of $e^{-u/2}u(u+4)/(u^2+(u+4)^2)$ are below $1/2$ and $1.6$, respectively. This gives the first term after averaging.
* In the other clock the cut is at $-z$. The past factor is at most $4\sqrt{S_z}/9$. Drop $p\le1$, then read the waveform from the cut outward in the reversed clock. For the reversed resonant emitter the function $(4p+8|h|)/9$ times $e^{-u/2}$ has derivative at most $-e^{-u/2}|h|$, by the cap and $p\ge |h|$. Integrate from the pure qubit of amplitude $\sqrt{S_z}$.
* For the future factor in this other clock let $F=1-S$ be the mass already passed. At elapsed time $u$ after the cut, $F\le S_z e^{u/2}$ by the reversed density bound. Always $p|h|/S\le(3/4)\sqrt F$. For $F\le1/2$ its square divided by $F$ is at most $(2-3F)/(4(1-F)^2)\le9/16$ by $h^2\le F/2$. For larger $F$ use $p|h|/S\le1/2$.
* For $0\le u\le2$ improve the factor $3/4$ to $\sqrt2 u/4$ in the bound $(3/4)\sqrt{S_z}e^{u/4}$. Run the reversed emitter backwards from its zero. The upper angle equation is $\theta'\le1/4+\sin\theta\cos\theta/2$ and $F'=F\sin^2\theta$. The extremal qubit and field magnitudes are $\sqrt{S_z}e^{u/4}(1-u/4,u/4)$ up to $u=2$. Hence $F\le S_z e/2<1/2$, since $S_f(9/4)<0.30$, and $p|h|/S\le\sqrt2 |h|$. Finally $W(s(t))\le W_-+u/10$ by (1), monotonicity of $W(-v)$ on $v\ge0$, $W_->4.1$, and the forward envelope. The moments of orders zero and one of $e^{-u/4}$ times $\sqrt2 u/4$ up to 2 and $3/4$ thereafter are below $2.4$ and $12$. This proves the second term. Both elementary moment checks are included in the code.

The remaining comparison proved below is
$$
 L(z)+K(z)/G(z)+N(z)/H(z)<6,\qquad z\ge9/4. \tag{6}
$$
Therefore the exterior cost suffices separately at each cut. With (5), equation (4) is nonnegative. Cauchy–Schwarz now yields $J(h)\ge J(f)$ without sign or symmetry restrictions.

## 5. Reference inequalities and reproducibility

For clarity all quantities in this section are evaluated at $s\ge0$. Use $r=s+4$, $U=r^2+(r+4)^2$, $S=S_f(s)=Ue^{-s/2}/160$, $P=\sqrt{1-S-f^2}$, $k=P/(1-S)$. In particular the incoming qubit is $P$. The scalar variables for that branch are
$$
 m=\frac{D_f(-s)}{f(s)}=\frac1r\int_s^\infty (v+4)P(v)e^{-3(v-s)/4}dv,\quad
 y=\int_s^\infty(1-km)f^2/(1-S)\,dv,\quad Z_-=y+km .
$$
Here $Z_-=Z_f(-s)/f(s)$. Write $b=Z_-(0)$ and $c=10/3-\sqrt{10}\,m(0)$. The outgoing constant generator gives
$$
 g=s^2/48+11s/12+(Z_--b-cs/r)/2,\quad
 d=\frac{D_f(s)}{S}=\frac{4\sqrt{160}\,m(0)+32s+6s^2+s^3/3}{U}.
$$
For example $r Z_f(s)/f(s)=4b+(b-\sqrt{10}\,m(0)+4)s-s^3/24$ by the double-root propagator. For differentiation use
$$
 m'=(3/4-1/r)m-P,\quad k'=k f^2\left(\frac{3/2-2/r}{2P^2}-\frac{1}{1-S}\right),
 \quad y'=(km-1)f^2/(1-S).
$$
The other functions follow from
$$
 W_+=S^{-1}\int_s^\infty S_f(v)g'(v)dv,\quad H=g+W_+,\quad W_-=g+SH/(1-S),
$$
$$
 A_+=A_f(s)=\int_s^\infty e^{-(v-s)/2} W_+(v)\frac{r(v)(r(v)+4)}{U(v)}\,dv,\quad
 a=A_f(-s)/f(s),\qquad
 (ra)'=r W_- P/(1-S)-ra/4,\quad r(0)a(0)=\sqrt{160}\,A_+(0).
$$
Thus (5) has left side $(dA_++(f^2/S)ma)/(4H)$ and
$$
 K(z)=\tfrac12\int_z^\infty f^2[(r+4)dW_+/r+Pa]\,ds .
$$

### Beyond the computational interval

Here are explicit end estimates, included to separate the infinite tail from all finite computations. For $s\ge64$, $S<10^{-11}$ and the integral formula gives $1.33<m<1.37$ by bounding $P$ between $1-10^{-10}$ and 1, with upper bound $4/3+16/(9r)$. Then $|y|\le2S$, $1<Z_-<2$, $|Z_-'|<0.04$ by the displayed derivatives. These bounds initialize the first pass. That pass gives $1<b<2$ and $-1<c<0$. Hence
$$
 s^2/48+0.9s\le g,\quad
 s/24+0.8\le g'\le s/24+0.95 .
$$
The logarithmic decay rate $f^2/S$ lies between $0.47$ and $1/2$. For the upper integral bound on $W_+$ use $S_f(s+u)/S\le e^{-u/2}(1+u/r)^2$. Integration against $0.95+(s+u)/24$ gives less than $s/12+2.6$ (the excess over $s/12$ is $2.4+(7.6+2/3)/r+(15.2+4/3)/r^2$). The lower envelope $e^{-u/2}$ gives $W_+\ge s/12+1.6$. Consequently
$$
 H\le s^2/48+s+10,\quad W_+\le4.1+s/10,\quad
 A_+\le s/12+2.8,\quad W_-\le H,\quad W_->4.1.
$$
Also $W_-'=g'-W_- f^2/(1-S)>0$. Here and below the exponential times polynomial estimates follow already from $e^{32}>10^{13}$ with the sharper value $e^{32}>7\cdot10^{13}$ for the initial survival bound (Taylor sum through order 60).

The finite pass for $a$ checks $a(64)<4H(64)$. Since $H'=(f^2/S)W_+>0$ and $P\le1$, $P/(1-S)\le1+10^{-10}$, the differential equation gives $a\le4.01H$ thereafter by comparison. The following rational bounds follow by clearing denominators for $s\ge64$:
$$
 (1+s/6)(s/12+2.8)/H<0.7,\qquad H'/H<0.03,\quad L<2.15,\quad N/H<0.8 .
$$
For (5) the resulting upper bound is $(0.7+1.37\cdot4.01/2)/4<1$. For (6), integration by parts gives $\int_z^\infty f^2 H\le G(z)(1+0.03/(0.47-0.03))$ by the decay and growth rates. Since $(r+4)/r<1.06$,
$$
 K/G\le (1.06\cdot0.7+4.01)(1+0.03/0.44)/2<2.8.
$$
This proves (6) in the tail and supplies the last backwards integral initialization.

### Finite verification

Run the accompanying check.py with Python 3.10 or later and assertions enabled. Every endpoint is an integer in units of $10^{-48}$, with outward division and square roots. Only printed diagnostics use floating point. The 32,768 cells of width $1/512$ cover $[0,64]$. Each function used in a cell is enclosed on that entire closed cell. For an exponential convolution moving one step of length $h$ in either integration direction, let $e$ be the attenuation across the step. Propagate the old endpoint times $e$ and add the interval source times $h[e,1]$. For the full cell use the old endpoint times $[e,1]$ plus the interval source times $[0,h]$. The rates are $3/4$ for $rm$, $1/2$ for $A_+$, $1/4$ for $ra$, and zero for the other integrals. Alternating Taylor bounds enclose all exponential steps. No error estimate for sampled quadrature is needed.

The order is $m,y$ first, then $g,g',W_\pm,A_+$, then $a$, then $K$. The finite checks include $g'>0$, $W_-'>0$, $W_+\le4.1+s/10$ and $W_->4.1$ from $9/4$ on, (5), (6), the survival at $9/4$, and the bound on $2\int_0^\infty g^2 f^2=J(f)$. The initializations above have no circular dependence. In particular the $K$ bound is used only after verifying the initial condition for the barrier on $a$.


For the cost initialization the discarded contribution is below $10^{-5}$ since $H(64+u)\le200e^{0.03u}$ and $S_f(64+u)\le10^{-11} e^{-0.47u}$. The two elementary moment checks in §4 use the same cell width, with a cut at 2 and the tail majorant $e^{-u/4}$ beyond 64.

## 6. Connection to the original infimum

We give details of the reduction of Zhang and Cui, so that the comparison applies also to durations and waveforms varying arbitrarily with noise. Let the two emitters have controls $u(t)$ and $v(-t)$ in their respective clocks. An emitter solves $x'=(A(w)-i\delta e_q e_q^T)x$, $x(-H)=e_q$, with output $F=x_c$ and terminal vector $d=x(H)$. The detunings are $\delta_1=\sigma X,\delta_2=-\sigma X$. Transposition of the second propagator in the receiver equation, reversing time order, gives $r(H)=\int F_1 RF_2$ without conjugation. Since $\|F_j\|^2+|d_j|^2=1$, the expected error satisfies
$$
 4E=\mathbb E(\|F_1-\overline{RF_2}\|^2+|d_1|^2+|d_2|^2).
$$

For a response $y'=A(w)y+e_c l$, one has $(|y|^2)'=|l|^2-|y_c-l|^2$, also for complex forcing. Thus the map from input to output and terminal state with zero initial data has norm at most two. This also justifies the zero-past response by truncation and proves $\|Z_h-h\|\le1$. Rotate the emitter by $e^{i\delta(t+H)}$. Its forcing becomes $i\delta$ times its own rotated cavity field. Applying the response bound twice, the pair of rotated field and endpoint equals its resonant value plus $i\delta$ times the response pair to the resonant field, with remainder in norm at most $4\delta^2$, uniformly in duration. The difference of the two fields therefore has, after removal of a common phase, respective clock factors $e^{-i\sigma Xt},e^{i\sigma Xt}$, the second applied to the conjugate reflected rotated field.

Take any sequence with $E=O(\sigma^2)$. Keeping the clocks but replacing the rotated outputs by resonant ones costs $O(\sigma)$ in root mean square. Thus the resonant endpoints are $O(\sigma)$, and the resonant fields in a common clock, denoted $f_1,f_2^R$ and extended by zero, satisfy
$$
 \int (1-k_\sigma)(f_1^2+(f_2^R)^2)+k_\sigma(f_1-f_2^R)^2=O(\sigma^2),
 \qquad k_\sigma=e^{-2\sigma^2 t^2}.
$$
This gives $\|f_1-f_2^R\|=O(\sigma)$ and bounded integrals of both squared fields against $\min(t^2,\sigma^{-2})$. At resonance $p\ge|h|$ follows from the cooperative equations for $p\pm h$. The energy cannot go to zero in bounded time, so $H\to\infty$. Uniform local Lipschitz bounds, tightness and the energy identity give a subsequence converging locally uniformly and strongly in $L^2$ to one unit matched field of finite second moment. Indeed the qubit components converge locally by energy and positivity. The controls have local weak-star subsequences and the integral equations pass to the limit. The driven responses converge locally uniformly by the same argument: the energy bound supplies compactness and the tight past tails force zero past data. On any fixed compact interval the imaginary part of the field difference divided by $\sigma$ consequently converges in mean square to $-2X(th-B_h)$ by the uniform expansion and finite Gaussian moments. Dropping all other costs and exhausting the line proves $\liminf E/\sigma^2\ge J(h)$ along a subsequence realizing the lower limit.

For the reverse inequality take the two reference emitters restricted to $[-H,H]$, $H=8\log(1/\sigma)$. The omitted resonant field norm, end state and initial state discrepancy are $O((1+H)e^{-H/4})=o(\sigma)$. By the energy identities the perturbed resonant fields and endpoints have the same accuracy, and the response fields converge in norm with vanishing response endpoints. Indeed on the outgoing side the reference generator is constant with a double root $-1/4$, driven by an exponentially decaying polynomial. At the past end the response is bounded by the omitted field norm. The expansion above therefore gives $E/\sigma^2\to J(f)$ by dominated convergence using $tf\in L^2$. This completes the proof for the full measurable control class.
