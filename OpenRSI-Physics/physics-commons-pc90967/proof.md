# No return of pair entanglement in ideal Dicke superradiance

**Yohtaro Soga · Independent researcher**  
Physics Commons PC-90967 · Computer-assisted proof · CC BY 4.0

## 1. Statement and division of credit

Write $t=\Gamma t_{\rm lab}$, use unconditional collective decay with the sole jump $J_-$, and start in $(\sqrt{1-p}\,|g\rangle+\sqrt p\,|e\rangle)^{\otimes N}$ with $0<p<1$. For the two-emitter state $R$ set $b=R_{eg,eg}$, $g=R_{ee,gg}$ and $\mu=b-g$.

**Theorem.** For every integer $N\ge3$, the positive times at which the pair is entangled and those at which $\mu<0$ both form the open ray $(t_*,\infty)$. Here $t_*=0$ for $p\le1/2$. Otherwise $t_*$ is the unique positive zero of $\mu$ and the crossing is transverse.

Hartmann [1] gave the physical question, early and late behavior and finite numerical tests. Zhang and Cui [2] proved fixed-time uniqueness and simplicity of the probability threshold for all sizes and certified the result through $N=32$. Qian [3] proved the witness characterization for all sizes and tested time ordering numerically. We use these cited mathematical results regardless of the moderation status of the issues. The **new step** is the strictly positive time derivative of the threshold for every $N\ge33$, on continuous time. This fills the gap in equality (II) of [3]. The short proof below uses a birth chain. All $N\ge513$ are treated analytically. A finite interval certificate covers the middle times for $33\le N\le512$. We make no claim for extra decay channels, conditional evolution or the endpoints of the preparation interval.

## 2. A positive-coefficient representation

Put $m=N-1$, $\lambda=m-1$, $q=1-p$, $E=e^t-1$, $x=\lambda t$. A prime denotes differentiation in **t**, including in sections using $x$. Let $Y$ start at 1 and jump from $j$ to $j+1$ at rate $d_j=j(m-j)$, with $m$ absorbing. Write $F_j=\Pr(Y_t\ge j)$, $P_j=F_j-F_{j+1}$, $F_{m+1}=0$, and $B=\int_0^t F_m(v)\,dv$. Define

$$
 S=\sum_{j=1}^m j F_j p^j,\qquad
 U=\sum_{j=1}^{m-1}\frac{j}{m-j}F_{j+1}p^j+m^2 Bp^m.
$$

Then

$$
 J=e^{Nt}(g-b)=EqS-pU,\qquad
 S'=\sum_{j=1}^m (j+1)d_jP_jp^{j+1},\qquad
 U'=\sum_{j=1}^m j^2P_jp^j. \tag{1}
$$

Indeed, the mean excitation $M$ satisfies $M(0,p)=Np$ and $M_t=\mathcal G M$ with
$\mathcal G p^k=-k(N+1-k)p^k+k(N-k)p^{k+1}$. Use Qian [3], sections 2 and 4, in particular $Nm b=-M_t-M$ and $Nm g=e^t(-M_t-p M_p)$. In $e^{Nt}M/N=\sum a_kp^k$ we have $a_1=1$ and

$$
 a_k'=(k-1)[(N-k+1)a_{k-1}-(N-k)a_k].
$$

Since $F_1=1$, $F'_{j+1}=d_jP_j$ for $j<m$, the solution is $a_k=m F_k/(N-k)$ for $k<N$ and $a_N=m^2 B$. Substitution gives $e^{mt}g=qS$ and $e^{Nt}b=qS+pU$. Differentiating the sums gives (1).

At each $t>0$ there is one root $p_*(t)$ in $(0,1)$, with $J_p<0$ there, $J>0$ to the left, $J<0$ to the right and limiting probabilities $1/2$ and 1 at the two ends of time [2, section 5]. For an additional check let $L_j=F'_j/F_j$. Then $L_1=0$ and $L'_j=(L_j+d_{j-1})(L_{j-1}-L_j)$ for $2\le j\le m$. The $L_j$ increase strictly with index, initially by $L_j=(j-1)/t+O(1)$ and thereafter by the triangular linear equations for their adjacent differences (each has nonnegative input and positive initial value at small positive time). The coefficient of $p^k$ in $J$, divided by $F_k$, equals $E-[E L_k+(k-1)]/(N-k)$ for $1\le k\le m$. These decrease strictly, starting positive. The last coefficient, of $p^N$, is $-m E F_m-m^2B<0$. Descartes' rule gives simplicity and uniqueness since $J(t,1)<0$. Also $J/t\to p(1-2p)$ at zero, and at infinity $U=O(1+t)$ while $S\ge p$. This recovers the limits. It remains to show $J_t>0$ at the root.

## 3. Two comparisons and the early interval

Set $w=1-e^{-x}$, $h=w/\lambda$ and $\beta=\lambda/(e^x-1)=1/h-\lambda$. Put
$r_j=F_{j+1}/[(m-j)F_j]$ for $j<m$ and $r_m=m B/F_m$. We claim

$$
 h\le r_j\le\frac1{m-j+\beta},\qquad
 L_j\ge(j-1)\beta . \tag{2}
$$

In fact $r_1=h$, and $r_j'=j-(d_j+L_j)r_j$ including at $m$. Also $L_j=(j-1)(1/r_{j-1}-(m-j+1))$ for $j>1$. The preceding lower bound on $r_{j-1}$ makes the right side of the $r_j$ equation at $h$ at least $1-(m-2j+1)h\ge h'$. The preceding upper bound gives $L_j\ge(j-1)\beta$. At $v=1/(m-j+\beta)$ the right side is thus at most $\beta v\le v'$ because $-\beta'=\beta(\lambda+\beta)$. Linear comparison proves (2), starting at a positive time tending to zero since all compared functions vanish there and the integrating propagator has norm at most one.

Consequently $U/S\ge h$, as the ratio is the average of $r_j$ with weights proportional to $jF_jp^j$. At a root,

$$
 p/q\le E/h,\qquad e^t q/p\ge w/x. \tag{3}
$$

Let $A=1/(1-e^{-t})$. At such a root $J_t/p=AU+(U/S)S'-U'$. Using (2), $P_j/F_j\le1-(m-j)h$, and (1), we have

$$
 \frac{J_t}{p S}\ge h\big(A-\beta-\mathbb E_*[j(j-1)]\big), \tag{4}
$$

where the star is the same weighted law. Indeed the termwise lower bound is $Ah+h(j-1)\beta-j[1-(m-j)h]$. Also $F_{j+1}/F_j\le w$ by (2). Thus this law is dominated by weights proportional to $j(pw)^{j-1}$ on all positive integers, by the decreasing likelihood ratio. Summing the geometric derivatives gives $\mathbb E_*[j(j-1)]\le 4z+6z^2$ with $z=pw/(1-pw)$.

We have $A-\beta\ge\lambda f(x)$ where $f(x)=1/x-1/(e^x-1)$ is decreasing by $2\sinh(x/2)>x$. The bound $E/h=\lambda(e^{x/\lambda}-1)/w$ increases with $x$ and decreases with $\lambda$ (factor out $x/w$). Thus the following bounds are obtained at the indicated endpoints, using (3).

| Range | $p/q$ at most | $z$ at most | lower bound for $\lambda f(x)$ | $4z+6z^2$ at most |
|---|---:|---:|---:|---:|
| $m\ge32,\ x\le1$ | 1.62 | 0.65 | 12 | 5.135 |
| $m\ge512,\ x\le4.2$ | 4.29 | 4 | 113 | 112 |

This proves strict positivity at the root on both early ranges.

## 4. Middle times for arbitrary large systems

Assume $m\ge512$, $4.2\le x\le6\log m$. For $j\le m-2$ the forward equations, starting from $P_1=e^{-x}$, give

$$
 P_j\le e^{-x}\prod_{i=1}^{j-1}\frac{d_i}{d_{i+1}-\lambda}
 =e^{-x}\frac{(m-1)(m-2)}{(m-j)(m-j-1)}. \tag{5}
$$

Each convolution with the next exponential only uses $d_{i+1}>\lambda$. Take $k=\lceil\alpha m\rceil$. In the table below, throughout each row $P_j\le c e^{-x}$ for $j<k$, $p/q\le D x$ at a root and $kq\ge k/(1+Dx)>2$. For the first bound use $(m-1)(m-2)\le m^2$ and $j<\alpha m$, so $1/[(1-\alpha)(1-\alpha-1/512)]\le c$. For the second use (3) and $(e^t-1)/t$ at the largest possible $t$, dividing by the smallest $w$.

Let $S_0=p/q^2$ (the infinite sum). For $j\le k$ use $F_j\ge1-(j-1)c e^{-x}$. In $U'$ use (5) below $k$ and the decreasing sequence $j^2p^{j-1}$ from $k$ on. Hence

$$
 \frac S{S_0}\ge 1-2cDx e^{-x}-(1+kq)e^{-kq},
 \qquad
 \frac{xU'}{S_0}\le cx(1+2Dx)e^{-x}+x(kq)^2p^{k-1}. \tag{6}
$$

The omitted geometric tail is $p^k(1+kq)$. The second estimate uses $\sum_{j\ge1} j^2p^j/S_0=1+2p/q$.

| $x$ | $\alpha$ | $c$ | $D$ | $wS/S_0>$ | first upper term $<$ | second upper term $<$ |
|---|---:|---:|---:|---:|---:|---:|
| $[4.2,5]$ | $7/60$ | 1.29 | 1.03 | .81 | .79 | .015 |
| $[5,9]$ | $1/5$ | 1.60 | 1.03 | .88 | .62 | .05 |
| $[9,6\log m]$ | $3/4$ | 16.3 | 1.05 | .95 | .37 | .27 |

Here are details to make the rounding reproducible. In the first two rows substitute the left endpoint for the decreasing factors $xe^{-x},x(1+2Dx)e^{-x}$ and for the minimum of $w$. Use $k\ge60,103$ respectively and the right endpoint $b$ for $q\ge1/(1+Db)$. The last term is bounded by $b(k/(1+Db))^2(1-1/(1+Db))^{k-1}$ at the indicated smallest integer $k$, since it decreases in $q$ and $k$ on these ranges. In the last row use $b=6\log m$ and $Z=3m/[4(1+Db)]$. Then $kq\ge Z$, and the last term is at most $b Z^2\exp(-Z+1/(1+Db))$, because $y^2\exp(-(1-1/k)y)$ decreases for $y=kq\ge Z>9$, and $Z/k\le1/(1+Db)$. This bound decreases from $m=512$ since $Z>9$, $d\log Z/d\log m=1-6D/(1+Db)>0.8$ and $d\log b/d\log m=1/\log m<0.17$. Use $6\log512<37.44$ for outward rounding. The script accompanying this proof checks the scalar inequalities with rationals.

Thus $xU'<wS$. Equation (3) and $S'\ge0$ in (1) give $J_t>0$ at every root throughout the middle range.

## 5. The late interval

Take $m\ge32$ and $x\ge6\log m$. Let $\delta=\Pr(Y_t<m)$. The time to reach $m$ is the sum of independent exponential waiting times. The two end rates equal $\lambda$. Bound the survival probability of this pair after conditioning on the sum $V$ of the other waiting times by $(1+x)e^{-x}e^{\lambda V}$, also valid for $V>t$. Hence

$$
 \delta\le(1+x)e^{-x}\prod_{j=2}^{m-2}\frac{d_j}{d_j-\lambda}
 =(m-2)^2(1+x)e^{-x}.
$$

Write $S_m=\sum_{j=1}^m jp^j$. Then $S\ge(1-\delta)S_m$. We have $S'\le2m\delta S_m$ from (1), since $j(j+1)p^j\le2 S_m$. Also $S''\ge-(m^2/4)S'$ by the nonnegative incoming flux. Finally $U''\le 6m\delta S_m$, by applying the birth generator to $j^2p^j$ and bounding each upward increment by $(2j+1)p^j$. At a root this gives

$$
 \frac{J_{tt}}{q e^t S_m}
 \ge 1-\delta-\left(\tfrac12 t m^3+6mx/w\right)\delta
 \ge 1-(1+xm^2)\delta>0 . \tag{7}
$$

Here $E/e^t\le t$, $p/(qe^t)\le x/w$, $w>0.99$ and $m\ge32$, so $m/[2(m-1)]+6/(0.99m)<0.706$. For the last inequality the upper bound $(1+xm^2)m^2(1+x)e^{-x}$ decreases in $x\ge6\log m$ and at that endpoint is $(1+6m^2\log m)(1+6\log m)/m^4$, decreasing for $m\ge32$ and less than $0.45$ there.

At any stationary point of the root curve in this late range, $p_*''=-J_{tt}/J_p>0$. A first stationary point after a point with positive slope cannot have strictly positive second derivative. This continues the strictly positive slope to all later times. For $32\le m\le511$ we enter this argument at $x=40>6\log511$, using section 6. For $m\ge512$ section 4 already reaches its start.

## 6. The finite interval and conclusion

For every integer $32\le m\le511$, the accompanying verifier proves $J_t>0$ at every zero throughout $1\le x\le40$. Its interval construction and integer ranges are detailed in the [certificate](certificate.md). The successful calculation used 168,378 accepted time cells including 3,840 preliminary propagation steps, with at most two bisections from a width of $1/8$ in $x$. No interpolation of a sampled root is used.

Combining sections 3–6 gives $p_*'(t)=-J_t/J_p>0$ for all $N\ge33$. The limits and sign in section 2 now give exactly the claimed ray for $\mu<0$. For the entanglement equivalence we invoke [3, section 3]: in the partial transpose the only possibly negative eigenvalue is $b-g$. In particular the positive-semidefinite decomposition there suffices, even without strict definiteness. For $N\le32$ use [2, sections 6–10]. The onset itself is excluded. A state may tend to a separable limit at infinite time without a return at finite time.

## Sources and priority

1. S. Hartmann, [Coherence-Induced Entanglement in Ideal Dicke Superradiance](https://arxiv.org/abs/2612.40739), especially sections IV–V and VII.
2. X. Zhang and Z. Cui, [Physics Commons #8651](https://github.com/OpenRSI-Foundation/physics-commons/issues/8651), [proof and finite certificates](https://github.com/DelicateNorman/dicke-pair-onset/tree/f1d53528e6ae74069430aa1a82288b7762e493ba).
3. Q. Qian, [Physics Commons #9255](https://github.com/OpenRSI-Foundation/physics-commons/issues/9255), [proof, sections 2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/8601ed46aa1d3d28342714902588082b80d90b20/problems/PC-90967-dicke-pair-entanglement/proof.md).
4. OpenRSI Foundation, [Physics Commons, problem PC-90967](https://openrsi.foundation/openrsi-physics/commons/p/PC-090967/).
