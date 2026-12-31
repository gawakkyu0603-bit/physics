# Review of the two-scale upper bound

I checked [strength-cuts.md](strength-cuts.md), SHA-256
**1DCAEFD003A91D2A17051C839027792DDF741E1578B334E77B6C8CF37048CF07**.
I found no gap in the bound for every $\beta<\alpha r/(1+\alpha r)$. In particular the proof covers $\beta=2/3$. [Submission #16066, §3](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) already gives the stationary predictor method and the smaller exponent $\alpha/(1+\alpha)$. The two successive conditioning scales and the localization of high predictors are essential to the stronger estimate here.

## Gate and predictor

After averaging the two entries on each series branch, direct expansion gives the stated cubic in $u$ for $(H-p)/u$. With $x_0=9/40$, $p_-=61803/10^5$, $p_+=61804/10^5$, define $b_+=1-p_-$ and $A_\pm=p_\pm(1+x_0^2)-4(1-p_\pm)x_0$. My independent rational comparisons give

$$
\begin{aligned}
 A_- -4p_+x_0(1+x_0)b_+-3x_0^2 b_+^2
 &=369853560981/16000000000000>0.02,\\
 \frac{A_+^2}{8p_-x_0(1+x_0)(1-x_0)^2}
 &=149391241850041/1309608660150000<0.115 .
\end{aligned}
$$

The first controls the derivative on the whole lower range. On the upper range $A(x)/(1-x)$ decreases and the extra denominator $x(1+x)$ increases. The convexity gap coefficient exceeds $(3/2)(5/8)/8>0.115$, since $(4b_+)^{13}<256$ and $(4(1-p_+))^5>8$. The extreme pair $(1,1,p,p)$ also precludes any smaller exponent in the power mean with coefficient $\zeta$.

In the variance iteration the normalized variance at the start of the last $n$ levels stays away from one, since $u/\zeta^d\le1$ and $u/\zeta^n\ge1$. I get $\gamma=1/(2a^{r/2})=2^{r-2}$, so $0<\gamma<1$. In the exponential moment bound $\gamma^{-l}/4^l=2^{-rl}$, while $4^l$ is comparable to $y^2$ for the chosen integer $l$. The restriction $l\le n$ follows from $y\le a^{-n/2}$ and $a^{-1/2}<2$. For the centered moment bound the negative tail needs only the variance. Integration of the positive tail against the derivative of $z^2 e^{\theta z}$ gives the claimed Gaussian scale. The comparison in (3) is an unconditional stationary estimate. The two increasing functions are $P_v\phi(Y_u)$ and $P_v(KY_u-\phi(Y_u))$. Association and Jensen indeed compare the centered exponential moments in the needed direction.

## Stopping and conditioning

- The first martingale uses samples $1,\ldots,N$ and predictors at indices $0,\ldots,N-1$. Persistence implies all those next observations succeed. The exceptional event can be bounded unconditionally. Jensen applied to the positive deviations yields the lower bound on their mean $r$th power.
- At each split the ignored small-child cost relative to a continuing parent is at most $2(\zeta^{\alpha/2}/L)^r$. Accumulation over $O(L)$ steps stays bounded. The terminal level satisfies $R\le s$ for large $s$, since the first crossing is within a factor $\zeta$ of $sL^{-4/\alpha}$. The stopped-node sum is nonnegative, so enlarging it to the entire level is valid without conditioning on the stopping decisions. The weight $2^{-h}n_h=R^r$ and the pigeonhole cost $O(L)$ give (4).
- For deterministic surviving $h$, $m\le 2Rs^{v-1}$ and $N/m$ grows at least as a constant times $s^{(\alpha-1)v}$. Thus all residue classes have the asserted size order. Within a class the conditional product bound holds given its previous full configuration and earlier class history, by independence of future subtree refreshes. Its exponent has positive margin $1-(e-1)/2$. On the other alternative one takes a union over possible preceding times. At each fixed time the subtree configurations have independent stationary laws. This last use of independence does not condition on persistence or on selection of an exceptional class.
- The two cost lower bounds divided by $s^{\alpha v}=T/s$ are at least constant multiples of $s^{r-v}/L^{1+2r}$ and $L^{-4}$ respectively. Here the sign of $1-r$ matters in using the uniform upper bound on $w_h$. The scales satisfy $(s+t)/R\le\zeta^{k-h}$ as needed, and polynomial union factors are absorbed. The logarithmic loss permits each fixed smaller exponent. The calculation yields $\beta_*\approx0.67508416555$ without asserting the endpoint or an exponential decay rate.
