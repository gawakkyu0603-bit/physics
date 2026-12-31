# Certificate for the minimum phase and depth of the oscillation

[The theorem](proof.md) is analytic. These independent numerical enclosures make its minimum quantitative. [Run the standard-library script](check.py) with `python -I -B check.py` on Python 3.9 or later. See [the output](check_output.txt). The ratio of the lower to the upper limit is between $0.815220057339$ and $0.815220057340$.

## 1. Depth of the pole

Set $a=(2-\sqrt3)/(2+\sqrt3)$ and $b=(\sqrt5-2)/(2+\sqrt5)=-w_*$. The slit probability $\nu$ used in [Zhang and Cui, §2](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) may be chosen explicitly. For the arcsine probability $\gamma$ on $[0,a]$, take
$$
 d\nu(t)=\frac{(1-at)^{-1/2}}{Z}\,d\gamma(t),\qquad
 Z=\int(1-at)^{-1/2}\,d\gamma(t).
$$
Indeed substituting this in their fixed point equation leaves $\int (1-ut)^{-1}\,d\gamma(u)=(1-at)^{-1/2}$ by the binomial series. Their analytic coordinate has degree one on the outer circle and inner modulus $\sigma$. It is the normalized conformal annulus coordinate, also by the argument principle after opening the slit, since every regular target in the ring has winding count one from the two boundaries. The modulus at $w=0$ and at $w_*$ therefore gives
$$
 L=\int-\log t\,d\nu(t),\qquad x_0=-\log\rho
                 =\int\log\frac{1+bt}{b+t}\,d\nu(t),\qquad\omega=x_0/L .
$$

Writing $u=t/a$, put $B_j=4^{-j}\binom{2j}j$. Under $\gamma$ the needed moments are
$$
 \mathbb E[u^j(1-u)^k]=\frac{B_j B_k}{\binom{j+k}{j}},\qquad
 \mathbb E[-u^j\log(au)]=B_j\left(\log(4/a)-2\sum_{i=j+1}^{2j}1/i\right).
$$
These are the beta integral and its derivative, with the initial logarithmic moment also obtained from the integral of $\log\sin$ on a half-period. Expand the weight as $\sum_{j\ge0} B_j a^{2j}u^j$. Keeping $0\le j<12$ incurs error at most $(0.08)^{24}/(1-0.08^2)$ for $Z$, and at most five times that for each unnormalized numerator. Indeed $a<0.08$, $\log(4/a)<5$ and $0\le\log[(1+bt)/(b+t)]\le-\log b<5$. For the second numerator expand
$$
 \log\frac{1+bt}{b+t}
   =-\log(a+b)+\sum_{k\ge1}
     \frac{[a/(a+b)]^k(1-u)^k-(-ab)^k u^k}{k}.
$$
Both ratios in absolute value are below $0.6$. Keeping $k\le108$ incurs at most $4(0.6)^{109}/[109(1-0.6)]$ after weighting, using $Z<2$.

## 2. The critical point

For $0<y<1$ put $\gamma_0(y)=g(e^{-Ly})$ on the positive ray, opposite the pole. With $q=\exp(-\pi^2/L)$,
$$
 \gamma_0(y)=4\sum_{n\ge1}
       \frac{q^n\sin(n\pi\omega)\sin(n\pi y)}{n(1-q^{2n})}.
$$
For a derivation, in the strip of width $L$ the Green function at depth $Ly$ with pole at depth $L\omega$ and angular displacement $t$ is
$$
 \frac12\log
 \frac{\cosh(\pi t/L)-\cos(\pi(y+\omega))}
      {\cosh(\pi t/L)-\cos(\pi(y-\omega))}.
$$
This follows by the exponential map to a half-plane. Periodization gives the annular Green function by the boundary values, logarithmic singularity and uniqueness. At $t=(2j+1)\pi$ expand the logarithms by the absolutely converging power series with parameter $q^{|2j+1|}$. Summing over $j\in\mathbb Z$ gives the displayed series. For both the value and derivative divided by $\pi$ the tail after $n=30$ is below $6\cdot10^{-31}$ because $q<0.1$.

The program tests opposite strict signs of the derivative at the rational depths $0.517490987525223$ and $0.517490987525225$. By uniqueness in the theorem the critical depth $y_c=-\log r_c/L$ lies between them. It then evaluates the series on that interval. The lower-to-upper ratio is $\exp(-\gamma_0(y_c)/(1+\omega))$, and the minimum phase measured downwards in periods from $d_0$ is $y_c+\gamma_0(y_c)/(L+x_0)$. In particular the minimum is strictly beyond half a period. The corresponding multiplier divided by $d_0$ is the exponential of minus that phase times $L+x_0$.

## 3. Arithmetic

Interval endpoints are integers scaled by $10^{-58}$. Products use the four endpoint products, inverses use positive intervals, and roots use integer square roots with one unit added at the upper end. The code uses Machin's formula for $\pi$ with the alternating-series remainder. For $\log x$ it takes four square roots, then uses the odd series in $(x^{1/16}-1)/(x^{1/16}+1)$ through degree 87 with a geometric tail at absolute argument at most $1/4$. The exponential series through degree 100 uses twice the first omitted absolute term at argument four. For sine and cosine a common error $4^{96}/96!$ follows by Taylor's theorem through degree 95. Multiple angles use the addition formulas. The script checks the assumed argument bounds and reports decimal enclosures by outward division.

