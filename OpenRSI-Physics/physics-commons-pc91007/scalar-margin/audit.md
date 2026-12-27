# Independent review of the scalar margin in PC-91007

27 December 2026 UTC. The checked SHA-256 values are

| File | SHA-256 |
|---|---|
| proof.md | 25F1BE28C40228695CDF9EDA61C981BC6EEDF20CF67FDABC574C33B28B120F36 |
| check.py | 62E0372F285322850B51E8B729DDD040A0E0F15EC8FFFFF04EFC6B9F8EB7FB03 |
| box.py | 54D815C55ECB42808F208BC5306B6D1C6B1C8A4731CC54630B1266AF8B8E099E |
| Underlying PC-91007 solution.md | 69B17895D6A54DC83CD3ECB645085BCD186D00FAEE422A2D27E76ABB2B170737 |

I found no required correction. The numerical optimality is for the relaxation in (7) of [the original proof](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91007/solution.md). The argument does not show attainability by a density or by a trajectory.

## Logical and numerical checks

* The two affine functions, the factors of the smaller eigenvalue, and the lower obstacle agree with §4 of that proof. The substitution $Y=\max(X,r^2)$ is valid even when one slope is negative. Raising $X$ by $d$ increases the maximum by at most $d$, and in the case $X<r^2$ the simultaneous replacement of $Z$ costs at least $c(s)d$ in the subtracted term. At $r=0$ the unnormalized inequality holds directly. For $r>0$ division by $r^2$ preserves the direction.
* In the inner rectangle, replacing the maximum in the second line by its $9z^3s/2$ branch lowers the objective. The intersection of the reduced lines has $Y=sv$ because the slope difference is $krD$. This gives a global lower comparison at fixed $r,s$ before the obstacle. Evaluating the rising line at $w(s)$ gives the other lower bound regardless of whether $w(s)<r^2$. Subtraction of the two bounds gives $b(sv-w)/r^2$. At the crossing the retained branch is active and $sv>r^2$. Strictly opposite slopes give a unique optimizing $Y$, and the strict derivative signs in $s$ exclude all other $s$. In particular the three active constraints are simultaneously realized.
* Outside the rectangle the small-$r$ lower bounds follow from the decrease of $w$ and $c$ on $[0,1/2]$. In the rational box test the lower bound $E$ on the second slope is required to be positive on each certified leaf. With $B<0$ the combination of lower lines with weights $E,-B$ cancels $Y$. Its constant strictly exceeds $(E-B)T$ exactly when the last test in box.py succeeds. The other cases cover all lower rays beginning at $y$. Closed bisection leaves no gaps. The 113 internal boxes are wholly inside the rectangle. I reproduced the 2,864 certified leaves, with maximal depth 12.
* I ran the supplied check.py with assertions enabled using Python and python-flint 0.9.0. The 240 intervals, 88 bisections and all three strict decimal brackets passed. For the series argument the input is the constant ball plus a formal perturbation with first coefficient one. The square root has positive constant term. Thus the coefficients through degree two contain $f,f',f''/2$ everywhere in the ball and the strict tests decide the needed signs. The final ball encloses the unknown critical point by the sign-preserving bisection.

## Independent calculation

I also used integer lower and upper bounds on a $2^{-218}$ mesh. Arithmetic rounded outwards after each operation, with the integer square root for positive radicals. I enclosed $k$ via
$(32\arctan(1/5)-8\arctan(1/239))/3$ with 50 and 51 terms of the alternating series. This check did not use Arb or series differentiation.

For 311 equal closed subintervals of $I$ I used
$$
\begin{aligned}
 R'&=(1+2r)^2+16m^2/9,& R''&=4(1+2r)-32m/9,\\
 D'&=64m/27,&D''&=-64/27,\\
 v'&=(3-R'-D'v)/D,&v''&=(-R''-D''v-2D'v')/D.
\end{aligned}
$$
Writing $s=s_*(r)$ in this calculation, implicit differentiation of $w(s)=sv$ gives
$$
 s'=\frac{sv'}{w'-v},\qquad
 s''=\frac{sv''+2s'v'-2(s')^2/(1-s)^3}{w'-v}.
$$
With $g=(1-4kr)/r^2$, $g'=(4kr-2)/r^3$, $g''=(6-8kr)/r^4$, $L_0=3k+gv$ and $U=L_0+25(1-2s)/4$ I evaluated
$$
 f'=Us'+sL_0',\qquad f''=Us''+2s'L_0'+sL_0''-25(s')^2/2.
$$
This gave $f''>49.11$ and, on the full independent $s$ interval in the obstacle test, the decreasing bound had derivative below $-9.20$. The remaining strict signs and branch checks also passed. After 100 bisections I obtained the following strict lower bounds with widths $10^{-25}$ in each coordinate.
$$
 r>0.2159094948227208831123176,\qquad
 s>0.4094061341618562842835195,\qquad
 f>0.0566600989067845650703743 .
$$

For the outside check I covered four closed rectangles. These were the left and right full-height strips terminating at $.19$ and starting at $.23$, together with the two parts of $I\times[0,1/2]$ ending at $.39$ and starting at $.42$ in $s$. I evaluated both second-line branches separately by interval arithmetic, subtracting $(c(s)+.057)r^2$ from both intercepts. For lower lines $A+BY,C+EY$ with $E>0$, test $C+Ey>0$ or $B\ge0$ and $A+By>0$ or $B<0$ and $EA-BC>0$. One passing branch suffices on each box. Bisect the $r$ interval if three times its length is at least the length of the $s$ interval and bisect $s$ otherwise. This separate check finished with 1,325 passing leaves of maximal depth 23. The original small-$r$ estimate handles the rest.
