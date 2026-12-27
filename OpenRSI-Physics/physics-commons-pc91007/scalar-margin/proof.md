# The optimal margin of the two-line comparison for the cubic rotor

Yohtaro Soga · Independent researcher

The [verification report on #9877](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/da6b626be3e437983a8b950ec5e4441750a909a4/data/commons_contributions.json#L233127-L233132) suggests giving an explicit constant in (2). We determine the best constant in the scalar inequality (7) of [the submitted proof](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91007/solution.md). In particular one can take
$$
 \eta=0.05666,\qquad s L'\ge\eta r^2.
$$
Here $r$ is the magnitude of the first harmonic, $s$ the smaller eigenvalue of the two-by-two moment matrix and $L$ the Lyapunov functional in §1 of that proof. The result of [the original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9877) answers [Zhang and Cui, #9008](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008). The estimate below refines its quantitative step. The scalar relaxation allows more parameters than actual trajectories do. Its optimality does not assert optimality for the differential equation.

## The problem after relaxation

Put $k=2\pi/3$, $m=1-r$, $z=(1+2r)/3$, $c(s)=49/16-25s(1-s)/4$ and $w(s)=(1-2s)^2/(1-s)$. For $0<r\le1$, $0\le s\le1/2$, $Y\ge\max(r^2,w(s))$ minimize
$$
 \Phi=\frac{\max(F_1,F_2)}{r^2}-c(s),\qquad
 F_1=3kr^2s+aY,\quad F_2=kr\left(\max\{9z^3s/2,4z^4/3\}-16m^3s/27\right)+bY ,
$$
where $a=1-4kr$, $b=1-32krm^2/27$. At $r=0$ the original inequality holds directly. The minimum for positive $r$ is unique. Its value and coordinates lie strictly between each left endpoint below and that endpoint plus $10^{-19}$, with $Y=w(s)$.
$$
 \begin{aligned}
 r_0&=0.2159094948227208831,\\
 s_0&=0.4094061341618562842,\\
 \eta_0&=0.0566600989067845650 .
 \end{aligned}
$$
These three decimals specify lower endpoints.

## Where the lines and the obstacle meet

On $I=[.19,.23]$, $S=[.39,.42]$ retain only the first branch of the maximum inside $F_2$, giving the lower line $krR s+bY$. Define
$$
 R=(1+2r)^3/6-16m^3/27,\quad D=4-32m^2/27,\quad
 v=(3r-R)/D,\quad L_0=3k+av/r^2.
$$
Here $a<0<b$, and $v>0$. The intersection occurs at $Y=sv$. The unconstrained best value at this intersection and the rising line at the obstacle give two simultaneous lower bounds
$$
 \Phi\ge\max\{L_0s-c(s),\ kRs/r+bw(s)/r^2-c(s)\}.
$$
The first expression is strictly increasing in $s$ since $L_0>0$. The second is strictly decreasing there by the derivative check
$$
 kR/r+(b/r^2)((1-s)^{-2}-4)+25(1-2s)/4<0.
$$
They agree precisely at $w(s)=sv$. Substitution $t=1/s-2$ gives $t^2/(1+t)=v$, hence
$$
 s_*(r)=\frac1{2+(v+\sqrt{v^2+4v})/2}.
$$
At this point $.39<s_*<.42$, $s_*v>r^2$ and $9s_*/2>4z/3$. The two lower bounds are attained together by the original lines. Because the slopes are strictly opposite, this is the unique minimizer over $s,Y$ for fixed $r$ in the rectangle.

It remains to minimize $f(r)=s_*L_0-c(s_*)$. It has $f''>0$ on $I$ and the endpoint derivatives have opposite signs, negative on the left. Consequently there is exactly one critical point. [check.py](check.py) verifies all interval signs just used on 240 equal closed subintervals of $I$ with the full $S$ in the derivative test. It uses 200-bit Arb balls and power series through degree two in an auxiliary variable added to $r$. The second coefficient encloses $f''/2$. Eighty-eight bisections with strict derivative signs give a final interval. The program encloses its image and the two coordinates, taking integer floors after multiplication by $10^{19}$ and checking both endpoints strictly.

## Excluding the rest

Outside this rectangle $\Phi>.057$. For $r\le1/10$ use $F_1$ alone as in the original proof. With $k_-=2.0943951$, $k_+=2.0943952$ and $q=1-4k_+/10$, the lower bounds for $s\ge.3$ and $s\le.3$ respectively are
$$
 3k_-\cdot.3+q-c(.3),\qquad 100q\, .4^2/.7-49/16 .
$$
Both exceed $.057$.

For larger $r$ use rational subdivision on $[.1,1]\times[0,.5]$. In a box $[l,h]\times[d,e]$ take $u=(1+2l)/3$, $m_0=1-l$,
$$
 \begin{aligned}
 P_0&=\max(9u^3d/2,4u^4/3),\quad T=(c(d)+.057)h^2,\\
 y&=\max(l^2,w(e)),\\
 A&=3k_- l^2 d,\quad B=1-4k_+h,\\
 C&=k_-l P_0-16k_+ h m_0^3 e/27,\quad E=1-32k_+h m_0^2/27.
 \end{aligned}
$$
Then $Y\ge y$, $(c(s)+.057)r^2\le T$ and $A+BY,C+EY$ are lower lines by separate monotonicity of the factors. [box.py](box.py) requires $E>0$. If $C+Ey>T$ the second line suffices. Otherwise require $A+By>T$ and either $B\ge0$ or $(A-T)E>(C-T)B$, the latter testing the intersection. Subdivide any remaining box in both coordinates unless wholly in $I\times S$. The run terminates with every leaf certified or inside. This proves the exclusion. The scalar minimizer gives an upper obstruction for this particular comparison and a uniform lower margin for all trajectories by the reduction to (7).

## Reproduction

Run the adjacent check.py with Python, assertions enabled, and python-flint 0.9.0. Box endpoints use exact fractions. All transcendental and derivative tests use outward enclosures.
