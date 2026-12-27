# Uniform exchange uniquely maximizes the finite Ising susceptibility

**Yohtaro Soga** (Independent researcher)

## 1. Result and attribution

The answer to [PC-91073, proposed by Xinglang Zhang and Zhiqing Cui in #9487](https://github.com/OpenRSI-Foundation/physics-commons/issues/9487), is **yes**, with equality only at uniform exchange. This proof uses computer-assisted rational inequalities in at most three variables.

Write $J$ for the symmetric zero-diagonal array of nonnegative couplings with $\sum_{i<j}J_{ij}=n$, $J^*_{ij}=2/(n-1)$ off the diagonal, and $M=\sum_i\sigma_i$ for spins $\sigma_i=\pm1$. The objective is $E_J M^2/n$ under weights $\exp(\sum_{i<j}J_{ij}\sigma_i\sigma_j)$.

Zhang and Cui's [research note](https://github.com/DelicateNorman/ising-exchange-budget/blob/d1dcd4ca23abe7139943653b8e96b5eebc335bff/proof.tex) (ZC) establishes the result up to 110 spins, local stability and a sharp leading asymptotic. We rely on their §§2 and 2a for $n\le110$, with a fresh implementation of their two finite tests below. Their Gaussian mixture in §3 and weighted edge inequality in §4 motivate this approach.

For $n\ge111$ we keep the Gaussian mixture of the **uniform** model and put the entire deviation of the graph in a signed residual interaction. Its partition function relative to independent spins decreases in the field above 1.3. A quantitative decrease around the ordered saddle pays for the small-field region where we have no such theorem. The critical estimate splits vertices according to a degree threshold that depends on their actual spin mean. It works even when the residual couplings have both signs.

## 2. The Gaussian comparison

Assume $n\ge111$, put $c=2/(n-1)$, $A=J-J^*$ and $Y=\sum_{i<j}A_{ij}\sigma_i\sigma_j$. For real $h$ write
$$
 G(h)=E_h^{\rm ind}\exp Y,\qquad
 g(h)=\log\cosh h-h^2/4,\qquad
 p(h)=\exp(ng(h)+h^2/4).
$$
The independent spins have mean $m=\tanh h$. Then $G\ge1$ by Jensen since $E_h^{\rm ind} Y=0$. It is strictly greater than one for all finite $h$ if $A\ne0$, by linear independence of the distinct spin monomials under uniform signs.

The density proportional to $p(h)G(h)$ on the line is the field marginal of the weight
$$
 \exp[-(n-1)h^2/4+h M+Y].
$$
Integrating $h$ recovers the required spin law, and the conditional Gaussian has mean $2M/(n-1)$ and variance $2/(n-1)$. Thus it suffices to show that $G$ decreases the mean of $h^2$ under $p$. Both functions are even.

We will prove
$$
 G'(h)\le0\quad(h\ge1.3),\qquad
 G'(h)\le-.015(G(h)-1)\quad(1.5\le h\le2.16). \tag{1}
$$
To see why these constants suffice, define $H^2=\int_0^\infty h^2 p/\int_0^\infty p$ with $H>0$. The conditional Gaussian gives $H\le2.03$. Also $H\ge1.5$. Indeed $g(3-h)-g(h)$ is concave on $[0,1.5]$ because $g''$ decreases on the positive half-line, and both endpoint values are nonnegative. Pairing $h$ with $3-h$ gives the assertion.

Put $U=G(H)-1>0$ for $A\ne0$. On $h\ge1.3$ the integrand $(H^2-h^2)(G(h)-G(H))$ is nonnegative. On $[1.68,2.16]$ it is at least $.014\,U(h+H)(h-H)^2$ by integrating (1) on the intervening segment and using $1-e^{-.015t}\ge .014t$ for $0\le t\le1$. There $p(h)\ge 2\exp(n(g(1.3)+.057))$ by concavity of $g$ on this interval and its endpoint values. Since $\exp(111\cdot .057)>500$, this part contributes, in units of $U\exp(ng(1.3))$, at least
$$
 .014\cdot3\cdot 2\cdot500\cdot .48^3/12>.38.
$$
Here the integral of $(h-H)^2$ over an interval of given length is least when centered at $H$.

On $[0,1.3]$ we use only $G\ge1$. On $[0,.6]$, $g\le g(.6)<.1$, while $g(1.3)>.255$. On $[.6,1.3]$, $g'\ge .2$ by concavity of $g'$ and the endpoint bounds. Hence in the same units the adverse contribution is at most
$$
 4.2\cdot1.6\left(.6e^{-.155 n}+\frac{1}{.2n}\right)<.31 .
$$
This proves strict improvement by the uniform model since $\int_0^\infty(H^2-h^2)p(h)\,dh=0$.

## 3. A degree-dependent comparison

At fixed $h$, let $E$ denote expectation under the independent law tilted by $\exp Y$. Define
$$
 x_i=E\sigma_i,\quad z_i=x_i-m,\quad Z=\sum_i z_i,\quad d_i=\sum_jJ_{ij},
 \qquad u_i=\sum_j A_{ij}\sigma_j,\quad r_i=\tanh(h+u_i).
$$
Conditioning gives $E r_i=x_i$, $\sum_i E(r_i u_i)=2 E Y$, and
$$
 E u_i=\sum_j J_{ij}x_j-2m+cz_i-cZ,\qquad |u_i|\le d_i+2 .
$$
Moreover $G'/G=Z$ and $E Y\ge \log G$ by Jensen applied to $\exp(-Y)$.

Use $\epsilon=0$ on the full high-field range and $\epsilon=.014$ for the quantitative estimate on $[1.5,2.16]$. Set
$$
 v=1-m^2,\quad b=\frac{v+\epsilon m}{1-(2+c)v},\quad k=1.05,\qquad
 \lambda(x)=\min(m,2m-1.24x).
$$
We will assign nonnegative $w_i,L_i$ so that
$$
 z_i+2mb+\epsilon E(r_i u_i)
 \le w_i(2m+E u_i-cz_i)+L_i d_i, \tag{2}
$$
$$
 w_i x_j+w_j x_i+L_i+L_j\le 2mb. \tag{3}
$$
Summing (2) and using (3) and the budget gives
$$
 (1+c\textstyle\sum_i w_i)Z\le-2\epsilon E Y.
$$
In our construction $w_i\le1.24b$ and, for the quantitative estimate, $b\le .312$. Since $cn\le 2+1/55$, the last inequality gives (1) using $G\log G\ge G-1$.

Suppress the site index. If
$$
 z+2mb+2\epsilon\le (b\lambda(x)-\epsilon)d, \tag{4}
$$
take $w=0,\ L=b\lambda(x)$. Then (2) follows from $|u|\le d+2$. Otherwise take
$$
 t=z/m,\qquad w=b(1-t-kt^2),\quad L=0 .
$$
This $w$ is positive by the scalar certificate below and is at most $1.24 b$ by completing the square. For a pair of the first type, (3) follows from $\lambda\le m$. For a mixed pair it follows from $\lambda(x)\le 2m-1.24 x$ when the first type has $x\ge0$, and from $\lambda\le m$ when it has $x<0$.

For two sites of the second type, denote the two values of $t$ by $t,t'$. The gap in (3) divided by $mb$ is
$$
 (t+t')^2+(k-1)(t^2+t'^2)+ktt'(t+t').
$$
Equivalently the gap divided by $mb$ is
$$
 2tt'+k[(1+t')t^2+(1+t)t'^2].
$$
For two negative arguments $t,t'$ we use $t,t'\ge-1.2$, which the certificate verifies. Writing $a=-t,\ a'=-t'$, the expression equals $k(a-a')^2+aa'[2+2k-k(a+a')]$, which is nonnegative. For two nonnegative arguments every term of the expanded expression is nonnegative. For opposite signs put $t=-a\le0$, $t'=u\ge0$. If $a\ge u$ every term in the first display is nonnegative. If $a<u$, the sum of its first and last terms is at least $-k^2 a^2 u^2/4$, absorbed by $(k-1)u^2$ since $a<u\le .17$.

## 4. A conditional tangent for the second type

Here $b\lambda(x)>\epsilon$ by the parameter ranges ($m\ge.861$ and $m\ge.905$ when $\epsilon>0$, in which case $m\le.975$ and $b\ge v\ge .049$). Hence failure of (4) gives
$$
 s=z/v,\quad D=2+\frac{vs+2mb+2\epsilon}{b\lambda(x)-\epsilon}>d+2,
 \qquad q=1-m,\qquad T=q+\frac2{e^{2D}-1}.
$$
The normalized conditional residual $y=(r-m)/v$ has $E y=s$, and is in $[-1/T,1/(1+m))$, by applying the addition formula of $\tanh$ to $h-D$. On that interval put
$$
 f(y)=\operatorname{arctanh}(m+vy)-h
 =\tfrac12\log\frac{1+qy}{1-(1+m)y},\qquad A(y)=1-2my-vy^2 .
$$
Then $u=f(y)$, $f'=1/A$, and
$$
 B=\frac{w-\epsilon m}{v}=1+(2+c)b-\frac bm s(1+kt),
 \qquad F(y)=(B-\epsilon y)f(y).
$$
Dividing (2) by $v$ and regrouping gives the desired inequality
$$
 E F(y)\ge s+2b s(1+kt)+cw s . \tag{5}
$$

Choose $0<\alpha<1$ from the certificate and set $a=\alpha s$. We require the following strict tests, with $A=A(a)$:
$$
 \begin{aligned}
 &A>0,\quad B>0,\quad B-\epsilon s>0,\\
 &B(m+va)-\epsilon(1-ma)>0,\\
 &B-2\epsilon a-\epsilon T a^2>(BT+\epsilon)D A . \tag{6}
 \end{aligned}
$$
They force the tangent to $F$ at $a$ to lie below $F$ on the full interval. Indeed $F''(y)A(y)^2/2=B(m+vy)-\epsilon(1-my)$ is increasing and positive at $a$. Therefore it suffices to check the left endpoint. There $f(-1/T)=-D$, and the tangent comparison reads
$$
 (B-\epsilon a)(a+1/T)\ge (B+\epsilon/T)(D+f(a))A .
$$
The function $f$ is convex between $a$ and zero because $m+va>0$ by (6) (also $a<1/(1+m)$). Thus $f(a)\le a/A$, and substitution gives (6).

Finally set
$$
 P=\tfrac14\left(
 \frac{(1+m)^2}{1-2(1+m)a/3}
 -\frac{q^2}{1+\min(qa,0)}\right).
$$
Then $f(a)\ge a+a^2P$. To see this, write $-\log(1-u)-u=u^2\int_0^1 t/(1-tu)\,dt$ and use Jensen with density $2t$ for $u=(1+m)a$, and a denominator lower bound for the subtracted term $u=-qa$.

The expected tangent is
$$
 (B-\epsilon s) f(a)+(B-\epsilon a)(s-a)/A .
$$
Using the preceding lower bound and subtracting the right side of (5) gives at least $s^2$ times
$$
 \begin{aligned}
 &(B-\epsilon s)\alpha^2P+
 (B-\epsilon a)(1-\alpha)\alpha(2m+va)/A\\
 &\quad-\epsilon\alpha(2-\alpha)
 -\frac bm[(1-cv)(1+kt)+2kv].
 \end{aligned} \tag{7}
$$
Positivity of (7) is the final scalar test. This deduction includes $s=0$, for which division by $s^2$ is unnecessary.

## 5. Reproducing the certificate

The accompanying [check.py](check.py) uses integer endpoints on an outward rounded grid of spacing $10^{-14}$, with no floating-point decisions. In the scalar checks $c\in[0,1/55]$. The two boxes in $(m,\epsilon)$ are $[.861,1]\times\{0\}$ and $[.905,.975]\times\{.014\}$. The first box includes the limit $m=1$ by writing $b/v=(1+m\epsilon/v)/(1-(2+c)v)$ with $\epsilon/v=0$ for the zero case. In the code the local variable b inside box denotes this ratio. The bound $2mb/v+2\epsilon/v<5$ and $1/(1+m)<.54$ give $-5\le s\le .54$ on the second type. Boxes wholly violating $vs+2mb+2\epsilon>0$ or $(1+m)s\le1$ are skipped, with the first test divided by $v$.

For each remaining box the checker verifies the weight bounds and finds a single rational $\alpha$ satisfying (6) and (7) throughout. In (6) one may increase $T$, and the checker uses the degree-16 Taylor lower bound on $e^{2D}$ to do so. In the code c is allowed to vary independently of $m$ and $s$. The subdivision order and the finite list of candidate values of $\alpha$ are in the script. The two runs terminate after 884 and 52 terminal boxes respectively, counting skipped boxes.

The Gaussian constants and the ZC small-size tests use a finer grid with spacing $10^{-72}$. For nonnegative arguments up to 256, the exponential is computed by dividing the argument by 256, truncating at degree 46 with tail at most $2/47!$, then squaring eight times. All reciprocals use strictly positive lower endpoints.

For clarity, ZC fold the homogeneous layer weights at the middle. Use $X_j=(n-2j)^2$, $D_j=4j(n-j)/(n-1)$, $p_j=\binom nj e^{-D_j}$ with half weight at the midpoint, and $F_*=\sum p_j X_j/\sum p_j$. For $2\le n\le47$ the program verifies $F_*>(n-2)^2$ as in ZC §2. For $48\le n\le110$ set $A_j=p_j(X_j-F_*)$. The program verifies the absence of ties, $K=\max\{j:A_j>0\}\in\{1,2\}$, and, using the subset-coupling coefficients $c_{jl}$ of ZC §2a,
$$
 B_j=-\sum_{l>K} A_l c_{jl}>0\quad(1\le j\le K),\qquad
 \sum_{j=1}^K A_j/B_j<1.
$$
These are precisely their sufficient strict optimality criteria. The new argument concerns the full remaining range $n\ge111$.

OpenAI Codex assisted with the derivation, writing and verification. The computer-assisted part certifies the inequalities in this proof, without any search over networks.
