# Three escape windows in a circular billiard: global optimality by a finite certificate

**Yohtaro Soga** (Independent researcher)

## 1. Answer and reduction

**Yes.** The unrestricted limiting minimum in [PC-91059](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403) is the minimum in the proposed box. This is a computer-assisted proof with integer and rational checks. It works with the collision measure and the order of limits in the question.

The main input is Zhang and Cui [ZC], [proposal #9403](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403) and [its mathematical note](https://github.com/DelicateNorman/three-window-escape/blob/a93a2e64252e4ce3324f5e05d9590cb5e62a6e59/proof.tex). Their §§1–3 and 5–8 reduce the limiting minimum to rational bases with linear drifts. They also give the candidate, the local analysis and the Fourier coefficients. The global exclusion below is the new step. No decimal enclosure of a stationary point is needed. For the background on the fixed-width tail see [Bunimovich and Dettmann](https://arxiv.org/abs/math/0603373).

Write the window width in turns as $\delta$. The representatives are
$x_i=u_i/s+\delta v_i$ modulo one, $i=0,1,2$, where $u_0=v_0=0$ and $\gcd(u_1,u_2,s)=1$. At a repeated base the absolute drift difference must be at least one. By [ZC, (3)] their limit is
$$
 J=3\sum_{j=0}^{s-1}\omega_j\int_0^1 F(t,ju/s+tv)\,dt,\qquad
 F(t,y)=\sum_g(g-t)_+^2 ,
$$
where $g$ runs through the three circular gaps, including zero gaps. The weights sum to one and are proportional to $\prod_{p\mid s}(p-{\bf1}_{p\mid j})$, over primes. Multiplying all residues by a unit permutes the sum. Translating the three bases or the three drifts together, or permuting labels, preserves $J$. Negating all drifts also preserves it by reflecting the circle and replacing $j$ by $-j$. Thus sort and normalize the drifts to $(0,a,a+b)$ with $0\le a\le b$.

The trial $(0,A\delta,1/2+B\delta)$ at
$$
 A=141776957/10^8,\qquad B=110355811/10^8
$$
has cost $J_0<0.26$ by exact integration in §6. We exclude everything outside the prescribed family up to the stated symmetries by showing cost greater than $J_0$.

## 2. A curvature inequality

Along an affine path of positions with velocities $v_i$ and threshold with velocity $d$, the second derivative of $F$ is bounded above in the distributional sense by
$$
 2\left(3d^2+\sum_{i<j}(v_i-v_j)^2\right).
$$
Indeed between collisions the three directed gap velocities sum to zero. Their squares use each unordered pair once. A threshold crossing is continuously differentiable. At a two-point collision the gap opening from zero has zero first-order contribution. Each neighboring gap changes its slope downwards by the relative speed, so its contribution has a nonpositive derivative jump. At a triple collision the only positive gap is one minus the local span, again giving a downward slope jump. These statements concern nonnegative thresholds. Persistent coincidences follow by continuity.

For a univariate second-derivative upper bound $2C$, interpolation from the ends of an interval of length $h$ is a lower bound after subtracting $Ch^2/4$, or $Ch^2/6$ for the average over the interval. This follows by subtracting the quadratic with second derivative $2C$ and using concavity. Consequently:

- The trapezoidal estimate of $J$ with $M$ equal time steps is a lower bound after subtracting
$$
 \frac{3+a^2+b^2+(a+b)^2}{2M^2}.
$$
- On a square of side $h$ in $(a,b)$, $J$ is bounded below by its smallest corner value minus $h^2$. In either coordinate the two varying gaps have speed of magnitude $t$, so $C=3\int_0^1 2t^2dt=2$. Apply interpolation successively.

## 3. Fourier budgets and the axes

Use [ZC, (2), §§5–7]. The constant contribution is $3/10$. A frequency triple summing to zero has multiplier
$$
 \lambda(d)=\mu(d)/\prod_{p\mid d}(p^2-1),
$$
where $\mu$ is the Möbius function and $d$ is the order of the frequency dotted into $u/s$ modulo one. For the $h$-th harmonic the order becomes $d/\gcd(d,h)$. The weighted sums of absolute multipliers over positive $h$, with weights $h^{-2}$ or $h^{-4}$ normalized to sum to one, are respectively
$$
 D(d)=2^{\omega(d)}/d^2,\qquad H(d)=\prod_{p^e\parallel d}(p^2+2)/p^{4e}.
$$
Here $\omega(d)$ counts distinct primes. These follow by summing the valuations at each prime, as in [ZC]. We have $H\le D$ and $H(d)\le 3/d^2$ since $\prod_p(1+2/p^2)\le\zeta(2)^2<3$.

An axis consists of the nonzero frequencies measuring one pair separation. At base order $r$ its absolute contribution is at most $D(r)/5$ by [ZC, §§6–7]. For drift difference $w\ge2$ in absolute value a stronger bound is
$$
 \frac{1}{60w^2(w^2-1)}+\frac{1}{375w(w-1)^2}.
$$
Indeed for harmonic $j>0$, $\Omega=2\pi j$, integrate the axis coefficient
$\int_t^1(1-h)(1-\cos(\Omega h))\,dh/(\pi j)^2$
against $\cos(\Omega wt)$. The result is
$$
 \frac{-1}{4\pi^4j^4 w^2(w^2-1)}
 +\frac{\sin(\Omega w)}{8\pi^5j^5 w}
 \left(\frac1{2(w-1)^2}+\frac1{2(w+1)^2}-\frac1{w^2}\right).
$$
Use both signs, the factor three, and $\zeta(5)\le\zeta(4)$. The bound is below $0.003$ for $w\ge2$ and below $0.0001$ for $w\ge8$.

The maximum possible **loss** from one axis (negative contribution in magnitude) is bounded as follows:
$$
 1000\,L(r)=8,27,15,7,8,4
 \quad\text{for}\quad r=1,2,3,4,5,\ge6
$$
respectively. For $r\ge20$, $D(r)\le(4/\sqrt6)r^{-3/2}<1/50$ by treating primes two and three separately. For $r<20$ the function axis in the checker averages over an independent uniform third point, keeping exactly the constant and this axis. For each pair gap $g$ replace its term in $F$ by
$$
 (1-g)(g-t)_+^2+\tfrac23(g-t)_+^3
$$
as in [ZC, §7]. Sample $w$ from zero through two in steps $1/32$, starting at one for $r=1$. Use $128$ time steps. By §2, keeping the third point fixed before averaging, the corrections are $1/(2\cdot32^2)$ in drift and $11/(2\cdot128^2)$ in time. The test verifies the corrected minimum exceeds $0.3-L(r)$.

### Nonaxis lines

Choose a primitive line by selecting the negative coordinate and putting $(m,n,-l)$ in the corresponding order, with $m,n\ge1$, $l=m+n$, $\gcd(m,n)=1$. Use both signs. The Fourier coefficient is
$$
 f(t)=\frac{c_m/m+c_n/n-c_l/l}{4\pi^4mnl},\qquad c_j=1-\cos(2\pi jt).
$$
Crucially this is nonnegative by the sine addition inequality and weighted Cauchy–Schwarz. Thus integration, summation over harmonics and the factor six bound the line's absolute contribution by $C_{mn}H(d)$, where
$$
 C_{mn}=\frac1{60}\left(\frac1{m^2n^2}-\frac1{mnl^2}\right).
$$
The sum of $C_{mn}$ over all primitive lines is exactly $1/10$. In fact over all positive pairs the first summand without $1/60$ sums to $\zeta(2)^2$ and the subtracted term sums to $\zeta(4)/2$, by summing
$1/(m^2n^2)=(1/m^2+1/n^2+2/(mn))/l^2$.
Divide by $\zeta(4)$ for primitivity and multiply by $3/60$.

## 4. Cutting the common denominator

### Directional estimate

Choose a reference pair of base order $r$, and put $q=s/r$. Its positions can be written as $0,q/s$ by multiplying by a unit (units modulo $s$ map onto units modulo $r$ by the Chinese remainder theorem). Write the third as $z/s$, with $\gcd(z,q)=1$. The other two pair orders are multiples of $q$. For any nonaxis frequency having third index $n>0$, the order is a multiple of $q/\gcd(q,n)$. Absolute multipliers therefore do not exceed $|\lambda(q/\gcd(q,n))|$.

The whole nonaxis contribution is bounded in magnitude by $D(q)/6$. To see this use individual harmonics, writing the frequencies as $(-m-n,m,n)$ with $m\in\mathbb Z\setminus\{0,-n\}$. The integrated weight including both signs and the factor three, before the multiplier, is
$$
 \frac{3}{2\pi^4}\cdot\frac12
 \left(\frac1{m^2n^2}+\frac1{m^2(m+n)^2}+\frac1{n^2(m+n)^2}\right).
$$
This is the same symmetric expression as in §3 before summing harmonics. Summing the half-parenthesis over $m$ gives $4\zeta(2)/n^2-4/n^4$ by partial fractions, using $\sum_m1/(m(m+n))=2/n^2$ with those exclusions. Discard the negative term and sum over $n$.

Thus $q\ge18$ is impossible for a winner. Indeed $D(q)<1/50$ for $q\ge18$ (check 18 and 19 separately), and the total loss is at most
$$
 0.027+(2/5+1/6)D(q)<0.04 .
$$
Here $D$ cannot increase on passing to a multiple.

### Determinant estimate

Suppose $s\ge128$. Every pair then has $r\ge 128/17>5$, so the axes cost at most $0.012$ in loss. For two distinct primitive nonaxis lines of heights $k,j$ (largest absolute indices) the absolute determinant of their last two coordinates is between one and $kj$. The upper bound follows from the hexagon $|x|,|y|,|x+y|\le1$ by checking vertex pairs. If both orders divide $e$, then $s$ divides $e$ times that determinant by the adjugate identity. In particular, for a line of order one at height $k$, a second line at height $j$ has order at least $s/(kj)$.

The following small rational calculation (large_s) bounds the nonaxis loss by $0.027$. Start at the full budget $1/10$ and tighten heights through 50, retaining the rest in full.

- Let $k$ be the first height through 50 with an order-one line. For all other lines at height $j$ cap $H$ by $t_j=\min(1,3(kj/128)^2)$, further capped by $3/8$ for $j<k$ since their orders exceed one. If there is no such $k$, use $k=51$ and $t_j=3/8$ throughout.
- At height $k\le50$ return the allowance $(1-t_k)$ times the largest single $C_{mn}$ at that height for the chosen line.
- For $j<k$ with $2j^2<128$, the order is at least three except for at most one line **over all these heights**, by the determinant test with $e=2$. For order at least three $H\le11/81$ by its product formula. Cap $t_j$ accordingly and return the largest single allowance removed by this last cap.

The resulting bound plus $0.012$ is below $0.04$.

### Remaining discrete screen

For $s<128$ choose a pair of smallest order $r$. In the normalization above, loop over divisors $q\le17$ of $s$ and third residues $z$. Keep only $\gcd(z,q)=1$ and $\gcd(z,s),\gcd(z-q,s)\le q$. Among equivalent $z$ keep a smallest one under multiplication by units fixing $q$ and the swap $z\mapsto q-z$ (translate and reflect). These operations preserve the unrestricted drift search.

The function finite adds the three axis bounds $\min(L(r_i),D(r_i)/5)$ and uses first the directional bound, then the full $1/10$ nonaxis budget reduced by $C_{mn}(1-H(d))$ per line through height 22. Each test rejects if total loss is below $0.04$. Axis bounds round upwards in units $10^{-9}$ and subtractions round downwards. The function oriented now restores every labeling for sorted drifts, normalizing the first base to zero and identifying unit multiples. There are 47 oriented cases, with $s\le14$.

## 5. Cutting the drifts

Suppose $b\ge8$. For a primitive nonaxis line let $w$ be the magnitude of the frequency dotted into the drift vector. In addition to $C_{mn}$ we have the bounds
$$
 \frac1{30mnlw}\quad(w>0),\qquad
 \frac1{375mnlw}\sum_{j=m,n,l}\frac{j}{w^2-j^2}\quad(w>l),
$$
where repeated entries are counted. For the first use $\int|f'|\le1/(\pi^3mnl)$ from [ZC, §6] and integrate against the cosine by parts. For the second integrate each $c_j/j$ against $\cos(2\pi wt)$ directly. The result is $-\sin(2\pi w)j/(2\pi w(w^2-j^2))$. Both bounds sum harmonics using $\zeta(4)$ as an upper bound for any higher exponent.

Partition $a/b$ into ten sectors $[r,R]=[i/10,(i+1)/10]$. Lower bounds on the three possible $w$ for each ordered pair are
$$
 8\max(0,n-mR,mr-n),\quad 8(mr+n(1+r)),\quad 8(m+n(1+r)).
$$
Use the minimum applicable bound at these lower endpoints. The check large_drift subtracts savings through height 45 from $1/10$, rounding each saving down in units $10^{-10}$. In sectors $i<3$ the total nonaxis loss is below $0.009$, to which the axes add at most $0.027+2(0.0001)$. In the other sectors the loss is below $0.02$ and all three axes have drift above two. This proves $b<8$ for any competing design.

## 6. Finite verification

The program check.py is part of the proof. Run it with Python 3 and NumPy 2, with assertions enabled. It uses no floating-point decisions.

The function broad covers $[0,8]^2$ by squares of side $1/D$ starting at $D=2$, doubling through 32. It discards squares strictly violating $a\le b$ or disjointness at equal bases. For each remaining square it uses the corner and time corrections of §2 with $M=10D+1$, taking upper endpoints for the time error. Reject a square if the resulting lower bound exceeds $0.26$. At a corner $(x/D,y/D)$ and time $t=i/M$, positions and threshold are integers in units $1/(MsD)$. Thus the trapezoidal numerator is computed by integer sorting, squaring, weighting and summation. With $H=MsD$, the signed 64-bit sums are guarded by $18H^2 M\sum_j w_j<2^{62}$ for the unnormalized integer weights $w_j$. Unreduced positions are below $18H$. Grid coordinates through 256 fit separately in the base-1000 keys. Final comparisons use Python integers.

Only 41 squares for $s=2$, $(u_1,u_2)=(1,0)$ and ten for $s=3$, $(1,2)$ remain. The function narrow continues bisection using exact corner costs and threshold $J_0$. To evaluate a corner, cost splits time at every pair crossing modulo one. On each interval the midpoint fixes the ordered lifts. For an affine gap excess with nonnegative endpoint values $p,q$ the integral of three times its square over length $h$ is $h(p^2+pq+q^2)$. With only $q$ positive the positive-part integral is $hq^3/(q-p)$, and similarly on reversing endpoints. This implements the integration rule in [ZC, §11].

A square may also be removed in the $s=2$, $(1,0)$ case if its entire image lies in the proposed box after accounting for the orientation. More explicitly, for drifts $(0,a,a+b)$ and bases $(0,1/2,0)$ the direct middle displacement is $a$. Reflecting and translating to start at the other member of the close pair instead gives
$$
 (A,B)=(a+b,b).
$$
This latter map is the one tested throughout, using all endpoint inequalities. The check terminates at depth 17, with 36 squares removed by box inclusion and no other survivors. Therefore every contender is represented in the box. Since the box itself consists of admissible competitors for small widths, the two minima agree.

## Reproducibility and assistance

The accompanying check.py and check-output.txt record the certificate and its output. OpenAI Codex assisted with the analysis, literature search, computation and writing. The proof uses the reduction in [ZC] and does not rely on the numerical precision of their reported minimizer.
