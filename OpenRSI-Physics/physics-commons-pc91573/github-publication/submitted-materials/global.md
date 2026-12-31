# Global count for symmetric convex equilateral five-body configurations

This continues *Bifurcation of the regular equilateral five-body configuration* (the companion note). We use its notation and equation (3). In particular the interaction is the vector difference divided by distance to the power $A$, and the masses are positive and allowed to vary. The discussion on [pp. 10–11 of Deng and Hampton](https://arxiv.org/pdf/2112.06755#page=10) gives a numerical prediction for their type A4. The following result proves that prediction, including uniqueness at the transition.

**Theorem (computer-assisted).** For every real $2\le A\le A_c$ there is exactly one type A4 solution, the regular pentagon. For every $A>A_c$ there are exactly three. The two nonregular shapes depend analytically on $A$ in this open range. Their parameters $x$ move strictly monotonically away from $x_*=p/2$ and together cover $(1/2,1)\setminus\{x_*\}$. Each such $x$ occurs at exactly one exponent. Here $p=(1+\sqrt5)/2$ and $A_c/(p^{A_c}-1)=2/\sqrt5$. The theorem counts reflection-symmetric convex pentagons with their unit cycle in boundary order, up to isometry, dihedral relabeling and mass normalization. No global conclusion about asymmetric shapes is used.

## 1. A root test

For clarity, the full strictly convex mirror section is covered. The reflection of a convex pentagon in boundary order fixes one vertex and swaps the endpoints of the opposite edge. Place that edge horizontally as in §2 of the companion note and use the upper half-plane. Strict convexity gives $0<x<1$, $y>0$ and $z>y$. All determinants $D_j$ in the complementary order of (2) have the same nonzero sign. Thus the two-term equations and positive masses force all $\delta_j$ to have the same sign, since the index step is two modulo five. The diagonal $a=\sqrt{1+2x}>1$ makes that sign positive. Therefore $d=2x>1$ as required.

Recall
$$
 y=\sqrt{1-(x-1/2)^2},\quad w=\sqrt{1-x^2},\quad z=y+w,\quad
 a=\sqrt{1+2x},\quad b=\sqrt{1/4+z^2},\quad d=2x,
$$
$$
 \alpha=1-a^{-A},\quad \beta=1-b^{-A},\quad\gamma=1-d^{-A},\quad
 D=2xz/w,\quad C=\frac{(1+D)^2}{2D},\quad
 F=1+D-C\frac{\alpha}{\beta}-2\frac{\gamma}{\alpha}.
$$
On $1/2<x<1$ all zeros are physical by §2 of the companion note. We will prove
$$
 F=0,\qquad x\ne x_* \quad\Longrightarrow\quad F_x<0 .
 \tag{10}
$$
This is a condition at the roots. It suffices for the count. Indeed $F$ has positive sign at $1/2$ and negative sign near $1$. At $x_*$ it crosses downwards for $A<A_c$, crosses downwards with a cubic zero at $A_c$, and crosses upwards for $A>A_c$ by (5)–(6) of the companion note. A second downward crossing on the same side would require an intervening zero that is not a downward crossing. The endpoint signs now give the counts by continuity.

Further, for $\ell>1$ the derivative
$$
 \partial_A\log(1-\ell^{-A})=\frac{\log\ell}{\ell^A-1}
$$
decreases strictly with $\ell$ because $1-e^{-u}<u$ for $u>0$. On the left $d<a<b$ and on the right $b<a<d$. Thus $F_A<0$ on the left and $F_A>0$ on the right. By (10) and the implicit function theorem the roots depend analytically on $A$, with $x'(A)<0$ on the left and $x'(A)>0$ on the right. By §§3 and 5 of the companion note they approach $x_*$ as $A\downarrow A_c$ and the respective endpoints as $A\to\infty$.

## 2. Large exponents

Here $A\ge64$ and primes are $x$-derivatives except where indicated. We use
$$
 A(6/5)^{-A}<0.0006 ,
$$
which follows by direct integer comparison at 64 and monotone decrease thereafter. In particular any distance at least $6/5$ has inverse power below $0.001$. Also $D'>4$ and $D>2$, since $y/w>1$ increases strictly.

**Left part, $1/2<x\le3/5$.** Here $w\ge4/5$, $D\le2.7$, $C<3$ and
$$
 D'\le 2(1+1/w)+2x^2/w^3<6 .
$$
We have $\alpha>0.999$, $\beta'<0$ and $0<\alpha'=Aa^{-A}/a^2<0.001$. At a root,
$$
 \frac{\gamma}{\alpha}=\frac{1+D-C\alpha/\beta}{2}
 \le\frac{D^2-1}{4D}+\frac{C(1-\alpha)}2 <0.6 .
$$
Consequently $\gamma'=A(1-\gamma)/x>2A/3$. Since $C'>0$, we obtain
$$
 F_x\le D'-2\gamma'/\alpha+2\gamma\alpha'/\alpha^2<0 .
$$

**Middle part, $3/5\le x\le19/20$.** All three distances are at least $6/5$ and their absolute logarithmic derivatives are less than 4. For $b$, use $|b'/b|\le |z'|/z$, $w>0.312$, $y>0.866$, $|z'|\le 0.45/y+0.95/w$ and $z=y+w$. For $a,d$ the bounds are immediate. Thus $\alpha,\beta,\gamma>0.999$ and their derivatives have absolute value less than $0.003$. Both ratios $e=\alpha/\beta$ and $r=\gamma/\alpha$ have derivatives bounded in absolute value by $0.007$. Here $D<8$, $C<7$, and
$$
 F_x=D'\left(1-\frac{e}{2}(1-D^{-2})\right)-Ce'-2r'>0 .
$$
The only root in this interval is $x_*$.

**Right part, $19/20\le x<1$.** Use $w$ as independent variable and $v=1/D=w/(2xz)$. Then $D>7$ by $w<0.313$ and $y>0.866$. Also $x_w=-w/x$, $z_w\ge1$ and
$$
 0<v_w\le\frac{1}{2x^3z}<0.7,\qquad
 \frac{b_w}{b}=\frac{zz_w}{z^2+1/4}>0.6 ,
$$
since $0.866<z<1.313$. Here $\alpha>0.999$, $-0.001<\alpha_w<0$, $\gamma_w<0$. At a root,
$$
 \frac\alpha\beta=\frac{2D}{1+D}-\frac{4D}{(1+D)^2}\frac\gamma\alpha
 >\frac{14}{8}-\frac{28}{64\cdot0.999}>1.31 .
$$
It follows that $\beta<0.8$ and $\beta_w=A(1-\beta)b_w/b>0.12 A$. Define
$$
 K=F/C=\frac{2}{1+v}-\frac{\alpha}{\beta}
          -\frac{4v}{(1+v)^2}\frac{\gamma}{\alpha}.
$$
Differentiating and keeping the positive term $\alpha\beta_w/\beta^2$ gives the lower bound
$$
 K_w\ \ge\ 0.999\cdot0.12 A-(2+4/0.999)\,0.7
              -4v\frac{0.001}{0.999^2}>0 .
$$
Since $x_w<0$ and $C>0$, this proves (10) at these roots.

## 3. Finite range and the regular root

For $2\le A\le64$, the accompanying integer verifier establishes the following four statements. All endpoints in the tests are inclusive. Write $S=[49/64,55/64]$.

| Test | Domain | Certified condition |
|---|---|---|
| third | $x\in S,\ A\in[3,7/2]$ | $F_{xxx}<0$ |
| isolated | $x\in S,\ A\in[2,3]\cup[7/2,64]$ | $F_x\ne0$ |
| left | $x\in[1/2,49/64]\cup[55/64,61/64],\ A\in[2,64]$ | $F\ne0$ or $F_x<0$ |
| right | $0\le w\le5/16,\ A\in[2,64]$ | $E\ne0$ or $E_w>0$ |

The last row uses $x=\sqrt{1-w^2}$, $v=w/(2xz)$, $g=(1+v)\alpha$, and
$$
 E=g(2\beta-g)-4v\beta\gamma .
$$
For $w>0$ this equals $2v\alpha\beta F$ with positive multiplier, so $E_w>0$ at a root implies $F_x<0$. At $w=0$ the formula for $E$ remains regular. The charts overlap because $(61/64)^2+(5/16)^2>1$.

The isolated test leaves only the known regular root on $S$ at each of its exponents. For the third test, write $t=x-x_*$, $s=A/(p^A-1)$, $s_*=2/\sqrt5$. From (5) of the companion note,
$$
 f_2=\eta f_1,\qquad
 \eta=4-2\sqrt5/5+\frac{-15+5\sqrt5}{5(1-\sqrt5)}(s-s_*).
$$
Here $|\eta|<4$ since $0<s<1$ in this range, and $|t|<0.06$ on $S$, so $1+\eta t>0$. Taylor's formula for a nonregular root yields
$$
 0=\frac{F(x,A)}t=f_1(1+\eta t)
   +t^2\int_0^1\frac{(1-u)^2}{2}F_{xxx}(x_*+ut,A)\,du.
$$
Eliminating $f_1$ from the Taylor formula for $F_x$ gives
$$
 \frac{F_x(x,A)}{t^2}=
 \int_0^1 (1-u)\left(1-\frac{(1-u)(1+2\eta t)}{2(1+\eta t)}\right)
                   F_{xxx}(x_*+ut,A)\,du <0.
$$
The parenthesis is positive, being affine in $u$ with positive endpoint values. This proves (10) even as a root approaches $x_*$. No separation threshold on that approach is used.

## 4. Reproducibility and enclosure rules

Run `python -I -B global.py` with standard Python. The preceding Taylor identities can be checked separately with `python -I -B check.py`. The verifier covers the four rows of the table by recursive bisection. It processes 5,307, 1,426, 3,556 and 447 boxes respectively, including internal nodes. The respective maximum depths are 12, 18, 22 and 12. Failure to certify by depth 52 raises an exception. The tests depend only on integer operations. Floating point is used solely in the diagnostic representation of an interval.

* Intervals have integer endpoints at scale $B=2^{80}$. Addition and subtraction are exact. Products use the minimum and maximum of the four endpoint products with directed integer division. Positive reciprocals use floor and ceiling division of $B^2$ by the opposite endpoints. Square roots use integer square root, with $\lceil\sqrt n\rceil=\lfloor\sqrt{n-1}\rfloor+1$ for positive integers. A nonpositive lower bound where strict positivity is needed defers the test.
* To enclose $u^{-h}$, the only bases are $a^2,b^2,d$ with true values at least one, so intersecting the base with $[1,\infty)$ is valid. The extreme powers follow by monotonicity in base and exponent. After inversion, a dyadic exponent endpoint $m/2^j$ is handled by $j$ square roots and binary powering to the integer $m$. Every operation is rounded down for the lower bound and up for the upper bound. This proves continuous exponent coverage without transcendental library routines.
* The routine `data` evaluates $F,F_x$ or $E,E_w$ by the product and quotient rules. The factor derivatives are $A(1-\alpha)x'/a^2$, $A(1-\beta)zz'/b^2$, $A(1-\gamma)x'/x$ for the chosen coordinate. A function value test can also use its value at the midpoint of the shape interval plus the whole-box derivative times the displacement interval. The exponent interval is held unchanged, so this encloses every derivative segment at fixed exponent.
* The routine `third` computes $F_{xxx}/6$ by ordinary power series through order three, with interval coefficients centered at every point of the current box. For $Y^\nu$ it uses the recurrence in §3 of the companion note, treating the exponent as constant in the shape variable. All square-root arguments and required denominators are positive on this strip.
* The algorithm bisects the shape interval when its width times 16 exceeds the exponent width and otherwise bisects the exponent interval. Both child intervals include the splitting point. No undecided box is accepted.

This completes the proof for all real $A\ge2$. $\square$
