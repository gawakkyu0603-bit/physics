# Independent mathematical review of PC-90999

**Assessment.** I found no gap in the two-sided convergence argument in *A convergent two-sided computation of the Plummer escape-flux constant*. It addresses the specified supremum of subsequential limits for continuous, nonnegative equilibria. The smaller example proves the strict lower bound $C_*>1.0030185$. Its peak is a value of a particular limiting trial. The sharp constant itself remains unevaluated numerically.

This is an AI-assisted review of §§1–8 and the accompanying Python checker. It includes separate exact calculations and direct numerical quadrature. It supplies no formal verification, editorial decision or determination of research priority.

## Question and prior work

The supplied problem statement agreed with [proposal #8969](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969) after line-ending and outer-whitespace normalization. The problem explicitly permits convergent upper and lower bounds. The equilibrium must be fixed along the shrinking sequence, and the moments must hold at every positive radius.

I compared the argument with Zhang and Cui's [pinned source, *Escape tails at fixed Plummer moments*](https://github.com/DelicateNorman/plummer-escape-flux/blob/0a7368ffae596f06e152f75aca35b74c3670389a/proof.tex). Sections 1–5 already give the flux normalization, crossing-population inequalities, augmented pressure identities, elementary angular powers and the ordinary-limit benchmark. Sections 6–9 give a particular scale-dependent family and report a lower bound of $1.0015234$. Section 10 identifies the outstanding extension problem. The argument under review retains all accessible orbits in the limiting pressure equations and repairs approximate solutions at physical radii. It does not require the earlier note's numerical certificates.

## Pressure equations and loss of compactness

1. **Normalization.** Integration over the two signs of the radial velocity gives $F\,d^3v=f\,dE\,dh/(12R\sqrt Y)$ after azimuthal integration. The radial and one-component tangential factors are $2Y$ and $h/R$. Thus $p,t$ indeed equal six times the respective pressures. The moving-boundary derivatives of the augmented $p$ have integrable inverse-square-root kernels and continuous integrals by rescaling to a fixed triangle. From $t=\partial_R(Rp)=p$ one gets $\partial_Rp=0$ along the curve. Differentiation there gives $\partial_xp=6x^5$, recovering the required density independently of any differentiability of $f$.

2. **Nearly circular and nearly radial orbits.** With $|dy|=dz/z$ the orbit weights in (5) follow from $Y/x=(U_E-u)/(4zD^2)$. The third root of $z(U_E-u)$ is $-E^2/(ab)$. Put $Q=1+E^2/(abz)$ and use the cosine substitution of §2. The weights against $d\theta$ become

$$
 \frac{z^2(b-a)^2\sin^2\theta\sqrt Q}{4D},
 \qquad \frac{z^2u}{8D\sqrt Q}.
$$

   For $z$ bounded away from zero, $Q,D\to1$ uniformly since $a\ge E$ and $b$ stays bounded below. Coalescence of $a,b$ leaves tangential mass $\pi/32$ at $\tau=\log 2$. Dropping it would invalidate the periodic trial. At the other endpoint the masses on $z\le q$ are at most $2q^{7/2}/7$ and $\pi q^3/2$, using the arcsine integral on $[a,b]$. These estimates remove the cutoff even for sequences approaching $u=0$.

3. **Compactness and crossing.** The first half of the limiting angular interval contributes at least $\pi/64$ in total since $z^2\ge1/4$ there. Sequential convergence gives a uniform lower bound $1/32$ on the physical mass with $z>1/4$ for sufficiently small $E$. Integrating both pressure equations over a strip enlarged by $\log4$ bounds the input mass by $64(1+\log4)<153$. Slightly enlarged open strips therefore suffice to transfer the bound $256$ to the vague limit. The tails at negative log energy are summable against either pressure test because they decay as $e^{-2\tau}$. The closed crossing rectangles give the required **upper** inequality even if extra noncrossing orbits collapse to $u=0$. No assumption on the energy marginal at the selected endpoint is needed. The separate estimate at $x=2\delta$ gives $C_*\le16\sqrt2/A<16$.

## Exact repair at all radii

For $i=0,1$ the two pressure columns are $(1,1)H_0$ and $(1,2)RH_1$. Their sum with $H_i=x^{6+2i}b_i$ equals the missing pair by (6). The coefficient of the composed Abel integrals in (8) is

$$
 \frac{2}{\pi}\mathrm B(i+1,3/2)\mathrm B(1/2,i+5/2)
 =\frac{i!}{(i+2)!}=\frac1{(m_i-1)!}.
$$

This last equality uses $i=0,1$. The missing integration constants vanish since ordinary derivatives of order $j\le m_i$ are $O(x^{6+2i-j})$ under the bounded log-derivative hypothesis. The products bounding the ordinary derivatives are $7\cdot6\cdot5=210$ and $9\cdot8\cdot7\cdot6=3024$. The two powers in (9) follow on integrating once with the square-root kernel.

I checked the potentially singular quotient in (13) in three parts.

* The cutoff isotropic term has $t=p$ exactly. Its normalized radial pressure is a beta average with parameters $9/2,5/2$. The first absolute log moment controls the error from moving the cutoff, also after four log derivatives.
* At fixed $x$ the substitution $u=(1-x^2)v$ gives the Jacobian $1-x^2$. The square-root argument becomes $1-z-v/(4z)$. Compact angular support of the smoothed labels gives the $O(x^2)$ comparison in four derivatives and forces $x\le4e^{-N}/u_{\min}$ for any cutoff contribution. The smoothing is fixed before choosing $N$.
* For the fixed-$h$ term, $z=(1-q)v$ gives the powers $(1-q)^4$ and $q(1-q)^3/2$ in §4. The fifth derivative of the input bounds the shift of its fourth derivative by $O(x)$ at small $x$. For $x>(\sqrt{65}-1)/8$ one has $hx/(1-x^2)>1$ on the support. The entire term vanishes there. On the remaining interval bounded away from zero the substitution in $h$ leaves integrable endpoint powers. Integration of $z^{5/2}$ up to $e^{-N}/x_0$ gives the stated $O_{x_0}(e^{-7N/2})$ decay. This controls the moving turning point without differentiating a singular kernel there.

Consequently the leading errors of the two repair coefficients are bounded by $12.75/n$ and $8.5/n$. The slack to $15/n$ and $10/n$ permits the cutoff errors. The cap in (7) changes no accessible value because $4Eh<1$ there. On the entire domain the absolute correction relative to $f_{\rm iso}$ is at most

$$
 \frac{4\cdot7}{1536n}(210\cdot15+3024\cdot10/4)
 =\frac{12495}{64n}<\frac{512}{n}.
$$

The isotropic addition therefore restores nonnegativity everywhere. Scaling the sum restores the exact pressure normalization. Continuity at $E=0$ follows from the bounded periodic inputs, the powers of $E$ in (12), and the cap. With all choices fixed, $\delta_j=e^{-jT}$ includes the entire fixed-$h$ support for large $j$, excludes the smoothed positive angular labels, and gives normalized contribution $O(\delta_j)$ from the isotropic and signed repair terms. This verifies the required order of quantifiers.

## Finite programs and errors

An independent feasibility check starts from the constant density $384/(7\pi)$ in $(s,u)$. The angular integrals of the two kernel masses are both $7\pi/384$, obtained by integrating $\pi(1-u)(5-u)/128$ and $\pi u(3-u)/64$ on $[0,1]$. This source satisfies both limiting equations and the strip bound.

* The one-sided polynomial integrates to one since $12012(6!)^2=13!$. The derivative estimate uses $12012\cdot64\cdot12^5=191294078976<10^{12}$. The extension has five continuous derivatives.
* Periodization by the triangular weights uses at most $2BT$ mass per half-open period. In (17) the weights at $y$ are inserted **after** differentiation. Each strip uses at most six translated sources, and on the negative strip indexed by $d$ the kernel must have $\tau\ge d$. The resulting multiplier of $BM/T$ is at most $24(1+16/9)=200/3<100$, using $e^{-2}<1/4$.
* Rounding $u$ by at most $m^{-2}$ changes $z$ by at most $1/(2m)$ even at the circular endpoint. The derivative bound $3Mz$ for $z^2\rho_T^{(k)}(a+\log z)$ extends the Lipschitz estimate to zero. Including the log-position shift, the constant for $M/m$ is bounded by $4+\pi(3/8+1/4)<6$. Thus $10$ suffices. Including coefficient errors gives at most $(1+0.10+0.25)/n<2/n$ in the forward construction. In the reverse direction the grid interpolation error is at most $4MH/m=0.04/n$. This gives $(2+0.25+0.04)/n<4/n$.
* The coefficient integrals admit the stated midpoint bounds. The angular integrand on the unit interval has Lipschitz constant at most $\pi^2(1/4+3/8)M<100M$, and the objective uses $(1+\alpha)M<5M$. The periodic piece boundaries are harmless through order four. Rational enclosure to the specified tolerance and finite vertex enumeration suffice for computability.
* The loss from the central triangular weight is at most $B/[AT(1-e^{-\alpha})^2]<2B/T$. The downward grid projection and left-sided smoothing retain any mass at $s=0$ and cost a factor at most $7/n$ in relative weight. The exact objective is nonnegative on all other contributions. Rounding errors of either sign are bounded by $1/(4n)$.

Substituting $R_n\le16(1+512/n)+1/n$ into the difference before clipping gives $n$ times the width at most $132896/9+512<20000$. The procedure is impractical even at $n=16$, where it has approximately $5.79\times10^{174}$ variables. I did not solve an instance.

## Independent check of the three-label example

The supplied checker reproduced the saved output line for line. I checked the factor for $|p_0(10)|^2$ using [DLMF 5.4.3–4](https://dlmf.nist.gov/5.4#E3) and [5.5.1](https://dlmf.nist.gov/5.5#E1). The coefficient ratio in the supplied degree-31 expansion is at most $1/7$ once $6k\ge103$. The code correctly encloses the omitted tail.

For a second exact calculation I used $v=\sin^2(\theta/2)$ and $z=(4/7)(1-v/4)$. Under $d\theta/\pi$ the moments satisfy $\mu_0=1$ and $\mu_{k+1}=(2k+1)\mu_k/(2k+2)$. Suppress the common unit phase. For the radial amplitude, multiply the coefficients of $(1-v/4)^{2+10i}$ by $\mu_{k+1}-\mu_{k+2}$ and sum with prefactor $\pi d^2(4/7)^2$. For the tangential amplitude use $\mu_k$ and $\pi u(4/7)^2/8$. I kept terms through degree 63 and bounded each unscaled remainder by $4/3$ times the sum of the absolute real and imaginary parts of coefficient 64. The subsequent ratio is bounded by $1/4$. The constant terms use exponent two.

I bounded $\pi$ by adjacent alternating sums of 60 and 61 terms for $4(\arctan(1/2)+\arctan(1/3))$, used $1-2(3/8)^{60}<\tanh(10\pi)<1$, and bisected square roots 130 times with rational endpoints. The following integers $L$ give outward intervals $[L,L+1]\,10^{-20}$.

| Quantity | $L$ |
|---|---:|
| Radial positivity load | 6185052535715107869 |
| Circular positivity load | 99332650062503340031 |
| Peak $J$ of the limiting trial | 100301855429090393251 |

Direct floating-point integration of the angular kernels and of one phase-aligned period gave $J\approx1.003018554290904$, consistent with the enclosures. The exact result suffices for a single physical model. Taking $n=10^{10}$ in the lifting lemma gives

$$
 \frac{1.0030185542}{1+512/10^{10}}-1.0030185
 =\frac{222301}{78125004000000}>0.
$$

This last use of the lifting lemma requires no grid optimization. The periodic source, the regularized physical equilibrium and the supremum over equilibria play distinct roles in the conclusion.

## Author response

The general rational programs certify computability. The small explicit trial and the associated rational arithmetic are separately reproducible. No large program is reported as executed.
