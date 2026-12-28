# PC-91119 · A uniform estimate from the Fourier Hamiltonian to the gap

Yohtaro Soga · Supplement to [the submitted proof](https://github.com/gawakkyu0603-bit/physics/blob/893bf37d1a0d2d3eaaa6d64ee360d7288db356bc/OpenRSI-Physics/physics-commons-pc91119/solution.md), in response to [the request for verification](https://github.com/OpenRSI-Foundation/physics-commons/issues/10516#issuecomment-8128498473)

**Claim.** In [Zhang and Cui's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874), one admissible, deliberately loose choice is
$$
 \kappa_0=64,\qquad C=10^{75},\qquad
 |\Delta-\Delta_{\rm dip}|\le C(g/\kappa)e^{-6\kappa^2}.
$$
This holds for every even $L\ge12$, $g>0$ and $\kappa\ge\kappa_0$. The purpose of the numbers is to show the order of choices, including at arbitrarily large $L$. No computation of a many-body eigenvalue enters the proof.

The block argument and lift representation come from [Xinglang Zhang and Zhiqing Cui, §§2–8](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md). We derive their required inputs here. We then track the constants through the triangular similarities of the submission. The argument uses neither the companion's finite-size gap estimate nor a bound on the size of the ground energy shift.

## 1. All integer lifts, including the diagonal

Use the $N=L/2$ particle space on the cycle. With $k_{mn}=(\kappa m,2\pi n/(\kappa L))$ and $R_{mn}=\sum_j e^{2\pi i n j/L} c^\dagger_{j+m}c_j$, take
$$
 H=\sum_{(m,n)\ne(0,0)}
 \frac{g e^{-|k_{mn}|^2/2}}{2L|k_{mn}|}
 (R_{mn}^\dagger R_{mn}-NI).
$$
Write $P_0$ for the two alternating words, $P_1$ for all adjacent swaps of either one, $Q=1-P_0-P_1$, also using these symbols for the projections. Let $E_0$ be the alternating diagonal value. In increasing order with multiplicities, $\Delta=\lambda_3(H)-\lambda_1(H)$ and $\Delta_{\rm dip}=\lambda_{\min}(P_1HP_1)-E_0$ on the indicated range. Put
$$
 q=\kappa^2,\qquad w=e^{-2q}/\kappa,\qquad r=e^{-3q}/\kappa,\qquad
 (H-E_0 I)/(g\kappa)=D+T,
$$
where $D$ is the diagonal.

The contraction in $R^\dagger R$ gives $NI$. Interchanging the two remaining annihilators after normal ordering gives the positive coefficient of
$M_{i,m,t}=c_i^\dagger c_{i+m+t}^\dagger c_{i+t}c_{i+m}$ with phase $e^{2\pi i nt/L}$. Here $i$ is cyclic. For $m\ne0$ use
$e^{-x/2}/\sqrt{x}=\pi^{-1/2}\int_{1/2}^\infty e^{-xu}(u-1/2)^{-1/2}\,du$
with $x=|k_{mn}|^2$. The Gaussian sum over $n$ with that phase equals
$$
 \frac{\kappa L}{2\sqrt{\pi u}}\sum_{s\in\mathbb Z}
                  e^{-q(t+sL)^2/(4u)}
$$
by the Fourier coefficients of the periodized Gaussian. The interchange with integration is absolutely convergent for fixed $L,m\ne0$. Thus after unwrapping the lifts $t\in\mathbb Z$ the coefficient in dimensionless units is
$$
 A_m(t)=\frac1{4\pi}\int_{1/2}^\infty
  e^{-q(m^2u+t^2/(4u))}\frac{du}{\sqrt{u(u-1/2)}}.
$$
Repeated creation or annihilation indices give zero. The off-diagonal terms have $m\not\equiv0$ and $t\not\equiv0,\pm m$ mod $L$. Put $a=|m|$, $b=|t|$. Two useful bounds are
$$
 A_m(t)\le \epsilon^{a^2+ab},\quad \epsilon=e^{-q/8},
 \qquad
 A_m(t)\le e^{-qab}/\kappa\quad(a\ne b).
 \tag{1}
$$
Indeed, with $u=1/2+z^2$ the measure becomes $2\,dz/\sqrt u$. Half the exponent bounds the integral by $1$ including its prefactor, by comparison with $2\sqrt2\, e^{-qz^2/2}/(4\pi)$. The two remaining quarters use $a^2u\ge a^2/2$ and $a^2u+b^2/(4u)\ge ab$. For the sharper bound remove $ab$ from the phase, leaving $(au-b/2)^2/u$. For $a>b$, $au-b/2\ge u$ since the indices are integral. For $b>a$ put $z_0^2=(b-a)/(2a)$. Then
$$
 |au-b/2|/\sqrt u=a|z-z_0|(z+z_0)/\sqrt u\ge |z-z_0|,
$$
because $a^2(z+z_0)^2\ge z^2+1/2$. In both cases the full-line Gaussian integral with prefactor $2\sqrt2/(4\pi)$ costs at most $1/\kappa$.

For a nonzero pair separation $j$ the pair potential $W=J+E$ is
$$
 J(y)=\frac1\pi\sum_{n\ge1}
 \frac{e^{-2\pi^2 n^2/(qL^2)}}{n}\cos(2\pi n y/L),\qquad
 E(j)=2\!\!\sum_{\substack{m\in L\mathbb Z\setminus\{0\}\\t\equiv j}}A_m(t)
 -2\!\!\sum_{\substack{m\equiv j\\t\in L\mathbb Z}} A_m(t).
$$
Here $J$ comes from $m=0$, omitting the Fourier origin. The two diagonal cases of $M$ are direct when $m\equiv0$ and exchange when $t\equiv0$. The signs are opposite, both pair orderings contribute, and coincident sites contribute zero. This gives $\sum_{i<j}W(j-i)n_i n_j$ before subtraction of the alternating value. All congruences are modulo $L$. For $s=\rho(0,j)\ge1$ in cyclic distance, the first bound of (1) gives
$$
 |E(j)|\le
 \frac{8\epsilon^{1+s}+4\epsilon^s(1+\epsilon)}{(1-\epsilon)^2}
 \le16\epsilon^s .
$$
Use $a\ge1,b\ge s$ in the first sum and $a\ge s,b\ge0$ in the second, bounding $a^2+ab\ge a+b$ and keeping the zero lift of $t$.

## 2. Discrete curvature and a summable distance moment

Write $\partial f(j)=f(j+1)-f(j)$, $\partial_2 f(j)=f(j+1)+f(j-1)-2f(j)$ and $K=\partial_2 W$, setting $W(0)=W(1)$ only in the full quadratic form, where the self term is constant. For $s=\rho(0,j)\ge2$, put $\ell(y)=-\log(1-y^{-2})$. We prove
$$
 .98\sum_h \ell(j+hL)\le\pi K(j)\le1.02\sum_h\ell(j+hL),
 \qquad
 \|K\|_{\ell^1}+\sum_j(1+s)(|\partial K(j)|+|\partial_2 K(j)|)\le256 .
 \tag{2}
$$
In the second inequality the sum runs over the whole ring with $s=\rho(0,j)$.

In fact $\pi J''$ is the periodization of
$G(y)=-\int_0^\infty t e^{-t^2/(2q)}\cos(yt)\,dt$.
To see this, $G$ is the inverse Fourier transform of $-\pi|\xi|e^{-\xi^2/(2q)}$ in the convention with inverse measure $d\xi/(2\pi)$. It is integrable by the bound below. Its periodization therefore has the Fourier coefficients of $\pi J''$, including zero mean. Four integrations by parts give
$$
 |G(y)-y^{-2}|\le46/(q|y|^4).
$$
Indeed for $f(t)=t e^{-t^2/(2q)}$ one has $f'(0)=1$, $|f'''(0)|=3/q$, and $q\|f^{(4)}\|_{L^1(0,\infty)}\le8+20+15=43$ by integrating $(v^5+10v^3+15v)e^{-v^2/2}$ after scaling $t=\kappa v$.

Integrating $G(x+v)$ against $1-|v|$ on $[-1,1]$ gives the lift of $\pi\partial_2 J$. The main term integrates to $\ell(x)$ and the error is at most both $(46/q)\ell(x)$ and $(46/q)(|x|-1)^{-4}$ for $|x|\ge2$. The remaining $|\partial_2 E(j)|\le64\epsilon^{s-1}$ has $s^2|\partial_2 E(j)|\le256\epsilon$ since $s^2\epsilon^{s-2}\le4$. Now $\ell(s)\ge1/s^2$, and $46/q+256\pi\epsilon<.02$.

For the second estimate of (2), summing the tails $s\ge2$ costs at most $(2.04/\pi)\log2<1$, by telescoping $\prod_{k=2}^m(1-k^{-2})=(m+1)/(2m)$. Reflection gives $W(1)-W(2)=\sum_{j=2}^{N-1}K(j)+K(N)/2$. Thus $K(0)=0$, $|K(\pm1)|\le1$ and $\|K\|_{\ell^1}\le3$. Edges incident to $0,\pm1$ cost at most $4\cdot3\cdot2=24$ in the weighted first difference. On all other edges compare two consecutive lifts with smaller absolute argument $x\ge2$. The main terms differ by at most $3/x^3$ before division by $\pi$, since $|\ell'(x)|=2/(x(x^2-1))$. The two errors together cost at most $(92/q)(x-1)^{-4}\le1/x^3$. The two correction curvatures together cost at most $128\epsilon^{s'-1}\le1/(s')^3$ for the smaller endpoint distance $s'\ge2$, assigned to a closest lift. Consequently $|\partial K|$ is bounded by the sum of $4/x^3$ over the edge lifts. Each $x$ occurs at most twice over the ring, with $1+s\le x+2$. The additional cost is at most $8\sum_{x\ge2}(x+2)/x^3\le16$. The weighted second difference costs at most three times the weighted first difference by shifting one index. This proves (2).

## 3. The full classical band

Define $b_j=K(j)$ for $2\le j<N$ and $b_N=K(N)/2$. Integrating the differences from the antipode gives, for $1\le k<L$,
$$
 W(k)-W(N)=\sum_{j=2}^N b_j\big((j-k)_+ +(j-L+k)_+\big).
$$
The half weight gives the correct first step $W(N-1)-W(N)$. The parentheses count the length-$j$ blocks containing the pair. Write $S_{ij}$ for the number of particles in the $j$ sites starting at $i$. Summing $\binom{S_{ij}}2$ over $i$ and subtracting the alternating value gives
$$
 D=\sum_{j=2}^N b_j F_j,\qquad
 F_j=\frac12\sum_i(S_{ij}-\lfloor j/2\rfloor)(S_{ij}-\lceil j/2\rceil),
$$
because the two quadratics differ by an affine function and $\sum_i S_{ij}=Lj/2$. Each summand is nonnegative. A small correction to the companion's §4 concerns integrality. For even $j$ an individual half-square can be $1/2$. The total $F_j$ is always integral because it is a difference of counts of pairs in blocks. Equivalently the even-length deviations have zero sum, hence their squares sum to an even integer. For $B$ equal-neighbor bonds one has $F_2=B/2$.

A swap changes two block counts at each length. Odd lengths interchange the two minimizing counts, even lengths give deviations $\pm1$. Thus the dipole energy is $d=\sum_{j\ {\rm even}} b_j$. Reflection and half weight count each positive even lift at most once. In particular
$$
 \pi d\le1.02\sum_{k\ge1}\ell(2k)
 \le1.02\big(\log(4/3)+1/6\big),\qquad
 \pi b_2\ge.98\log(4/3),\qquad
 \pi b_4\ge.98/16.
$$
Use $\ell(2k)\le1/(4k^2-1)$ and telescope from $k=2$. Here $4<N$. Even $B\ge4$ costs at least $2b_2>d+.01$. For $B=2$ there is exactly one $00$ and one $11$, since the numbers agree at half filling. No period $0<j<L$ is possible, so the length-$j$ counts cannot be constant. Thus $F_j\ge1$ for even $j$. If the bad bonds are two steps apart, interchanging the two middle sites restores alternation. Otherwise the two disjoint pairs forming a length-four block cannot both be bad. Each bad bond occurs as one such pair in two blocks, so $F_4=2$. This costs at least $d+b_4$. We obtain
$$
 D\ge B/32,\qquad .08<d<.16,\qquad QDQ\ge(d+.01)Q.
 \tag{3}
$$
For example $3<\pi<22/7$ and $.28<\log(4/3)<.29$ suffice.

## 4. Terms and two field identities

The charge $\sum j n_j\bmod L$ is conserved. Translation of ordered Fock words includes $(-1)^{(N-1)n_{L-1}}$, so its conjugation of a fixed displacement has just a constant seam sign. Bit complement preserves the diagonal at half filling by the constant row sum of $W$. It sends $c_j$ to $(-1)^j c_j^\dagger$ by occupied-prefix parity. For four distinct sites the sum of the indices is even and reversing the four factors has positive sign. Thus $M_{i,m,t}$ goes to its adjoint $M_{i+m,-m,t}$ with equal coefficient. Translation and complement commute up to a constant sign on this sector. We keep invariance under both conjugations as well as charge conservation throughout.

A term acts by $|n\rangle\mapsto f(n_A)|n+\xi\rangle$, zero unless legal, with an optional single field factor specified below. Keep a nonempty site set $A$, a positive integer size $u$ and an expansion
$$
 \xi=\sum_j d_j e_j,\qquad e_j=\delta_{j-1}-2\delta_j+\delta_{j+1},
 \qquad u\ge\max(|A|,\sum_j|d_j|).
$$
Here $\delta_j$ denotes a unit mass. Include in $A$ every stencil center, changed site and its neighbors. Products keep unions and add sizes and displacements. Impossible products are dropped. The four-site change is the product of two first differences of lengths $m,t$ applied to $\delta_i$, hence a sum of $p=|mt|$ signed translates of $e_0$ by telescoping, including for negative lifts. Take its interval with one extra site at each end, or the ring when covered. Its size is at most $|m|+|t|+3\le3p$ since $p\ge2$. Ordered fermion signs are local there by rotating the interval off the seam using the constant sign above.

Let $\Omega_a(n)$ be the alternating word agreeing at $a$. The optional factor is
$$
 P_{i,a}(n)=\Pi_i(n-\Omega_a(n)),\qquad
 \Pi_i(y)=\sum_j K(j-i)y_j,\qquad i,a\in A .
$$
It is bounded by $256$ and changes sign under complement. We will use
$$
 \sum_h |P_{i+h,a+h}(n)|\le256(1+\rho(i,a))B(n),\qquad
 \Pi_i(\xi)=\sum_j d_j\partial_2 K(j-i).
 \tag{4}
$$
Indeed $y=n-\Omega_a(n)$ satisfies $y_j+y_{j+1}=n_j+n_{j+1}-1$. Write $2y_j$ as this sum plus $y_j-y_{j+1}$ and move the latter difference to $K$. Under simultaneous translation the first sum costs $\|K\|_{\ell^1}B$. At most $\rho(j,a)B$ translates have disagreement at $j$ by following an arc from $a$. Since $\rho(j,a)\le\rho(i,a)+\rho(i,j)$, the backward difference costs at most twice the weighted forward bound times $(1+\rho(i,a))B$. Divide by two and use (2). The second identity follows by moving the stencil. No absolute first moment of $K$ is used.

Put $F_A=u+\operatorname{diam} A$ in cyclic distance, distinct from the block costs $F_j$. For represented sums define
$$
 |X|_{\alpha,l}=\frac1L\sum_{\rm terms}
       u^l e^{\alpha u}F_A\|f\|_\infty,\qquad
 |X|_\alpha=|X|_{\alpha,0},\quad 1\le\alpha\le2,\quad l=0,1 .
$$
These bound the chosen expansions. We average symmetric sums over the two conjugations and all translations, keeping the averaging coefficients in the expansion. There is no increase in either norm. For fixed $L$, $\|X\|_{\rm col}\le256L |X|_\alpha$, where $\|\cdot\|_{\rm col}$ is the induced absolute column norm. Absolute sums thus define matrices.

Call fields and ordinary terms vanishing on both alternating restrictions *marked*. A marked sum $R$ satisfies
$$
 \|R|n\rangle\|_1\le 1024 |R|_\alpha B(n).
 \tag{5}
$$
Indeed a containing arc of length at most $2\operatorname{diam} A$ is obtained by extending that diameter each way from one site. At most $2\operatorname{diam} A\, B$ translates can fail to alternate there. For fields use (4), and in either case the translation average gives $1/L$. The estimate holds for absolute contributions separately.

For a nonzero displacement legal on an alternating word, that word is fixed by any changed site. Let $C_\xi$ apply the displacement with coefficient one when the changed sites and all their neighbors match that word, and zero otherwise. It strictly raises $B$ because every boundary bond of the changed set becomes bad and all others retain their status. There is a boundary since the two alternating words have charges differing by $N$. We call sums of these operators *creations*, always retaining the old sets and sizes.

Split a symmetric sum $X$ into scalar, marked and creation parts. For a nonzero displacement subtract its vacuum amplitude times $C_\xi$ whenever available. For zero displacement first pair with the complement so that the two alternating values agree and subtract that scalar. Fields already vanish on both. The respective bounds are $L|X|_\alpha$ for the absolute scalar, $2|X|_{\alpha,l}$ for the marked part and $|X|_{\alpha,l}$ for creations. If the vacuum columns are scalar the creation sum cancels exactly, as each $\xi$ has just one starting orientation and all labels use the same $C_\xi$. Also
$$
 \mathcal B(X)=P_1XP_1-\langle\Omega|X|\Omega\rangle P_1,\qquad
 \|\mathcal B(X)\|_{\rm col}\le10^6 |X|_\alpha .
 \tag{6}
$$
Only the marked part survives, with $B=2$. Here $\Omega$ is either alternating word.

For $U=T_{p=2}$ the flip $0110\leftrightarrow1001$ kills the alternating words and preserves $P_1$. Its middle bond must be one of the two defects, and the other defect lies two bonds away. The flip toggles the two outer boundary bonds and keeps the middle defect, shifting the pair by two. $U$ is Hermitian. For each $p$ there are at most $4p$ signed shapes per anchor. Using $u=3p$, $F_A\le6p$ and (1),
$$
 |T_{p}|_{2,1}\le72p^3 e^{6p} e^{-pq}/\kappa.
$$
The ratio of successive bounds is below $1/2$. Splitting $T-U$ as above gives $T=R_0+V_0$ with $R_0$ marked and $V_0$ a creation sum. There is no scalar initially. In particular
$$
 |U|_{2,1}\le10^{15}w,\qquad
 |R_0-U|_{2,1},\ |V_0|_{2,1}\le10^{15}r .
 \tag{7}
$$

## 5. Two estimates without hidden volume factors

Use $M=10^6$. For a creation sum $A_0$ and any represented symmetric sum $X$,
$$
 |[X,A_0]|_\alpha\le M |X|_{\alpha,1}|A_0|_{\alpha,1},\qquad
 |[D,A_0]|_\alpha\le M |A_0|_{\alpha,1}.
 \tag{8}
$$
For the first bound use sets $A,S$ of sizes labeled $u,v$. The two translation averages and the norm give $L^{-3}$ before summing the shifts. The common shift gives $L$, leaving $L^{-2}$ for the sum over relative shifts, precisely the normalization on the right.

To check this last sum, omit the two coefficient suprema and the common exponential. There are at most $uv$ overlapping shifts, with $F_{A\cup S}\le F_A+F_S\le2F_AF_S$ there. In the product applying the creation first, evaluate the old field on the input plus its change. The commutator with the old field held fixed vanishes for disjoint sets, and the change of reference requires overlap. The two products and reference change together cost at most $3\cdot256$ per overlap before the union weight, since the reference difference has entries bounded by one. The remaining field change for a shifted creation is the ordinary scalar $\Pi_i(\xi')$ for its displacement $\xi'$. For each unshifted stencil center $j\in S$ and shift $h$,
$$
 F_{A\cup(S+h)}\le F_A+F_S+\rho(i,j+h).
$$
By (2) and (4) the relative shifts here cost at most $256v(F_A+F_S)$ in total. This proves (8) for $X$. Local product coefficients depend only on the union, since all intermediate bits there are determined by the input and fixed moves. At most one field remains.

On a legal guarded input for $C_\xi$, take $a$ a changed site and $\Omega=\Omega_a(n)$. The quadratic energy gives
$$
 D(n+\xi)-D(n)=D(\Omega+\xi)+\sum_j d_j P_{j,a}(n).
$$
Indeed $\xi^t W(n+\xi/2)$ is the energy difference, with $W$ viewed as a circulant matrix. The first term has modulus at most $256u$ by moving the stencils onto $W$ and using $0\le\Omega+\xi/2\le1$. The field coefficients have sum at most $u$. This gives the second bound of (8).

**Inverse at the same radius.** Write $P'=1-P_0$, including the dipoles. For marked $R$, creation $V$ and $|R|_{\alpha,1}\le10^{-9}$, there is a symmetric creation $A_0$ satisfying
$$
 P'\big(V+[D+R,A_0]\big)P_0=0,\qquad
 |A_0|_\alpha\le128 |V|_\alpha .
 \tag{9}
$$
On the two vacuum columns use the negative of
$$
 D^{-1}\sum_{k\ge0}(-P' R P'D^{-1})^k VP_0
$$
with inverses restricted to $P'$. The matrix series converges by (3),(5), and $RP_0=0$. The following stronger estimate lets us extend it to a creation with all labels controlled.

A retained path from $\Omega$ has union $S$, total size $v$, and current nonvacuum word $y=\Omega+\xi$. All stencil centers of $\xi$ lie in $S$ with budget at most $v$. For the next term with set $A$, size $u$, let $c_h$ be the absolute coefficient on $y$ at shift $h$, including the field but before translation averaging. Then
$$
 \sum_h F_{S\cup(A+h)} c_h
 \le 4096\,u F_A F_S B(y)\|f\|_\infty .
 \tag{10}
$$
The part carrying $F_S$ costs at most $1024 F_A F_S B(y)$ after factoring out $\|f\|_\infty$, by the single-term counting in (5). The excess on overlaps costs at most $256 F_A uv$. Off overlaps every ordinary marked term vanishes, and the field reference agrees with $\Omega$. The field there equals $\Pi_{i+h}(\xi)$. Its excess weight, estimated separately for each stencil, costs at most
$$
 \sum_{j\in S}|d_j|\sum_h
     (F_A+\rho(i+h,j))|\partial_2 K(j-i-h)|
 \le256 F_A v .
$$
This proves (10) since $F_S\ge v$ and $B(y)\ge1$. In particular a new distant set costs only one power of the distance.

Divide by the **incoming** $D(y)\ge B(y)/32$, multiply by $e^{\alpha u}$ and average in $h$. For the weight $e^{\alpha v}F_S$ the multiplier per step after summing over $R$ is at most $32\cdot4096 |R|_{\alpha,1}<1/2$. Projections discard paths. The starting weight of both columns is at most $2L |V|_\alpha$, the terminal $D^{-1}$ costs at most $32$, and the geometric sum costs at most two. Insert each final amplitude with the required sign times $C_\xi$, retaining the union and summed sizes. Every final changed site and neighbor was included by some step. The nonzero displacement identifies its original vacuum, so this introduces no extra amplitudes on the other column. Dividing by $L$ in the norm now gives (9). Symmetry averaging preserves the equation by equivariance.

## 6. Closing the iteration with fixed numerical bounds

At a step write the dimensionless matrix as $D+cI+R+V$. Put $\delta=|V|_\alpha$, assume $|R|_{\alpha,1}\le10^{-9}$, $0<\sigma\le1$, $\alpha-\sigma\ge1$ and $\delta/\sigma^2\le10^{-20}$. Use (9) and multiply on the left by $e^{-A_0}$ and on the right by $e^{A_0}$. The result is
$$
 D+cI+R+Y+Z,\qquad Y=V+[D+R,A_0].
$$
The vacuum columns of $Y$ are scalar by (9), distinct charges and complement symmetry. Its creation sum therefore cancels as a matrix. Here $Z$ collects all remaining commutators.

For $0<\eta$ the size cost is $|X|_{\beta-\eta,1}\le |X|_\beta/\eta$ by $t e^{-\eta t}\le1/\eta$. At $\alpha-\sigma/4$ we have
$$
 b=|A_0|_{\alpha-\sigma/4,1}\le10^3\delta/\sigma,\qquad
 |[D,A_0]|_{\alpha-\sigma/4}\le M b.
$$
Over the next half interval divide the loss equally among $l$ brackets with $A_0$. By (8) and $l!\ge(l/e)^l$, the $l$-fold bracket divided by $l!$ costs at most $\theta^l$ times the initial norm, where
$\theta=2e M b/\sigma\le10^{10}\delta/\sigma^2\le10^{-10}$.
For $D$ start with its first bracket and bound $1/(l+1)!$ by $1/l!$. Thus at $\alpha-3\sigma/4$
$$
 |Y|\le\delta+2M b\le10^{10}\delta/\sigma^2,\qquad
 |Z|\le2(\delta\theta+\theta^2+M b\theta)
       \le10^{21}\delta^2/\sigma^4 .
 \tag{11}
$$
The terms correspond to one or more brackets on $V$, at least two on $R$ and at least one more on $[D,A_0]$. Splitting $Y,Z$ and using the last quarter for the size factor yields
$$
 \begin{aligned}
 |V_+|_{\alpha-\sigma}&\le10^{21}\delta^2/\sigma^4,\\
 |R_+-R|_{\alpha-\sigma,1}&\le10^{12}\delta/\sigma^3,\\
 |c_+-c|&\le10^{11} L\delta/\sigma^2 .
 \end{aligned}
 \tag{12}
$$
Indeed $|Z|\le10\,\delta/\sigma^2$ under the step hypothesis, and the marked increment costs at most $8(|Y|+|Z|)/\sigma$.

Take $\alpha_j=1+2^{-j}$, $\sigma_j=2^{-j-1}$ and $\delta_j=|V_j|_{\alpha_j}$. Since $q\ge4096$, both $w,r<10^{-100}$. The initial bounds (7) and (12) give simultaneously
$$
 \delta_j\le2^{-6j}\delta_0,\qquad
 |R_j-U|_{\alpha_j,1}\le10^{29}r .
 \tag{13}
$$
In detail, the next creation bound is $16\cdot10^{21}2^{-8j}\delta_0^2\le2^{-6(j+1)}\delta_0$. For the marked increments use $\sum_{i\le j}\sigma_i^{-3}\delta_i\le10\delta_0$. Hence the next marked norm relative to $U$ is bounded by $10^{15}r+10^{13}\delta_0\le10^{29}r$. These inequalities ensure both step hypotheses at the next index. This induction uses no prior convergence assumption.

At each fixed $L$, (12) gives an absolutely convergent scalar series, and $\sum_j\|A_j\|_{\rm col}\le256 L\cdot128\sum_j\delta_j<\infty$ for the successive generators. The products of exponentials and their inverses converge by the exponential majorant for each tail. Thus there is exact similarity to
$$
 D+c_\infty I+R_\infty,\qquad R_\infty P_0=0,\qquad
 |R_\infty-U|_{1,1}\le10^{29}r .
$$
The marked limit uses the absolutely summable increments at radius one. Neither the similarity condition number nor the scalar has been bounded independently of volume.

## 7. Centering and locating the gap

The projections $P_0,P_1$ reduce $D+U$, and both compressions of a creation are zero. Hence $\mathcal B([D+U,A_j])=0$. Also $\mathcal B(V_j)=0$. In the change of the centered dipole block only $[R_j-U,A_j]$ and $Z_j$ remain. By (6), (8), (11) and (13),
$$
 \begin{aligned}
 \|P_1(D+R_\infty)P_1-P_1(D+T)P_1\|_{\rm col}
 &\le\sum_j \left(10^{44}r\,\delta_j/\sigma_j
                   +10^{27}\delta_j^2/\sigma_j^4\right)\\
 &\le10^{60}r^2.
 \end{aligned}
 \tag{14}
$$
Use $\sum_j\delta_j/\sigma_j\le3\delta_0$ and $\sum_j\delta_j^2/\sigma_j^4\le17\delta_0^2$. The original vacuum expectation is zero. The possibly extensive scalar cancels before taking absolute values.

Subtract $c_\infty I$. The two vacuum columns are zero, so the remaining spectrum is that of the quotient on $P'$. By (3), (5), (7) and (13)
$$
 \|P' R_\infty P'D^{-1}\|_{\rm col}
 \le32M(10^{15}w+10^{29}r)<10^{-4}.
$$
On multiplying $R_\infty$ by $t\in[0,1]$, column disks about $D(n)$ with radii $10^{-4}D(n)$ contain the quotient spectrum. The dipole disks lie inside $|z-d|<.004$, the other disks to the right of $d+.004$, and all disks are strictly in the right half-plane. The final spectrum is real by similarity to the Hermitian original. The ground energy therefore has multiplicity two.

Charge and two-site translation commute and the homotopy respects both. The two backgrounds have charges differing by $N$, and each has dipole offsets $\pm1$. These four charges are distinct. For each offset the two-site translation is a single signed cycle of length $N$, with simple spectrum since its characteristic polynomial is $z^N\pm1$. Thus the dipole component of a joint sector has dimension at most one. Along the homotopy the rank of the contour projection around $|z-d|=.004$ in each sector is constant, by continuity and integrality. Each sector with a dipole contributes exactly one eigenvalue inside.

For $|z-d|\le.004$ we have $\|D Q(D-z)^{-1}Q\|_{\rm col}\le30$ with inverse taken on $Q$, using $(d+.01)/.006\le.17/.006$. Factoring $Q(D+R_\infty-z)Q$ on the right by $Q(D-z)Q$, the perturbation in the other factor has norm at most $.003$. Hence
$$
 \|D Q[Q(D+R_\infty-z)Q]^{-1}\|_{\rm col}\le100.
$$
Since $U$ reduces $P_1$, the two couplings satisfy
$$
 \|Q R_\infty P_1\|_{\rm col}\le 2M\,10^{29} r,\qquad
 \|P_1 R_\infty QD^{-1}\|_{\rm col}\le 32M\,10^{29} r .
$$
Thus eliminating $Q$ from the eigenvalue equation costs at most $100\cdot64 M^2 10^{58}r^2$ in column norm. On the one-dimensional dipole component of the sector, the modulus of each scalar action is bounded by its full column norm by testing any nonzero vector in that line. The dipole projection of the quotient eigenvector is nonzero by invertibility on $Q$. With (14) the resulting eigenvalue differs from its sector value in $P_1(D+T)P_1$ by at most $10^{75}r^2$. Taking minima over the same sectors and restoring $g\kappa$ proves the claim, since $g\kappa r^2=(g/\kappa)e^{-6\kappa^2}$.

**Reproduction.** The adjacent [check script](check.py) tests the numerical majorants by rational arithmetic and the cyclic block argument by exhaustive finite enumeration, including the antipode. See [saved output](check-output.txt) and [the work log](log.md). The argument for unbounded $L$ is analytic.
