# Five collinear bodies force a reflection in central configurations with two bodies off the line

Yohtaro Soga · Independent researcher

At an occupied line, every on-axis body in a central configuration has the same transverse acceleration. When only two particles lie off that line, this turns an $N$-body equation into a question about the number of equal values of one real function. We prove that five on-axis particles force reflection across the occupied line and equal masses off it. A six-body Newtonian example with four on-axis particles proves that this threshold is sharp for arbitrary positive masses. For the benchmark with eight equal masses, any noncollinear configuration without a reflection axis therefore has at most five bodies on any line.

## Statement

**Theorem 1.** In a collision-free Newtonian central configuration of positive masses in Euclidean space, suppose exactly two particles lie outside a line containing at least five other particles. Then the two external particles have the same mass, their perpendicular projections onto the line coincide, and they are exchanged by reflection across the line in their common plane. In particular any eight-body central configuration with six collinear particles and two external particles is reflection symmetric. No equality of the on-axis masses, equilibrium of the isolated collinear subsystem, or assumption of symmetry is used. The argument in fact works for any attractive pair force proportional to the displacement vector times distance to the power $-2p$, $p>0$.

## The transverse-field lemma

For $p>0$, nonzero real $\alpha,\beta$ and $B,D>0$, every real horizontal level of
$$
 f(x)=\alpha((x-a)^2+B)^{-p}+\beta((x-c)^2+D)^{-p}
$$
has at most four distinct real preimages unless $f$ vanishes identically. The constant case occurs exactly when $a=c,\ B=D,\ \alpha=-\beta$. Four distinct level points can occur already for positive coefficients when $p=3/2$.

When $a=c$, with $y=x-a$, a nonzero critical point must satisfy
$(y^2+D)^{p+1}/(y^2+B)^{p+1}=-\beta/\alpha$. If $B\ne D$ the ratio is strictly monotone in $y^2$, so there are at most two such points in addition to zero. Equal widths give a single kernel or total cancellation. Rolle's theorem now gives the claimed bound.

For distinct centres, translate and rescale to $a=0,c=1$; divide either side of the derivative equation by the nonzero coefficients. Neither 0 nor 1 is a critical point. On writing $t=x/(1-x)$, $k=p+1$, the critical points solve
$$
 t\left(\frac{F(t)}{G(t)}\right)^k=\beta/\alpha,\quad
 F=1+D(1+t)^2,\quad G=t^2+B(1+t)^2 .
$$
Here $x=t/(1+t)$. The missing $t=-1$ is the point at infinity. The positive function $R(t)=|t|(F/G)^k$ extends smoothly and positively across $-1$. For $t\ne0$ the zeros of its logarithmic derivative coincide with those of
$$
 Q=FG+kt(F'G-FG').
$$
For $t>0$, its coefficients in ascending powers are
$$
 B(1+D),\quad 2B(2D-p),\quad 6BD-(2p+1)(1+B+D),\quad
 2D(2B-p),\quad D(1+B).
$$
Only four or two or zero sign changes are possible after removing zeros. Four would require $B,D<p/2$ and a positive middle coefficient. But $BD/(B+D)\le p/4$ in that range, so $6BD<(2p+1)(B+D)$. Descartes' rule then gives at most two positive roots. The equation $R(t)=|\beta/\alpha|$ has at most three positive solutions.

For $t<-1$ set $t=-1-w,\ w>0$. The coefficients of $Q(-1-w)$ are
$$
 -(2p+1),\quad -2(2p+1)+2(p+1)(D-B),\quad
 -(2p+1)(1+B)+(4p+5)D,\quad 2(p+2)D,\quad D(1+B).
$$
If the linear coefficient is positive, then $D>B+(2p+1)/(p+1)>B+1$, forcing the quadratic coefficient positive. Exactly one sign change remains. There is exactly one positive root by continuity and Descartes' rule. The reciprocal identity
$Q_{B,D}(t)=t^4 Q_{D,B}(1/t)$ gives exactly one root in $(-1,0)$. Since $Q(-1)=-(2p+1)\ne0$, $R$ has just two stationary points across the entire negative axis and at most three preimages of a positive value. Removing the artificial point $-1$ cannot increase that number.

The sign of $\beta/\alpha$ selects just one of the two half-axes. Thus $f'$ has at most three distinct real zeros, and any horizontal level of $f$ has at most four distinct real preimages. For sharpness take $a=0,c=1,B=D=1/16,\alpha=\beta=1,p=3/2$. The levels at each center exceed 64; at $x=1/2$ the value is $128/(5\sqrt5)<20$, and the tails tend to zero. The intermediate value theorem places four distinct roots of $f=20$. This checks sharpness of the auxiliary level bound, independent of the horizontal N-body equations.

## Application to central configurations

A central configuration obeys $\sum_{j\ne i}m_j(q_j-q_i)|q_j-q_i|^{-2p}=-\lambda(q_i-c)$ with center of mass $c$. Fix the line as coordinate axis and project these equations perpendicular to it for its on-axis particles. All on-axis sources have zero transverse force; the required transverse acceleration is the same constant $\lambda c_\perp$. Let $u,v$ be the nonzero transverse displacement vectors of the two external particles. If $u,v$ are linearly independent, take a linear functional vanishing on $v$ and nonzero on $u$. The resulting single inverse-power profile can take any given real value at no more than two axial positions. Thus already three distinct axial positions force $u,v$ dependent and all the masses in a common plane.

Use a signed transverse coordinate $b,d\ne0$ in this plane, horizontal coordinates $a,c_0$, and external masses $m_1,m_2$. The scalar transverse field has $B=b^2,D=d^2,\alpha=m_1b,\beta=m_2d$, with centers $a,c_0$. Five axial points on the same level of this field imply its identical cancellation. Hence $a=c_0$, $b^2=d^2$, and $m_1b=-m_2d$. Positivity of the masses forces $d=-b,\ m_1=m_2$. Reflection exchanges these external particles and fixes every axial particle. This proves the theorem.

In eight bodies, a configuration with seven collinear and just one off-line particle is also impossible by the single-profile bound (already three axial positions suffice). Consequently an asymmetric, noncollinear eight-body configuration has at most five points on any line. The count of six-on-a-line classes remains open here.

## Sharpness for Newtonian positive masses

Set $h=7/4$. Place masses $A$ at $(\pm a,0)$, masses $B$ at $(\pm b,0)$, and unit masses at $(\pm1,h)$. The four collinear particles have two external particles on the same side of their line. For $x\in\{a,b\}$ let $u_x=((x-1)^2+h^2)^{-3/2}$, $v_x=((x+1)^2+h^2)^{-3/2}$, $f_x=u_x+v_x$, $T_x=(x-1)u_x+(x+1)v_x$, and $J_x=(1-x)u_x+(1+x)v_x$. Write $\lambda=f_a(1+A+B)$ and $k_\pm=1/(b\pm a)^2$. The full Newton equations reduce by the vertical reflection symmetry to
$$
\begin{aligned}
0&=f_a-f_b,\\
0&=A/(4a^2)+B(k_+-k_-)+T_a-\lambda a,\\
0&=B/(4b^2)+A(k_++k_-)+T_b-\lambda b,\\
0&=1/4+A J_a+B J_b-\lambda.
\end{aligned}
$$
Indeed the centre of mass is $(0,h/(1+A+B))$. The upward acceleration at either bottom pair is $h f_x$ and downward acceleration at an upper particle is $h(A f_a+B f_b)$. The last three rows are precisely the three independent horizontal force equations.

Take a box of radius $10^{-8}$ in each variable $(a,b,A,B)$ about $(0.24926577935125,0.83679122099193,0.03297893086674,0.04096505889467)$. The supplied rational interval checker evaluates interval Jacobians by automatic differentiation and takes outward square roots by integer square root, with mesh $10^{-30}$. Let $R$ be the rational approximate inverse of the point Jacobian, and let $E=I-R F'(X)$. The checker establishes
$$
\max_i\big(|(RF(c))_i|/10^{-8}+\textstyle\sum_j \sup |E_{ij}|\big)<10^{-4}.
$$
It follows that $x\mapsto x-RF(x)$ maps the box to itself and contracts strictly in the sup norm. Also $RJ$ is invertible because $\|I-RJ\|<1$, so $R$ is invertible and the unique fixed point is a true zero of the original four equations. Throughout the box $0<a<b<1$, $h>0$, and $0<A<B<1$. Thus the exact configuration exists; four on the horizontal line do not force reflection across that line. Its vertical symmetry is retained. The implicit-function theorem also gives a local interval of positive solutions as $h$ varies. No equal-mass six- or eight-body counterexample follows. [Rational interval proof](certify_four_collinear.py) · [Verified result](four-collinear-certified.json) · [Independent search script](four_collinear.py)

## Equal-mass eight-body control

Place unit masses at $(\pm x_j,0)$ for $j=1,2,3$ and at $(0,\pm1)$. For an on-axis particle at $x$, the horizontal equation is
$$
 \sum_{y\ne x} (x-y)/|x-y|^3+2x(1+x^2)^{-3/2}=\lambda x,\qquad
 \lambda=\tfrac14+\sum_y(1+y^2)^{-3/2},
$$
where $y$ runs over the six signed axial positions. Scale the configuration by $\lambda^{1/3}$ to set the multiplier to one. Our three-variable Newton solve, started from $0.2,0.8,1.4$, determines the approximate centre of a 15-dimensional box. The unchanged organizer checker proved existence and local uniqueness of one eight-body central configuration in this full-dimensional box. Reflection in the occupied line and exchange of the upper and lower labels preserves the box and the fixed rotation convention, so uniqueness puts the six axial particles exactly on the line. The symmetric boxes also certify the second reflection: after the first symmetry is established, reflecting across the perpendicular line and exchanging the axial partners preserves the fixed first-body gauge and returns the root to the same box. This is a known symmetry type and demonstrates that the occupied-line case occurs for the benchmark masses. [Box generator](make_reference_box.py) · [Official input](submission/ccs.json) · [Local checker result](official-verdict.txt)

The official local result is A/L0, raw score 1.5, one distinct class and no completeness cover. The four-on-axis sharpness example has three mass values and belongs to the general theorem. The number of eight-equal-mass classes and the existence of a twenty-first remain open here. The comparisons for the shape classification, kernel argument and eight-body root count are documented in [Related work](related-work.md).
