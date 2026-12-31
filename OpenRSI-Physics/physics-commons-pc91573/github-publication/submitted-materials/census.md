# Counting the shapes without assuming simplicity

**Corollary (computer-assisted).** For every real exponent $2\le k\le61/20$, allowing the positive normalized masses to vary, there are exactly three solutions up to plane isometries and cyclic shifts and reversals of the specified unit cycle. They are the regular pentagon, the regular star, and a single concave solution. The latter depends real analytically on $k$. The count includes self-intersections.

The classification at $k=3$ is already accounted for by the prior work described in the main text. This calculation gives the count throughout the interval without invoking an earlier symmetric classification.

**Reduction.** In the notation of the uniform reflection proof, the reflection interchanges $p_0,p_2$ and $p_3,p_4$, fixing $p_1$. The length $r=|p_1-p_0|=|p_1-p_2|$ is the shortest complementary edge. In the unit-edge order $(p_0,p_2,p_4,p_1,p_3)$ write the positions as
$$
 (-1/2,0),\ (1/2,0),\ (x,y),\ (0,z),\ (-x,y),\qquad
 y=\sqrt{1-(x-1/2)^2},\quad w=\pm\sqrt{1-x^2},\quad z=y+w .
$$
Here a reflection of the entire drawing makes $y\ge0$. We allow $x$ or $z$ negative. The three complementary lengths satisfy
$$
 a^2=1+2x,\qquad b^2=1/4+z^2,\qquad d^2=4x^2,\qquad
 1/2\le b=r\le\min(a,d).
$$
Thus $x$ is in $[-3/8,-1/4]\cup[1/4,1]$ and $y>0$. No complementary length equals 1 by the zero-factor argument. In particular $w=0$ is excluded since it gives $b=1$. Also $z=0$ implies $y^2=w^2$, hence $x=1/4$ and $d=b=1/2$. In this case the difference of the vertical components of $H_0,H_3$ below is $\alpha y\ne0$, impossible for two points at the same height.

Normalize masses temporarily to $(M,M,1,L,1)$. Write
$$
 \alpha=1-a^{-k},\quad\beta=1-b^{-k},\quad\gamma=1-d^{-k},
 \qquad B=2xz,\qquad T=w+B .
$$
Use $H_i=\sum_{j=i\pm2}m_j(1-|q_i-q_j|^{-k})(q_j-q_i)$ in this order. Subtracting the unit interaction shows that $H_i$ must be affine in $q_i$ with a common scalar linear part. This is sufficient too, since the mass-weighted sum vanishes and the original interaction gives a positive central multiplier by pairing opposite forces and taking the inner product with positions. The mirror-section component calculation in the bifurcation proof works with either sign of $x,w,z$. More explicitly, write $H_0=(h,k_0), H_2=(-u,v), H_3=(0,j)$. Then
$$
 2h=2\alpha(x+1/2)+L\beta,\quad k_0=\alpha y+L\beta z,\quad
 u=M\alpha(x+1/2)+2x\gamma,\quad v=-M\alpha y,\quad j=-2M\beta z .
$$
From $k_0-j=2hz$, $k_0-v=2hy$, $u=2xh$ we obtain the equivalent test
$$
 M=\frac{\alpha T}{2z\beta}>0,\qquad L=\frac{\alpha y(2x-M)}{\beta w}>0,\qquad
 G=2BT\alpha\beta-T^2\alpha^2-4Bw\beta\gamma=0.
$$

**Interval test.** Run `python count.py` in the same environment as the uniform reflection certificate. The program uses 92-bit Arb arithmetic. Here $a,b,d$ in the code are squared lengths. The expressions for $J$ are the ordinary product rule for $\partial_xG$ at fixed $k$. The square-root argument $1-x^2$ is intersected with the nonnegative half-line because $x\le1$ and $x\ge-3/8$. All exclusions require strict comparisons. An indeterminate division cannot certify any sign.

Three marked intervals of $x$ are
$$
 [-.315,-.304]\quad(w<0),\qquad
 [.530,.544]\quad(w<0),\qquad
 [.804,.814]\quad(w>0).
$$
Outside them, a box closes if $b>a$ or $b>d$, if $G$ misses zero, or if either mass is negative. Within them the program checks that $J$ never vanishes and both masses are positive. For the middle interval it also checks that $b$ is the shortest length. On each marked interval the denominators are nonzero, by the displayed ranges and signs. The unmarked intervals include their common endpoints with marked intervals. Bisection splits the shape coordinate when its width times 16 exceeds the exponent width and otherwise splits the exponent. Overlapping outward-rounded endpoints ensure coverage. Depth 36 without a decision raises an error.

For fixed $k$, Rolle's theorem now gives at most one root in each marked interval. The first and last contain the equal-mass regular star and regular convex pentagon respectively, with $x=(1\mp\sqrt5)/4$. They solve the equations by symmetry. On the middle interval a separate check of opposite endpoint signs on 1,024 equal exponent subintervals proves existence. Here $0<z<y$, the apex lies inside the trapezoid of the other four points, and the solution is concave. The nonzero derivative gives analytic dependence by the implicit function theorem and uniqueness. The three types are inequivalent, also as physical point sets with masses at fixed scale. The two regular sets have different radii. The successful calculation visits 489,620 boxes, including subdivisions, and completes all 1,024 sign checks.
