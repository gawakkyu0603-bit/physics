# Independent review of the finite exclusion for a Newton’s cradle

**Verdict.** The argument establishes the stated partial result for [PC-91005, proposal #8994](https://github.com/OpenRSI-Foundation/physics-commons/issues/8994). It excludes perfect transfer in every chain of three through eleven particles with unit endpoints and all interior masses in $[1/3,1)$, for arbitrary positive initial gaps and any finite number of isolated binary elastic impacts. The lower endpoint is included. The conclusion leaves open the existence of a longer chain beating the threshold. This is an AI-assisted mathematical and computational review. It provides no formal proof certificate or editorial decision.

## What the earlier argument supplies

I compared the proposal and solution with Zhang and Cui’s [fixed note](https://github.com/DelicateNorman/perfect-cradle-masses/blob/a7f074d711f97aff2df57ac0637b7430a058ac8f/proof.tex) and [short-chain program](https://github.com/DelicateNorman/perfect-cradle-masses/blob/a7f074d711f97aff2df57ac0637b7430a058ac8f/small.py). Sections 2 and 4 already contain the suffix energy calculation, the order of first and last contacts, the two product bounds, vertex minimization and exclusion through eight particles. Edge $i$ of the solution is edge $i-1$ of the note. The two products on that edge become $p_i$ and $q_{i-1}$ in the solution.

The ordered-pair identity is the earlier energy calculation with its cross term retained. The additional restrictions come from the two overlapping strips of ordered pairs and from the second-input test. These arguments use no two-impact hypothesis from Sections 5–8 of the earlier note. The extension relative to that note concerns nine, ten and eleven particles. This comparison makes no claim of priority across the literature.

## Reversal and contact order

Take a short free flight after the final impact, so all gaps are positive. For a terminal time $T$ after that flight, the transformation
$$
\widetilde x_j(t)=-x_{n-j}(T-t), \qquad
\widetilde v_j(t)=v_{n-j}(T-t)
$$
preserves the launch and terminal conditions with reversed masses. If the original incoming velocities are $u>v$, the reverse incoming velocities are $v',u'$ with $v'-u'=u-v>0$. Thus each reversed event has the same positive impulse and the reverse outgoing velocities are $v,u$. The transformation exchanges $A_i$ and $B_{n-i}$ between the two paths.

First hits occur in increasing edge order because all unreached particles are stationary. Reversing both the time order and edge labels gives increasing order for last hits too. Telescoping the energy increments at inputs gives $m_i=1-2W_i$. Strict positivity of $W_i$ forces an output before a later input. In particular, denoting the event times by $\tau$, one has
$$
\tau(F_i)<\tau(F_{i+1})<\tau(L_i)<\tau(L_{i+1}).
$$
This argument includes the first and last edges, and justifies adding the first and last impulses on every edge without double counting. It also explains why the strict upper bound on mass matters.

## Overlaps and repeated inputs

Set $X=1-A_i$ and $Y=1-B_i$. The first output of size $f=F_{i+1}$ pairs with every input in the remaining amount $X$. The last input of size $\ell=L_i$ pairs with every earlier output in the amount $Y$. The shared term is $f\ell$. On $0\le f\le Y$ and $0\le\ell\le X$, the expression $fX+\ell Y-f\ell$ is nondecreasing in both $f$ and $\ell$. One can therefore first decrease $f,\ell$ to their product lower bounds and then decrease $X,Y$ using caps on $A_i,B_i$. This order of substitutions validates the subtraction in the final test. The upper estimate $W_i\le XY$ counts all possible pairs in that rectangle, including pairs whose chronology might fail.

Before a proposed second input to particle $i$ preceding its first output, put $c=C_i=\alpha A_{i-1}$ and $z=C_{i-1}$. The incoming momenta are $z-c,c$. Substitution in the collision law gives an increment $\alpha z-2c$, hence the strict condition $z>2A_{i-1}$. Equality would give zero closing speed. For $i\ge2$, any nonfinal total on the preceding edge is at most $1-L_{i-1}\le1-q_{i-2}$. Consequently $2p_{i-1}\ge1-q_{i-2}$ forces $z=1$ if that input occurs. The updated cumulative input is then $\alpha(1-A_{i-1})$. All further increments are positive, so this quantity cannot exceed the cap on $A_i$. The first edge is covered directly by $p_0=1$. This reasoning allows extra collisions on other edges during the interval.

## Arithmetic and coverage

In log masses $x,y$, the logarithm of the transfer factor is $\log 2+y-\log(e^x+e^y)$. Its second derivative in direction $(u,v)$ is
$$
-\frac{e^{x+y}(u-v)^2}{(e^x+e^y)^2}\le0.
$$
Each prefix therefore has a vertex minimum even with its last coordinate pinned to an endpoint. Keeping separate minima for the two last endpoints preserves the dependence shared by consecutive factors. A floor at each extension gives a lower bound by induction. Since every factor is at least $1/2$, the scaled prefix through edge $j\le10$ stays at least $S/2^j$ for $S=3\cdot2^{32}$. Thus after the sum test, the denominators $S-q_i$ in the integer code are strictly positive. The first disjunct of the repeat test short-circuits at $i=1$, avoiding a spurious negative index.

For the cap from the area estimate, the largest allowed mass and smallest allowed reverse product minimize the amount subtracted from one. Flooring this amount gives a safe upper bound. An impossibility test for the second input uses the smallest transfer factor. The forward cap uses the largest factor, and the backward pass divides by the smallest. Both caps round upward. The first-strip test minimizes $a(1-a)$ over the enlarged interval at its endpoints and uses the smaller transfer factor. In the lower estimates for $W_i$ the code compares against the largest possible $W_i$, and in the upper estimate it uses the smallest. The factor of two divides the scaled area exactly because $S$ is even.

The closed starting boxes include the face $m_i=1$ for convenience. The tree excludes candidates satisfying the strict interior-mass assumption in each box. Every split preserves its entire parent, including the common face. Both children are examined. Neither the depth guard nor the precision guard can report an unresolved box as a rejection.

## Computational checks and counterexample tests

I ran the supplied program under CPython 3.14.11 and reproduced every row of the recorded output, including the rejection counts by test. For eleven particles those counts were 99,367 by the sum, 1,098 by the intersection, 19,465 by the area, 71,929 by the first strip and 232,731 by the combined strips. No leaf required the range test as its first failing condition.

I separately implemented the inequalities in C++ with GMP rational arithmetic, using exact fractions throughout and choosing the rightmost widest coordinate on ties. For each rejected box with coordinate widths $w_i$, I added its normalized volume $\prod_{i=1}^{n-1}(3w_i/2)$ and checked it equaled $2^{-d}$ at depth $d$. The total was exactly one at each size. The full recursion reproduced all leaf totals and maximum depths, including 424,590 leaves and depth 65 at eleven particles. Some leaves violate several tests. The reflected splitting order and exact arithmetic gave a different breakdown at eleven particles, with 99,367 sum, 1,248 intersection, 19,402 area, 71,842 first-strip and 232,731 combined-strip rejections. No unresolved box remained. This separate implementation checks the calculation while sharing the mathematical inequalities under review.

I also compared the product routine with direct rational evaluation at every vertex of 108 oriented test boxes, six boxes in both directions at each size. Every computed bound was on the safe side. An interval of width $1/S$ enclosing the known three-particle middle mass $\sqrt5-2$ survived. The all-unit three-particle relay fails the sum test despite admitting perfect transfer. This is a useful control on the indispensable hypothesis $m_i<1$.

For the nine-particle example in Section 10 of the earlier note, the old maximum sum is approximately $0.962766$. The first strip at $m_1=0.334$ requires
$$
m_2\le\frac{74296463}{111555500}<0.667.
$$
The proposed $m_2=0.999$ violates this condition. The exact excess of the first-strip lower bound over $W_1$ is $24740222679/593037037000$. This rules out that particular candidate independently of the search. The exclusion of all other mass lists up to eleven particles under the theorem’s hypotheses rests on the complete subdivision.

## Author response

The revised first section explains the free-flight interval before time reversal. The result is limited to at most eleven particles. All local constraints are necessary conditions and the proof imposes no cap on the number of collisions.
