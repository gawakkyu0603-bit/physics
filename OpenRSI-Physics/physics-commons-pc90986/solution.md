# Finite stopping for a string with finitely many changes of the direction of a one-sided derivative bound

**Yohtaro Soga** (Independent researcher)

Research note for [PC-090986, issue 8862](https://github.com/OpenRSI-Foundation/physics-commons/issues/8862). This is a partial result. The case of arbitrary bounded initial slope and velocity remains open in this note.

## Statement

Use the assumptions and normalization of PC-090986, the bounded-data question of [Alain Haraux](https://arxiv.org/abs/2612.22629). On $0<x<L$, let $u$ be the fixed-end energy solution of $u_{tt}-u_{xx}=-f$ with $f\in\mathrm{Sgn}(u_t)$, where $\mathrm{Sgn}(0)=[-1,1]$. The data satisfy $u_0\in H^1_0(0,L)$, $u'_0,u_1\in L^\infty(0,L)$. Extend the displacement and velocity oddly with period $P=2L$, and set $w=u'_0+u_1$ on the resulting circle. Suppose $w$ has bounded variation. Choose a finite partition of this circle into arcs, each with a sign $\sigma\in\{+1,-1\}$. For some finite $K\ge0$, assume
$$
                  \sigma Dw\ \ge -K\,ds
                   \quad\text{on each open arc}.                 \tag{1}
$$
At each cut with a nonzero jump, its sign must be the sign of at least one of the adjacent arcs.

**Theorem.** There exists a finite $T_{\rm stop}$ such that $u_t(t,\cdot)=0$ in $L^2(0,L)$ for every $t\ge T_{\rm stop}$.

In particular, one arc may carry infinitely many upward jumps and positive singular continuous variation, another infinitely many downward jumps and negative singular continuous variation. Opposite signs can accumulate at the very same cut. No positive spacing of the singularities within an arc is required. The condition at cuts matters in the argument. A lone upward jump between two arcs which allow only downward singularities need not satisfy it.

The proof builds on the proposal's supporting note by **Xinglang Zhang and Zhiqing Cui**, *Can a string with bounded data keep moving forever?* (26 December 2026), in [issue 8862](https://github.com/OpenRSI-Foundation/physics-commons/issues/8862), especially §§4–9 and 11–13. The first ingredient below is their characteristic estimate. The additional step uses a short interval witnessing the failure of a one-sided bound on a late slice. A whole interval of earlier comparison signs is then forced at one of its endpoints. A uniform strip width follows from the initial variation measure, even when no open neighborhood is Lipschitz.

## Characteristic facts used

Write $v=u_t$, $s=t+x$, $p=t-x$ and $A(s,p)=2(u_x+v)(t,x)$. The energy identity gives
$$
 \int_0^\infty\!\int_0^L |v|\,dx\,dt\le E_0,\qquad
 E_0=\tfrac12\int_0^L(|u'_0|^2+|u_1|^2)\,dx .
$$
The odd extension gives $A(p,s)=2(u_x-v)(t,x)$ and
$$
 A(s+P,p-P)=A(s,p),\qquad A_p(s,p)\in-\mathrm{Sgn}(A(s,p)-A(p,s)).
$$
Indeed the equation extends by testing with the odd part of a periodic test function, and the transport equation for $u_x+v$ integrates on almost all rays starting from $A(s,-s)=2w(s)$. As in §§4–5 of the supporting note, use a full-measure periodic set of good first labels, with 1-Lipschitz representatives in the second variable. Choose only continuity points of the BV representative of $w$, with periodicity on the rays ensured by intersecting countably many full-measure sets. For good $r<z$, the quantity
$$
 \big(\pm[A(z,p)-A(r,p)]-(z-r)\big)_+
                                                        \tag{2}
$$
is nonincreasing in $p>-r$. Indeed, $A(p,z)-A(p,r)$ has modulus at most $z-r$ for almost every $p$, so the sign graph gives the required derivative wherever the positive part is positive. Comparing at $p=-r$ gives the measure bound
$$
              |D_s A(\cdot,p)|\le ds+2|Dw|.                  \tag{3}
$$
Indeed the two-point bound is $z-r+2|w(z)-w(r)|$, so one-sided traces exist on every interior slice and agree at every good first label. We give a short proof of the density estimate (10) of §8 of the supporting note. If $Dw=g\,ds+\nu$ is the Lebesgue decomposition and $m$ is a nonnegative integer, then for every fixed $p$ on $s+p>2mL$,
$$
        \pm (D_s A)_{\rm ac}\le [1+2(\pm g-m)_+]\,ds .        \tag{4}
$$
Here and below measures are lifted periodically where appropriate. Fix the final level $p$ and a point $s_*$ at which the BV profiles $A(\cdot,p)$ and $w$ are differentiable. Such points have full measure, with derivatives the respective densities. Suppose the derivative of $A(\cdot,p)$ there is $\lambda>1$. Take good endpoints $r<s_*<z$ tending to this point and write $h=z-r$. For any fixed $0<\delta<1/2$, and all good $y\in(r+\delta h,z-\delta h)$, we have
$$
       A(y,p)-A(r,p)>y-r,\qquad A(z,p)-A(y,p)>z-y
$$
for small enough $h$, by the uniform $o(h)$ error in the linear approximation on this interval. Both strict inequalities persist at every earlier common second coordinate by (2).

There are at least $m$ integers $k$ with $-s_*<s_*+kP<p$. Choose $m$ of them. At $q=y+kP$ we have $A(y,q)=A(q,y)$ by periodicity. For small $h$, these crossing intervals are disjoint and contained in $(-r,p)$. By 1-Lipschitz continuity of $A(q,\cdot)$, the two strict inequalities at $q$ give
$$
                  A(z,q)>A(q,z),\qquad A(r,q)<A(q,r).
$$
Thus the derivative of $A(z,q)-A(r,q)$ in $q$ equals $-2$ almost everywhere on each of the central crossing intervals of length $(1-2\delta)h$. This difference is nonincreasing throughout by (2). Its initial value at $-r$ is at most $h+2(w(z)-w(r))$. Dividing by $h$, taking limits and then sending $\delta$ to zero gives $\lambda\le1+2g(s_*)-2m$. Negating the solution proves the other sign, establishing (4).

Formula (2) also gives the signed version of (3), $\pm D_s A\le ds+2(Dw)^\pm$. Thus for $t>t_0=L\lceil K\rceil$, (1) and (4) give
$$
          \sigma D_s A(\cdot,p)\ge -ds
                         \quad\text{inside each arc}.        \tag{5}
$$
These facts include control of traces and singular parts. No estimate on the separation of jumps from the supporting note is used.

Let $J_s(p)=A(s,p)-A(p,s)$. In an open arc $(a,b)$ with $a>t_0$, for good $s,p$ in the arc,
$$
           \sigma J_s(p)\ge0\quad(p<s),\qquad
           \sigma J_s(p)\le0\quad(p>s).                     \tag{6}
$$
For the second inequality, $q\mapsto \sigma A(s,q)$ pursues $q\mapsto \sigma A(q,s)$ starting at equality at $q=s$. Their difference cannot become positive. On its positive set its absolutely continuous derivative is at most zero by (5), and its singular derivative is nonpositive. Equivalently, the positive part has nonpositive distributional derivative by the scalar BV chain rule. Interchange the labels for the first inequality. This is the local version of the pursuit argument in §9.

## One block of time

Subdivide arcs, keeping their signs, so each length is at most $L$, and write $d>0$ for the shortest length. New cuts satisfy the jump condition by (1). Choose a lift $c$ of a cut with $T=c-L>t_0$. Use the representatives in $[c,c+P)$, including the cut at $c$. Consider the slice $p_*=T+4L$. Every arc adjacent to a representative lies in $[T,T+4L]$.

Suppose the measure $\sigma D_s A(\cdot,p_*)-ds$ has a nonzero positive part in this half-open interval for one choice of $\sigma$. We first obtain a ray with prescribed slope. There are two cases.

* If the failure occurs inside an arc, (5) forces that arc to have sign $\sigma$. There are good labels $r<z$ in it with $z-r<d/32$ and
  $$
          \sigma[A(z,p_*)-A(r,p_*)]>z-r .                   \tag{7}
  $$
  Otherwise the signed profile minus the identity would be locally nonincreasing on a full-measure set and its derivative would be nonpositive throughout the arc.
* If a cut is responsible, its jump in $A$ has sign $\sigma$, so the signed version of (3) and the assumption at cuts give an adjacent arc of this sign. Choose good $r,z$ on opposite sides, arbitrarily close to the cut, satisfying (7). If the matching arc is on the left use $r$ in that arc. If it is on the right use $z$ in that arc.

By (2), (7) holds for all earlier second coordinates used below. Hence
$$
             \sigma J_z(p)>\sigma J_r(p)                    \tag{8}
$$
for all good $p$ there, by the second-variable Lipschitz bound. In the interior case either $r-a\ge d/3$ or $b-z\ge d/3$. In the cut case the matching side has the corresponding room as well.

If $r-a\ge d/3$ in the matching arc, (6) and (8) force $\sigma J_z(p)>0$ for almost every $a<p<r$. Thus $A_p(z,p)=-\sigma$ there. In the other case $\sigma J_r(p)<0$ on $z<p<b$, so $A_p(r,p)=\sigma$ there. Put
$$
       \ell=d/16,\qquad I=[\ell,2\ell].
$$
In either case, for a good ray $s_0$ equal to $z$ or $r$, respectively, and $\epsilon=1$ or $-1$, respectively, we have
$$
     \tfrac12 A(s_0,s_0-2\epsilon x)=C+\sigma x
                                  \qquad(x\in I).           \tag{9}
$$
Indeed $2x$ ranges from $d/8$ to $d/4$, greater than $z-r$ and within the available room. The sign of the slope in physical $x>0$ is the same for either choice of side. The cut case uses a reference ray just across the jump from the matching arc, which is allowed in (8).

## From one ray to a strip

Put $\mu=|Dw|$. Choose a finite set $F$ of atoms including all those of mass at least $\ell/128$. There is an $\eta>0$, depending only on this measure, the partition and $L$, such that $\eta<\ell/128$, any interval of length $2\eta$ contains at most one point of $F$, and the restriction of $\mu$ off $F$ assigns every such interval mass less than $\ell/64$. To see the last assertion, any countersequence of shrinking intervals would have a subsequence tending to a point carrying mass at least $\ell/64$ for the restricted measure, by compactness and continuity from above. Good labels may be taken outside the atoms.

Choose a one-sided interval $B$ of length $\eta$ from $s_0$ avoiding $F$. For almost all $s\in B,\ x\in I$, (3), (9), and the second-variable Lipschitz bound imply
$$
 \left|(u_x+\epsilon v)(s-\epsilon x,x)-(C+\sigma x)\right|
       \le |s-s_0|+\mu([\min(s,s_0),\max(s,s_0)])
       \le\ell/32.                                          \tag{10}
$$
For $\epsilon=-1$ we used odd reflection. All these strips lie within the stated block since $s_0$ is within $d/32$ of $[c,c+P]$ and this interval has margins $L$ at both ends of the block. The choice of $B$ need not respect any arc boundaries.

## Two signs force a uniform energy loss

Suppose both choices of $\sigma$ give failures on the slice. Let $\phi$ consist of a negative triangular tent on the first half of $I$ and a positive one on the second half, each of unit absolute height and vanishing at the ends of its half. Then
$$
 \int_I\phi=0,\quad \int_I|\phi|=\ell/2,\quad
 \int_I x\phi=\ell^2/8,\quad \|\phi'\|_\infty=4/\ell .
$$
For each sign average the left-hand field of (10) against $\phi(x)\,dx\,ds/\eta$ on its own strip. The two averages differ by at least
$$
                2\ell^2/8-2(\ell/32)(\ell/2)>\ell^2/8 .
$$
But $u_x+\epsilon v=\frac{d}{dx}u(s-\epsilon x,x)+2\epsilon v$ on almost every such line. The representation and (3) give bounded first derivatives on compact time intervals, so these integrations are valid by the Lipschitz representative and Fubini. Integrating by parts, the difference of the displacement terms costs at most $4D_T/\ell$, where
$$
                  D_T=\int_T^{T+4L}\!\int_0^L |v|\,dx\,dt .
$$
Indeed, at each good $x$ the difference of the two strip averages of the displacement is bounded by its full time variation there. The velocity terms cost at most $4D_T/\eta$, allowing overlap. Consequently
$$
                 D_T\ge c_*=\frac{\ell^2/8}{4/\ell+4/\eta}>0 .
                                                               \tag{11}
$$

## Stopping

Repeat the construction in consecutive blocks $T_j=T+4Lj$, shifting $c$ accordingly by two periods each time. By the energy identity one of the first $\lfloor E_0/c_*\rfloor+1$ blocks lacks a failure for at least one sign. On that slice, denoting the endpoint by $Q=T_j+4L$, we have $\sigma D_s A(\cdot,Q)\le ds$ on the representative interval $[T_j+L,T_j+3L)$, including the initial cut atom. This bound propagates to every later second coordinate on that interval by (2), using one-sided limits for the cut atom.

For any later slice restricted to $s+p>2Q$, lift $s$ back to its representative $s'$ and $p$ to $p'=s+p-s'$. Then $p'>Q$, so the same measure bound holds everywhere in this region by periodicity, also at the seams. Indeed, for fixed $p$ each translation interval uses a constant $p'=p+kP$. At a seam use the representative at the initial cut and take the two traces there with the same $p'$, so the propagated atom bound applies. For $s+p>2(Q+L)$, the last reflection $q=s+kP\le p$ lies less than $P$ behind $p$, and $A(s,q)=A(q,s)$. Pursuit on $[q,p]$ using the propagated bound gives $\sigma J_s(p)\ge0$. Interchanging the two labels gives the reverse inequality. Hence $v=0$ almost everywhere after $Q+L$, and continuity into $L^2$ gives the claim for every such time, including equality. $\square$

## Scope and example

On a period of length two take a Cantor staircase $H$ on $[0,1]$, and put $w(s)=H(s)-1/2$ on $[0,1]$, $w(s)=H(2-s)-1/2$ on $[1,2]$. This is even and has zero mean by the symmetry of the Cantor measure. It corresponds to a string of length one released from rest with $u'_0=w|_{(0,1)}$. The two singular parts have masses one each and their supports meet at both cuts. Condition (1) holds with $K=0$. Neither of the two global one-sided bounds holds, and no finite partition gives piecewise Lipschitz data. The same construction works with the distribution function of any symmetric atomless singular probability on $[0,1]$. In this generalization the assertion that the two supports meet at the cuts requires $0,1$ to belong to the support. For a measure carried by the middle third the supports can instead be separated, and the stopping theorem still applies.

The small width $\eta$ is data-dependent. The argument gives no bound for arbitrary bounded data and does not establish the uniform integer lattice estimate.
