# A speed limit on the period of a reciprocal hysteron ring

**Yohtaro Soga** (Independent researcher)

## Result

For [PC-90988, proposal #8880](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880), I obtain

$$
P_N\le N,\qquad \frac12\le\Lambda\le 1.
$$

This is a **partial result**. The upper bound holds for the full configuration period on any periodic orbit, allowing any preparation. The lower bound is due to X. Zhang and Z. Cui, [Long magnetic periods in a ring of reciprocal hysterons](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.pdf), pp. 6–9. Their upper bounds are $p<N$ on even rings and $p<2N$ on odd rings. I use their winding argument on pp. 3–5. The new steps count first passages of a family of paths through one site, exclude saturation of this count on the odd double cover, and bound the time between first passages on one path.

The choice of the site itself as first predecessor when available already occurs in [the proposers' winding.py, lines 25–36](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/winding.py#L25-L36). We use this rule to prove that moving to a new site requires a fresh switch, and derive restrictions on first passages. The stricter even-ring bound in the proposal remains in force.

## Paths and conventions

Let $p>1$ be the least period of a configuration orbit in full drive cycles. As in Zhang and Cui, use the common schedule of all negative candidate thresholds in increasing order within each half, including each site and value once. At an event of time $\theta$ the designated site in sweep coordinates is set to one if its current threshold is at most $\theta$. The rule is exact since every threshold of a still inactive site can only increase during the sweep. In particular an actual firing takes place at its current threshold. An inactive site cannot have a threshold at or below an already processed event.

Use physical bits complemented at odd positions on the ring of size $M=N$ if $N$ is even, $M=2N$ otherwise, duplicating the physical configuration and schedule in the latter case. Each update preserves the coordinate order. The centers in an event are nonadjacent. Let $X_t$ denote the resulting vector after integer layer $t$, with $W$ layers in one drive cycle. We can pad each half by identity layers to equal lengths. All times below are extended periodically to the past.

For a positive shift $k$ with $p\nmid k$, a plus is $(X_t(i),X_{t+kW}(i))=(1,0)$, a minus the reverse. Both occur at every phase since the two states are distinct and comparability would propagate to a cyclic chain of inequalities. At each mark choose a predecessor of the same sign, **preferring the same site whenever possible**. Otherwise the updated center acquired its discrepancy at that event. In sweep coordinates its two inputs at the center were both zero, and precisely one copy fired. A neighboring input must have been zero on the firing trajectory and one on the other. Choose such a neighbor as predecessor. These choices are possible by the explicit rule. In particular there is no jump to a site that already had the same mark.

Tracing on the finite space-time torus and repeating a cycle gives a path $f(t)$ in integer space, with steps of size at most one and periodic increments. All such signed paths for all admissible $k$ have a common velocity $a/b$ in turns per cycle, in lowest terms. Indeed, a plus and a minus cannot meet even for different $k$, by the first coordinate of their marks. They cannot swap in one step because updated centers are nonadjacent. Trapping one path between spatial copies of the other proves equal velocity. A plus path cannot meet its own $kW$ time translate modulo $M$, by the shared coordinate of its marks. If $p\nmid b$, taking $k=b$ would keep $f(t+bW)-f(t)$ strictly on one side of $aM$, contradicting its mean $aM$. Thus $p\mid b$, the velocity is nonzero, and by choosing the orientation we have $a>0$.

## First passages through a column

Choose $k>0$ with $ka=1+qb$. This shift is admissible because $p\mid b$ and $\gcd(k,b)=1$. Take a plus path and put

$$
f_j(t)=f(t+jkW)-jqM,\qquad
R_j(t)=\max_{s\le t} f_j(s),\qquad j\in\mathbb Z.
$$

The maxima exist by positive velocity. The paths are strictly ordered in $j$ since consecutive paths cannot meet or swap and have mean separation $M/b>0$. Hence the running maxima are strictly ordered too. The estimate

$$
R_j(t)=\frac{aM}{bW}t+\frac{M}{b}j+O(1)
$$

is uniform by periodic increments. In particular at any fixed phase this already gives $b\le M$ by integer spacing. This suffices for the even case. Assume henceforth that $N$ is odd.

A passage into $i\in\mathbb Z$ means that $R_j$ increases from $i-1$ to $i$. The actual step at this event must be from $i-1$ to $i$. Write $S_j$ for the sweep-coordinate trajectory from time shift $jkW$, aligned with $f_j$. Since $M$ is even, the spatial translations do not affect parity. Path $j$ compares $S_j$ and $S_{j+1}$. At a passage the firing trajectory has left input zero and the other has left input one.

**At most one passage into a given integer site occurs in a half-sweep.** Otherwise take consecutive passages in that half. They belong, in temporal order, to paths $j+1,j$ by strict ordering of the running maxima and unit steps. The trajectories share $S_{j+1}$. At the earlier event this shared trajectory cannot fire at $i$, since $i$ must still be zero on both trajectories just before the later event. Thus its left input was one. At the later passage the shared trajectory must fire because its role switches from first to second in a plus pair at the same parity and in the same half. Its left input must now be zero, impossible within the half.

For any fixed $i$ the number of passages in $H$ whole cycles is $aH+O(1)$, by counting the change in the least $j$ with $R_j\ge i$ using the uniform estimate. Consequently $a\le2$. Moreover, when $a=2$ every half contains a passage at each site. To see that isolated exceptions cannot occur, let $T$ be a period of the increments with $f(t+T)=f(t)+D$, choosing $T$ a multiple of $W$. Then $D=aMT/(bW)$. A time translation by $T$ is exactly a reindexing $j\mapsto j+aT/W$ of the family, since $(aT/W)kW=T+qbT$ and $qbD=(aT/W)qM$. The passage counts thus repeat.

## Why two passages per cycle are impossible

Suppose $a=2$. Fix one half and write $\tau_i$ for the threshold time of the unique passage at $i$, and $c_i$ for the local offset in this half. We have $\tau_i\ge c_i$. Adjacent times are distinct.

If $\tau_i<\tau_{i+1}$, both passages belong to the same path. Indeed a path ahead of the one entering $i$ has already reached $i+1$ at that time, while a path behind would have to pass $i$ a second time in the half. At the passage into $i$, the right neighbor is still zero on both trajectories because it will be newly marked at $i+1$ later. The left input is zero on the firing trajectory, so

$$
\tau_i=c_i\quad\text{if }\tau_i<\tau_{i+1}.
$$

If $\tau_i>\tau_{i+1}$, the earlier passage into $i+1$ belongs to the path just ahead of the later one entering $i$. At the beginning of the half that earlier path had running maximum exactly $i$, since the passage into $i$ is still to come. Any intervening path would also have to pass $i$ in this half. Write these paths as $j+1,j$. Just before the earlier event the shared trajectory $S_{j+1}$ has zero at $i$ because that site must be zero before the later event. It therefore fires at $i+1$. At $i$ the parity is reversed and the shared trajectory is now second, so it also fires at $i$. Its left input at $i$ is zero at this later event and hence was zero earlier. Thus just before $\tau_{i+1}$ both neighbors of $i$ in this trajectory were zero. Since $i$ had yet to fire,

$$
c_i>\tau_{i+1}\ge c_{i+1}.
$$

Furthermore such a descent can occur only on one parity of $i$ in this half, since the second trajectory of a plus pair must be the one firing at $i$.

There is at least one descent because the event times belong to a finite set. A descent at $i$ implies an ascent at $i+N$ by odd parity. Thus $\tau_{i+N}=c_i$. If there were also an ascent at $i+N+1$, then $\tau_{i+N+1}=c_{i+1}<c_i$, a contradiction. There must be a descent at $i+N+1$. Iterating forces the offsets to decrease strictly through an entire physical circuit, impossible. We have proved $a=1$.

## Minimum speed when the shift is one cycle

Now use a plus path for $k=1$. It satisfies $f(t+W)>f(t)$ by nonmeeting and positive mean displacement. Let $n_i$ be the first layer reaching $i$ from the infinite past. Thus $n_i<n_{i+1}\le n_i+W$. Write $h_i$ for the difference of the half-sweep indices of these two events, so $h_i\in\{0,1,2\}$. Put $e_i=1$ if the first trajectory fires at this passage into $i$, and $e_i=0$ otherwise. A change of site reverses parity and a change of half reverses the sweep coordinate. Hence $e_{i+1}=e_i$ for $h_i=1$ and $e_{i+1}=1-e_i$ otherwise.

If $h_i=2$ then $e_i=0$. Indeed, if $e_i=1$, at layer $n_i+W$ the actual first trajectory is zero at $i$ by the shifted comparison at $n_i$. Yet just before the passage into $i+1$ at $n_{i+1}$ the first trajectory must have a one at $i$, since $e_{i+1}=0$ and the arriving path uses the left input. These times lie in the same half and the bit cannot decrease. This also covers paths that backtrack between records.

It follows that $h_i\le 1+e_{i+1}-e_i$. Summation bounds the elapsed number of half-sweeps for $L$ sites by $L+1$. The mean speed is therefore at least two sites per cycle. Since it equals $M/b$ and $M=2N$, we get $p\le b\le N$. The count period divides $p$, as required.

The proof leaves open whether a family accessible from saturation can attain the coefficient one in the upper-reversal count. The companion check only illustrates the finite-orbit arguments and does not establish the asymptotic bound.
