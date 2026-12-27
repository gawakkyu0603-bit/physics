# Failure of finite-period attainment near the two-colour reflection transition

**Answer to [PC-91088](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593).** No. There are open intervals arbitrarily close to the transition on its right in which every transcendental contrast fails to have such an optimal pair. Finite periods can still approximate the optimum arbitrarily closely.

I use [Zhang and Cui, #9593](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593) and their [fixed note](https://github.com/DelicateNorman/two-colour-coating/blob/036f7e0be7a330dfb708595919bf0e6fab2599e4/proof.tex), denoted by ZC. They show, among other things, that no **fixed** finite library suffices on a right neighborhood. The difficulty here is to exclude even a library selected separately at a single contrast. The idea is to cut hypothetical maximizing periods where they visit the same vertex of the polygon in ZC. A local change locks some visit lengths to individual integers. Exchanging parts of periods then forces agreement of the mean lengths of the remaining visits. This would require a single period to balance both frequencies exactly.

## 1. A supporting line near the transition

Use the pair labels, signed mean $d_w$ of the letters' charges $e=(0,1,-1,0)$, fundamental exponent $X_w$, parameters $l=\log r$, $h=\log b$, $R=l/2$, and matrices $B_j=r^{-1/2}b^{e_j}A_j$ from ZC, pp. 2–4. The scalar $d$ defining the contrast in the question is distinct from $d_w$. A word of $n$ pairs has rates $(X_w,l|d_w|)$, and reversal changes only the sign of $d_w$. Thus orient periods with $d_w\ge0$. We use the following results of ZC.

- The optimum $\Gamma$ is the supremum over mixtures of oriented periods. The normal periods give $(X_w,d_w)=(R,0),((l-h)/2,1/2)$.
- Write $\alpha=\log g>0$, $L=\log(1/\alpha)$, $d_0=R/(l+h)$, $\Gamma_0=ld_0$, $H=2l\alpha/L$. Here $g$ is the turn factor from ZC, p. 3. As $r\downarrow r_*$, $\alpha\to0$ with positive derivative in $r$. By the asymptotic formula on that page,
$$
\Gamma-\Gamma_0=\frac{l}{l+h}(1-2d_0)H(1+o(1)).
\tag{1}
$$
- We use the polygon and actions on pp. 4–5, and the trial products on p. 8. In particular $0<2h<l$ with strict margins at the transition.

The closed convex hull of the oriented rate pairs is compact. Its best minimum coordinate is $\Gamma$, by ZC or by maximizing on the boundary of each finite polygon. Separate it from the open quadrant where both coordinates exceed $\Gamma$. The normal has nonnegative entries. Both are positive, since the normal periods attain $R>\Gamma$ in the first coordinate and $l/2>\Gamma$ in the second for small $\alpha$. Hence there is $s>0$ with
$$
 X_w+s d_w\le (1+s/l)\Gamma .
$$
This inequality applies also to negatively oriented periods by reversal. A mixture attaining the optimum must have both averages equal to $\Gamma$, and each word of positive fraction must have equality in the supporting line. Put
$$
 a=(1+s/l)\Gamma-R,\qquad b' = a-(s-h)/2 .
$$
The normal periods give $a,b'\ge0$. Thus
$$
 X_w+h d_w-R\le a(1-2d_w)+2b'd_w .\tag{2}
$$
At $d_*'=\Gamma/l$ the right side equals $(1+h/l)(\Gamma-\Gamma_0)$, so $a,b'=O(H)$. In fact
$$
 a/H\to1,\qquad b'/H\to0 .\tag{3}
$$
To see this use the eight-block products on p. 8 of ZC with
$k=\lceil (L+\log L)/(2l)\rceil$ and $m=2k$. The charge is $1/3$, strictly below $d_0$. Their log spectral radius in the $B$ matrices is $8\alpha+O(e^{-2lk}+e^{-2(l-h)m})=8\alpha+o(\alpha)$, since $2(l-h)>l$. Divide by $8(k+m)$ to get $H/3+o(H)$ on the left of (2). On dividing (2) by $H$, the limiting upper line therefore dominates $1-2x$ at $x=1/3$, agrees with it at the limit of $d_*'$ by (1), and dominates it at $x=1/2$ by nonnegativity. Every subsequential limiting line must be $1-2x$. This also proves uniformity over choices of support.

## 2. The possible form of maximizing words

Call any period with equality in (2) maximizing. Use letters
$$
 C_j=\exp(-a(1-2e_j)-2b'e_j)B_j .
$$
All products have spectral radius at most one, with equality for maximizing periods. Moreover their operator norms are bounded uniformly for small $\alpha$. Indeed the four connecting products in ZC, p. 2 still span the real two by two matrices, with uniformly bounded inverse for the trace pairing, by continuity at the transition. Appending any of them gives absolute trace at most two. It follows that
$$
 N(x)=\sup_w |C_w x|_2
$$
including the empty word is a norm uniformly equivalent to Euclidean, and all generators are nonexpanding for it. Each letter has determinant uniformly below one in modulus, by the formula for $B_j$ and $2h<l$. Thus every maximizing period has a real simple leading eigenvalue of modulus one. Repetition gives a two-sided orbit with $N=1$ at every step.

Read words in **order of action**. We claim that, uniformly as $r$ tends to $r_*$ from above, every maximizing period either follows one of the normal two-letter cycles or is a cyclic concatenation of rows of the following table in order, possibly many times. The integers $k_i$ count extra repetitions on arrival at vertex $i$ and may differ on different visits. Their minimum tends to infinity.
$$
\begin{array}{c|c|c|c}
\text{departure}&\text{entry letters}&\text{arrival }i&\text{extra letters}\\ \hline
0&1&4&(01)^{k_4}\\
4&21&2&(21)^{k_2}\\
2&3&7&(13)^{k_7}\\
7&0&0&(30)^{k_0}
\end{array}\tag{4}
$$

Here is a compactness proof that excludes even isolated departures from the table. Take any sequence tending to the threshold and any marked positions on maximizing orbits. Pass to a subsequence on which the norms converge locally uniformly by equicontinuity and the trajectories and letters converge on every fixed finite window. The limiting generators are the $B_j$ at $r_*$, the trajectory has constant limiting norm, and the polygon norm of ZC is nonincreasing. Normalize the limiting norm so that the maximum on the eight unsigned vertices is one, scaling the trajectory correspondingly to keep its norm one. In fact all eight vertices have limiting norm one. Normal cycles equate the two values within each pair. A turn followed forever by common letters approaches the target cycle in distance, by ZC, p. 5 with $g=1$. Thus the target norm is at most the starting norm, and the turns cycle through all four pairs.

The polygon norm is therefore at least one along the limiting trajectory. It has some finite limit $M$ toward negative infinity. Taking another limit by shifting toward negative infinity gives a two-sided trajectory of constant polygon norm $M$ and constant limiting norm one. In any constant-polygon-norm future, a starting signed vertex must preserve its polygon norm forever under the same letters. Indeed decompose the normalized starting vector as a convex combination of vertices. No vertex of positive coefficient can ever lose norm. By ZC, pp. 4–5, a vertex can follow normal steps, then at most one turn followed forever by the common alternating letters. For clarity, if a turn at vertex $i$ points to $v_k$ with residual vertex $v_{\bar i}$ and weight $p$, the two common letters immediately following it have product $W$ with

$$
 W v_k=-v_k,\qquad
 W v_{\bar i}=-((1-p)g v_k+p v_{\bar i})
$$

by the action tables. At the intermediate step both components follow normal actions. After a turn both coefficient magnitudes are positive at every finite step, and a disallowed action on either would strictly decrease the bound on the norm. Thus the future eventually alternates. Powers of its normal two-step product converge up to sign to the leading projection, since the other eigenvalue has modulus less than one. The ratio of polygon to limiting norm tends to one on this nonvanishing orbit, proving $M=1$.

Consequently the first limiting trajectory also has constant polygon norm. On every finite window its letters are from a normal path with at most one turn and the common continuation. In such a path each adjacent pair alternates between one of the four unordered pairs of labels
$\{3,0\},\{0,1\},\{2,1\},\{1,3\}$.
A change is marked by a triple with unequal first and third letters. Reading the action tables gives precisely the four change triples
$301,012,213,130$, respectively, the last letter being the turn. After each change the new alternating pair determines the next possible change uniquely. The earliest arrival at its next turning vertex gives the entry letters in (4). In detail, after $0$ turns the new vertex is $4$, after $4$ turns it is $3$ and then $2$ by one normal step, after $2$ turns it is $7$, and after $7$ turns it is $0$.

If arbitrarily close maximizing periods contained a forbidden local pattern or two changes a bounded distance apart, marking there and taking the above limits would contradict the window description. This proves (4) and the divergence of the minimum repetition count, including across period boundaries.

## 3. Coordinates at a visit

Suppose for the moment that maximizing periods with turns exist. Use the cyclic list of vertices $0,4,2,7$ in (4). Subscripts $i,+$ below refer to a vertex $i$ and its successor $+$ on this list. At vertex $i$ the two normal letters in (4) give, after removing an overall minus sign, a matrix $D_i$ in the $B$ normalization. Its eigenvalues are $1,p_i$, where
$$
 p_0=p_2=r^{-2},\qquad p_4=p_7=(b/r)^2.
$$
Write $P_i$ for its leading projection. In the order $0,4,2,7$ the residual vertices from the preceding turn are
$$
 u_i=v_6,v_1,v_4,v_3,\qquad
 U_i=(v_i,\ u_i-P_i u_i).
$$
These are positively oriented bases by the polygon order on p. 9 of ZC. The normal repetitions have matrix $\operatorname{diag}(1,p_i^{k_i})$ in this basis. Throughout this section we omit scalar factors independent of direction.

Write $F_i$ for the entry letters from $i$ to $+$ in (4), using the $B$ normalization. In the indicated bases divide by its first entry to write
$$
 T_i=\frac{U_+^{-1}F_i U_i}{(U_+^{-1}F_i U_i)_{11}}
 =\begin{pmatrix}1&-c_i\\ \beta_i&f_i\end{pmatrix}.
$$
At the transition and in a neighborhood we have
$$
 c_i>0,\qquad \beta_i>0,\qquad f_i+c_i\beta_i>0 .\tag{5}
$$
Here is a proof using only the polygon actions. In order $0,4,2,7$ take $\sigma=(-1,-1,+1,-1)$. With the overall minus sign removed from the normal products as above, the action tables give

$$
 D_i u_i=(1-p_i)g v_i+p_i u_i,\qquad
 F_i v_i=\sigma_i\big((1-p_+)g v_{+}+p_{+}u_{+}\big).
$$

In particular the entry $21$ from $4$ has product $B_1B_2$. Applying $P_i$ gives $P_i u_i=g v_i$. The divisor is $\sigma_i g$ and $\beta_i=p_+/g$. Now work at $g=1$. The first coordinate in $U_+$ has norm one as a functional in the polygon norm, because $P_+$ is the limit of nonexpanding powers and $v_+$ is a unit vertex. The first entry letter of $F_i$ is disallowed on $u_i$ in every row. Hence $F_i u_i$ has polygon norm strictly below one. Its first coordinate after division is $1-c_i$, proving $c_i>0$. The determinant is positive by orientation. All inequalities persist by continuity.

For a period with turns cut at an arrival just **before** the extra repetitions, write its leading right eigenvector as $(1,t_i)$ in that basis. Write its leading left covector just **after** these repetitions as $(1,-q_i)$. The symbols refer to a particular visit. They satisfy
$$
 t_+=\frac{\beta_i+f_i p_i^{k_i}t_i}{1-c_i p_i^{k_i}t_i},
 \qquad
 q_i=\frac{c_i+f_i p_+^{k_+}q_+}{1-\beta_i p_+^{k_+}q_+}.
\tag{6}
$$
In particular $t_i=\beta_{\mathrm{prev}}+o(1)$ and $q_i=c_i+o(1)$ uniformly over all visits and maximizing periods, where $\mathrm{prev}$ is the preceding vertex. To justify this without assuming eigenvector bounds, take a fixed compact interval in $(0,\infty)$ containing all threshold values $\beta_i,c_i$ in its interior. For (4) sufficiently long at every visit the maps in (6) send the interval strictly inside itself and have derivatives positive and uniformly less than $1/2$, by (5). Compose round a period, forward for $t$ and backward for $q$. The resulting fixed directions are attracting and hence the dominant eigenlines, since the derivative of a projective map at an eigenline is the other eigenvalue divided by that eigenvalue. The same reasoning applies to the transpose. The estimates now follow directly from (6).

## 4. A cost for one more repetition

Let $\eta_i=a$ for $0,2$ and $\eta_i=b'$ for $4,7$. In the $C$ normalization the extra repetitions contribute, up to sign,
$$
 e^{-2\eta_i k_i}\operatorname{diag}(1,p_i^{k_i}).
$$
A single insertion or deletion at this visit implies, for $z=p_i^{k_i}t_iq_i$,
$$
 e^{-2\eta_i}\frac{1-p_i z}{1-z}\le1,\qquad
 e^{2\eta_i}\frac{1-z/p_i}{1-z}\le1 .\tag{7}
$$
Indeed replace just this visit in one copy and append arbitrarily many unchanged copies of the period. To see the exact comparison, write the unchanged product starting at arrival as $M=V D$, with $D$ the extra repetitions, and the modified product as $V D'$. Even powers of $M$ converge to the leading projection, since the other eigenvalue has modulus below one. The absolute trace of the limiting rank-one product with $VD'$ is at most one by the spectral bound and continuity. With right and left eigendata $x,y$ of $M$ that trace in absolute value is $|y V D' x/(y V D x)|$. Here $x$ is the stated right vector and $y V$ is proportional to the stated covector after the repetitions. This gives (7), with positive fractions because the counts tend uniformly to infinity.

In particular both $a$ and $b'$ must be strictly positive if a maximizing period has turns. No normal period can then be maximizing. Let a star on a matrix parameter denote its threshold value. Put $K_i=(1-p_i^*)\beta_{\mathrm{prev}}^*c_i^*>0$. Taking logarithms in (7) gives the uniform restrictions
$$
 K_i p_i^{k_i}(1+o(1))\le 2\eta_i\le
 K_i p_i^{k_i-1}(1+o(1)).
\tag{8}
$$

For $i=0,2$ the value of $p_i$ is the common $p=r^{-2}$. We can choose open contrast intervals arbitrarily close to the transition so that $k_i$ is **fixed at each of these two vertices**, across all visits and all maximizing periods for a given support. Indeed $2a=2H(1+o(1))$ by (3). Choose an open arc of the circle $\mathbb R/\mathbb Z$ whose closure avoids the two values
$$
 \frac{\log K_i}{\log p^*}\pmod 1,\qquad i=0,2 .
$$
Restrict to contrasts with $\log(2H)/\log p$ in that arc modulo one. This continuous expression tends to positive infinity, so these open sets contain intervals approaching the transition. For sufficiently close such contrasts, $(\log(2a)-\log K_i)/\log p$ stays a fixed distance from the integers for each $i=0,2$. By (8) it is between $k_i-1-o(1)$ and $k_i+o(1)$. This determines $k_i$ uniquely. The two vertices do not have to use the same integer.

## 5. Comparing two periodic visit lists

We next show that **any** two maximizing periods with turns for the same support have the same total mean number of extra repetitions per circuit of (4). Align their two-sided periodic lists of counts by a common starting vertex. At a cut after $j$ of the $k_i$ repetitions, including either endpoint, the normalized right and left directions are
$$
 (1,T)^{\mathsf T},\qquad(1,-Q),\qquad
 T=p_i^j t_i,\quad Q=p_i^{k_i-j}q_i .
$$
For two cuts at the same vertex type with coordinates $T_1,Q_1$ and $T_2,Q_2$, one necessarily has
$$
 (T_1-T_2)(Q_1-Q_2)\le0 .\tag{9}
$$
Indeed the product of the leading projections is a limit of products of even powers at the two cuts. Its trace is
$$
 \frac{(1-Q_1 T_2)(1-Q_2 T_1)}
      {(1-Q_1 T_1)(1-Q_2 T_2)} .
$$
Its absolute value is at most one, and the denominator is positive. Subtracting one gives (9) after multiplication by the denominator.

This is a periodic version of the cross-ratio ordering in [Bochi and Rams, Lemmas 4.2–4.3](https://arxiv.org/pdf/1312.6718#page=15). Where defined, the projection trace is the reciprocal of their cross-ratio for the leading lines through $(1,T_i)$ and transverse lines through $(Q_i,1)$. We gave the direct argument because the full alphabet is not dominated, as $C_0^2$ is scalar.

Choose $\kappa<1$ strictly above both threshold values of $p_i$. Close enough to the threshold all $p_i<\kappa$, while all ratios between corresponding $t$ values or corresponding $q$ values at identical vertex types exceed $\kappa$ by (6), in either order.

Corresponding counts cannot differ by two or more. Otherwise take the cut at arrival on the shorter visit and after one repetition on the longer. The shorter visit has both larger $T$ and larger $Q$, since $p_i$ stays below one by a fixed amount and both the $t$ values and the $q$ values have ratios tending uniformly to one at identical vertex types. This contradicts (9).

Moreover, consecutive nonzero differences in the aligned counts must have opposite signs, ignoring all intervening zeros. If the first period was shorter at the last difference, its $t$ at the next arrival is strictly larger by the first equation of (6), since $p_i^{k_i}t_i$ is larger. The same strict order propagates through any equal counts by (5)–(6). At the next difference cut just before the extra repetitions. If the first period were again shorter, its $Q$ would also be larger, contradicting (9). Interchanging periods proves the other direction. This argument uses only strict monotonicity along the intervening visits, without any quantitative separation after a long common string.

Thus the nonzero differences alternate between $+1$ and $-1$ on a periodic list. Their sum over a common period is zero. This proves the asserted equality of the total means. On the intervals from Section 4 the counts at $0,2$ are locked, so the sum of the counts at $4,7$ has the same mean per circuit as well. If $S$ is the common mean total, the charge per pair is $(1+S-k_0-k_2)/(5+2S)$. The entry letters in a circuit have total length five and charge one. Each extra repetition has length two, with charge zero at $0,2$ and one at $4,7$. Consequently **all maximizing periods with turns have the same signed mean charge** on these intervals.

## 6. Exact balance is impossible at transcendental contrast

If a finite mixture attained the optimum, at least one positive-weight period would have turns, since the normal periods alone give at most $\Gamma_0<\Gamma$. Thus normal periods are excluded by (7), and all periods used have the same mean charge by Section 5. Equality on the support then forces the same $X_w$ for each of them. Each period would balance the two rates by itself, with
$$
 X_w=l d_w=\Gamma>0 .
$$
For a word of $n$ pairs put $E=n d_w>0$, an integer. Its unweighted fundamental matrix would have trace
$$
 \operatorname{tr} A_w=\pm(r^E+r^{-E}),
\tag{10}
$$
by determinant one. The trace is a Laurent polynomial in $r$ with rational coefficients because there are an even number of slots.

Neither sign can give a polynomial identity. Cyclically delete four consecutive slots of the same material whenever possible, including across the seam. This preserves trace up to sign because the fourth power of the single-slot fundamental matrix is $-I$. It preserves the absolute alternating count $|E|$, since the removed positions balance and cyclic shifts at most reverse the sign. The reduced even word cannot be empty or constant since $E>0$. Its alternating runs of the two materials have lengths from one to three. Write the number of runs as $2m$. Each run of length $j$ has matrix $D_a(j\pi/4)$ in the question. In the trace the highest degree in $r$ is $m$, with leading coefficient in absolute value
$$
 \prod_{\text{runs}}\sin(j\pi/4).
$$
Indeed to reach that degree each high-index run must contribute its lower-left entry, forcing the upper-right entry in every intervening low-index run. There is exactly one such cyclic index selection. The product is positive and strictly below one, since at least one run is odd (otherwise the alternating count vanishes). This contradicts either proposed identity. Thus (10) is impossible for transcendental $r$.

Every open interval from Section 4 contains transcendental contrasts. This proves the negative answer. For context, [Jenkinson and Pollicott](https://arxiv.org/abs/1501.03419) and [Gao](https://arxiv.org/abs/2512.07340) study optimizing measures for special pairs. Here the four physical pair matrices and the joint-rate constraint require the additional control of visit lengths.

The proof imposes no uniform bound on the lengths of the competitors and does not assert nonattainment at all nearby algebraic contrasts.
