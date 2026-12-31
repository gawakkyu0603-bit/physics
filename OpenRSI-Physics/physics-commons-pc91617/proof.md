# Equality and a quadratic strengthening for the four IFJK measurements

**Setting (PC-91617).** Let $I=I_4$ and take the columns of the following matrices as measurement bases, with $a,b,c,d,e$ arbitrary complex numbers of modulus one.

$$
 F=\tfrac12\begin{pmatrix}
 1&1&1&1\\1&1&-1&-1\\1&-1&a&-a\\1&-1&-a&a
 \end{pmatrix},\quad
 J=\tfrac12\begin{pmatrix}
 1&1&1&1\\ b&-b&c&-c\\-1&-1&1&1\\ b&-b&-c&c
 \end{pmatrix},\quad
 K=\tfrac12\begin{pmatrix}
 1&1&1&1\\ d&-d&e&-e\\d&-d&-e&e\\-1&-1&1&1
 \end{pmatrix}.
$$

**Prior result.** For every density matrix on $\mathbb C^4$, the sum of the four Shannon entropies of the measurement distributions, in bits, is at least four. This statement, [Scacchetti, Conjecture 4.3](https://arxiv.org/pdf/2612.00039#page=15) as posed in [#15871](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871), was already proved in [*Seven Bits for Five Mutually Unbiased Bases in Dimension Four*, Appendix C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex#L65-L140).

**Theorem.** For a probability vector $t$ on four outcomes, put $w=t_1+t_2$ and

$$
 Q_2(t)=4w(1-w)+\frac{4t_1t_2}{w}+\frac{4t_3t_4}{1-w},
$$

with a zero contribution from an empty pair. For every density matrix, using the displayed column order, the four $Q_2$ values sum to at least four. Moreover, the minimum of the Shannon sum equals four precisely when at least one of the following conditions holds.

1. At least one of $b,c$ and at least one of $d,e$ are real.
2. $a$ is real, and either both $b,c$ or both $d,e$ are real.
3. All five phases are purely imaginary.

All Shannon equality states are pure. Section 4 lists every minimizing ray when the minimum is four. Off these phase sets the minimum is strictly greater than four.

The argument combines Scacchetti's binary estimate and vertex coordinates with a second pair of matchings in rotated coordinates. A real correlation sum passes unchanged between the two descriptions. A scalar inequality below accounts for the one unrestricted phase in $F$.

## 1. Two pairs of matchings

Both Shannon entropy and $Q_2$ are concave. For the latter, the two fractions are perspectives of the concave function $s\mapsto 4s(1-s)$, extended continuously to weight zero. It therefore suffices for the bounds to take a unit vector $\psi$. Write it as $\sum_i x_i v_i$, with the real orthonormal basis

$$
 (v_1,v_2,v_3,v_4)=\tfrac12
 \begin{pmatrix}
 1&1&1&1\\ 1&1&-1&-1\\ 1&-1&1&-1\\ -1&1&1&-1
 \end{pmatrix}.
$$

This orders the vertices in [Scacchetti, §2.3, Eq. (18)](https://arxiv.org/pdf/2612.00039#page=8) as $C,B,D,A$. Define four new amplitudes

$$
 A=(x_1-x_2)/\sqrt2,\quad C=(x_1+x_2)/\sqrt2,\qquad
 B=(x_3+x_4)/\sqrt2,\quad D=(x_3-x_4)/\sqrt2.
$$

Write $P,Q,R,S$ for the squared moduli of $A,B,C,D$, respectively, and $p=P+R,\ q=Q+S$, so $p+q=1$. We can assume all eight amplitudes are nonzero by density and continuity.

Group the first two outcomes and the last two outcomes of each measurement. The two relevant operations on amplitudes are

$$
 T_f(s,t)=\tfrac12\big((1+\bar f)s+(1-\bar f)t,\ (1-\bar f)s+(1+\bar f)t\big),\quad
 W_f(s,t)=\tfrac1{\sqrt2}(t+\bar f s,\ t-\bar f s).
$$

Direct multiplication gives these outcome amplitudes, up to signs and within-pair permutations.

|Measurement|First pair|Second pair|
|---|---|---|
|$J$|$T_b(x_2,x_4)$|$T_c(x_1,x_3)$|
|$K$|$T_d(x_1,x_4)$|$T_e(x_2,x_3)$|
|$I$|$W_1(C,B)$|$W_1(A,D)$|
|$F$|$W_1(C,D)$|$W_a(A,B)$|

Each pair has total probability $w=|s|^2+|t|^2$. Use the entropy chain rule, first for the pair label and then for the conditional bit inside the pair. Throughout we use

$$
 h((1+k)/2)\ \ge\ 1-k^2 \quad(-1\le k\le 1)
$$

for binary entropy, as in [Scacchetti, Lemma 2.6](https://arxiv.org/pdf/2612.00039#page=7). Indeed the deficit from one is the sum of $k^{2n}/[2n(2n-1)\ln2]$ over $n\ge1$ by Taylor expansion, and the positive coefficients sum to one by continuity at $k=1$. Equality holds precisely at $k=0,\pm1$. Applying the bound to the label and both conditional bits gives exactly $Q_2(t)$.

## 2. A common correlation sum

For a matching of two entries in one row with two in another, the pair-label probability difference is the sum or difference of the two within-row probability differences. Using both matchings and the binary estimate gives a lower bound of two minus twice the sum of squares of the within-row differences. For $J,K$ these differences are $2\Re(A\bar C),2\Re(B\bar D)$, and for $I,F$ they are $P-R,Q-S$ up to signs. Put

$$
 E=(\Im(A\bar C))^2+(\Im(B\bar D))^2 .
$$

Thus the four label entropies sum to at least

$$
 4-2(p^2+q^2-4E)=2+4pq+8E. \tag{1}
$$

Write $r(s,t)=\Re(s\bar t)$. The map $T_f$ preserves $r$ because it preserves the moduli of the sum and difference. If the outputs are $s',t'$, the weighted conditional entropy is at least

$$
 w\left[1-\left(\frac{|s'|^2-|t'|^2}{w}\right)^2\right]
 =\frac{4|s't'|^2}{w}\ \ge\ 4r(s,t)^2,
$$

using $w\le1$. Summing over $J,K$ gives a bound of $4M$, where

$$
 M=\sum_{i=1,2}\sum_{j=3,4}r(x_i,x_j)^2
  =\sum_{s\in\{A,C\}}\sum_{t\in\{B,D\}} r(s,t)^2 .
$$

Here and below these sums run over **positions** even if amplitudes coincide. The identity is Frobenius norm invariance of the real correlation matrix under independent real orthogonal changes in the two rows of amplitudes.

For $W_f$ the output probability difference is $2\Re(\bar f s\bar t)$. Its weighted conditional entropy is at least $w-4\Re(\bar f s\bar t)^2/w$. For $I,F$ together this yields $2-4U$ with

$$
 U=\frac{PQ}{P+Q}
  +\frac{r(C,D)^2}{R+S}
  +\frac{r(C,B)^2}{R+Q}
  +\frac{r(A,D)^2}{P+S},
$$

where only the $W_a$ term was bounded by the full modulus. By (1) it now suffices to prove

$$
 U-M\le pq+2E. \tag{2}
$$

## 3. Paying for the unrestricted phase

The $AB,CD$ terms of $U-M$ together are bounded above by

$$
 \frac{PQ}{P+Q}+\frac{RS}{R+S}-r(A,B)^2-RS
 \le pq-r(A,B)^2-RS.
$$

Indeed $1/(R+S)-1\ge0$, and the second inequality follows by subtracting $P^2/(P+Q)+R^2/(R+S)\ge p^2$ from $p$.

Let $\theta=\arg A-\arg B,\ \alpha=\arg C-\arg A,\ \beta=\arg D-\arg B$, and set

$$
 u=R/Q,\quad v=S/P,\qquad k=\frac{1+v}{1+u},\quad z=\cos^2\theta .
$$

The remaining two terms of $U-M$ are $r(C,B)^2(P+S)/(R+Q)$ and $r(A,D)^2(R+Q)/(P+S)$. Dividing the desired bound on them by $PQ$, we need only

$$
 u\,[k\cos^2(\theta+\alpha)-2\sin^2\alpha]
 +v\,[k^{-1}\cos^2(\theta-\beta)-2\sin^2\beta]
 \le uv+z. \tag{3}
$$

For $\lambda>0$, the maximum of $\lambda\cos^2(\theta\pm\gamma)-2\sin^2\gamma$ over $\gamma$ is the largest eigenvalue $f(\lambda)$ of

$$
 \lambda\, hh^T-2\operatorname{diag}(0,1),\qquad
 h=(\cos\theta,\mp\sin\theta)^T.
$$

It is the larger root of $f(f+2-\lambda)=2\lambda z$. By symmetry of the maximized inequality in $u,v$ we may take $k\ge1$. Put $X=f(k)$ and $Y=k f(1/k)$. Then

$$
 X(X+2-k)=Y(Y+2k-1)=2kz,\qquad 0\le Y\le1.
$$

The upper bound on $Y$ follows by substituting one in its increasing quadratic on $[0,\infty)$. Moreover $X\le Y+k-1$, since

$$
 (Y+k-1)(Y+1)-Y(Y+2k-1)=(k-1)(1-Y)\ge0
$$

and $Y+k-1$ lies on the increasing branch of the first quadratic. Substituting $v=ku+k-1$, we obtain

$$
 \begin{aligned}
 uv+z-uX-vY/k
 &=ku^2+(k-1-X-Y)u+\frac{Y(Y+1)}{2k}\\
 &\ge \frac{(ku-Y)^2}{k}+\frac{Y(1-Y)}{2k}\ \ge\ 0 .
 \end{aligned}
$$

This proves (3), hence (2) and the claimed bound even with every binary entropy replaced by its quadratic minorant.

## 4. All Shannon equality states

An edge is one of the pairs of indices used by $J$ or $K$. Its phase is the subscript of $T$ in the table. Call $(1,2)$ and $(3,4)$ the two row pairs. In the following list signs can be chosen independently where indicated. The coordinates are in the $v_i$ basis, and the vectors are understood up to a common phase.

|Ray|Necessary and sufficient condition for this ray|
|---|---|
|$v_i$|The two edges incident to $i$ have real phases.|
|$(v_i\pm v_j)/\sqrt2$ for a row pair|All of $b,c,d,e$ are real.|
|$(v_i\pm v_j)/\sqrt2$ for an edge|$a$ and both phases of the other matching are real.|
|$(v_1-v_2+\varepsilon i(v_3+v_4))/2$ for $\varepsilon=\pm1$|All five phases are purely imaginary.|

Here is the proof including zero amplitudes. Every estimate in §§1–2 is continuous at empty pairs with their vanishing weighted contributions. Inequality (2) also holds there by continuity. Thus at equality each binary probability with positive conditioning mass is $0,1/2$ or $1$, including the label probabilities. For a $T$ pair of mass $0<w<1$, equality in the bound on the weighted conditional bit forces $r(s,t)=0$ by the step $1/w\ge1$, and hence the conditional outcome is deterministic. For $w=1$, the conditional outcome must be deterministic or fair. If fair, equality forces $|r(s,t)|=1/2$, so the inputs are equal in modulus and relatively real.

The following facts follow immediately from the formula for $T_f$. With one nonzero input, a deterministic outcome requires and suffices that $f$ be real. With two equal nonzero moduli, a deterministic outcome requires and suffices that their relative phase and $f$ both be purely imaginary. Indeed zeroing an output requires $|s+t|=|s-t|$ and $\bar f=\pm(s+t)/(s-t)$. Two equal relatively real inputs yield fair outcomes for any $f$.

**One deterministic label in $J,K$.** The support lies in an edge. For a vertex the $I,F$ distributions are uniform, and both incident edges must give deterministic outcomes. This is the first row of the list. If both endpoints are occupied, the other matching has two positive label probabilities, necessarily $1/2$ each. Both its phases must be real. On the occupied edge a deterministic conditional outcome would imply a purely imaginary relative phase. Then all four of $A,B,C,D$ have modulus $1/2$, and all three $W_1$ pairs have fair conditional bits because their inputs have purely imaginary relative phases. The four entropies would sum to at least $0+1+2+3/2>4$. Thus the occupied edge gives a fair outcome on equal relatively real inputs. Now $J,K$ contribute one bit each and $I,F$ have fair labels. The three $W_1$ pairs are deterministic conditionally, and $W_a$ is deterministic exactly for real $a$. This gives the third row.

**Two fair labels in $J,K$.** Their equations imply $|x_1|^2=|x_2|^2=p/2$ and $|x_3|^2=|x_4|^2=q/2$. All four $T$ outcomes within pairs must be deterministic, so $H_J=H_K=1$. If one row is absent, all four edge phases must be real. Each occupied $W$ pair then has just one input and its conditional bit is fair. Hence both $I,F$ labels must be deterministic, which means only one of $A,B,C,D$ is nonzero. This gives exactly the second row.

If both rows occur, all four cross correlations $r(x_i,x_j)$ vanish. Each row is therefore relatively real and the two rows are relatively imaginary. Precisely one of $A,C$ and one of $B,D$ is nonzero. One of $I,F$ pairs the two occupied positions together. The other separates them and therefore has label probabilities $p,q$, which must both equal $1/2$. This latter measurement has entropy two, so the one pairing them together must have entropy zero. Only $W_a(A,B)$ can be deterministic on these relatively imaginary inputs. Consequently $C=D=0$ and $a$ is purely imaginary. The $T$ conditions force the remaining phases to be purely imaginary too. These requirements also suffice, giving the last row of the list. In all four rows the stated conditions give total entropy four by the pair operations.

**Mixed states and strictness.** Strict concavity of Shannon entropy on distributions implies that the pure components of any equality state must give identical distributions in all four bases. The four rows of the list are distinguished by the $J,K$ label distributions and whether $F$ is deterministic. A vertex is identified by its two deterministic labels. For an edge, the deterministic label identifies the edge and the two signs give disjoint supports in $I$, since distinct real Hadamard columns agree in two places. For row pairs all $J$ phases are real, so the $J$ support recovers the occupied row. Its two signs yield different deterministic labels in $F$. In the last row a deterministic $F$ distribution identifies a unique ray. Thus no mixed state gives equality.

Every $J$ edge meets every $K$ edge in exactly one vertex. Taking the union of the four rows therefore gives the three conditions in the theorem. Compactness of the state space and continuity give a strict gap for every other fixed phase tuple, uniform on compact sets disjoint from this equality locus.

## 5. A uniform purity gap

In fact, for $\mathcal H(\rho)=H_I+H_F+H_J+H_K$ we have the explicit refinement

$$
 \mathcal H(\rho)\ge 4+4\log_2(4/3)\big(1-\operatorname{tr}\rho^2\big).
$$

To see this, split $\rho-I_4/4=L+N$ into diagonal and off-diagonal parts in the vertex basis. For basis $B$, let $\Pi_B$ be the Hilbert–Schmidt projection onto traceless matrices diagonal in $B$. The collision probability in $B$ is $1/4+\|\Pi_B(L+N)\|_2^2$, where the norm here is Hilbert–Schmidt. The $I,F$ ranges are orthogonal to each other and to vertex-diagonal matrices by mutual unbiasedness, directly visible in the matrices and the pair table. Their combined squared projections are at most $\|N\|_2^2$.

Each of $J,K$ has a diagonal algebra supported on its two matching blocks in vertex coordinates. Projection onto that algebra has squared norm bounded by $\|L\|_2^2$ plus the squared norm of the entries of $N$ on its two edges, in both orientations. The two matchings use disjoint edges. Hence the sum of the four collision probabilities is at most

$$
 1+2(\|L\|_2^2+\|N\|_2^2)=1+2(\operatorname{tr}\rho^2-1/4).
$$

An equal mixture of two orthogonal rays has purity $1/2$, so the average collision probability is at most $3/8$. Jensen's inequality for $-\log_2$ first over outcomes and then over measurements gives $\mathcal H\ge4\log_2(8/3)$ on such mixtures. For a spectral decomposition $\rho=\sum_i \lambda_i\rho_i$ into orthogonal pure states, use concavity on

$$
 \rho=\sum_{i,j}\lambda_i\lambda_j\,\frac{\rho_i+\rho_j}{2}.
$$

The diagonal terms have total weight $\operatorname{tr}\rho^2$ and satisfy the four-bit bound. The other terms satisfy the stronger estimate just obtained, proving the refinement.
