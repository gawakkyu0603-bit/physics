# Steering from state spaces of bounded asymmetry without discarding a run

## Result

Consider [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879). Let $A,B$ be nonclassical real Archimedean order-unit spaces with all effects allowed. Assume $A$ is finite dimensional. Assume also there are a state $t$ of $B$ and a number $a>0$ such that
$$
              t\ge a p\qquad(p\in K=S(B)).                     \tag{1}
$$
Then some normalized positive bilinear form on $A\times B$ and two binary measurements of total $1_B$ steer $A$. There is **no dimension bound on $B$**. In particular the result applies to infinite-dimensional measured state spaces of bounded asymmetry without central symmetry or homogeneity assumptions. The same conclusion holds when $A^*_+$ has a nonsimplicial finite-dimensional face or contains a finite-dimensional nonsimplicial cone as a positive linear retract, by the receiving-side argument of [Cao, Section 6.3](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md).

Condition (1) means exactly that $K$ has a relative interior point in the dual norm on the mass-one hyperplane. In one direction the uniform bound permits extrapolation a fixed distance from $t$ away from each $p$ if $a<1$. In the other, the ball of radius $r$ in that hyperplane permits extrapolation by a factor smaller than $r/2$ since the diameter is at most two. To see the ball assertion in the first direction, $K-K$ contains the unit ball in the mass-zero space by the base norm formula. Equivalently, separation from the weak-star compact convex hull of $K\cup(-K)$ shows that hull is the dual unit ball. Thus $t+a(p-q)$ is a state for all $p,q\in K$.

We use [Cao's preceding solution #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106), cited below as C with [fixed text](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md). C proves the finite-dimensional theorem and addresses several other cases, including centrally symmetric infinite-dimensional measured state spaces. We use C's finite kite lemma, crossing identities and contact approach. The new steps are uniform rigidity for approximate contacts without extreme rays, a bound on the number of clusters, and a penalized quotient argument that handles nonclosed projected cones. For the contact estimate we use [Umekawa, Ono and Wen, Lemma 4.6(ii)](https://arxiv.org/html/2612.45218v1) as in C. The unrestricted question remains open here.

## 1. Approximate contacts

Suppose no allowed experiment steers $A$. All positive bilinear forms can then be used unnormalized. Choose $\tau\in K$ maximizing
$$
       \lambda=\inf\{\tau(e):e\in B_+,\ \|e\|=1\}.
$$
The infimum is upper semicontinuous, so the maximum is attained by weak-star compactness. We have $\lambda>0$ by (1), and $\tau\ge\lambda p$ for all $p\in K$ by the order-unit norm formula. A contact sequence consists of positive $e$ of norm one with $\tau(e)\to\lambda$. All unindexed limits below refer to a sequence or a subsequence. Call $p\in K$ a peak if $p(e)=1$ and an approximate peak if $p(e)\to1$.

**Peak rigidity.** For a contact sequence the norm distance between any two approximate peaks $p,q$ tends to zero. Otherwise pass to a subsequence and choose effects $f$ for which $(p-q)(f)$ is bounded below by a positive constant. Put
$$
 \rho=\lambda(p+q)/2,\quad \sigma=\tau-\rho,\quad \eta=\lambda(p-q)/2.
$$
Both $\rho,\sigma$ dominate $\pm\eta$, and $\rho(1-e)+\sigma(e)\to0$. Pass to a subsequence with $4\eta(f)\to u>0$. We have $4\eta(f)\le1$ since each of the two dominating functionals has mass at least $2\eta(f)$.

For clarity, take fixed $v\ge0$ in $A^*$ and $-v\le w\le v$. For every fixed positive split $v=a+b$ use the four maps of C, Section 5,
$$
      z\mapsto \rho(z)a+\sigma(z)b\pm\eta(z)w,
$$
and their versions with $\rho,\sigma$ interchanged. They are positive by domination. Sum their refinements for $e,f$, swapping rows on interchange and columns for the minus signs, and divide by two. Row sums tend to $a,b$, and the columns to $(v\pm uw)/2$. Entries are bounded by their total $v$ so a subsequence gives exact joint refinability of these limits. For any $\ell\in A$, define $F(v)=\max_{-v\le h\le v}h(\ell)$. The row differences in the two columns give
$$
    (a-b)(\ell)\le [F(v+uw)+F(v-uw)]/2.
$$
Maximizing over splits puts $F(v)$ on the left, contrary to the strict midpoint deficit for a suitable $\ell,v,w$ from UOW Lemma 4.6(ii). This proves rigidity. It uses only measurements at the prescribed unit.

## 2. Crossings

We record an approximate version of C, Sections 3 and 4. Write $y_i\in B^*_+$ for two splits of a common total $\nu$,
$$
 y_0+y_1=y_2+y_3=\nu,\qquad
 y_0(1-e)+y_1(e)+y_2(1-f)+y_3(f)\longrightarrow0,              \tag{2}
$$
where $e,f$ are effects. If $y_2$ is bounded and $y_0(f)$ bounded, then
$$
                     y_2(e)-y_0(f)\longrightarrow0 .          \tag{3}
$$
We include details since one use below allows $\nu(1)\to\infty$ and $y_0(f)$ merely tends to zero.

For $a_i\in A_+$ and $x_i\in A^*_+$ with $a_0+a_1=a_2+a_3=P$, $x_0+x_1=x_2+x_3=H$, $x_i(a_i)=0$, use C's tensor and crossed positive form
$$
 W=a_1\otimes1+(a_2-a_1)\otimes e+(a_3-a_1)\otimes f,
\quad T=x_0\otimes y_2-x_2\otimes y_2+x_2\otimes y_0+x_1\otimes y_1.
$$
Positivity follows by evaluating on the square of coordinates $(y_0(z),y_2(z))/\nu(z)$ for positive $z$ of positive $\nu$-mass. The four corner values after division by $\nu(z)$ are $x_0,x_2,x_3,x_1$ in order $11,10,01,00$. A zero mass contributes zero. No steering implies $T(W)\ge0$ since the joint entries evaluate on the corresponding $a_i$. By C's expansion, with errors bounded by a fixed multiple of the left side of (2),
$$
   T(W)=(x_2(a_1)-x_0(a_3))(y_2(e)-y_0(f))+o(1).
$$
Interchanging the two pairs in both lists flips the sign, so $T(W)\to0$. All four nonnegative evaluations tend to zero.

Take C's Lemma 2(1) on the dual cone as in C, Section 3, so the zero face of $a_0$ is the ray through $x_0$ and $x_0(a_2),x_0(a_3)>0$. The first column equals $y_0(f)x_0+y_1(f)x_3+o(1)$ and is bounded by our hypotheses. The first row is $y_2(e)x_0+y_3(e)x_2+o(1)$. The $11$ entry is bounded and every subsequential limit is a multiple of $x_0$. The first column evaluated at $a_3$ and the first row at $a_2$ determine the same multiple in the limit, proving (3).

**Determinism at contacts.** Suppose now $\nu$ is bounded, $e$ a contact sequence, $y_0=t p$ with $p$ a peak and $t$ bounded away from zero. Then
$$
                     \min(f(p),1-f(p))\to0,                    \tag{4}
$$
where $f(p)$ denotes $p(f)$. Assume instead, taking subsequences, that $t\to t_*>0$ and $p(f)\to s\in(0,1)$.

Use C's ordinary kite data on $A_+$, so $H$ is strictly positive and at most one $x_i$ vanishes at any nonzero positive element. In the norm on $A\otimes B$ given by a fixed basis of $A$ and the norm of each coefficient in $B$, $W$ is a limit of sums of positive products. Otherwise separation gives a continuous positive bilinear form negative on $W$. For each index choose an approximant within $o(1)$,
$$
                W=\sum_j u_j\otimes v_j+o(1),\quad H(u_j)=1,
               \quad u_j,v_j\ge0.
$$
Here and below the kite is fixed while taking limits. The norm of $\sum_j v_j$ stays bounded by $H(P)+o(1)$ by testing all states on the four corners of $W$. Since $T$ is bounded and $T(W)\to0$, we have $\sum_j T(u_j,v_j)\to0$. For $\nu(v_j)>0$ assign $v_j$ to a nearest corner of its normalized pair of coordinates. The sum, weighted by $\nu(v_j)$, of distances to these corners tends to zero. Indeed on the compact base $H(u)=1$ the normalized nonnegative affine evaluation can vanish only at a corner, so away from the corners it has a uniform positive minimum. The total weight is bounded. Assign zero-mass terms arbitrarily.

For one fixed kite select the sum $b$ of the factors assigned to either $11$ or $10$, choosing the one group with larger $y_0$-mass. This mass is bounded below along the sequence since
$$
 ({\rm id}\otimes y_0)W=t[p(f)a_0+(1-p(f))a_2].
$$
Indeed applying $H$ gives a positive lower bound and the other two groups contribute $o(1)$ to $y_0$. Thus $b$ is bounded, $y_1(b)\to0$, and $y_2(b)$ is within $o(1)$ of $0$ or $y_0(b)$. In view of (3), $|y_2(b)-p(b)y_2(e)|$ is bounded below.

Use this same $b$ for **every** fixed kite. For $h>0$ replace $e$ by $(e+hb)/\|e+hb\|$. Along any sequence $h\to0$ the denominator is $1+h p(b)+o(h)$ by peak rigidity applied to maximizers of $e+hb$. For a fixed kite choose $h\to0$ slowly enough that $T(W)/h\to0$ for both sign choices. The derivative calculation of C, Lemma 3 now gives
$$
 0\le \pm(x_2(a_1)-x_0(a_3))(y_2(b)-p(b)y_2(e))+o(1).
$$
Indeed the first-order increment $b-p(b)e$ is killed by $y_0$ and has $y_1$ evaluation tending to zero. Thus the first factor is zero for every kite.

Apply C's Lemma 2(2). It supplies kites with $H(P)=1$ and linear $g$ with $g(a_1)=g(a_3)=0$, $g(a_0)=g(a_2)=1$, $g\ge-\epsilon H$ on $A_+$, $\epsilon\to0$. Contracting the approximants with $g$ recovers $e$ to norm error $o(1)$ for each fixed kite. Drop negative coefficients at norm cost at most $\epsilon(1+o(1))$ and group the rest by the second bit of the assigned corner. For each fixed kite the weighted distance estimate gives $y_2(b_2)+y_3(b_3)\to0$, where $b_2$ groups the terms with second bit zero and $b_3$ the others. A diagonal choice, taking successive kites sufficiently slowly, gives positive $b_2,b_3$ with
$$
 \|e-b_2-b_3\|\to0,\qquad y_2(b_2)+y_3(b_3)\to0 .
$$
This only uses approximate positivity of $g$. No extreme ray of the measured cone is required.

Since $\tau(b_i)\ge\lambda\|b_i\|$ and $\tau(e)\to\lambda$, the sum of the norms tends to one. Also $p(b_i)-\|b_i\|\to0$. Pass to a subsequence where one piece has norm bounded below. Its normalization $e'$ satisfies $p(e')\to1$ and $y_1(e')\to0$. Apply (3) with $e'$ in place of $e$. We get $y_2(e')\to t_*s$ and $y_3(e')\to t_*(1-s)$, contradicting the vanishing for that piece. This proves (4).

## 3. Finitely many clusters

For each integer $n$ large there is a finite convex combination $h$ of positive elements of norm one with $h\le(\lambda+n^{-2})1$. Indeed the open sets $p(e)<\lambda+n^{-2}$ for the normalized positive elements cover $K$. Take a finite subcover and apply finite-dimensional convex separation to the compact convex image of $K$ under their simultaneous evaluations and the closed orthant with every coordinate at least $\lambda+n^{-2}$. The separating normal has nonnegative coefficients that can be scaled to sum to one.

Discard summands with $\tau(e)>\lambda+1/n$. Their combined weight is at most $1/n$. Since the positive slack $(\lambda+n^{-2})1-h$ has $\tau$-value at most $n^{-2}$, its norm is at most $1/(\lambda n^2)$. After rescaling the remaining weights we therefore have
$$
                \sum_j w_j e_j=1+o(1),\qquad
                \sum_j w_j\longrightarrow1/\lambda ,
$$
in norm, with all contacts uniform in $j$. Choose peaks $p_j$ for these effects. Uniformly over every pair of indices, $p_i(e_j)$ approaches the set $\{0,1\}$. Otherwise the offending sequences contradict (4) with total $\tau$, $y_0=\lambda p_i$, $y_2=\lambda p_j$, $e=e_i,f=e_j$. When $p_i(e_j)>1/2$, peak rigidity forces $\|p_i-p_j\|\to0$ uniformly. In the other case the distance is at least $1-o(1)$ by evaluation on $e_j$. Thus for large $n$ the first relation is an equivalence by the triangle inequality. Each class has total weight $1+o(1)$ uniformly, by evaluating the approximate identity at its representative. After taking a subsequence the number of classes is a fixed integer $k=1/\lambda$.

Retain one peak $p_i$ and one contact $e_i$ from each class, $1\le i\le k$, so $p_j(e_i)=\delta_{ij}+o(1)$. All contacts of a class have peaks within $o(1)$ of its representative. For any $x\in K$, **some original contact** has $x(e)\ge\lambda-o(1)$. We may change its class representative to that peak and contact when evaluating this inequality. In the quotient below, whenever the span of the representatives is already fixed, we instead use the nearby peak and explicitly correct the small error.

## 4. A penalized quotient

If $B^*$ has dimension at most $k$, the invertible approximate identity matrix just obtained forces dimension $k$. Then $K$ is a simplex. Indeed pass to limits of the $k$ representatives and the $k$ grouped effects $\sum_{j\text{ in class }i}w_j e_j$ in finite dimensions. The latter sum to the unit and take the identity matrix of values on the limiting peaks, hence give barycentric coordinates. This contradicts nonclassicality.

Otherwise keep the representatives and write $J=\operatorname{span}\{p_1,\dots,p_k\}$. For $h\in B$ vanishing on $J$ write $M(h)=\max_K h$ and, when $M(h)=1$, put $m(h)=-\min_K h\ge0$. The infimum $r$ of $m(h)$ for such $h$ with $M(h)=1$ lies in $[0,1]$ by sign and scale. Here $J,r$ may depend on $n$.

**Case I.** After passing to a subsequence, $r$ stays bounded below by a positive constant. In the weak-star quotient by $J$ with projection $\pi$, we have $-r\pi K\subset\pi K$ by support-function comparison. The quotient is Hausdorff since $J$ is finite dimensional, and its continuous functionals are precisely the elements of $B$ vanishing on $J$. For example $-r\min_K h\le\max_K h$ follows by applying the infimum to $-h$ after normalization.

Choose $h$ with $M(h)=1$, $m=m(h)=r+o(1)$ and a maximizing state $x$. Some $v\in K$ satisfies $\pi v=-r\pi x$. Set $f=(h+m1)/(1+m)$ and $\nu=(rx+v)/(1+r)$. Then $x(f)=1$, $v(f)\to0$, and $p_i(f)=m/(1+m)$ is bounded away from zero and one. Write $\nu=\sum t_i p_i$. The coefficients are bounded and $t_i\ge-o(1)$ by the approximate identity matrix and $\nu(e_i)\ge0$. Replace each negative coefficient by zero and add the corresponding positive correction to the split into $x,v$, putting the correction into its second term. For some $i$, $t_i$ stays bounded below along a subsequence. We have (2) with first split $t_i p_i$ and the other nonnegative terms, second split $rx/(1+r)$ and the corrected residual, and $e=e_i$. This contradicts (4).

**Case II.** Pass to a subsequence on which $r\to0$. For each fixed $L\ge1$ put
$$
 \gamma_L=\inf_{h|_J=0,\ M(h)=1}\{\tau(h)+L m(h)\}.
$$
We have $\gamma_L\ge\lambda$ since $\tau\ge\lambda x$ at a maximizing state $x$ and $\tau(h)\ge\lambda-(1-\lambda)m(h)$. Also $\gamma_L\le1+Lr$. By diagonal subsequence extraction for $L=2^j$, $j\ge0$, the limits of these quantities exist and form an increasing sequence bounded by one. Choose $L=2^j\to\infty$ sufficiently slowly that
$$
 \gamma_L\le1+o(1),\qquad\gamma_L-\gamma_{L/2}\to0 .
$$
Take $h$ within $o(1)$ of the infimum for $L$. Then $(L/2)m(h)\le\gamma_L-\gamma_{L/2}+o(1)$, so $Lm(h)\to0$. Let $x$ maximize $h$, $m=m(h)$ and $f=(h+m1)/(1+m)$.

There is a positive $\xi$ of mass at most $L$ with
$$
                 \gamma_L x+\xi=\tau+\sum_i a_i p_i .           \tag{5}
$$
Indeed in the quotient $\pi(\tau-\gamma_L x)$ belongs to $L\pi\operatorname{conv}(\{0\}\cup K)$ by compact convex separation. For any functional $l$ vanishing on $J$ we need
$\tau(l)-\gamma_L x(l)\ge L\min_K l$. For positive maximum normalize and use the defining infimum. If the maximum is zero, use $x(l)\le0$ and $L\ge1$. This proves (5) and avoids assuming closedness of the cone over the projection. Evaluating (5) on $h$ gives
$$
 0\le(1+m)\xi(f)=\tau(h)-\gamma_L+m\,\xi(1)\le o(1).
$$
Also $\sum_i|a_i|=O(1+L)$ by the uniformly invertible evaluation matrix.

In choosing $L$ slowly, additionally ensure that $L$ times the maximum peak distance within classes, the maximum off-class contact evaluation and the maximum $\tau(e_j)-\lambda$ all tend to zero. Find an original contact $e$ with $x(e)\ge\lambda-o(1)$ and let $p$ be its peak in class $i$. Write $a_j=a_j^+-a_j^-$ and put
$$
 y_2=\gamma_L x,\quad y_3=\xi+\sum_j a_j^- p_j,\qquad
 y_0=(\lambda+a_i^+)p_i,\quad
 y_1=\tau-\lambda p_i+\sum_{j\ne i} a_j^+ p_j.
$$
These are positive with equal totals, and (2) holds. Indeed $p_i(e)=1-o(1/L)$ and $\tau(e)-\lambda p_i(e)\to0$. The evaluation on $f$ of every $p_j$ is $m/(1+m)=o(1/L)$. Hence $y_0(f)\to0$ and $y_3(f)\to0$, whereas $y_2(e)\ge\lambda(\lambda-o(1))$. This contradicts (3). Both cases are impossible, proving the theorem.
