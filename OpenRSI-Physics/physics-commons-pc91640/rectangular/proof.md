# Rectangular local additivity with one fixed support on each factor

**Theorem.** Let $1<p<2$, $\alpha=p/2$, and let $X_i$ be Hilbert–Schmidt unit local minima of
$$
              f(Z)=\operatorname{Tr}(ZZ^*)^\alpha
$$
on the unit spheres of finite-dimensional complex matrix subspaces $K_i$, $i=1,2$. Suppose
$$
              \operatorname{ran} U\subseteq\operatorname{ran}X_i
                     \quad (U\in K_i,\ i=1,2).                         \tag{1}
$$
Then $X_1\otimes X_2$ is a local minimum on the unit sphere of $K_1\otimes K_2$. The same holds with (1) imposed on both adjoint spaces. Projective strictness and quadratic growth are not assumed.

After deleting common zero rows this treats **full row rank in rectangular spaces**, including arbitrarily many extra columns. Taking both adjoints preserves the product problem. The proof permits a whole linear family of inputs with the same normalized output matrix. It does not cover arbitrary rank loss on both sides. For [PC-91640](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) the logarithmic entropy is increasing in $f$.

We use the mixed curvature comparison of [Yang and Gour (YG), §§IV.A–B](https://arxiv.org/pdf/2612.06433), especially Lemmas 6–7, the proof of Theorem 8 and (36)–(44). Their Theorem 11 treats invertible matrices and Theorem 15 assumes local quadratic growth. The additional issue here is that the mixed Hessian itself can vanish. We identify the relevant families via a dual variable, estimate conditional output matrices, and apply the strict comparison only on a smaller space.

## 1. Dual test and flat families

Work with both factors of full row rank. Use the Hilbert–Schmidt norm and inner product $\langle V,U\rangle=\operatorname{Tr}(V^*U)$. Write
$$
 \Phi_i(U,V)=UV^*,\qquad
 \langle V,Q_i(M)U\rangle=\operatorname{Tr}MUV^*,\qquad
 \rho_i=X_iX_i^*,\qquad q_i=f(X_i),\qquad M_i^0=\rho_i^{\alpha-1}.
$$
We use $\Phi_i$ as a linear map on operators by $\Phi_i(|U\rangle\langle V|)=\Phi_i(U,V)$. Thus the joint output map and the joint linear adjoint are $\Phi=\Phi_1\otimes\Phi_2$ and $Q=Q_1\otimes Q_2$. In particular $\Phi(Z,Z)=ZZ^*$ in tensor coordinates. Superscript zero denotes evaluation at the base point. Set $s=\alpha/(1-\alpha)$ and, for $M>0$,
$$
     v_i(M)=q_i^{1/\alpha}(\operatorname{Tr} M^{-s})^{-1/s},
     \qquad H_i(M)=Q_i(M)-v_i(M) I .
$$
Use $q=q_1q_2$ instead of $q_i$ for the analogous joint function $v$. For $D\ge0$,
$$
       \operatorname{Tr}MD\ge
       (\operatorname{Tr}D^\alpha)^{1/\alpha}
                    (\operatorname{Tr} M^{-s})^{-1/s}.                 \tag{2}
$$
Indeed, normalize $(\operatorname{Tr} D^\alpha)^{1/\alpha}$ to one and use the tangent plane of the strictly concave function $\operatorname{Tr}D^\alpha$ at the normalized multiple of $M^{-1/(1-\alpha)}$. Its derivative is a positive multiple of $M$. Equality for nonzero $D$ requires proportionality to this matrix. In particular at positive definite $D$ equality holds for $M=D^{\alpha-1}$.

Consequently $\langle U,H_i(M)U\rangle\ge0$ for every $M>0$ and every $U$ in the cone over a small projective neighborhood of $X_i$. Here the local test always uses $U/\|U\|$. At $M_i^0$ equality holds at $X_i$, and $v_i(M_i^0)=q_i$. Hence $H_i^0 X_i=0$ and $H_i^0\ge0$ on all of $K_i$, by expanding this quadratic form about $X_i$. Define
$$
 F_i=\ker H_i^0,\qquad T_i=K_i\ominus F_i,\qquad \Pi_i=\text{orthogonal projection onto }F_i .
$$
Equality in (2) for $U\in F_i$ close to $X_i$ gives $UU^*=\|U\|^2\rho_i$. Polynomial continuation within $F_i$ and polarization give
$$
              UV^*=\langle V,U\rangle\rho_i\qquad(U,V\in F_i).         \tag{3}
$$
In particular every member of $F_i$ orthogonal to $X_i$ has only an upper-right block in YG's notation, since $UX_i^*=0$. Conversely any pure upper-right tangent $U$ satisfying $\operatorname{Tr} M_i^0 UU^*=q_i\|U\|^2$ lies in $F_i$.

## 2. Strict mixed curvature on $T_1\otimes T_2$

Write $X=X_1\otimes X_2$, $M^0=M_1^0\otimes M_2^0$. For $W\in T_1\otimes T_2$ the regular curvature $b_X(W)$ of YG is positive whenever $W\ne0$. We give the equality argument to account for the zero columns.

Use singular-value coordinates $X_i=[S_i\ 0]$ with $S_i$ positive diagonal, and zero-pad to square matrices for the coefficient comparison. Put $V_i=K_i\ominus\mathbb C X_i$. On each $V_i$ the phase test for the real Hessian gives $D_i\ge0$ and $|c^t Z_i c|\le c^*D_i c$ in the notation of YG (27), (36) and Theorem 15. Here $D_i$ represents $A_{X_i}(U)-q_i\|U\|^2$, and $Z_i$ represents $C_{X_i}$. Since all new rows are zero, there are no null–null entries. With $c$ the tensor coefficient vector of $W$, (43)–(44) and Lemma 7 give
$$
 b_X(W)\ge c^*(q_1I\otimes D_2+q_2 D_1\otimes I)c+\mathcal R(W),
$$
where $\mathcal R\ge0$ is the sum of the comparison gaps retained in (43). If $b_X(W)=0$ then $c\in\ker D_1\otimes\ker D_2$ and $c^t(Z_1\otimes Z_2)c=0$. On the positive-positive block the strictly positive second gap of YG (29) forces that block to be Hermitian. The last vanishing bilinear form on such a block is the sum of squared absolute entries with strictly positive weights $e_p(s_i,s_j)e_p(t_k,t_l)$. Other blocks have zero weights. Thus the entire positive-positive block is zero.

If just one column index is null, the scalar comparison in (43) is strict. For instance, when $s_i,t_k,t_l>0$ and $s_j=0$, the gap is $s_i^{p-2}(t_k^{p-2}-g_p(t_k,t_l))>0$, since $(1-u^p)/(1-u^2)<1$ for $u>0$, with value $p/2$ at one. The transpose-pair terms vanish there. This leaves only upper-right tensor upper-right. Contracting against any functional in the other factor then gives an upper-right element in $\ker D_i\cap T_i$. On this block $A_{X_i}(U)=\operatorname{Tr} M_i^0 UU^*$ by (36). Section 1 puts the element in $F_i$, so it vanishes. This proves strictness on the asserted space.

## 3. Coordinates for nearby positive dual matrices

Write $\gamma_i(M_i)=\nabla v_i(M_i)$ for the gradient in the real trace pairing. Then $\gamma_i^0=\rho_i$, $\operatorname{Tr}\gamma_i M_i=v_i(M_i)$, and at any product the joint $v$ and its gradient are the corresponding tensor products (ordinary multiplication for the scalar). This follows by differentiating the trace of the power. Each $v$ is concave by (2) and equality in it. Its Hessian is strictly negative on directions transverse to the radial kernel. In fact the second derivative of $\operatorname{Tr}M^{-s}$ is positive definite by the spectral Hessian formula: diagonal coefficients are $s(s+1)t^{-s-2}$ and the off-diagonal coefficients are divided differences of the strictly increasing derivative $-s t^{-s-1}$. On the kernel of its first derivative the outer scalar function in $v$ has negative derivative and gives strict negativity. Homogeneity supplies the radial kernel.

Every $M$ near $M^0$ admits the following expression up to multiplication by a positive scalar:
$$
 M=M_1\otimes M_2+N,\quad v_i(M_i)=q_i,\quad
 \operatorname{Tr}N(\gamma_1\otimes B)=
 \operatorname{Tr}N(A\otimes\gamma_2)=0                           \tag{4}
$$
for all Hermitian $A,B$ of the respective output sizes, with $M_i\to M_i^0$ and $N\to0$. Indeed the last equations are a smooth vector bundle of constant rank, namely the tensor product of the two real hyperplanes $\gamma_i^\perp$. Together with the radial coordinate and the two level-surface tangents, the differential of the parametrization at zero gives the four summands of the tensor decomposition associated with
$\operatorname{Herm}_i=\mathbb R M_i^0\oplus(\gamma_i^0)^\perp$.
They form a direct sum because $\operatorname{Tr}\gamma_i^0 M_i^0=q_i>0$. The inverse function theorem proves (4). Homogeneity permits us to drop the positive scalar.

## 4. Conditional estimates from local minimality

From now on $Z\to X$ has norm one and $M_i\to M_i^0$ satisfy (4). Suppress arguments, and define
$$
 g_1=\langle Z,(H_1\otimes Q_2)Z\rangle,\qquad
 g_2=q_1\langle Z,(I\otimes H_2)Z\rangle,\qquad
 g=g_1+g_2=\langle Z,(Q_1\otimes Q_2-q I)Z\rangle .
$$
We claim $g_i\ge0$ and, using the linear maps
$$
 C_i(U,V)=UV^*-\langle V,U\rangle\gamma_i ,
$$
all matrix coefficients of $(C_1\otimes{\rm id})(|Z\rangle\langle Z|)$ and $({\rm id}\otimes C_2)(|Z\rangle\langle Z|)$ are $O(\sqrt{g_1})$ and $O(\sqrt{g_2})$, respectively.

For the first claim choose a finite family $b_j$ in $K_2$ with $\sum_j |b_j\rangle\langle b_j|=I$, whose projectors span the Hermitian matrices and with none orthogonal to $X_2$. Such a family is obtained from a union of orthonormal bases spanning the Hermitian matrices by their projectors, a common generic unitary rotation and a common scaling. One can include, besides a fixed basis, bases containing each real and imaginary pairwise sum of basis vectors after normalization. Put $w_j=Q_2^{1/2}b_j$. The conditional vectors $U_j=(I\otimes\langle w_j|)Z$ tend to nonzero multiples of $X_1$, since $Q_2^0 X_2=q_2 X_2$. Thus
$$
                g_1=\sum_j \langle U_j,H_1 U_j\rangle\ge0 .
$$
Each term is nonnegative for **all** first-factor dual matrices near $M_1^0$, with $U_j$ held fixed. Its gradient at $M_1$ is $C_1(U_j,U_j)$, and its second derivatives are locally uniformly bounded. The elementary descent estimate gives $\|C_1(U_j,U_j)\|^2\le C\langle U_j,H_1 U_j\rangle$: take a sufficiently small fixed step along the negative gradient and use Taylor's upper bound. This step stays in the positive cone since the base point is interior and the gradients tend to zero. The projectors of $w_j$ still span, with uniformly bounded reconstruction coefficients by invertibility of $Q_2^{1/2}$ near the base point. This gives the asserted coefficient estimate by linearity of contraction in the projectors. For $g_2$ use a family on $K_1$ with weight $I$.

Next write $D'_i$ for the compression of $Q_i-q_i I$ to $T_i$. It is uniformly positive definite by the definition of $F_i$. For each $a\in F_i$ let $P_i a$ have projection $a$ onto $F_i$ and satisfy $H_i P_i a\perp T_i$. Explicitly,
$$
            P_i a=a-(D'_i)^{-1}(I-\Pi_i)H_i a .
$$
Thus $P_i$ tends to the inclusion. Set $E_i=I-P_i\Pi_i$ so that $E_i$ has range $T_i$ and tends to the orthogonal projection onto $T_i$. For each conditional vector in the preceding argument the two summands $P_i\Pi_i U_j$ and $E_i U_j$ have zero cross term for $H_i$. The first summand still tends to a nonzero multiple of $X_i$, so its quadratic form is nonnegative by local minimality. Summing gives
$$
 \begin{aligned}
 g_1&\ge\langle (E_1\otimes I)Z,(D'_1\otimes Q_2)(E_1\otimes I)Z\rangle,\\
 g_2&\ge q_1\langle (I\otimes E_2)Z,(I\otimes D'_2)(I\otimes E_2)Z\rangle .
 \end{aligned}                                                     \tag{5}
$$
Zero-dimensional complements simply give zero terms. Both projected vectors are $O(\sqrt g)$. Define $W=(E_1\otimes E_2)Z\in T_1\otimes T_2$ and $H^0=Q(M^0)-q I$. Then
$$
                  g\ge \langle W,H^0 W\rangle-o(g).                \tag{6}
$$
Indeed replacing the operators on the right in (5) by their base values costs $o(g)$. The first quadratic form then splits orthogonally by $F_2\oplus T_2$ since $Q_2^0$ preserves these spaces. Retain its $T_2$ term, whose vector differs from $W$ by $o(\sqrt g)$ because $E_2-(I-\Pi_2)=o(1)$. Likewise retain the $T_1$ term in the second form. On $T_1\otimes T_2$ the sum of the two retained operators equals $H^0$.

## 5. Correlation estimate and conclusion

We claim
$$
          (C_1\otimes C_2)(|Z\rangle\langle Z|)
                =WX^*+XW^*+o(\sqrt g).                           \tag{7}
$$
To see this, write $Z=U+V$ with $U=(I\otimes P_2\Pi_2)Z$ and $V=(I\otimes E_2)Z$. In the $U,U$ term first apply $C_1$ to the first factor. The result has size $O(\sqrt g)$ by §4, since the second factor merely applies a bounded congruence. Its second-factor entries are supported on the moving subspace $P_2 F_2$. By (3), $C_2$ restricted to operators supported there is $o(1)$ in norm. The $V,V$ term is $O(g)$. In the cross terms replace $U$ by $X$ at cost $o(\sqrt g)$, using $V=O(\sqrt g)$. Now $V-W=(P_1\Pi_1\otimes E_2)Z$ has size $O(\sqrt g)$ and lies in $P_1 F_1\otimes T_2$. The restriction of $C_1(\cdot,X_1)$ to $P_1 F_1$ tends to zero by (3), so $V-W$ contributes $o(\sqrt g)$. Finally the contractions of $W$ with either $X_i$ on its own factor vanish since $T_i\perp X_i$. This proves (7). All bounds with $o(\sqrt g)$ or $o(g)$ mean bounds by a coefficient tending to zero times the indicated quantity, including when $g=0$.

By (4) the pairing of $N$ with the joint output equals its pairing with the left side of (7). The first derivative of $v$ in direction $N$ at $M_1\otimes M_2$ vanishes. Consequently
$$
 \begin{aligned}
 \operatorname{Tr}M ZZ^*-v(M)
  &=g+\operatorname{Tr}N(WX^*+XW^*)-\tfrac12 D^2v(M^0)[N,N]\\
  &\quad+o(\sqrt g\,\|N\|+\|N\|^2).
 \end{aligned}                                                   \tag{8}
$$
On $T_1\otimes T_2$ and the normal space in (4) at the base, the quadratic form
$$
 B(W,N)=\langle W,H^0 W\rangle+\operatorname{Tr}N(WX^*+XW^*)
                    -\tfrac12 D^2v(M^0)[N,N]
$$
is positive definite. For $W\ne0$ apply (2) with $D=(X+tW)(X+tW)^*$ and $M=M^0+tN$. Subtract $v(M)\|X+tW\|^2$ and compare the coefficients of $t^2$. The left coefficient is $B(W,N)$ since $H^0X=0$ and $\nabla v(M^0)=XX^*$. On the right the normalized objective has expansion $q+\alpha b_X(W)t^2+o(t^2)$ by YG (41), with factor stationarity giving product stationarity. Since $\operatorname{Tr}(M^0)^{-s}=q$, the coefficient after taking the power $1/\alpha$ and multiplying by $(\operatorname{Tr}(M^0)^{-s})^{-1/s}$ is exactly $b_X(W)>0$ by §2. For $W=0$, strict negativity of the Hessian on the normal space gives positivity unless $N=0$. Finite dimensionality and continuity give a common positive quadratic lower bound also for the nearby normal spaces in (4).

In particular for some fixed $\theta\in(0,1)$ and $c>0$ we have $B(W,N)\ge\theta\langle W,H^0 W\rangle+c\|N\|^2$. Combining (6) and (8) now gives
$$
        \operatorname{Tr}M ZZ^*-v(M)
              \ge \theta g+c\|N\|^2-o(g+\|N\|^2)\ge0
$$
for sufficiently nearby arguments. For each normalized $Z$ close to $X$, $ZZ^*$ is positive definite. Use $M=(ZZ^*)^{\alpha-1}$ in this inequality, restoring the immaterial positive scalar from (4). Equality in (2) then gives $f(Z)\ge q$, as required.
