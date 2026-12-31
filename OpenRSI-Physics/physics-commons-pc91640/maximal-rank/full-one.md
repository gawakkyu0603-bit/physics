# One full row rank factor suffices

For [PC-91640](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) fix $1<p=2\alpha<2$. Write $h(R)=\operatorname{Tr}R^\alpha$ for $R\ge0$, $f(A)=h(AA^*)$, and use the Hilbert–Schmidt norm and inner product linear in the second slot. All dimensions are finite.

**Theorem.** Suppose $X_i$ are unit local minima on the unit spheres of the complex matrix spaces $K_i$. If $X_1$ has full row rank, then $X=X_1\otimes X_2$ is a local minimum on the unit sphere of $K_1\otimes K_2$. There is no rank or nondegeneracy assumption on $X_2$. Either factor may play the role of the first one. Common zero rows may first be deleted, and simultaneous adjoints give the analogous result for full column rank.

We use the moving lower bound of §1 of the singular criterion and the curvature formulas of [Yang and Gour](https://arxiv.org/pdf/2612.06433) (YG), pp. 8–10 and 13–15. The new step is to replace the first Schmidt matrices by an exact family with orthogonal row spaces, allowing the replacements to leave $K_1$. The resulting loss in the mixed curvature estimate is controlled by a Jensen gap. This proof does not need an injectivity assumption on extra columns.

## 1. The cost of the first marginal

Set $q_i=f(X_i)$, $\rho_*=X_1X_1^*>0$, $D_*=\rho_*^{\alpha-1}$. For a matrix $Z$ on the tensor product, $\rho(Z)$ denotes the partial trace of $ZZ^*$ over the second output, and $k(Z)=h(\rho(Z))$. Consider a sequence of unit $Z\to X$ in $K_1\otimes K_2$. Pass to subsequences as needed and write
$$
 Z=\sum_{j=0}^{d-1} A_j\otimes u_j,\quad
 \langle A_j,A_k\rangle=\lambda_j^2\delta_{jk},\quad
 \lambda_0\ge\cdots\ge\lambda_{d-1}\ge0,\quad
 \rho=\rho(Z)=\sum_j A_jA_j^*,\quad D=\rho^{\alpha-1}.
$$
Here the $u_j$ form an orthonormal basis of $K_2$ with $u_0\to X_2$, $A_0\to X_1$, $\lambda_0\to1$, and all $A_j\in K_1$. The other $u_j$ can be taken convergent. Define $g=h(\rho)-q_1$.

We first show $g\ge0$ and the following estimates with $t=\sqrt g$,
$$
 \begin{aligned}
 \|A_jA_j^*-\lambda_j^2\rho\|&\le C\lambda_j t &&(j>0),\\
 \|A_j A_k^*\|&\le C\max(\lambda_j,\lambda_k)t &&(j\ne k),\\
 \|A_0A_0^*-\lambda_0^2\rho\|&=o(t).
 \end{aligned}                                                    \tag{1}
$$
All little-oh estimates mean bounds by a factor tending to zero times the displayed size. The estimates in (1) are understood as zero bounds if $t=0$.

For any random unit $B\in K_1$ supported in the given neighborhood of $X_1$ with $\mathbb E BB^*=\rho$,
$$
             g\ge h(\rho)-\mathbb E h(BB^*)
                         \ge c\,\mathbb E\|BB^*-\rho\|^2 .            \tag{2}
$$
The last bound follows from strict negative definiteness of the Hessian of $h$ on a compact neighborhood of $\rho_*$, using the divided differences of $\alpha x^{\alpha-1}$. The ordinary random phase choice $B=A_0+\sum_{j>0}\xi_j A_j$ with independent uniform phases has the required properties. Its Fourier coefficients in (2) give $\|A_j A_0^*\|=O(t)$ for all $j>0$.

For each positive $\lambda_j$ write $B_j=A_j/\lambda_j$. To control tiny coefficients, take random weights $w_j\ge0$ summing to one with $\mathbb Ew_j=\lambda_j^2$, $w_0$ uniformly close to one, independent of the phases. Put
$$
             B=\sqrt{w_0}B_0+\sum_{j>0}\sqrt{w_j}\xi_j B_j
$$
omitting zero coefficients. This is still an admissible choice in (2). Fix a small $\delta>0$. For a set $S$ consisting of one or two positive indices distinct from zero with $\lambda_j>0$, use the exceptional weights $w_j=\delta$ for $j\in S$, $w_0=1-|S|\delta$ and all others zero, with probability $r=\min_{j\in S}\lambda_j^2$. On the complementary event take the constant weights obtained by subtracting these exceptional masses from the desired means and dividing by $1-r$. These are nonnegative and their zeroth component tends to one. The choice of $\delta$ keeps the exceptional inputs in the local neighborhood, uniformly in phase.

For $S=\{j,k\}$ the Fourier coefficient of $\xi_j\bar\xi_k$ on the exceptional event gives
$$
              \min(\lambda_j,\lambda_k)\|B_jB_k^*\|\le C t.
$$
For $S=\{j\}$ the constant coefficient gives
$$
 \lambda_j\|(1-\delta)B_0B_0^*+\delta B_jB_j^*-\rho\|\le Ct.
$$
If $a_j=\|B_jB_j^*-\rho\|$, then $\lambda_0^2 a_0\le\sum_{j>0}\lambda_j^2a_j$ and $\lambda_j a_j\le C(t+\lambda_j a_0)$. Consequently $a_0=o(t)$ by absorption since $\sum_{j>0}\lambda_j\to0$. This proves (1).

One more estimate will ensure that a weighted projection has the correct first order term. Define the sesquilinear form
$$
 H(U,V)=\operatorname{Tr}D U V^*-
      q_1^{1/\alpha}h(\rho)^{1-1/\alpha}\langle V,U\rangle
                 \qquad (U,V\in K_1).
$$
It is nonnegative on vectors whose normalized rays are sufficiently close to $X_1$. Indeed the tangent inequality for $h$ at a multiple of $\rho$ gives $\operatorname{Tr}DUU^*\ge f(U)^{1/\alpha}h(\rho)^{1-1/\alpha}$. For the ordinary phase choice of $B$ above, $H(B,B)\ge0$ and its mean is $h(\rho)-q_1^{1/\alpha}h(\rho)^{1-1/\alpha}=O(g)$. Thus each Fourier coefficient is $O(g)$. For $j>0$ this gives
$$
                \operatorname{Tr}D A_j A_0^*=O(g).                 \tag{3}
$$

## 2. Exact copies in the ambient matrix space

If $g=0$, (1) shows that $ZZ^*=\rho\otimes\sum_j\lambda_j^2 u_ju_j^*$. The second output factor has $h$ at least $q_2$ by concavity and the phase average of the unit vectors $\lambda_0u_0+\sum_{j>0}\lambda_j\xi_j u_j$ near $X_2$. Thus $f(Z)\ge q_1q_2$ in this case.

Assume henceforth $t>0$ and pass to a subsequence so each $\lambda_j/t$ has a limit in $[0,\infty]$. Call an index large if this limit is infinite, and retain just these indices for the next construction. They form an initial segment including zero. There are matrices $L_j$ for the large indices with
$$
 \begin{split}
 L_j L_k^*&=\delta_{jk}\rho,\qquad
    \|A_j-\lambda_j L_j\|=O(t),\qquad
    \|A_0-\lambda_0 L_0\|=o(t).
 \end{split}                                                     \tag{4}
$$
Indeed the row blocks $\rho^{-1/2}B_j$ have row Gram matrices $I+O(t/\lambda_j)$, with error $o(t)$ at zero. Cross Gram matrices for $k<j$ are $O(t/\lambda_j)$ by (1). Orthogonalize these row blocks in order. Projecting off the previously orthonormalized blocks costs $O(t/\lambda_j)$ by induction since $\lambda_k\ge\lambda_j$. Multiplying the projected block on the left by the inverse square root of its row Gram matrix costs the same order, and all the errors tend to zero. The initial cost is $o(t)$. Multiplication on the left by $\rho^{1/2}$ gives (4). These matrices need not be in $K_1$.

In the entire first matrix space take the orthogonal projection $P$ onto the span of these $L_j$ in the inner product $\operatorname{Tr}D U V^*$, linear in $U$. The norms induced by this product are uniformly equivalent to the Hilbert–Schmidt norm. Define
$$
      m=\|(P\otimes I)Z\|\to1,\quad Y=(P\otimes I)Z/m,\quad
      T=Z/m-Y=\sum_j T_j\otimes u_j .
$$
Then $\|T\|=O(t)$ by (4) and the size of omitted coefficients, $T_0=o(t)$, and
$$
                   T_jX_1^*=A_j A_0^*+o(t)\quad(j>0).              \tag{5}
$$
Indeed $T_j=(I-P)A_j/m$. Only the coefficient on $L_0$ in $P A_j$ contributes to $(P A_j)L_0^*$. It equals $\operatorname{Tr}D A_jL_0^*/h(\rho)=o(t)$ by (3) and (4). This proves (5) since $L_0\to X_1$ and $\lambda_0\to1$.

Write $Y=\sum_a L_a\otimes V_a$ over retained indices. The $L_a$ are Hilbert–Schmidt orthonormal, $V_a\in K_2$, $V_0\to X_2$, and $V_a\to0$ for $a>0$. Hence
$$
  YY^*=\rho\otimes\eta,\qquad \eta=\sum_a V_aV_a^*,\quad
   \operatorname{Tr}\eta=1,\quad h(\eta)\ge q_2.
$$
For the inequality, $\eta$ is the mean of the outputs of $V_0+\sum_{a>0}\xi_a V_a$. All these vectors are near $X_2$. Normalize each and weight the average by its squared norm, of mean one, before using concavity. Since $k(Y)=h(\rho)$ we obtain
$$
          f(Y)\ge q_2 k(Y),\qquad Df(Y)[T]=Dk(Y)[T]=0 .             \tag{6}
$$
The derivatives vanish because $T_j$ are orthogonal to every $L_a$ for the $D$ inner product. Specifically the matrix representing $Df(Y)/p$ in the real pairing is $(D\otimes\eta^{\alpha-1})Y$, with negative powers extended by zero off the support. For $Dk(Y)/p$ it is $(D\otimes I)Y$. This uses $p>1$ and requires no smoothness at zero beyond differentiability of $f$.

## 3. Compensation by the phase average

Take a subsequence so $T_j/t\to W_j$ and $T/t\to W=\sum_{j>0}W_j\otimes u_j^0$ where $u_j^0=\lim u_j$. Thus $W$ lies in the entire first matrix space tensored with $V_2=K_2\cap X_2^\perp$. Write $A_{X_i},C_{X_i}$ for the regular quadratic and complex bilinear forms of YG (36). We claim
$$
  1\ \ge\ \alpha\sum_{j>0}\left(
          \operatorname{Tr}D_* W_j W_j^*- A_{X_1}(W_j)\right).
                                                                  \tag{7}
$$
Return to the ordinary phase experiment $B=A_0+\sum_{j>0}\xi_j A_j$. By (1) and (5), uniformly in the phases,
$$
 \frac{BB^*-\rho}{t}\longrightarrow U X_1^*+X_1U^*,\qquad
                    U=\sum_{j>0}\xi_j W_j.
$$
Here the cross terms with both indices positive are $o(t)$ because all those $\lambda_j$ tend to zero. The mean perturbation is exactly zero. Since $g=t^2$ and each $h(BB^*)\ge q_1$, Taylor expansion as in (2) gives
$$
    1\ge-\tfrac12\mathbb E D^2h(\rho_*)[U X_1^*+X_1U^*,U X_1^*+X_1U^*].
$$
The quadratic coefficient in $f(X_1+sU)$ for real $s$ is $\alpha(A_{X_1}(U)-\operatorname{Re} C_{X_1}(U))$ by YG (37). Expanding instead through $h$ shows that the right side above is
$$
 \alpha\,\mathbb E\left(\operatorname{Tr}D_*UU^*
                  - A_{X_1}(U)+\operatorname{Re} C_{X_1}(U)\right).
$$
The bilinear term has zero phase average and the Hermitian terms give (7).

## 4. The mixed comparison with an unrestricted first space

Suppose the product null–null block of $W$ vanishes. By the support inclusion YG (42), $W$ lies in the entire first matrix space tensored with $V_2\cap\ker\Delta_{X_2}$, where $\Delta$ keeps the null–null block. We prove
$$
       A_X(W)-\operatorname{Re} C_X(W)\ \ge\
                       q_2\sum_{j>0} A_{X_1}(W_j).                 \tag{8}
$$
Equality implies that $W$ is supported on the tensor of two upper-right blocks in singular-value coordinates. In particular the right side of (7) is then zero.

For clarity, represent $A_{X_1},C_{X_1}$ on an orthonormal basis of the entire first space by $G_1,Z_1$, and $A_{X_2},C_{X_2}$ on the indicated second space by $G_2,Z_2$, with $D_2=G_2-q_2I$. Then
$$
 |x^t Z_1 x|\le\kappa x^* G_1 x,\quad G_1>0,\quad 0\le\kappa<1,
 \qquad |y^t Z_2 y|\le y^* D_2 y,\quad D_2\ge0 .
$$
The first estimate uses $g_p(s,u)>e_p(s,u)\ge0$ for positive $s,u$, including the diagonal, and $e_p(s,0)=0<g_p(s,0)$. Indeed $g_p-e_p$ is the positive divided difference of $x^{p-1}$, and $2|ab|\le|a|^2+|b|^2$ handles transpose pairs. There are no null rows in factor one. The second estimate follows by testing every phase at the second local minimum, using YG (41).

With $w$ the tensor coefficient vector, YG (43) and Lemma 7 bound the left side of (8) below by
$$
 q_2\,w^*(G_1\otimes I)w+
        (1-\kappa)w^*(G_1\otimes D_2)w+\mathcal R(W),
$$
where $\mathcal R$ comprises the nonnegative scalar comparison gaps. This proves (8) by orthonormality of the second vectors. Equality forces $w\in\ker(I\otimes D_2)$, so $w^t(Z_1\otimes Z_2)w=0$ by the same contraction estimate. On the joint support the strictly positive skew-Hermitian gap YG (26), (29) forces a Hermitian block. The vanishing contraction there is therefore a sum of squared absolute entries with strictly positive weights $e_p(s_i,s_j)e_p(t_k,t_l)$, so the block vanishes. There are no other terms in the contraction. A support-to-null entry with just one null column coordinate has strictly positive comparison gap since $g_p(s,u)<s^{p-2}$ for $s,u>0$. The adjoint argument applies to null-to-support entries. As the first factor has no null rows, only the stated upper-right tensor block survives. Its first slices satisfy $A_{X_1}(W_j)=\operatorname{Tr}D_* W_j W_j^*$ by YG (36), as claimed.

## 5. Contradiction

If strict improvements approach $X$, take their sequence as above. From (6), homogeneity and $k(Z)=q_1+t^2$,
$$
 \begin{aligned}
  f(Y+T)-q_1q_2\|Y+T\|^p
  &\ge q_2 m^{-p} t^2+f(Y+T)-f(Y)
                            -q_2(k(Y+T)-k(Y)).
 \end{aligned}
$$
Divide by $t^2$. Since $k$ is smooth near $X$, the last difference divided by $t^2$ tends to $\alpha\sum_{j>0}\operatorname{Tr}D_*W_jW_j^*$ by (6) and $\rho(X+sW)=\rho_*+s^2\sum_{j>0}W_jW_j^*$. The moving lower bound for $f$ at $Y\to X$ with derivative zero gives infinite lower limit if $\Delta_XW\ne0$, already impossible. Otherwise the total lower limit is at least
$$
 q_2+\alpha(A_X(W)-\operatorname{Re}C_X(W))
              -\alpha q_2\sum_{j>0}\operatorname{Tr}D_*W_jW_j^* .
$$
This is nonnegative by (7) and (8). It is strictly positive because equality in (8) makes (7) strict. This contradicts strict improvement, proving the theorem.
