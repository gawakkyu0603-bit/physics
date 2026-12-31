# Full occupation support through degree three removes all phase exceptions

## Result and scope

Let $m\ge1$ and $L\ge3$ be integers. Order **all** occupations $\mathbf n\in\mathbb Z_{\ge0}^m$ of total number at most $L$ increasingly in lexicographic order, first mode first, as $\mathbf n_1,\ldots,\mathbf n_J$, with $J=\binom{m+L}L$. For any nonzero complex number $\zeta$, put
$$
 |\Psi\rangle=\frac{1}{\mathcal N}\sum_{j=1}^J\zeta^j|\mathbf n_j\rangle,
 \qquad \mathcal N=\left(\sum_{j=1}^J|\zeta|^{2j}\right)^{1/2}.
$$

**Theorem.** No nonzero Hermitian Gaussian generator annihilates this ket in the full Fock space. Its Gaussian orbit has real dimension $2m^2+3m+1$, including the direction of global phase. The result holds even for $\zeta=1$ and for every root of unity, without conditions on its order. The same ket has maximal orbit dimension for every subgroup in Table I of [Mamon](https://arxiv.org/pdf/2506.07995#page=3).

[Qian's solution to PC-91583](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843) answers the [original cutoff-two question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755) and treats reduced phases with consecutive values distinct. The states here include all occupations through $L$, whereas [Mamon's Eq. (J29)](https://arxiv.org/pdf/2506.07995#page=46) stops at $\min(2,L)$. Our result treats the additional cubic sector and removes the phase restriction for the enlarged support.

The companion [quadratic analysis](quadratic.md) classifies the two-photon symmetries. For a unit ratio of order $h$, set $k=\lfloor(m-1)/h\rfloor$ with $k=0$ for infinite order. Through two photons the ket stabilizer is $O(k)$. Away from the unit circle the orbit has full dimension, with residual reflections possible at only finitely many algebraic ratios for each $m$. The [initial note](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91583/proof.md) gave a different proof for the prescribed phases. The comparison with Qian and the new results here supersede its priority discussion.

## 1. A cubic criterion

In the polynomial realization write $|\mathbf n\rangle=x^{\mathbf n}/\sqrt{\prod_i n_i!}$, so creation is multiplication and annihilation is differentiation. For any finite state polynomial $P$ with nonzero constant term, take a Gaussian generator in the form of the issue, with scalar $c$, Hermitian passive matrix $A_0$, symmetric pair-creation matrix $B$ and displacement $u$. For the highest nonzero degree $r$ in $P$, the equation of degree $r+2$ in $HP=0$ gives $(x^{\mathsf T}B x)P_r=0$. Thus $B=0$ by symmetry and the integral-domain property of polynomials. The degree $r+1$ equation now gives $u=0$ in the same way. These comparisons use the full output above the cutoff. The adjoints vanish with their creation terms. The constant term then forces $c=0$, leaving $x^{\mathsf T}A_0\partial_x P=0$.

For the remaining equation we allow **any complex matrix** $A$. Suppose the linear, quadratic and cubic parts of a polynomial are
$$
 v^{\mathsf T}x,\qquad
 \tfrac12 x^{\mathsf T} M x,\qquad
 \tfrac16\sum_{i,j,k} C_{ijk}x_i x_j x_k.
$$
Assume $v_i\ne0$, and put
$$
 K_{ij}=v_{\max(i,j)},\qquad D=\mathrm{diag}(v),\qquad
 M=K+dD,\qquad d=\sqrt2-1.
$$
Let $C$ be symmetric. For $i\le j\le k$ assume
$$
 C_{ijk}=w_i v_k
 \begin{cases}
 1 & i<j<k,\\
 \sqrt2 & \text{exactly two indices equal},\\
 \sqrt6 & i=j=k,
 \end{cases}
 \qquad w_i\ne0 .
 \tag{1}
$$
The $v_i$ and $w_i$ can be chosen independently. Higher homogeneous parts are unrestricted.

We claim that if $x^{\mathsf T}A\partial_x$ kills these three parts then $A=0$. The linear and quadratic equations are
$$
 Av=0,\qquad AM+MA^{\mathsf T}=0. \tag{2}
$$
In particular $AM$ is skew-symmetric. The cubic equation at indices $i,i,j$ is
$$
 2\sum_t A_{it} C_{tij}+\sum_t A_{jt} C_{tii}=0 . \tag{3}
$$

We first prove by increasing $i$ that $A_{ji}=0$ for every $j\ge i$. In the induction step we know $A_{jt}=0$ whenever $t<i$ and $j\ge i$. The column identity
$$
 M e_i=v+\sum_{t<i}(v_i-v_t)e_t+d\,v_i e_i \tag{4}
$$
and $Av=0$ give
$$
 (AM)_{ji}=d\,v_i A_{ji}\qquad(j\ge i). \tag{5}
$$
In particular $(AM)_{ii}=0$ implies $A_{ii}=0$.

Fix $j>i$. In the first sum of (3), the terms $t\le i$ vanish. For $t>i$ we have $C_{tij}=w_i M_{tj}$, including the double at $t=j$. In the second sum, $t<i$ gives zero and $t=i$ changes a double into a triple. Explicitly, by (1), (2) and (5),
$$
 \begin{aligned}
 \sum_t A_{it} C_{tij}
 &= w_i (AM)_{ij}=-d\, w_i v_i A_{ji},\\
 \sum_t A_{jt} C_{tii}
 &= \sqrt2 w_i(Av)_j+(\sqrt6-\sqrt2)w_i v_i A_{ji}.
 \end{aligned}
$$
Using $Av=0$, equation (3) reduces to
$$
 (\sqrt6-3\sqrt2+2)\, w_i v_i A_{ji}=0.
$$
The numerical factor is positive since $(\sqrt6+2)^2=10+4\sqrt6>18$. Hence $A_{ji}=0$. The initial hypothesis is empty at $i=1$, and at the final column the diagonal argument suffices. This also covers $m=1$.

Now (5) makes $AM$ zero on and below the diagonal. Skew-symmetry gives $AM=0$ everywhere. Applying $A$ to (4) and using $Av=0$ again gives $Ae_i=0$ successively for $i=1,\ldots,m$, since $d v_i\ne0$. This proves the claim even when $M$ is singular.

## 2. Lexicographic indexing and bosonic normalization

Reverse the mode labels so $1$ denotes the last original mode. Define
$$
 p_i=\binom{i+L-1}L,\qquad q_i=\binom{i+L-2}{L-1},\qquad
 r_i=\binom{i+L-3}{L-2}.
$$
For $i\le j\le k$, the indices of the relevant occupations are
$$
 \begin{aligned}
 e_k &:\ 1+p_k,\\
 e_j+e_k &:\ 1+p_k+q_j,\\
 e_i+e_j+e_k &:\ 1+p_k+q_j+r_i .
 \end{aligned}
$$
Indeed $p_k$ words use only the lower labels. In the following block with largest occupied label $k$, removing one photon at $k$ is an order-preserving bijection to the full list on labels $1,\ldots,k$ with cutoff $L-1$. Repeat within the residual list at $j$ to obtain $r_i$. Repeated labels require no change to the count.

After the degree reduction in Section 1, let $P$ and $A_0$ be written in the reversed mode order. Set $S=\mathrm{diag}(\zeta^{-q_i})$ and $Q(x)=\mathcal N\zeta^{-1}P(Sx)$. This sets the vacuum coefficient to one. By the chain rule,
$$
 x^{\mathsf T} A\partial_x Q(x)
 =\mathcal N\zeta^{-1}
 \left[y^{\mathsf T} A_0\partial_y P(y)\right]_{y=Sx},
 \qquad A=S^{\mathsf T}A_0 S^{-\mathsf T}.
$$
This is an invertible algebraic substitution in the passive equation. When $|\zeta|\ne1$ the substitution can be nonunitary and $A$ need not be Hermitian. The criterion permits this. With
$$
 v_i=\zeta^{p_i-q_i},\qquad w_i=\zeta^{r_i-q_i},
$$
the coefficients of $Q$ in the normalized Fock basis for the three occupations above become $v_k$, $v_k$, $w_i v_k$, respectively. In a homogeneous part of degree $a$ written with a factor $1/a!$ and a symmetric tensor, the tensor entry at multiplicities $n_t$ equals the corresponding Fock coefficient times $\sqrt{\prod_t n_t!}$. Indeed there are $a!/\prod_t n_t!$ equal terms. This gives the required diagonal $\sqrt2\,v_i$ of $M$ and all three factors in (1).

The criterion gives $A=0$ and hence $A_0=0$. This proves injectivity for the full Gaussian Lie algebra. Its real dimension is $1+m^2+m(m+1)+2m$, and injectivity restricts to each smaller Lie algebra. The orbit dimension assertion follows from [Mamon, Theorem 1, Eq. (11)](https://arxiv.org/pdf/2506.07995#page=3).

## 3. Why the additional degree matters

A statement uniform in all phases and mode counts fails for cutoff two. For $\zeta=1$, $m=3$ and $L=2$, the rephased data are $v=\mathbf1$ and $M=\mathbf1\mathbf1^{\mathsf T}+d I$. Take $A$ to be $i$ times the real skew-symmetric matrix with rows $(0,1,-1),(-1,0,1),(1,-1,0)$. This is a nonzero Hermitian matrix satisfying (2), so its passive generator annihilates the entire degree-two state. The cubic coefficient in (3) forbids the same symmetry as soon as the full degree-three sector is included.
