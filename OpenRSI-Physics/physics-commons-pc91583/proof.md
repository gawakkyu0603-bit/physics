# The equally spaced Fock phases have maximal Gaussian orbit dimension

**Answer to [PC-91583, issue 15755](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755).** Yes, for every $m\ge 1$. The map $H\mapsto H|\psi_m\rangle$ has real rank $2m^2+3m+1$ in the full Fock space. We retain global phase.

This also proves [Mamon, Conjecture J1, p. 46](https://arxiv.org/pdf/2506.07995#page=46) for all four groups and every cutoff. Section 4 gives a further extension in which the superposition itself includes all occupations up to any prescribed cutoff $L\ge 2$.

**Prior result.** E. Z. Mamon, [*Orbit dimensions in linear and Gaussian quantum optics*, arXiv:2506.07995v5](https://arxiv.org/abs/2506.07995v5), Table I, Theorem 1 and Appendix J, establishes the generic maximum and exhibits another maximizing family with distinct positive quadratic coefficients in (J20). The equal-phase-spacing family (J29) appears as a conjecture. We use the same highest-degree reduction as in (J21)–(J22). The key new step is to combine the one- and two-photon coefficients by a column induction, using a strict norm inequality that requires no information on singular-value multiplicities.

## 1. A criterion for the first two photon sectors

Use the polynomial realization
$$
|\mathbf n\rangle\ \longleftrightarrow\
\frac{x^{\mathbf n}}{\sqrt{\prod_j n_j!}},\qquad
a_j^\dagger=x_j,\qquad a_j=\partial_{x_j}.
$$
These identities follow from the normalized Fock ladder coefficients. Permuting and rephasing the variables amounts to a unitary change of modes. This change preserves the class of generators in the question and acts invertibly on it. We may also scale the state by any nonzero scalar.

Suppose that in some such coordinates a finite polynomial state of degree $L\ge 2$ has the form
$$
P=1+v^{\mathsf T}x+\tfrac12 x^{\mathsf T}M x+\text{terms of degrees greater than two},
$$
where $|v_j|=1$, $v_j\ne v_{j+1}$ for $1\le j<m$, and
$$
M=K+dD,\qquad K_{ij}=v_{\max(i,j)},\qquad
D=\operatorname{diag}(v_1,\ldots,v_m),\qquad d>0.
\tag{1}
$$
We claim that no nonzero Hermitian Gaussian generator annihilates this state.

Write $P_L$ for its nonzero top homogeneous part. If $HP=0$, the term of degree $L+2$ gives $(x^{\mathsf T}B x)P_L/2=0$. The polynomial ring has no zero divisors, so symmetry implies $B=0$. Now the term of degree $L+1$ is $(u^{\mathsf T}x)P_L$, forcing $u=0$. These comparisons use the full output, including degrees above the input cutoff. The constant coefficient then gives $c=0$. The passive operator $x^{\mathsf T}A\partial_x$ preserves degree, so the linear and quadratic equations are
$$
Av=0,\qquad AM+MA^{\mathsf T}=0.
\tag{2}
$$
Since $A$ is Hermitian, $A^{\mathsf T}=\overline A$.

For the norm estimate let $\mathbf 1$ denote the column of ones. If $i\le j$, the $(i,j)$ entry of $D^\dagger K+K^\dagger D$ equals $\overline v_i v_j+1$. Hermitian symmetry gives the full identity
$$
D^\dagger K+K^\dagger D=\mathbf 1\mathbf 1^{\mathsf T}+\overline v v^{\mathsf T}.
$$
Also $K$ is invertible. Subtract row $i+1$ from row $i$ in increasing order of $i$ from $1$ to $m-1$. The resulting row $i$ is $v_i-v_{i+1}$ through column $i$ and zero thereafter. Thus
$$
\det K=v_m\prod_{i=1}^{m-1}(v_i-v_{i+1})\ne 0,
$$
including the empty product when $m=1$. As $D$ is unitary, every $w\ne 0$ therefore satisfies
$$
\|Mw\|^2-d^2\|w\|^2
=\|Kw\|^2+d\bigl(|\mathbf 1^{\mathsf T}w|^2+|v^{\mathsf T}w|^2\bigr)>0.
\tag{3}
$$

Let $e_k$ be a coordinate vector and suppose $Ae_j=0$ for $j<k$, initially an empty condition. The $k$th column in (1) is
$$
M e_k=v+\sum_{j<k}(v_k-v_j)e_j+d\,v_k e_k.
$$
By (2) it follows that
$$
M\overline{Ae_k}=-AM e_k=-d\,v_k Ae_k.
$$
If $Ae_k\ne 0$, the norms of these two sides would contradict (3) applied to $w=\overline{Ae_k}$. Induction proves $A=0$ and the criterion follows.

## 2. The lexicographic phases in the question

Reverse the mode labels so that $k=1$ is the last original mode. In these labels the lexicographic comparison starts at $k=m$ and works downwards. Write $T_k=k(k+1)/2$ and $\zeta=\exp(2\pi i/J)$ with $J=(m+1)(m+2)/2$. The vacuum has index 1. For fixed largest occupied label $k$, the occupations in the block are
$$
e_k,\quad e_k+e_1,\quad e_k+e_2,\quad\ldots,\quad e_k+e_k.
$$
There are $T_k$ occupations on the $k-1$ lower labels of total at most two, including the vacuum. Hence $e_k$ has index $1+T_k$ and $e_i+e_k$ has index $1+T_k+i$ for $i\le k$.

Scale by $\sqrt J\,\zeta^{-1}$ and substitute $\zeta^{-k}x_k$ for $x_k$. The one-photon coefficient becomes
$$
v_k=\zeta^{T_k-k}=\zeta^{k(k-1)/2}.
$$
For $i<k$ the coefficient of $x_i x_k$ is also $v_k$, since the extra index $i$ is canceled by the phase of mode $i$. The coefficient of $x_k^2$ is $v_k/\sqrt2$ by Fock normalization. In the convention $\tfrac12 x^{\mathsf T}M x$, this means $M_{kk}=\sqrt2\,v_k$. Thus (1) holds with $d=\sqrt2-1$. The adjacent ratios $v_{k+1}/v_k=\zeta^k$ differ from 1 for $1\le k<m$.

The criterion proves the assertion. The real parameter count is $1+m^2+m(m+1)+2m=2m^2+3m+1$, giving the claimed rank. By [Mamon, Theorem 1, Eq. (11)](https://arxiv.org/pdf/2506.07995#page=3), this is the Gaussian ket orbit dimension.

## 3. Consequence for the full Conjecture J1

For any of the four groups $G$ of [Table I](https://arxiv.org/pdf/2506.07995#page=3) (PLO, DPLO, ALO, GO), the ket of (J29) has orbit dimension
$$
\dim G-\mathbf 1_{\{N=0\}}m^2-\mathbf 1_{\{N=1\}}(m-1)^2.
\tag{4}
$$
This equals the maximum in [Eq. (J12)](https://arxiv.org/pdf/2506.07995#page=45). Indeed, each Lie algebra contains all passive terms and lies inside the Gaussian algebra. The ket in (J29) uses occupations up to $\min(2,N)$, so for every $N\ge 2$ it is exactly the ket of Section 2. Injectivity restricts to each algebra.

For completeness the small cutoffs follow as in (J15)–(J19). For $N=0$ the vacuum is annihilated precisely by the passive terms, a space of real dimension $m^2$. For $N=1$ write the rescaled state as $1+b^{\mathsf T}x$ with $b\ne0$. Degrees three, two and zero successively force $B=u=c=0$. The remaining equation $Ab=0$ permits precisely a Hermitian block on $b^\perp$, of dimension $(m-1)^2$. These kernels are present in all four algebras. This proves (4) and Conjecture J1 in the ket convention.

## 4. Extension to uniform support through arbitrary degree

Fix any integer $L\ge2$ and instead include **every** occupation of total at most $L$ in increasing lexicographic order, with the same phase prescription using $J=\binom{m+L}{L}$. This enlarges the support of (J29) when $L>2$. All four orbit dimensions again attain $\dim G$.

To prove this, keep the reversed labels and define
$$
p_k=\binom{k+L-1}{L},\qquad q_k=\binom{k+L-2}{L-1}.
$$
The index of $e_k$ is $1+p_k$ since $p_k$ counts occupations of total at most $L$ on the $k-1$ lower labels. Within the block whose highest occupied label is $k$, removing a photon at $k$ gives an order-preserving bijection to occupations of total at most $L-1$ on labels $1,\ldots,k$. Hence the index of $e_i+e_k$ for $i\le k$ is $1+p_k+q_i$, including $i=k$.

Scale as in Section 2 and substitute $\zeta^{-q_k}x_k$ for $x_k$. The same calculation gives (1) with $d=\sqrt2-1$ and
$$
v_k=\zeta^{p_k-q_k}=\zeta^{\binom{k+L-2}{L}},\qquad
v_{k+1}/v_k=\zeta^{q_k}.
$$
We take $\binom{a}{b}=0$ for $0\le a<b$. Since $0<q_k\le p_k<J$ for $k<m$, the phases satisfy the criterion. The components above degree two require no further assumptions beyond the presence of a nonzero top component. This proves the extension.
