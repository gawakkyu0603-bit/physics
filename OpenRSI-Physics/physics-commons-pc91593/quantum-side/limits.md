# Limits of two restrictions on redistribution with a classical input marginal

Consider [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778), with the notation of commuting.md. Both examples below have the source form (1) of that note. They illustrate limitations of intermediate reductions. Neither separates EA and NS.

## 1. A fixed diagonal mixture can lose a factor $M$

Let $M=2^m$ and take one reference label, with the target
$$
           |\psi\rangle=M^{-1/2}\sum_{b=1}^M |b\rangle_B|b\rangle_C ,
$$
and trivial $A$. Thus $p_b=1/M$. Write $|y_b\rangle=|b,b\rangle$ and take $T_b=|y_b\rangle\langle y_b|$. The compressed channel with Choi blocks
$$
          J_{bc}=|y_b\rangle\langle y_c|
$$
has $\operatorname{Tr}_Y J=I$ and $J\le M\bigoplus_b T_b$. The latter holds since $J$ is rank one with nonzero eigenvalue $M$ on a subspace of that direct sum's support. Its output is the exact target. This also has a full protocol interpretation. Alice measures $C$ in a Fourier basis of size $M$, sends her outcome to Bob and he corrects the phase on $B$ and copies its basis label to a new register. If the message is replaced by a uniform independent guess, Bob's corrected output on each basis input is $T_b$. Averaging over guesses dominates the true protocol in CP order with factor $M$, because the correct branch occurs with probability $1/M$.

For any $Z_b\ge0$ with $Z_b\le M T_b$ and $\operatorname{Tr}Z_b\le1$, the mixture $\sum_b p_b Z_b$ is diagonal on these labels. Its overlap with the target is at most $1/M$. Thus a restriction to that mixture for the given comparator loses an exponential factor in $m$. The example does not preclude selecting a different comparator or using a coherent phase step.

## 2. Commuting comparators can lose an exponential factor

Here even optimization over the common output basis is allowed. Use zero forward bits. For a fixed $t\in(1/2,1)$, let $x,b\in\{0,1\}$ with $p_x=1/2$ and $p(b|x)=t$ when $b=x$, $1-t$ otherwise. Take
$$
 |\psi\rangle=2^{-1/2}\sum_x |x\rangle_R|x\rangle_A|\chi_x\rangle_{BC},
 \qquad
 |\chi_x\rangle=\sum_b\sqrt{p(b|x)}\,|b,b\rangle,\qquad
 \sigma_x=|\chi_x\rangle\langle\chi_x|.
$$
The input marginal on $RB$ is classical. The target marginal on $RY$, $Y=BC$, is classical on $R$ with two noncommuting pure states on $Y$.

**Claim.** For some $\lambda\in(0,1)$ and $\epsilon>0$ depending only on $t$, the $n$-copy optimal squared fidelities satisfy
$$
 f_{\rm EA}(n,0)=f_{\rm NS}(n,0)=\lambda^n,\qquad
                   f_{\rm com}(n,0)\le\lambda^n 2^{-\epsilon n}
$$
for all sufficiently large $n$. The restricted supremum fixes the computational input basis of $B^n$ in (1), but allows a completely arbitrary common eigenbasis on $Y^n$. The strict one-copy inequality $f_{\rm com}(1,0)<\lambda$ holds as well.

At $M=1$ the CP domination of [George, Berta and Tomamichel](https://arxiv.org/pdf/2612.34883), Lemma 6.2 and Theorem 6.1, forces the protocol channel to equal the comparator since both are trace preserving. Thus the output marginal depends on Bob's input alone. Write $z\in\{0,1\}^n$ for his basis string and $T_z$ for that output state. For one copy put
$$
      H_b=t\sigma_b+(1-t)\sigma_{1-b},\qquad
      H_z=\bigotimes_{i=1}^n H_{z_i}.
$$
On the plane spanned by $|0,0\rangle,|1,1\rangle$, let $X,Z$ denote the two Pauli matrices in that order of basis vectors. Then
$$
   H_b=\frac12(I+cX+(-1)^b s Z),\quad
       c=2\sqrt{t(1-t)},\quad s=(2t-1)^2,\quad
       u=\sqrt{c^2+s^2},\quad \lambda=(1+u)/2 .
$$
These operators vanish outside the plane. Since $0<c<u<1$, their two distinct positive eigenvalues are $\lambda,1-\lambda$. By tracing out Alice, using the pure conditional targets and Jensen's inequality on the classical average of the root fidelities, every protocol has
$$
             f\le 2^{-n}\sum_z\operatorname{Tr}(H_z T_z)\le\lambda^n .
                                                                  \tag{1}
$$
The first inequality follows by interchanging the sums over $x^n,z$ and using uniformity of Bob's bit. For one copy let $v_b$ be the top eigenvector of $H_b$. Bob can prepare $v_b$ coherently controlled by his input and teleport his original register back to Alice. The conditional overlaps with $\sigma_x$ are equal for both values of $x$ by bit-flip symmetry. Their average is $\lambda$. Alice holds the purification of the output marginal, so Uhlmann's theorem attains $\lambda$ for the pure target, as in commuting.md. Tensor products of this EA protocol attain the upper bound in (1).

The top eigenprojectors for $b=0,1$ are distinct and nonorthogonal. Attaining equality in (1) for one copy forces both, making a commuting choice impossible. The set of commuting pairs of density matrices is compact, so even the supremum is strictly lower.

## 3. The gap survives collective eigenbases

For commuting states $T_z$ choose a simultaneous orthonormal eigenbasis $(w_j)$ of all of $Y^n$. Set $A_z=H_z/\lambda^n$. Then
$$
        f/\lambda^n\le 2^{-n}\sum_z \max_j\langle w_j,A_z w_j\rangle .
                                                                  \tag{2}
$$
We give a uniform exponential bound on the right. In the $X$-basis $|+\rangle,|-\rangle$ of the plane the squared coefficients of $v_b$ are $1-\delta,\delta$ for both $b$, with $\delta=(1-c/u)/2<1/2$. The orthogonal lower eigenvector in the plane has the swapped probabilities. Also $|\langle v_0,v_1\rangle|=d=c/u\in(0,1)$.

Write $H_2$ for binary entropy in bits. Choose $\beta>0$ with $\delta+\beta<1/2$, put $Q=H_2(\delta+\beta)<1$, and choose $\rho\in(0,1/2)$ with $Q+H_2(\rho)<1$. Finally choose $0<\gamma<\min(\beta,\rho/2)$ so small that
$$
    H_2(\gamma)\ln 2 < 2(\beta-\gamma)^2,\qquad
    H_2(\gamma)+(\rho-2\gamma)\log_2 d<0 .
$$
Let $P$ project onto the $X$-basis strings having at most $(\delta+\beta)n$ minus signs. Its rank is at most $2^{Qn}$. Let $P_z$ project onto the products of the eigenvectors of the factors of $H_z$ in the plane, with at most $\gamma n$ lower eigenvectors. Then for some $\kappa>0$ independent of $n,z$,
$$
 \begin{split}
    A_z&\le P_z+2^{-\kappa n}I,\\
    \|(I-P)P_z\|_{\rm op}^2&\le 2^{-\kappa n},\\
    \|P_z P_{z'}\|_{\rm op}&\le2^{-\kappa n}
                       \quad\text{if }\operatorname{dist}(z,z')\ge\rho n .
 \end{split}                                                       \tag{3}
$$
For the first bound use $(1-\lambda)/\lambda<1$. For the second bound each defining product of $P_z$ has mean number of minus signs at most $(\delta+\gamma)n$. Hoeffding's inequality bounds its mass outside $P$ by $\exp(-2(\beta-\gamma)^2 n)$. Sum over at most $2^{H_2(\gamma)n}$ products to bound the squared Hilbert–Schmidt norm. For the third bound, any two defining products have at least $(\rho-2\gamma)n$ positions with distinct top eigenvectors. Each inner product has magnitude at most $d^{(\rho-2\gamma)n}$. Bounding the operator norm by the Frobenius norm of their overlap matrix gives the result. All Hamming ball counts here follow from the binomial theorem.

Take $a>0$ with $a<\kappa$ and $Q+H_2(\rho)+2a<1$. Put $w=2^{-an}$ and call a pair $(j,z)$ large if $\langle w_j,A_z w_j\rangle\ge w$. For all sufficiently large $n$, (3) implies for such a pair
$$
      \|P_z w_j\|^2\ge w/2,\qquad \|P w_j\|^2\ge w/8 .
$$
The second follows by splitting $w_j$ at $P$ and bounding $\|P_z(I-P)\|_{\rm op}$. Thus at most $8\cdot 2^{Qn}/w$ basis vectors can have a large pair, by summing their weights on $P$.

For each such basis vector choose a maximal family of its large strings at pairwise Hamming distance at least $\rho n$, of size $k$. By (3) the sum of the $k$ corresponding projections has operator norm at most $1+(k-1)2^{-\kappa n}$. Indeed the addition map from the orthogonal direct sum of their ranges has block Gram matrix with identity diagonal and off-diagonal norms at most $2^{-\kappa n}$. Testing the sum on $w_j$ gives $kw/2\le1+(k-1)2^{-\kappa n}$, hence $k\le4/w$ for large $n$. Maximality puts every large string for this basis vector inside one of the corresponding Hamming balls. The fraction of strings large for any basis vector is therefore at most
$$
              32\cdot2^{(Q+H_2(\rho)+2a-1)n}.
$$
On all other strings the maximum in (2) is below $w$, and it is always at most one. The two exponentially decreasing bounds prove the claim for a sufficiently small $\epsilon>0$.

This example rules out using a restriction to commuting comparators as a general exponent-preserving reduction in the fixed classical input presentation. It gives equal unrestricted EA and NS exponents for this source.
