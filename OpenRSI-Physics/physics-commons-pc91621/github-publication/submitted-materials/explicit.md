# An explicit uniform gap for the constant-width construction

This appendix uses the Hilbert space, operators, state body and notation of `rigid.md` §§1–3 (SHA-256 `0436D729248D77E9FBD3662DF056E919E92B2805A10BE67DA1FA6BDFE4904DD5`). Its six-function argument can be made quantitative by interpolating absolute values on a finite angular grid. We prove that the chord and intrinsic norm bounds there hold with
$$
           \rho=1-2^{-4096},\qquad \eta=\rho^{-1}-1 .
$$
These deliberately loose constants are independent of the finite dimension. The proof replaces the ultrafilter argument for the gap. It uses no assertion about the optimal gap.

Suppose some affine plane $t+V$ of finite dimension at least two has chords inside $K$ of length at least $2\rho$ in every unit direction of $V$. Choose $t$ in the section and let $P$ project orthogonally onto $V$, $Q=I-P$. As in §3 of the construction, the diameter bound applied to the chords and the support pair gives
$$
   \|Q(d(u)-t)\|\le 2\sqrt{1-\rho}\le\varepsilon=2^{-1800}
        \qquad(u\in V,\ \|u\|=1).                                      \tag{A}
$$
Here $S(u)=\langle u,|u|\rangle$, $\alpha=2^{-6}$, $\beta=2^{-18}$,
$$
 \begin{aligned}
 p(u)&=\alpha+\beta\langle u,Lu\rangle+3\beta S(u)^2\langle u,Mu\rangle,\\
 d(u)&=2p(u)|u|+2\beta S(u)Lu+2\beta S(u)^3Mu .
 \end{aligned}
$$

## 1. Uniform projected second differences

On unit vectors in $V$ we have $\|Q|u|-R(u)\|\le64\varepsilon$, where
$$
    R(z)=\frac{Qt-2\beta S(z)QLz-2\beta S(z)^3QMz}{2p(z)}.
$$
Indeed the denominator is at least $1/64$ on the unit ball. For any two unit vectors $u,x\in V$ and $0<s\le1/2$ define
$$
   D_s(u,x)=\frac{|u+sx|+|u-sx|-2|u|}{2s}=(|x|-|u|/s)_+ .
$$
We will use
$$
       \|QD_s(u,x)\|\le2^{30}(s+\varepsilon/s).                         \tag{B}
$$
Here are bounds for the differentiations. On the unit ball the numerator of $R$ has norm at most three. Both numerator and denominator have derivative norm and derivative Lipschitz constant at most one. In fact the products in them have at most four factors, each of norm at most one, derivative bounded by two and derivative Lipschitz constant at most two, so the unscaled products have bounds $8$ and $56$. The nonconstant coefficients in either expression have sum of absolute values at most $8\beta$. The reciprocal denominator has value at most $64$, derivative norm at most $64^2$, and derivative Lipschitz constant at most $64^2+2\cdot64^3$. Thus $R$ has norm, derivative norm and derivative Lipschitz constant bounded by $2^8,2^{14},2^{23}$ respectively.

Extend the sphere values by $\widetilde R(z)=\|z\|R(z/\|z\|)$. On the segments $u+rx$, $|r|\le1/2$, the length is between $1/2$ and $3/2$, with first and second derivatives bounded by $1,2$. The normalized argument has first and second derivatives bounded by $2,12$ by direct differentiation. The product and chain rules bound the Lipschitz constant of the first derivative of $\widetilde R$ along the segment by
$$
       2\cdot2^8+4\cdot2^{14}+\tfrac32(4\cdot2^{23}+12\cdot2^{14})
       <2^{28}.
$$
The error in replacing $Q|z|$ by $\widetilde R(z)$ there is at most $96\varepsilon$. Applying the centered difference proves (B).

## 2. Angular interpolation

We show that every unit $x\in V$ satisfies
$$
                \|Q|x|\|\le\lambda=2^{-120}.                             \tag{C}
$$
Fix an orthogonal unit $y\in V$. Write $(x_i,y_i)=b_i(\cos\theta_i,\sin\theta_i)$ with $b_i\ge0$. Use angles modulo $\pi$ for absolute values, with measure $\mu=\sum b_i^2\delta_{\theta_i}$ of mass two. For a continuous periodic function $f$ put $Jf=(b_i f(\theta_i))_i$, so $\|Jf\|^2=\int f^2\,d\mu$.

Let
$$
 N=2^{600},\quad \Delta=\pi/N,\quad s_0=\tan\Delta,\quad
 \delta=2^{-260},\quad \nu=2^{-750}.
$$
In particular $1/N\le s_0\le8/N$. At the $N$ equally spaced nodes $\theta_k=k\Delta$ define
$$
       f_k(\theta)=\frac{\sin((\Delta-\operatorname{dist}(\theta,\theta_k))_+)}
                         {\sin\Delta},
$$
where the distance is on the circle of length $\pi$. Put $a_k=x\cos\theta_k+y\sin\theta_k$, $b'_k=-x\sin\theta_k+y\cos\theta_k$. Then
$$
       Jf_k=D_{s_0}(b'_k,a_k),\qquad
       |x|=\sum_{k=0}^{N-1}|\cos\theta_k|Jf_k .                         \tag{D}
$$
The first identity follows from the sine subtraction formula. The second holds because $|\cos\theta|$ is a sinusoid on each grid interval, as its zeros are nodes. The two adjacent tents interpolate that sinusoid exactly from the endpoints.

Call a tent light if the measure of its positive set is at most $\delta/6$. Since each angle belongs to at most two positive sets, at most $24/\delta$ tents are not light.

If there are no six light tents of norm $\|Jf_k\|\ge\nu$ with disjoint positive sets, at most fifteen light tents have norm at least $\nu$. Indeed choosing one removes at most itself and two neighbors. By (B) and (D),
$$
    \|Q|x|\|\le N\nu+(24/\delta+15)2^{30}(8/N+N\varepsilon)<\lambda .
$$

Otherwise choose six such tents. For any $z$ in the span of $x,y$, the projection $Q|z|$ lies within $64\varepsilon\|z\|$ of
$$
             W=\operatorname{span}(Qt,QLx,QLy,QMx,QMy)
$$
by (A) and the formula for $R$. Thus $QJf_k$ lies within $2^8N\varepsilon$ of $W$ by (D) and the centered difference. The six vectors $Jf_k/\|Jf_k\|$ are orthonormal. The projection of their $Q$ images onto $W$ has a nontrivial kernel on their span. Choose a unit combination $z=Jg$ in that kernel. Cauchy–Schwarz gives
$$
           \|Qz\|\le \sqrt6\,2^8N\varepsilon/\nu<2^{10}N\varepsilon/\nu.
$$
Consequently $u=Pz/\|Pz\|$ exists and $\|u-z\|\le2^{11}N\varepsilon/\nu$. The support of $g$ where it is nonzero has measure at most $\delta$. Thus $\||x|-D_s(z,x)\|\le\sqrt\delta$ by the positive-part formula, which also gives $\|D_s(z,x)-D_s(u,x)\|\le\|z-u\|/s$. Take $s=2^{-170}$. From (B),
$$
   \|Q|x|\|\le\sqrt\delta+\frac{2^{11}N\varepsilon}{\nu s}
                       +2^{30}(s+\varepsilon/s)<\lambda .
$$
This proves (C) in both cases.

## 3. Two nearly invariant operators

Projecting $|x|$ and normalizing gives a unit vector in $V$ within $2\lambda$ of $|x|$. Since $S$ is two-Lipschitz on the ball, its value there is at least $1-4\lambda$. By oddness and connectedness of the sphere in $V$, $S$ attains both zero and $1/2$. At a zero, (A), (C) and $2p\le1$ give $\|Qt\|\le2\lambda$. Hence $\|Qd(u)\|\le3\lambda$ for every unit $u\in V$.

For any unit $v\in V$ write $v=v_+-v_-$. Each part $w$ has $\|Qw\|\le\lambda/2$ by (C). For $\|w\|>\lambda$ put $a=w/\|w\|$. There is a unit $u\in V$ within $\lambda/\|w\|$ of $a$ by projection and normalization. Since $a\ge0$, $S(a)=1$ and
$$
   2\beta\|Q(L+M)w\|\le\|w\|\,\|Qd(a)\|+2p(a)\|Qw\|
             \le 3\lambda+\lambda+\lambda/2<5\lambda .
$$
We used the Lipschitz constant of $d$ below one. The bound holds also for $\|w\|\le\lambda$ by contraction of $L,M$. Subtraction gives $\|Q(L+M)P\|\le2^{21}\lambda$.

Take a unit $u_*$ in $V$ with $S(u_*)=1/2$. For unit $u\in V$ within $1/16$ of $u_*$, $3/8\le S(u)\le5/8$, so $|S(u)^3-S(u)|\ge1/4$. Using $Q(L+M)$ to combine the two operator terms in $Qd(u)$ gives
$$
    (2\beta/4)\|QMu\|\le 3\lambda+\lambda+2\beta\,2^{21}\lambda
                        <2^6\lambda .
$$
Hence $\|QMu\|\le2^{25}\lambda$ there. Both $u_*$ and the normalization of $u_*+v/32$ lie in this patch for every unit $v\in V$. Subtracting their unnormalized images gives $\|QMP\|\le2^{32}\lambda$. In particular
$$
               \max(\|QLP\|,\|QMP\|)\le\chi=2^{33}\lambda .
$$

## 4. Explicit contradiction

Write $e(A)=\|QAP\|$, so $e(AB)\le\|A\|e(B)+e(A)\|B\|$. Each of the four coordinate projections $E_i$ is a product of three factors $(L-jI/4)/((i-j)/4)$ with norms at most four and errors at most $4\chi$. Thus $e(E_i)\le2^8\chi$. The blocks $E_i(3M)E_j$ all have norm at most one and error at most $3(2\cdot2^8+1)\chi<2^{11}\chi$. For block indices $1,\ldots,4$ let $B_1=E_1$ and $B_i=E_i(3M)E_1$ for $i>1$. Each $B_i$ and each adjoint satisfies the same estimate. For $j=0,1$ the isometry of §1 of the construction is
$$
      R_j=\sum_{i=1}^4 B_i B_2^* \big(E_2(3M)E_{3+j}\big)B_{3+j} B_i^* .
$$
Therefore $e(R_j)\le20\cdot2^{11}\chi<1/4$. The two square compressions $A_j=PR_j|_V$ satisfy $\|A_i^*A_j-\delta_{ij}I_V\|<1/16$ by orthogonality and these bounds. Each has least singular value greater than $1/2$, as does its adjoint, yet $\|A_0^*A_1\|<1/16$. This contradiction proves the claimed uniform chord bound. The intrinsic base-norm and simultaneous signed-interval conclusions now follow exactly as in §§5–6 of the construction.
