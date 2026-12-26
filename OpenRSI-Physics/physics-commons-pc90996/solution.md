# Two injection energies identify a reversible three-state cooling environment

**Yohtaro Soga** (Independent researcher)

**Theorem.** In [PC-90996, proposal #8963](https://github.com/OpenRSI-Foundation/physics-commons/issues/8963) the answer is **yes**. In fact, any two distinct positive injection coordinates $s_1<s_2$ suffice. Equality of both survival curves forces equality of the ordered $D$ and the physical generator $Q$.

The model, the equivalence with the two ideal daughter spectra, the tail and curvature invariants, and the full-rank argument are due to Xinglang Zhang and Zhiqing Cui, [*Two lines through an intermittent magnetic field*, fixed version](https://github.com/DelicateNorman/muon-switching/blob/7ae9773d26cbe3337d1be05f8bcab65921ed30a7/proof.md), Sections 1–4 and 9–11. Their Sections 5–7 show why a single injection can fail. We treat the exceptional cases by first separating the two trajectories and then comparing the polynomial normals to their planes. The contradiction comes from strict monotonicity of a two-dimensional determinant.

Here $x$ is inverse energy, $D$ has strictly increasing positive diagonal entries, and $Q$ is a row generator with positive off-diagonal entries and detailed balance for $\pi$. In the notation of the proposal $y_{s,i}=p_{s,i}/r_i$. Each daughter moment divided by the corresponding positive moment of the independent energy fraction gives the corresponding parent moment. The parent energy is supported in $[0,1/s]$, where polynomial approximation determines the law from these moments. Thus equality of the two pairs of daughter spectra suffices for the survival comparisons below.

## 1. The two trajectories are independent

Use $K=DQ$, $r_i=\pi_i/d_i$, $\mathbf d=D\mathbf1$ and the real inner product $\langle u,v\rangle=\sum_i r_i u_i v_i$. The equations and observations are
$$
 y_s'=(K-xD)y_s,\qquad y_s(s)=\mathbf d,\qquad S_s=\langle\mathbf1,y_s\rangle .
$$
Here $K$ is self-adjoint, $L=-K$ is positive semidefinite with kernel $\mathbb R\mathbf1$, and $\langle\mathbf1,\mathbf d\rangle=1$. Write
$$
 M=\sum_i\pi_i d_i,\quad M_2=\sum_i\pi_i d_i^2,\quad
 V=M_2-M^2>0,\quad J=\langle\mathbf d,L\mathbf d\rangle>0 .
$$
The slopes $-sM$ and curvatures $-M+sJ+s^2 M_2$ at the two injections give common $M,J,V$.

Consider $n=y_{s_1}/\|y_{s_1}\|$ on $[s_1,s_2]$. For $B_x=D+L/x$ and $\nu=\langle n,B_x n\rangle$,
$$
 n'=-x(B_x-\nu I)n,\qquad
 \nu'=-\langle n,Ln\rangle/x^2-2x\|(B_x-\nu I)n\|^2\le0 .
$$
If $y_{s_1}(s_2)$ were proportional to $\mathbf d$, the factor would be positive by positivity of the evolution. Then $\nu(x)\ge\nu(s_2)=(M_2+J/s_2)/M>M$. But $f=\langle\mathbf1,n\rangle$ obeys
$$
 f'=x(\nu f-\langle\mathbf d,n\rangle)\ge x(\nu f-\sqrt M).
$$
It starts at $1/\sqrt M$ and is strictly increasing whenever at or above this level, contradicting its required return. Thus the two columns are independent at every point by uniqueness. We use their entire continuations throughout.

## 2. What a common observation plane determines

For clarity we recall the rational-rank argument. The observation row $r^\top$ and its next two derivative rows, formed by $a\mapsto a'+a(K-xD)$, give a matrix $O$ invertible over $\mathbb R(x)$ by its leading Vandermonde determinant. Consequently the vector of the two output functions and its derivatives span the same rational row space as the rows of $Y=(y_{s_1},y_{s_2})$. Both candidate models have the same rank, at least two.

At rank three, $\widetilde Y=T Y$ for $T=\widetilde O^{-1}O$ implies $T'=(\widetilde K-x\widetilde D)T-T(K-xD)$ and $\widetilde r^\top T=r^\top$. A pole of $T$ is impossible by differentiation. The top coefficient of this polynomial intertwines $D,\widetilde D$, so has at most one nonzero entry per column. The output row excludes a positive degree. The constant invertible map matches the ordered spectra and is diagonal, hence the identity by injection. This is the full-rank case of Zhang and Cui.

Suppose the rank is two. Write $A(x)=K-xD$. In any constant coordinates let $N$ be a polynomial row spanning the unique rational annihilator of $Y$, with no common nonconstant factor. Then
$$
 N'=-NA+gN . \tag{1}
$$
Indeed $N'+NA$ also annihilates $Y$. The multiplier $g$ has no finite pole by primitivity, and has degree at most one. In the original coordinates the leading row of $N$ is a multiple of a single coordinate row $e_k^\top$ by distinctness of the $d_i$. Comparing the next coefficient at index $k$ gives
$$
 g=K_{kk}-dx,\qquad d=d_k .
$$
The omitted index $k$ cannot be 1. As in Section 3 of the fixed note, the positive solution approaches direction $e_1$ and $\log S_s(x)=-d_1 x^2/2+O(x)$. Indeed $h=\max_{i>1}y_i/y_1$ has upper derivative at most $C+(C-(d_2-d_1)x)h$. Comparison with a sufficiently large multiple of $1/x$ gives the direction, and integration of $y_1'/y_1$ gives the tail. Thus $d_1$ is common, and taking the leading limit in $NY=0$ excludes $k=1$.

Call the other two cooling coefficients $A_0=d_1$ and $B_0$ (those with indices different from $k$). **Both are common to the models.** To see this, use the two observed coordinates
$$
 S=\langle\mathbf1,y\rangle,\qquad t=\langle\mathbf d,y\rangle-MS=-S'/x-MS .
$$
The determinant of these two rows on the two columns is not identically zero. Otherwise the two outputs would be proportional by the scalar Wronskian test, implying proportional trajectories by $O$. In coordinates starting with $S,t$, the row of signed two-row minors of $Y$ is a multiple of $N$. This multiplier is entire because the primitive components of $N$ have a polynomial linear combination equal to one. By differentiation of determinants the row of minors solves the adjoint equation with multiplier $\operatorname{tr}A$. Thus the scalar multiplying $N$ has logarithmic derivative $\operatorname{tr}A-g$. The observed determinant equals a nonzero polynomial times
$$
 \exp\left(\int_0^x(\operatorname{tr}A(u)-g(u))\,du\right).
$$
Its quadratic exponential coefficient gives $-(A_0+B_0)/2$. This proves the assertion.

## 3. Symmetric coordinates and the two injection jets

Put
$$
 m=1/\langle\mathbf1,\mathbf1\rangle,\qquad
 \lambda=1/(M-m),\qquad j(x)=J+Vx .
$$
Strict Cauchy–Schwarz gives $M>m$. Choose a unit vector $e$ perpendicular to $\mathbf1,\mathbf d$ with $v=\langle e,D\mathbf d\rangle>0$, possible by the three distinct $d_i$. For $H=\langle e,y\rangle$,
$$
 y=-m\lambda t\,\mathbf1+(S+\lambda t)\mathbf d+He .
$$
Writing $c=\langle e,(K-xD)\mathbf d\rangle=u-vx$ and $b=\langle e,(K-xD)e\rangle$ gives
$$
 S'=-x(MS+t),\quad t'=-j(S+\lambda t)+cH,\quad
 H'=c(S+\lambda t)+bH . \tag{2}
$$
The injection vector is $(1,0,0)^\top$. Thus
$$
 t''(s)=-V+j(s)Ms+\lambda j(s)^2+c(s)^2 .
$$
With tildes for the competitor and $\delta=\widetilde\lambda-\lambda$, the polynomial
$$
 P=c^2-\widetilde c^2-\delta j^2
$$
vanishes at both injections.

Let $R=V+(M-A_0)(M-B_0)$. This is the expectation of $(d_i-A_0)(d_i-B_0)$ under $\pi$, hence nonzero since only the omitted atom contributes. If $M_3=\sum_i\pi_i d_i^3$, projecting $(D-MI)\mathbf d$ orthogonally to $\mathbf1$ and along $\mathbf d-m\mathbf1,e$ gives
$$
 M_3-2MM_2+M^3=\lambda V^2+v^2 .
$$
The expectation of $d_i(d_i-A_0)(d_i-B_0)$ equals $dR$, so the quadratic coefficient of $P$ is $M_3-\widetilde M_3=(d-\widetilde d)R$.

If $d=\widetilde d$, the ordered $D$ coincide. The first two moments and normalization determine $\pi$ by Vandermonde inversion. Then $\lambda,v$ are common, and $P$ has degree at most one, so $P=0$ and $c=\widetilde c$ by the sign convention. Equation (2) gives $H=\widetilde H$ and then $b=\widetilde b$, since $H$ cannot vanish identically by its equation at and near injection. The entire matrix in (2) is common in the same coordinates, so $K$ agrees.

It remains to exclude $d\ne\widetilde d$. Put $p=(d-\widetilde d)R\ne0$. Then
$$
 P=p(x-s_1)(x-s_2),\qquad
 \delta=-p C,\qquad C=\frac{A_0B_0}{F(d)F(\widetilde d)}>0,\qquad
 F(z)=MR+(V-R)z .
$$
Indeed, dividing the cubic with roots $A_0,B_0,d$ by the atom and taking expectations gives
$$
 1/m=\frac{R+d(A_0+B_0-M)}{A_0B_0 d},\qquad
 \lambda=\frac{R+d(A_0+B_0-M)}{F(d)} .
$$
The numerator and denominator are positive, and subtraction gives the stated difference. In particular the affine functions $c,\widetilde c$ have distinct roots. Comparing the discriminants of $c^2-\widetilde c^2=p[(x-s_1)(x-s_2)-Cj^2]$ gives
$$
 W^2=p^2\left((s_2-s_1)^2/4+Cj(s_1)j(s_2)\right)>0,\qquad
 W=c'\widetilde c-c\widetilde c' .
$$

## 4. The polynomial normal forces a contradiction

Set $Z=\widetilde c^2+\widetilde b j$ and $\ell=b-\widetilde b+\delta j$. By the two $t'$ equations,
$$
 \widetilde c\,\widetilde H=cH+\delta jt .
$$
Differentiate this identity, multiply by $\widetilde c$ and use (2) in both models. The resulting annihilating row in the first model's $(S,t,H)$ coordinates is
$$
 N_S=P\widetilde c,\qquad N_t=\lambda N_S+w,\qquad
 w=\delta(j'\widetilde c-j\widetilde c'-\widetilde c Z),\qquad
 N_H=W+c\widetilde c\,\ell . \tag{3}
$$
This row is primitive. At the root of $\widetilde c$, $N_H=W\ne0$. Any other common root would be an injection $s$ where $N_S$ has a simple zero. But if $N(s)=0$, differentiating $N y_s=0$ in these coordinates gives $N_S'(s)=0$. This is impossible. Thus (1) applies to (3) with exactly the multiplier $g$ found above.

The $H$ component of (1) and the difference between its $t$ and $\lambda$ times its $S$ component read
$$
 N_H'=-cN_t+(g-b)N_H,\qquad
 w'=-(\lambda M-1)xN_S+gw . \tag{4}
$$
At the root $z$ of $\widetilde c$, the first equation becomes, after dividing by $c(z)\widetilde c'\ne0$,
$$
 \ell(z)=\delta j(z)-g(z)+b(z).
$$
Hence $\widetilde b(z)=g(z)$ even if $j(z)=0$. Affineness gives $(\widetilde b-g)\widetilde c'=(\widetilde b'-g')\widetilde c$.

Now $j'\widetilde c-j\widetilde c'$ is constant. Substitute (3) into the second equation of (4) and cancel $\delta\widetilde c$ as a polynomial factor, using the preceding affine identity. This yields
$$
 gZ+\frac{\lambda M-1}{\delta}xP
 =Z'+\widetilde c'\widetilde c+(\widetilde b'-g')j+g j'
 =\tfrac32 Z'+(\widetilde b'/2-g')j+(g-\widetilde b/2)j'. \tag{5}
$$
The last two terms together are constant, being the alternating derivative of two affine functions.

In the second model, the matrix of the bilinear form associated with $-\widetilde K+x\widetilde D$ on $\widetilde{\mathbf d}-M\mathbf1,\widetilde e$ is
$$
 \begin{pmatrix} j&-\widetilde c\\ -\widetilde c&-\widetilde b\end{pmatrix}.
$$
Its constant term is positive definite since the plane misses the kernel $\mathbb R\mathbf1$ except at zero. Its linear coefficient is positive definite since $\widetilde D>0$. Consequently its determinant $-Z$ has strictly positive constant, linear and quadratic coefficients, as follows by reducing the constant matrix to the identity by congruence. On $x\ge0$, $gZ$ is therefore strictly increasing because $-g=-K_{kk}+dx$ is positive and strictly increasing. The right side of (5) is strictly decreasing because $Z''<0$.

At $s_1$ and $s_2$ the term $xP$ vanishes. Equation (5) would make these increasing and decreasing functions agree twice, a contradiction. This completes the rank-two case and proves the theorem since $Q=D^{-1}K$. The conclusion concerns exact identification in the stated ideal model. It gives no conditioning bound.
