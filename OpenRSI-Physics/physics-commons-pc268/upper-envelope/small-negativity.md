# The sharp initial slope of maximum two-qubit relative entropy of entanglement at fixed negativity

Yohtaro Soga · Independent researcher · 2 December 2026. Companion derivation to the [main result](proof.md). Use bits for $E_R$, natural logs in estimates, and $\nu(\rho)=(\|\rho^\Gamma\|_1-1)/2$ for the partial transpose on qubit B. Write $M(2t)=\max_{\nu(\rho)=t}E_R(\rho)$, $0<t\le1/2$. Then

$$\boxed{\lim_{t\downarrow0}\frac{\ln(2)\,M(2t)}t=1.}$$

More precisely, with $L=\ln(1/t)$,

$$t-t^{3/2}+O(t^2)\ \leq\ (\ln2) M(2t)\
\leq t+4t^{3/2}\sqrt L+16t^{3/2}L^{3/2}\qquad(0<t\le e^{-4}),$$

where the asymptotic expression on the left denotes the value of an explicitly constructed family. In the notation $N=2t$ used by Miranowicz et al., the universal coefficient is $1/\ln4$. They computed precisely that first-order coefficient for the standard Horodecki family itself. Their conjecture in Eq. (35) concerns all two-qubit states at every fixed negativity. Our upper estimate quantifies the small-negativity envelope over all states, including arbitrary ranks and changing Schmidt bases. [Miranowicz et al., Eqs. (6)–(9), (35)](https://arxiv.org/pdf/quant-ph/0409009)

## 1. A negativity-preserving reduction to rank at most two

A two-dimensional complex subspace of two qubits contains a product vector (apply the homogeneous determinant to a pencil of two $2\times2$ coefficient matrices). Since a partial transpose has nonnegative expectation on every product vector, it has at most one negative eigenvalue. Given $\rho$ with $\nu=t>0$ and negative eigenvector $v$, consider the convex affine slice of density operators $\tau^\Gamma v=-tv$. All states of the slice have exactly that negativity. On the support of a rank-$r$ member, the real vector space of Hermitian perturbations has dimension $r^2$. The conditions $\operatorname{Tr}H=0$ and $H^\Gamma v=0$ impose at most $1+1+2\cdot3=8$ real linear equations. For $r\ge3$ there is a nonzero traceless supported solution. Along this line the interval of positive matrices has finite endpoints on both sides of zero, since the perturbation has both signs. Each endpoint has smaller rank, lies in the same slice, and the original state is their convex combination. Iteration expresses every starting state as a mixture of at most four states of rank at most two, each at the original $t$. Convexity of $E_R$ by joint convexity of relative entropy transfers any bound depending only on $t$ to the starting state. The compact fixed-$t$ level has a maximizing state by finite-dimensional continuity of $E_R$ ([Donald and Horodecki](https://arxiv.org/abs/quant-ph/9910002)); taking a supremum instead gives the same argument without an attainment requirement.

## 2. A physical separable trial state from the negative vector

Let the unit vector $v$ in the partially transposed space have Schmidt amplitudes $u,w\ge0$, $u^2+w^2=1$, with $v=u|e_0 f_0\rangle+w|e_1 f_1\rangle$. Complex conjugation on the second qubit means conjugation in the basis used to define $\Gamma$. Put $k=uw$ and choose on the physical space the unnormalized positive separable operator

$$J=t(u+w)\left[u|e_0\bar f_0\rangle\langle e_0\bar f_0|+
w|e_1\bar f_1\rangle\langle e_1\bar f_1|\right].$$

In the two Schmidt product directions, $J^\Gamma/t-|v\rangle\langle v|$ equals $uw\begin{pmatrix}1&-1\\-1&1\end{pmatrix}$ and it vanishes on their orthogonal complement. Therefore $J^\Gamma\succeq t|v\rangle\langle v|$. Since $\rho^\Gamma+t|v\rangle\langle v|\succeq0$, $\rho+J$ is positive and PPT. Its normalized version $\sigma=(\rho+J)/(1+t(1+2k))$ is separable by the two-qubit PPT criterion. Positivity yields $\rho\preceq \rho+J$. Operator monotonicity of log gives $\operatorname{Tr}\rho(\ln\rho-\ln(\rho+J))\le0$. For singular inputs apply the log inequality first after adding $\epsilon I$ to both matrices, then let $\epsilon$ decrease to zero; the kernel of $\rho+J$ is contained in the kernel of $\rho$. The normalized relative entropy therefore satisfies

$$(\ln2)E_R(\rho)\le D_{\rm nat}(\rho\|\sigma)\le
\ln(1+t(1+2k))\le t(1+2k). \tag{1}$$

This refines the elementary $2t$ robustness construction of Vidal and Tarrach by choosing the optimal diagonal weights to majorize the negative projector. The combination $t(1+2k)$ is also the two-qubit binegativity in the normalization of Girard and Gour, as follows from their definition and the single negative eigenvalue. The general comparison with log robustness also follows from max-relative entropy. [Datta, max-relative entropy](https://arxiv.org/abs/0803.2770) · [Datta, log robustness](https://arxiv.org/abs/0807.2536) · [Vidal and Tarrach, Appendix C.4](https://arxiv.org/pdf/quant-ph/9806094) · [Girard and Gour, definition of binegativity](https://arxiv.org/pdf/1701.02724)

## 3. An eigenvector estimate for states of rank at most two

Their kernel has dimension at least two and therefore contains a product vector. Rotate it to $|01\rangle$ using local unitaries; in the partially transposed space these act as $U_A\otimes\bar U_B$, preserving the Schmidt amplitudes of $v$. In the remaining basis $00,10,11$ write the positive principal matrix as

$$R=\begin{pmatrix}a&x&y\\ \bar x&b&z\\\bar y&\bar z&c\end{pmatrix},\qquad a+b+c=1.$$

Write $s=|y|$. We have $s>0$ for an entangled state in this form: when $y=0$, positivity of the partial transpose follows directly from the same principal minor conditions as for $R$. The concurrence in this class is exactly $2s$. For completeness the spin-flipped matrix $\tilde\rho=(Y\otimes Y)\bar\rho(Y\otimes Y)$ has $|10\rangle$ in its kernel, while $\rho$ has $|01\rangle$ in its kernel. In the order $10,00,11,01$ the first column and last row of $\rho\tilde\rho$ vanish; its central two-dimensional diagonal block is the product of the corresponding principal blocks:

$$\begin{pmatrix}a&y\\\bar y&c\end{pmatrix}
  \begin{pmatrix}c&y\\\bar y&a\end{pmatrix}.$$

Its eigenvalues are $(\sqrt{ac}\pm s)^2$. Wootters's formula gives $C=2s$ and

$$(\ln2) E_R(\rho)\le(\ln2) E_F(\rho)
=h\!\left((1-\sqrt{1-4s^2})/2\right),\tag{2}$$

where $h(q)=-q\ln q-(1-q)\ln(1-q)$. The upper bound by $E_F$ follows by convexity and equality to entanglement entropy on pure inputs (the inequality on pure inputs alone follows by taking the Schmidt-diagonal separable trial state). [Wootters, Eqs. (8)–(10)](https://arxiv.org/pdf/quant-ph/9709029)

In the order $00,01,10,11$, the off-diagonal entries of $\rho^\Gamma$ connect only to $|10\rangle$. In row order, the entries of its $|10\rangle$ column outside that row are $x,y,\ z$ up to complex conjugation. Consequently the eigenvalue equation for $-t$ implies

$$|v_{01}|=(s/t)|v_{10}|,\quad
 |v_{00}|=\frac{|x|}{a+t}|v_{10}|,\quad
 |v_{11}|=\frac{|z|}{c+t}|v_{10}|.$$

The Schmidt product is $k=|v_{00}v_{11}-v_{01}v_{10}|$. The positive principal minors give $|xz|\le b\sqrt{ac}$ and $\sqrt{ac}\ge s>0$. Thus $|xz|/((a+t)(c+t))\le b/\sqrt{ac}\le1/s$. Using $|v_{10}|\le t/s$ from normalization yields

$$ k\le |v_{10}|^2(1/s+s/t)\le \frac{t}{s}+\frac{t^2}{s^3}. \tag{3}$$

## 4. Uniform upper bound

Let $L=\ln(1/t)\ge4$, $s_0=\tfrac12\sqrt{t/L}$. If $s\le s_0$, the argument $q$ in (2) satisfies $q\le2s^2\le t/(2L)$. Because $h(q)\le q(1-\ln q)$ and the right-hand side increases on $[0,1]$,

$$ (\ln2) E_R(\rho)\le \frac{t}{2L}\big(1+L+\ln(2L)\big)\le t.$$

Here $1+\ln(2L)\le L$ for $L\ge4$. For $s\ge s_0$, (3) gives $k\le2\sqrt{tL}+8\sqrt t\,L^{3/2}$. Inserting this estimate into (1) gives the stated upper estimate. The constants in the split depend only on $t$. Convex decomposition in Section 1 therefore makes the estimate uniform over all states of all ranks.

## 5. Direct derivation of a matching lower example

Let $\rho_p=(1-p)P_{00}+pP_+$, where $P_\pm$ are projectors onto $(|01\rangle\pm|10\rangle)/\sqrt2$. Its negativity $t$ satisfies $t(t+1-p)=p^2/4$ and hence $p=2(\sqrt{t+2t^2}-t)$. Put $s'=p/2$, $q'=1-p/2$ and consider the separable trial state with probabilities $A_0=(q')^2,\ B_0=2q's',\ 0,\ (s')^2$ in the orthonormal order $00,+,-,11$. Its partial transpose is positive: the $00,11$ corner has determinant zero, and the other two diagonal entries are $q's'\ge0$.

For any separable state $\tau$ write $A=\langle 00|\tau|00\rangle$, $B=\operatorname{Tr}(P_+\tau)$. The operator $H=(1-p)P_{00}/A_0+pP_+/B_0$ obeys

$$ I-H=(|g\rangle\langle g|)^\Gamma+\frac{1-p}{q'}P_-,\qquad
 |g\rangle=(s'/q')|00\rangle-|11\rangle.$$

Both summands have nonnegative expectation in $\tau$. Thus $(1-p)A/A_0+pB/B_0\le1$. The scalar tangent bound $\ln u\le u-1$ implies $(1-p)\ln A+p\ln B\le(1-p)\ln A_0+p\ln B_0$ with the usual support conventions. Data processing for this measurement gives $D_{\rm nat}(\rho_p\|\tau)\ge(1-p)\ln[(1-p)/A]+p\ln[p/B]$. The commuting separable trial attains the resulting lower bound. The exact value is

$$(\ln2)E_R(\rho_p)=(1-p)\ln(1-p)-(2-p)\ln(1-p/2)
=p^2/4+p^3/8+O(p^4).$$

As $p=2\sqrt t-2t+O(t^{3/2})$, substitution gives $t-t^{3/2}+O(t^2)$. In particular $M(2t)$ has the claimed asymptotic slope. This computation reproduces the Horodecki expression in the 2008 source. It does not require optimization over the more general GH family.
