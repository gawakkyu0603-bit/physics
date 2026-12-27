# A smooth periodic potential with a nonconvergent continuum Davis–Yin orbit

For [PC-91132](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370) I obtain alternative **(B)**. I construct one real two-orbital example with occupation factor one, for which all sufficiently small fixed positive steps give well-defined iterates and failure of whole-sequence convergence. Even the two-dimensional occupied subspace fails to converge.

The example uses a symmetry class in which the two individual normalizations are preserved by the polar projection. The lowest Fourier eigenspaces supply two phase coordinates. At fixed phases the remaining variables have a uniformly positive Hessian. A transverse common zero of the two orbitals moves with these phases. Dirac exchange at that zero makes the response of the reduced energy to the local potential invertible with finite loss of derivatives. This allows a smooth potential that induces a flat valley winding around a circle. A direct estimate keeps the discrete splitting iterates in that valley.

The finite-grid convergence theorem of [Li and Zhang, Theorem 5.6](https://arxiv.org/html/2612.32633v1) concerns a different setting. I use the Lyapunov function from the question and prove the estimates needed in this example below. For historical context, the use of a winding reduced potential in PDE nonconvergence problems has precedents in [Poláčik's account, pp. 165–166](https://www.dml.cz/bitstream/handle/10338.dmlcz/700319/Equadiff_10-2001-1_18.pdf). Here only a scalar multiplication potential is chosen in the prescribed Kohn–Sham energy, and the trapping estimates are for the unmodified discrete iteration.

## 1. Symmetries and the reduced energy

Let $\Omega=(2\pi)^3$, let $n$ be a sufficiently large positive integer and put $\delta=n^{-2}$. Use $X=(n x_1,n x_2)$ on the two-dimensional $2\pi$ torus, normalized mean $\langle\cdot\rangle$, and normalized $L^2$ and Sobolev norms there. Take
$$
 u_i(x)=\Omega^{-1/2} U_i(X),\qquad
 V_{\rm loc}(x)=n^2 V(X),\qquad
 U_i(X+\pi e_j)=(-1)^{\mathbf1_{i=j}}U_i(X).
$$
Here $e_j$ are the coordinate vectors and $V$ is real and $\pi$-periodic in both variables. These parity classes are orthogonal. Their squared densities are $\pi$-periodic, so the potential, Hartree and exchange gradients preserve the classes. The same holds for the Laplacian resolvent. Polar projection separately normalizes each real orbital. The allowed phase parameters modulo signs thus lie in $T=(\mathbb R/\pi\mathbb Z)^2$.

Write $K=-\Delta_X$ and use $K_0^{-1}$ with its zero mode set to zero. The energy divided by $n^2$ is
$$
 \mathcal E(U)=\tfrac12\langle|\nabla U|^2\rangle+\mathcal F(U),\qquad
 \mathcal F=\langle V\rho\rangle+
  \frac{2\pi\delta^2}{\Omega}\langle\rho K_0^{-1}\rho\rangle
  -\delta c_{\rm x}\Omega^{-1/3}\langle\rho^{4/3}\rangle,\qquad
 \rho=U_1^2+U_2^2. \tag{1}
$$
In fact each density carries a factor $\Omega^{-1}$, and the Hartree multiplier is $4\pi\delta K_0^{-1}$. The splitting on these variables uses step $h=n^2\gamma$ and resolvent $(1+hK)^{-1}$. Denote the real $L^2$ potential gradient by $G=\nabla\mathcal F$. On a fixed bounded $H^1$ ball, $G:H^1\to L^2$ is continuously differentiable and its size and derivative norm are bounded by $C\mu$, where $\mu=\delta+\|V\|_\infty$ for $0<\delta\le1$. This follows from two-dimensional $H^1$ embedding into every finite $L^q$, $K_0^{-1}:L^2\to L^\infty$, and the exchange derivative bound $C|U|^{2/3}$ for the vector field $|U|^{2/3}U$.

In the class of $U_i$ the low eigenspace of $K$ has eigenvalue 1 and basis $\sqrt2\sin X_i,\sqrt2\cos X_i$. Its orthogonal complement, called the high space, has eigenvalues at least 5. Let $\Pi_i$ project onto this high space. Use the coordinates
$$
 U_i=l_i E_i(a_i)+w_i,\quad E_i(a_i)=\sqrt2\sin(X_i-a_i),
 \quad w_i=\Pi_i w_i,\quad l_i=\sqrt{1-\|w_i\|_2^2}. \tag{2}
$$
In computations one lifts the phases to real numbers. A shift of a phase by $\pi$ changes the corresponding frame sign if $w_i$ is also negated. The kinetic term is exactly $1+\frac12\langle w,(K-1)w\rangle$. On a fixed small $H^1$ ball in $w$, for sufficiently small $\mu$, the energy has a uniformly positive and bounded high Hessian as an $H^1$ form. It has a unique local minimizing section $w=W_V(a)$ there with $\|W_V(a)\|_{H^1}\le C\mu$. This follows from the invertible quadratic part and a contraction for its inverse applied to the perturbation gradient, of Lipschitz constant $C\mu$. The section is $C^1$ in phases and potential by the Banach implicit function theorem. Its equation is
$$
 (K-1)w_i+\Pi_i G_i-
             l_i^{-1}\langle E_i(a_i),G_i\rangle w_i=0 . \tag{3}
$$
In particular the section is in $H^2$. Let $\Phi(V)(a)$ be the energy on this section. It is periodic on $T$ by uniqueness and sign symmetry. Its derivatives, with $U$ on the section, are
$$
 \partial_{a_i}\Phi=l_i\langle E_i'(a_i),G_i\rangle,\qquad
 D\Phi(V)Z(a)=\langle Z\rho\rangle. \tag{4}
$$
No derivative of $W_V$ appears, by (3).

I will prove that for each sufficiently small fixed $\delta>0$, the map $\Phi:C^\infty(T)\to C^\infty(T)$ is locally onto near $V=0$, with $\Phi(0)$ constant. Smallness of $V$ in any prescribed finite list of smooth norms can be required by reducing the target neighborhood.

## 2. Following the common zero

The statements about smooth functions below use the usual grading by derivatives on a compact torus. I give the details of the finite loss in this problem, since the exchange energy on general $H^1$ profiles does not have the corresponding smoothness.

Temporarily fix the common zero at $X=0$, take a potential $v$ small in the Banach space $B=C^{10,1/2}(T)$, and solve (3) with $U_i(0)=0$. In the space of high $C^{2,1/2}$ functions these last equations set
$$
 \alpha_i=\arcsin(w_i(0)/(\sqrt2 l_i)),\qquad a_i=\alpha_i .
$$
Near $w=0$ the resulting profiles $U$ vanish at each point of $\pi\mathbb Z^2$ and have an invertible first derivative there. Everywhere else they are nonzero. The map to $G$ in $C^{0,1/2}$ is analytic in these coordinates. In fact complexify the squared norms and $\rho$ bilinearly. At a distance $r$ from a zero, the unperturbed $\rho$ is comparable to $r^2$ and its complex perturbation is $O(\|w\|_{C^1} r^2)$. The principal cube root is well defined off the zeros. The expression $\rho^{1/3}U$ and its first spatial derivatives are bounded respectively by $Cr^{5/3},Cr^{2/3}$ there. Pointwise holomorphy and the uniform bounds give Banach analyticity by the Cauchy formula along complex lines, with the values at the zeros set to zero. The Hartree term uses the ordinary periodic Schauder estimate.

Consequently (3) is analytic to high $C^{0,1/2}$ functions. At $\delta=0,v=0$ its derivative in $w$ is $K-1$, an isomorphism by the high spectral gap and Schauder estimates. The analytic implicit function theorem gives a profile $U^{v,\delta}$ and phase $\alpha(v,\delta)$ analytic on a complex neighborhood of $(0,0)$. The section energy in these coordinates is also analytic there, using the same bounds for $\rho^{4/3}$. For real parameters (3) and uniqueness identify this profile with the section from §1.

We need the following uniform Fourier estimate for $\rho^{v,\delta}=\sum_i (U^{v,\delta}_i)^2$,
$$
 \sup_{m\in\mathbb Z^2} (1+|m|)^{20/3}
    |\langle e^{2im\cdot X}\rho^{v,\delta}\rangle|\le C . \tag{5}
$$
It holds on a smaller complex neighborhood. Here are regularity details. On annuli of radius $r$ at a zero, the second derivatives of $\rho^{1/3}U$ are $O(r^{-1/3})$ by the chain rule. The first derivatives are therefore uniformly Hölder of exponent $2/3$, by splitting pairs of points at separation half their distance from the zero. Schauder estimates in (3) give $U$ uniformly $C^{3,2/3}$. If $P$ is its cubic Taylor polynomial at the zero, then on these annuli
$$
 |\partial^j(U-P)|\le C_j r^{11/3-j}\qquad (0\le j\le8).
$$
For $j\le3$ this is Taylor's estimate. For the higher derivatives write $-\Delta U=F_{\rm reg}+F_{\rm ex}$ using (3). The regular term consists of smooth low modes and products of $U$, $v$, the Hartree field and constant multipliers. The exchange part is a constant times $\rho^{1/3}U$. In coordinates $X=rY$ on fixed enlarged annuli the $C^{8,1/2}$ norms of $U(rY)/r$ are bounded. Indeed they start bounded in $C^{2,1/2}$, the squared vector after rescaling stays in a compact subset of the right half-plane, and interior Schauder iteration on the rescaled equation gains two derivatives at a time. The Hartree field starts bounded in $C^{2,1/2}$ and gains the same regularity from its rescaled Poisson equation. Thus $F_{\rm ex}(rY)=O(r^{5/3})$ in $C^{6,1/2}$. The regular term after subtracting its linear Taylor polynomial is $O(r^2)$ in the same norm. For the latter assertion the smooth coefficients have this bound, and one may first use the rescaled equations for $U$ and the Hartree field after subtracting their affine parts. Their sup remainders are $O(r^2)$ and their rescaled right sides $O(r^2)$ in $C^{6,1/2}$. Since the affine Taylor polynomial of $F_{\rm reg}$ equals $-\Delta P$, the rescaled equation for $U-P$ now gives the claimed estimate by interior Schauder.

It follows from $P(0)=0$ that after subtracting the smooth localized polynomial $\sum_i P_i^2$, the density has derivatives of order $j\le8$ bounded by $Cr^{14/3-j}$. Away from the zeros all the needed derivatives are bounded. A smooth dyadic partition into these annuli gives a Fourier contribution at most $Cr^{20/3}(1+r|m|)^{-8}$ per annulus by integration by parts. Summation gives (5). Uniform complex bounds and coordinatewise analyticity imply analyticity into the weighted sequence space in (5), again by the Cauchy estimates. More explicitly, evaluate on a complex line through any parameter in a smaller ball. Cauchy's coefficient bounds hold simultaneously for all weighted Fourier coordinates with the same radius and bound, so the Taylor series converges in the weighted supremum norm. Polarization gives continuous multilinear Taylor coefficients, with at most an extra factor $l^l/l!$ at order $l$. The earlier analyticity into a Hölder space follows by applying the same argument to both point evaluations and normalized differences of pairs of evaluations.

For a smooth potential $V$ and a proposed zero location $b\in T$ put $v_b(X)=V(X+b)$. Translate the solution just constructed back by $b$. Its phase is
$$
 a=\psi_V(b)=b+\alpha(v_b,\delta).
$$
At $V=0$ the correction vanishes, by oddness of $U_i$ in its own coordinate and evenness in the other. These symmetries follow from uniqueness of the high solution at phase zero. For small $V$ in $C^{12}$ the phase map is a diffeomorphism, since the periodic correction has derivative norm less than one. With this parameterization $\Phi(V)\circ\psi_V$ is the aligned energy and (4) gives
$$
 (D\Phi(V)Z)(\psi_V(b))
 = T(V)Z(b):=\sum_m \widehat Z_m e^{2im\cdot b}\,
                  \langle e^{2im\cdot X}\rho^{v_b,\delta}\rangle. \tag{6}
$$
Here $\widehat Z_m$ denotes the coefficient at $2m$. Formula (6) differentiates at fixed phase before evaluation at $\psi_V(b)$.

## 3. Nonvanishing of every multiplier

For small fixed $\delta>0$ the diagonal multipliers $d_m$ of $T(0)$ satisfy
$$
 |d_m|\ge c_\delta(1+|m|)^{-20/3}. \tag{7}
$$
At $\delta=0$ the density is $R=2-\cos 2X_1-\cos 2X_2$. Its coefficients at $0,\pm e_1,\pm e_2$ are nonzero. By (5) the remainder after the first Taylor term in $\delta$ is $O(\delta^2)$ in the weighted space. It remains to control the first variation for all other $m$.

Let $a=1/3$, let $r_m$ be the Fourier coefficient of $R^a$ at $2m$, and put $M=|m|^2\ge2$. Differentiating (3) at $\delta=0,v=0$ gives high part
$$
 \partial_\delta w_i=\frac83 c_{\rm x}\Omega^{-1/3}
      (K-1)^{-1}\Pi_i(R^a\sqrt2\sin X_i).
$$
The phase correction stays zero. Multiplying by twice the unperturbed orbital, the first variation of the density coefficient is $(2/3)c_{\rm x}\Omega^{-1/3}$ times
$$
 S_m=\sum_{i=1}^2\left(
  \frac{r_m-r_{m-e_i}}{M-m_i}+
  \frac{r_m-r_{m+e_i}}{M+m_i}\right). \tag{8}
$$
Indeed the two shifted frequencies $2m\pm e_i$ have shifted eigenvalues $4(M\pm m_i)$ and both are high. By reflection take $m_i\ge0$.

For $m\ne0$,
$$
 r_m=-C_a\int_0^\infty t^{-1-a}e^{-2t}I_{m_1}(t)I_{m_2}(t)\,dt,\qquad C_a>0,
$$
by integrating $1-e^{-tR}$ against $C_at^{-1-a}$ and taking Fourier coefficients. Here $I_j(t)$ is the coefficient at $j$ of $e^{t\cos\theta}$. These coefficients decrease strictly with $j\ge0$ for $t>0$. For instance the positive-integral representation
$$
 I_j(t)=\frac{(t/2)^j}{\sqrt\pi\,\Gamma(j+1/2)}
 \int_{-1}^1 e^{tx}(1-x^2)^{j-1/2}\,dx
$$
follows by expanding the exponential, and integration by parts shows that $I_{j+1}/I_j$ is the weighted average of $x$ in this integral. Thus for $m_i>0$ the numbers $D_i=r_{m+e_i}-r_{m-e_i}$ are positive and $|\Delta_i r_m|\le D_i$, where $\Delta_i r_m=r_{m-e_i}+r_{m+e_i}-2r_m$.

Taking Fourier coefficients of $R\partial_i R^a=a R^a\partial_i R$ is valid distributionally since $R^a$ is continuous with locally integrable first derivatives. At frequency $2m$, division by the imaginary unit gives $-m_i\sum_j\Delta_j r_m-D_i=aD_i$. Multiplication by $m_i$ and summation yield
$$
 -M\sum_i\Delta_i r_m=(1+a)\sum_i m_iD_i.
$$
The $i$th summand of (8) is $(-M\Delta_i r_m+m_iD_i)/(M^2-m_i^2)$. It is at least $-\Delta_i r_m/M$, since $m_i\le M$ and the difference has numerator $m_iD_i-m_i^2\Delta_i r_m/M$. Therefore
$$
 S_m\ge\frac{1+a}{M^2}\sum_i m_iD_i .
$$
The Fourier recurrence $I_{j-1}-I_{j+1}=2jI_j/t$ now gives
$$
 \sum_i m_iD_i=2C_a M\int_0^\infty t^{-2-a}e^{-2t}I_{m_1}(t)I_{m_2}(t)\,dt
 \ \ge\ c M^{-1-a}.
$$
For the last inequality restrict to $M\le t\le 2M$. On that interval $e^{-t}I_j(t)\ge c t^{-1/2}$ for $0\le j\le\sqrt M$. Indeed rescale the angular integral by $\sqrt t$. The exponential converges in $L^1$ to a Gaussian by $1-\cos\theta\ge2\theta^2/\pi^2$ on $[-\pi,\pi]$, giving uniform Fourier convergence for $j/\sqrt t\in[0,1]$ to a strictly positive Gaussian transform. Compact values of $t$ use positivity. This proves $S_m\ge c M^{-10/3}$ and then (7) for sufficiently small $\delta$.

## 4. Local realization of smooth energies

I use [Hamilton's Nash–Moser inverse function theorem](https://doi.org/10.1090/S0273-0979-1982-15004-2), Part III §1, and his composition and inversion theorems for compact manifolds in Part II, Theorems 2.3.3 and 2.3.5. The inverse theorem requires a smooth tame map on an open set in a tame Fréchet space and a smooth tame family of inverses to its differentials throughout that open set. The spaces of real smooth functions on $T$ with the usual grading are tame. I detail the estimates for the oscillating kernel and inversion to control derivative loss uniformly on a neighborhood.

Use the equivalent graded norms $|V|_j=\sum_m(1+|m|)^j|\widehat V_m|$. These and the $C^j$ norms dominate each other with at most a fixed shift of three indices by Fourier integration by parts. For a Banach analytic function $B_0$ near zero on $B=C^{10,1/2}$ with values in any Banach space, $b\mapsto B_0(v_b)$ is a smooth tame function of $V$ in the corresponding weighted Fourier norms. Indeed the input $b\mapsto v_b$ has norm at grade $j$ at most $C|V|_{j+11}$. For a continuous $l$-linear coefficient of operator norm $A_l$ in the Taylor series, its output in grade $j$ is bounded by
$$
 A_l l^j\sum_{i=1}^l |v^{(i)}|_j\prod_{k\ne i}|v^{(k)}|_0,
$$
where the input norms are Banach-valued Fourier sums. This follows from the triangle inequality for the total frequency. The same estimates apply to every differential by termwise differentiation since the bounds $A_l$ grow at most geometrically and the grade-zero input is small. These are local tame bounds with a fixed shift, allowing constants depending on the grade and differential order. This argument applies to (5), to $\psi_V-\mathrm{id}$ and to the aligned energy. Composition with $\psi_V^{-1}$ therefore gives smooth tameness of $\Phi$.

For fixed small $\delta$, (5)–(7) give
$$
 T(V)=(I+Q(V))T(0),\quad
 (Q(V)y)(b)=\sum_m e^{2im\cdot b}q_m(b)\widehat y_m,
 \qquad q_m(b)=\frac{\langle e^{2im\cdot X}\rho^{v_b,\delta}\rangle}{d_m}-1.
$$
The Banach-valued estimate above applies with values in $\ell^\infty_m$. Write
$$
 [Q]_j=\sum_\ell(1+|\ell|)^j\sup_m |\widehat q_m(\ell)|.
$$
These norms are smooth tame bounds on the matrix coefficients. Shrink the neighborhood in a fixed finite norm, for instance $C^{14}$ controlling $|V|_{11}$, to ensure $[Q]_0<1/2$. In the Fourier matrix, the index $\ell$ is output frequency minus input frequency in units of two. Consequently matrix products are bounded by convolution of the absolute diagonal suprema, and
$$
 [Q^l]_j\le l^{j+1}[Q]_j[Q]_0^{l-1}\qquad(l\ge1).
$$
For clarity, if $R_1,\ldots,R_j$ are matrix increments with the same diagonal norms, the $j$th differential of $Q^l$ is a sum of at most $l^j$ ordered products with one factor each of $R_1,\ldots,R_j$ and $l-j$ copies of $Q$. Each product at grade $p$ is bounded by $l^p$ times a sum of $l$ products of norms with a single grade-$p$ norm and all other norms at grade zero. Thus for $l>j$ it is bounded, after summation of terms, by
$$
 l^{p+j+1}2^{-(l-j-1)}(1+[Q]_p+\sum_i[R_i]_p)\prod_i(1+[R_i]_0).
$$
The factor at grade zero is bounded in a neighborhood of any fixed increments. The series of these bounds converges at every fixed $p,j$. This proves smoothness and local tame estimates for the Neumann series in one neighborhood given by $[Q]_0<1/2$, regardless of higher norms. The Banach-valued Fourier estimates are used only as bounds on the coefficients of these operations. Application to a vector obeys the corresponding convolution estimate with one additional factor. Finally $T(0)^{-1}$ costs at most seven derivatives by (7). Hence
$$
 (D\Phi(V))^{-1}y=T(0)^{-1}(I+Q(V))^{-1}(y\circ\psi_V)
$$
exists as a smooth tame family, preserving real functions. The inverse function theorem proves the asserted local realization. In particular the target may be any fixed smooth function multiplied by a sufficiently small real constant and added to $\Phi(0)$. The high derivative cost in the shifted potential $v_b$ is a fixed loss of eleven indices in the Fourier grading. There is no iteration of that loss in the Neumann series, which uses matrix products after the coefficients have been formed.

## 5. Estimates for the actual splitting iteration

All constants in this section can be taken independent of small $\mu$ and small $h$ within the chart of §1. Write the scaled unprojected variables as $Z_i=b_i U_i$, with $b_i=\|Z_i\|_2$. The letter $b_i$ here denotes a norm, independent of the zero-location parameter used in §2. Work first with $1/2<b_i<3/2$ and $w$ in a sufficiently small fixed ball. Set
$$
 \lambda_i=\langle U_i,KU_i+G_i\rangle,\quad
 g_i=KU_i+G_i-\lambda_i U_i,\quad
 R_i=b_i-1+h\lambda_i,\quad
 L=\mathcal E(U)+|R|^2/h .
$$
These scalar multipliers correspond to twice the question's multipliers after energy rescaling. The identity for the increment $d=Z^+-Z$ is
$$
 (1+hK)d_i=-R_i U_i-hg_i,\qquad
 \|d\|_h^2=\|d\|_2^2+h\|\nabla d\|_2^2. \tag{9}
$$
Pairings involving $K$ and $g$ may use $H^{-1},H^1$ duality. Define
$$
 \eta=\|w-W_V(a)\|_{H^1},\qquad
 D=L-\Phi(V)(a)\asymp\eta^2+|R|^2/h .
$$
The last comparison uses strong high convexity and bounded Hessian. We abbreviate $\Phi(V)$ by $\phi$. In this chart
$$
 c\eta\le\|g\|_{H^{-1}}\le C(\eta+|\nabla\phi(a)|),\qquad
 \|d\|_h\le C(|R|+\sqrt h\,\|g\|_{H^{-1}}). \tag{10}
$$
Indeed the high-coordinate derivative has dual norm at least $c\eta$ by strong convexity. The chart and its tangent inverse have uniformly bounded derivatives between the product coordinate norm and $H^1$, directly by (2) and the lower bound for $l_i$. At the section the high derivative vanishes and the phase derivative is $\nabla\phi$. Also $g$ annihilates the two radial vectors $U_i$, and projection off these directions is bounded in $H^1$. This gives the section upper bound and the rest follows by the uniform Hessian bounds and (9).

### Descent

If $\|d\|_h$ is small and $U^+$ stays in a fixed bounded $H^1$ ball, the following estimate holds, where the required smallness is uniform,
$$
 L^+-L\le -c_1\|d\|_h^2/h. \tag{11}
$$
Here and below the next projected variables exist whenever $\|d\|_h$ is small enough, since the norms $b_i$ are bounded below. For a direct proof put $t_i=\langle U_i,d_i\rangle$. Testing (9) on $U_i$ gives
$$
 R_i=-t_i-h\langle\nabla U_i,\nabla d_i\rangle,\qquad
 |R|\le C\|d\|_h,\quad |R+t|\le C\sqrt h\,\|d\|_h .
$$
In particular $b_i=1+O(h+\|d\|_h)$. The norm expansion gives $b_i^+=b_i+t_i+O(\|d\|_h^2)$, and
$$
 v_i:=U_i^+-U_i=\frac{d_i-(b_i^+-b_i)U_i}{b_i^+}.
$$
Thus $\|v\|_2\le C\|d\|_h$, $\|v\|_{H^1}\le C\|d\|_h/\sqrt h$ and
$$
 \sqrt h\|\nabla v\|_2\le(1+C(\sqrt h+\|d\|_h))\|d\|_h.
$$
The multipliers are uniformly Lipschitz in $H^1$ on bounded balls, so $|R^+|\le C(\sqrt h+\|d\|_h)\|d\|_h$.

By (9), for each component $h|\langle g_i,d_i\rangle|\le C\|d\|_h^2$. The gradient term in the energy difference satisfies
$$
 \begin{aligned}
 h\langle g,v\rangle
 &=h\langle g,d\rangle+O((h+\|d\|_h)\|d\|_h^2)\\
 &=-\|d\|_h^2+|R|^2+O((\sqrt h+\|d\|_h)\|d\|_h^2).
 \end{aligned}
$$
The radial contribution uses $\langle U_i,v_i\rangle=-\|v_i\|_2^2/2$, hence costs $O(h\|d\|_h^2)$ after multiplication by $h$. The potential energy remainder is bounded by $C h\|v\|_{H^1}\|v\|_2$ using the $L^2$ estimate on $G$. The kinetic remainder is $h\|\nabla v\|_2^2/2$. Adding $|R^+|^2-|R|^2$ leaves coefficient $-1/2+O(\sqrt h+\|d\|_h)$ on $\|d\|_h^2$, proving (11).

Equation (9) also gives $h\|g\|_{H^{-1}}\le C\|d\|_h$ by the estimate on $R$ and testing against unit $H^1$ vectors. Thus (10) implies
$$
 \|d\|_h^2/h\ge c_2 h D. \tag{12}
$$

### Motion of the low phases

A crucial estimate holds before any limiting passage in $h$. Denote by $\Delta a=a^+-a$ the small real lift of the phase difference. The low projection of $(1+h)Z_i^+$ has coordinates in the orthonormal pair $E_i,E_i'$ given by
$$
 \left((1+h(b_i-1))l_i-h\langle E_i,G_i\rangle,\
                         -h\langle E_i',G_i\rangle\right).
$$
This follows by applying the iteration on the eigenvalue-one subspace. The first coordinate is bounded away from zero. Taking the arctangent and using (4) gives
$$
 \left|\Delta a/h+\nabla\phi(a)\right|
 \le C\big((\mu^2+h)|\nabla\phi(a)|+\mu\eta\big). \tag{13}
$$
Indeed the two $G$ pairings differ from the section values by at most $C\mu\eta$. The first coordinate changes by at most $C\eta$ upon replacing $w$ by $W_V(a)$ with $b_i$ held fixed. At the section $l_i=1+O(\mu^2)$ and $\langle E_i',G_i\rangle=\partial_i\phi/l_i$. To combine these observations let $J_i$ denote the first coordinate and put $q_i=\langle E_i',G_i\rangle$, with a star indicating the same quantities on the section at fixed $a,b_i$. Then
$$
 |q_i/J_i-q_i^*/J_i^*|\le C\mu\eta,
 \quad
 q_i^*/J_i^*=\partial_i\phi/(l_i^*J_i^*),
 \quad l_i^*J_i^*=1+O(\mu^2+h).
$$
The arctangent error is at most $Ch^2 |q_i|^3$ after division by $h$. This proves (13) without an additive error independent of the phase gradient and $\eta$.

## 6. The winding trajectory

Use the phase coordinates $s=a_1$, $\theta=2a_2$. Fix $s_*=1/32$. On $0<s\le2s_*$ prescribe
$$
 \phi(a)=\Phi(0)+A e^{-1/s}(2-\cos\psi),\qquad
       \psi=\theta-4/s,\qquad Q(s)=A e^{-1/s}s^{-2}. \tag{14}
$$
Extend the perturbation by zero at and below $s=0$, and on the positive side multiply it by
$$
 \frac{\chi(3s_*-s)}{\chi(3s_*-s)+\chi(s-2s_*)},
 \qquad \chi(t)=\begin{cases}e^{-1/t}&t>0,\\0&t\le0.\end{cases}
$$
Use $s$ represented in $[-\pi/2,\pi/2)$ and extend periodically. It is smooth including the flat endpoint. For each sufficiently small $\delta$ this target is realized by §4 for all sufficiently small $A>0$, with $\|V\|_\infty$ arbitrarily small as $A$ decreases. Specifically choose $V$ from the unique local inverse branch through $V=0$ applied to this target. One can take $A=2^{-j}$ for every sufficiently large integer $j$ after fixing any sufficiently large integer $n$. This specifies a countable family of examples by a single inverse germ at each $n$. On the displayed region
$$
 \nabla\phi=Q(s)\,(2-\cos\psi+4\sin\psi,\ 2s^2\sin\psi).
$$
This vector does not vanish. In what follows $Q$, $|Q'|$ and $Q/s^2$ can all be made uniformly as small as needed by reducing $A$.

Here is the control of the error from the high coordinates during this motion. There is a fixed large $B$ for which
$$
 D\le B^2 Q(s)^2,\qquad
 0<s<s_*,\qquad |\psi|\le\pi/2 \tag{15}
$$
persists from the initial point specified below. The phase $\theta$ in this condition is lifted continuously along the iteration by the small increments in (13).

First assume (15), with $w,b_i$ in the chart. By (10) one has $\|d\|_h\le C(1+B)\sqrt h Q$. Hence $U^+$ exists, is within $C(1+B)Q$ of $U$ in $H^1$, and (11) applies. In particular the high variables stay in the chart for this step, since $\|w\|_{H^1}\le C\mu+CBQ$ and $b_i=1+O(h+B\sqrt h Q)$. If $\mu B$ and $h$ are sufficiently small, (13) gives
$$
 |\Delta a/h+\nabla\phi|\le Q/4,\qquad |\Delta a|\le 10hQ. \tag{16}
$$
Thus $s^+\in[s/2,3s/2]$ and the intervening segment stays in the region of (14) when $Q/s$ is small. The bound on $|Q'|$ ensures $|Q(s^+)/Q(s)-1|\le10h\sup|Q'|$, also on the segment. Therefore $|\phi(a^+)-\phi(a)|\le C_3 h Q(s)^2$ with an absolute constant. By (11) and (12)
$$
 D^+\le(1-c_1c_2 h)D+C_3h Q(s)^2 .
$$
Choose $B^2>2C_3/(c_1c_2)$ and $20\sup|Q'|<c_1c_2/2$. For $h$ sufficiently small that $1-c_1c_2h\ge0$ these choices give
$$
 D^+\le B^2 Q(s)^2(1-c_1c_2 h/2)
       \le B^2 Q(s^+)^2,
$$
since $(Q(s^+)/Q(s))^2\ge1-20h\sup|Q'|$. This proves the first inequality of (15) at the next step. The choices are consistent. First take the fixed $B$, then choose $n$ large for small $\delta$, then $A$ and $\|V\|_{C^{14}}$ small using §4, and finally restrict $h$.

To verify the phase condition, note the exact formula
$$
 \psi^+-\psi=2\Delta a_2+4\Delta s/(s s^+).
$$
For $\pi/3\le\psi\le\pi/2$ the first component of $\nabla\phi$ exceeds $Q$, so $\Delta s\le-3hQ/4$. For $-\pi/2\le\psi\le-\pi/3$ it is less than $-Q$, so $\Delta s\ge3hQ/4$. Since $s,s^+\le2s_*$, the second term in the formula dominates the first in both boundary regions by (16). Hence the change points inward. Its absolute size is at most $20hQ+80hQ/s^2$, which we take below $\pi/6$. This preserves $|\psi|\le\pi/2$.

Initialize at $s=s_*/2$, $\theta=4/s$ with the high components on the section. Use $Z^0=U^0$ as required. This single frame is in $H^2$ and independent of $h$. Initially $D=h\sum_i\lambda_i^2$, so (15) holds for every sufficiently small $h>0$. Also
$$
 L^0<\Phi(0)+A e^{-1/s_*}
$$
for these steps. Indeed both initial inequalities hold if $h(1+\sum_i(\lambda_i^0)^2)<\min(B^2 Q(s_*/2)^2,A(e^{-32}-e^{-64}))$. By descent and $L\ge\phi$, the next point can never have $s^+\ge s_*$, since the one-step bounds already ensure $0<s^+<2s_*$. The high and radial estimates above keep the variables in their chart. This completes induction and ensures well-definedness at every step. All iterates remain in $H^2$ by the resolvent formula.

Fix any such step. The decreasing $L$ is bounded below, hence $\|d\|_h\to0$ by (11) and $\eta\to0$ by (12). Equation (9) gives $g\to0$ in $H^{-1}$. The phase derivatives on the section must then tend to zero by the chart bounds and the continuity estimate between $w$ and $W_V(a)$. Since (14) has no stationary point for $0<s\le s_*$, compactness of the phase circle away from zero implies $s\to0$. Now $\theta=4/s+\psi\to+\infty$ but the increments tend to zero by (16). The lifted angle therefore visits arbitrarily small neighborhoods of every residue modulo $2\pi$ infinitely often, as follows by taking first crossings of increasing real levels.

The low projection of orbital two has length bounded below and its line has direction $a_2$ modulo $\pi$. That line cannot converge. The other orbital has zero projection to this low space by parity. In fact compression of the occupied orthogonal projector to the second low space is the rank-one projector onto this line multiplied by $l_2^2$, which stays above a positive constant. Subsequences approaching two perpendicular lines have distinct compressed projector limits after also selecting convergent lengths. Thus neither the frames nor their occupied planes converge even in $L^2$. Returning to the original torus and $\gamma=h/n^2$ gives one admissible tuple with failure for every sufficiently small positive fixed step, proving (B).
