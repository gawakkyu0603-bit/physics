# Uniqueness of the optimal thin scattering screens by spectral interpolation

**Yohtaro Soga** (Independent researcher)

## Theorem and approach

The answer to [Physics Commons PC-91036, proposed by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9244), is **yes**. For every integer $N\ge2$ and every finite $L>0$, exactly one probability measure on $[0,L]$ supported on at most $N$ points maximizes the positive root $t$ of
$$
\prod_{j=1}^n(1+t^2\lambda_j^2)=2,\qquad
T_{ij}=\sqrt{p_i p_j}\exp(-|x_i-x_j|).
$$
Here $\lambda_j$ are the eigenvalues of $T$, the distinct sites are in increasing order and $p_i>0$ are their masses. Thus the result concerns $t=C_1$ in the specified geometric delay model.

The [proposers' research note](https://github.com/DelicateNorman/scintillation-screen-optima/blob/307ce74f33be151ed36ae4ffd67d645fb9d64545/proof.pdf), Sections 2–8, gives full use of sites and width, reflection symmetry and several uniqueness regimes. We repeat their half-maximum comparison and unused-site argument for completeness. The obstacle to averaging two competing measures is the cardinality cap. We instead average their **ordered spectra**. The key is a sharp formula for the least width needed to realize a spectrum, whose exponential is convex on the trace-one simplex. We derive the necessary inverse spectral facts below. The endpoint weights and reconstruction for reflection-symmetric Jacobi matrices are classical, see [Genest, Tsujimoto, Vinet and Zhedanov, Eq. (2.15) and Lemmas 3.1 and 3.2 in Section 3](https://arxiv.org/pdf/1605.00708).

## 1. Every optimizer has exactly N sites

Write $K(x,y)=e^{-|x-y|}$. It is the Gram kernel of unit vectors $k_x(u)=\sqrt2 e^{u-x}\mathbf1_{u\le x}$ in real $L^2(\mathbb R)$. They are independent at distinct sites by their support endpoints. Thus $T$ is positive definite with trace one and has the same positive spectrum as $S=\sum_i p_i k_{x_i}\otimes k_{x_i}$, by the two Gram products of the columns $\sqrt{p_i}k_{x_i}$. Allowing zero masses and coincidences gives a compact parameter set, and the latter representation shows that deleting zero masses and merging coincidences preserve the positive spectrum. The unique root is continuous by strict increase of the determinant in $t>0$ and continuity of the matrix entries. A maximum $t_*$ exists. It exceeds one since two distinct positive-mass sites give eigenvalues $a,1-a$ with $0<a<1$ and $(1+a^2)(1+(1-a)^2)<2$.

Every optimizer therefore has at least two positive eigenvalues, each satisfying $t_*\lambda_j<1$. It minimizes
$$
F(S)=\log|\det(I+\mathrm i t_*S)|
=\sum_j f(\lambda_j),\qquad f(r)=\tfrac12\log(1+t_*^2r^2),
$$
since every feasible determinant modulus at $t_*$ is at least $\sqrt2$. All operator calculations can be restricted to the finite span of the sites and any one test site.

If an optimizer used fewer than $N$ sites, consider adding infinitesimal mass at $x$. Use the complexified inner product linear in its second slot. The derivative of $F$ before compensating the mass is
$$
D(x)=\Re\left[\mathrm i t_* \langle k_x,(I+\mathrm i t_*S)^{-1}k_x\rangle\right]
=t_*^2 v(x)^T W v(x),
\qquad W=(I+t_*^2T^2)^{-1},
$$
where $v_i(x)=\sqrt{p_i}K(x_i,x)$. The first identity follows by differentiating the determinant. For the second, the inner product equals $1-\mathrm i t_* v^T(I+\mathrm i t_* T)^{-1}v$ by the Gram products. Transferring mass between existing sites in either direction forces $D$ to agree at them. Inside any gap $v''=v$, so $D''=2D+2t_*^2(v')^TWv'>0$. Moving a little mass from a site into the gap would decrease $F$, a contradiction.

## 2. Which spectra are possible?

For any $n\ge2$ and $\lambda_1>\cdots>\lambda_n>0$ of sum one, put
$$
H(\lambda)=\sum_{j=1}^n H_j(\lambda),\qquad
H_j(\lambda)=\frac{\lambda_j^{n-1}}{\prod_{k\ne j}|\lambda_j-\lambda_k|}.
$$
We prove that the **minimum span** $x_n-x_1$ realizing this spectrum is $\log H(\lambda)$, and that a minimum-span realization is unique up to translation. In particular the exact feasibility condition in $[0,L]$ is $H(\lambda)\le e^L$.

### The inverse matrix

For an array let $r_i=e^{-(x_{i+1}-x_i)}$. Its normalized kernel matrix $K=(K(x_i,x_j))$ has entries $\prod_{k=i}^{j-1}r_k$ for $i<j$. The lower bidiagonal transformation $B$ given by
$$
y\longmapsto\left(y_1,\left(\frac{y_{i+1}-r_i y_i}{\sqrt{1-r_i^2}}\right)_{i=1}^{n-1}\right)
$$
satisfies $BKB^T=I$ directly by the product formula. Therefore $A=T^{-1}$ is symmetric positive definite tridiagonal with strictly negative adjacent entries, since $K^{-1}=B^TB$ and the mass factors are positive diagonal scalings. Eigenvalues are simple because the first component of any eigenvector determines the rest by the tridiagonal equations.

Conversely, take any such $A$ with $\operatorname{tr}A^{-1}=1$ and set $T=A^{-1}$. Its entries are positive. Indeed for $c$ larger than the largest eigenvalue of $A$, $I-A/c$ is entrywise nonnegative with positive adjacent entries and norm below one, so its geometric series divided by $c$ has all entries positive. For $i<j<k$ we have
$$
T_{ik}=T_{ij}T_{jk}/T_{jj}.
$$
In fact, deleting index $j$ from $A$ leaves two diagonal blocks, whose combined inverse is the Schur complement of $T_{jj}$ in $T$ by block inversion. Its cross entries vanish. It follows that $p_i=T_{ii}$ and $r_i=T_{i,i+1}/\sqrt{p_i p_{i+1}}\in(0,1)$ recover a unique array up to translation, with gaps $-\log r_i$. Its span $\ell$ satisfies
$$
e^\ell=\frac{\sqrt{T_{11}T_{nn}}}{T_{1n}}.
$$

### The least span

Set $a_j=1/\lambda_j$, $P(z)=\prod_j(z-a_j)$ and $b=\prod_{i=1}^{n-1}|A_{i,i+1}|$. For real orthonormal eigenvectors of $A$ at $a_j$ write $u_j,v_j$ for the first and last components, respectively. Here these endpoint components are unrelated to the test vector of Section 1. The corner cofactor of $A-zI$ gives
$$
\sum_j\frac{u_jv_j}{a_j-z}=\frac{b}{\prod_j(a_j-z)}.
$$
Indeed the minor is triangular with the adjacent entries on its diagonal and the cofactor sign cancels their signs. Taking residues and setting $z=0$ give
$$
|u_jv_j|=\frac{b}{|P'(a_j)|},\qquad T_{1n}=\frac{b}{\prod_j a_j}.
$$
Thus Cauchy–Schwarz gives
$$
\begin{aligned}
e^\ell
&=\frac{\sqrt{(\sum_j\lambda_j u_j^2)(\sum_j\lambda_j v_j^2)}}{T_{1n}}
\ \ge\ \frac{\sum_j\lambda_j |u_jv_j|}{T_{1n}}
\\
&=\sum_j\frac{\prod_k a_k}{a_j |P'(a_j)|}
=\sum_j\prod_{k\ne j}\frac{a_k}{|a_j-a_k|}
=H(\lambda).
\end{aligned}
$$
Equality holds exactly when $|u_j|=|v_j|$ for all $j$, since the two endpoint rows are unit vectors. The first-row weights must then be
$$
w_j=u_j^2=\frac{|P'(a_j)|^{-1}}{\sum_k |P'(a_k)|^{-1}}.
$$

To see existence and uniqueness, for any positive weights $w_j$ of sum one orthonormalize $1,-z,z^2,\ldots,(-z)^{n-1}$ in the inner product $\sum_j w_j g(a_j)h(a_j)$, keeping the alternating leading signs. Multiplication by $z$ on functions on these nodes has a real symmetric matrix $A$ in this basis. Degree and symmetry give tridiagonality, and ratios of successive leading coefficients give strictly negative adjacent entries. Its eigenvalues are the positive $a_j$ and its first-row spectral weights are $w_j$, since the unit point functions are $\mathbf1_{\{a_j\}}/\sqrt{w_j}$ and the first polynomial is one. Conversely the map $g\mapsto g(A)e_1$ is an isometry from this weighted space for any candidate matrix with these weights. Orthogonalizing the listed powers under this map returns $e_1,\ldots,e_n$ in order by tridiagonality and the adjacent signs. This proves uniqueness.

For the displayed choice of weights the corner formula now implies $|v_j|$ is a common multiple of $|u_j|$, hence equal by normalization. This achieves the lower bound and finishes the minimum-span assertion.

## 3. Convexity under spectral interpolation

The ordered positive trace-one chamber is convex. On it, fix $j$ and a nonzero direction $h$ with $\sum_i h_i=0$. Define
$$
u=\frac{h_j}{\lambda_j},\qquad
z_k=u-\frac{h_j-h_k}{\lambda_j-\lambda_k}\quad(k\ne j),
\qquad s=\sum_{k\ne j} z_k .
$$
Because $h_k=u\lambda_k+(\lambda_j-\lambda_k)z_k$ for $k\ne j$, the trace condition gives
$$
u=-\lambda_j s+\sum_{k\ne j}\lambda_k z_k .
$$
Along the line $\lambda+\epsilon h$, the first derivative of $\log H_j$ at zero is $s$. Its second derivative is $\sum_{k\ne j}[(u-z_k)^2-u^2]$. Consequently
$$
\begin{aligned}
\frac{H_j''}{H_j}
&=s^2+\sum_{k\ne j} z_k^2-2us\\
&=\sum_{k\ne j}(z_k-s\lambda_k)^2
  +\left(1+2\lambda_j-\sum_{k\ne j}\lambda_k^2\right)s^2>0.
\end{aligned}
$$
The coefficient is positive since the positive $\lambda_k$ sum to one. Vanishing would force every $z_k=0$, then $u=0$ and $h=0$. Thus each summand is strictly convex on this chamber. In particular the entire feasible set of ordered spectra with exactly $N$ sites is convex.

## 4. From a unique spectrum to a unique measure

At $t_*$ we have
$$
f''(r)=\frac{t_*^2(1-t_*^2r^2)}{(1+t_*^2r^2)^2}>0
\quad (0<r<1/t_*).
$$
Two different optimal ordered spectra would both have length $N$ by Section 1 and all entries in this interval. Their midpoint would be feasible by Sections 2–3 and have strictly smaller $F$. This contradicts optimality.

Finally the unique optimal spectrum must satisfy $H(\lambda)=e^L$. Otherwise a sufficiently short interpolation towards $(1/N,\ldots,1/N)$ preserves strict ordering and feasibility by continuity. It decreases $F$ strictly by Jensen's inequality and strict convexity, since the original entries are distinct and their mean also lies in the same interval. Thus every optimizer has span at least $\log H=L$, hence exactly $L$. Section 2 gives a unique realization up to translation, and the interval forces $x_1=0$. This proves the claimed uniqueness. Reflection symmetry follows as well.

## Reproducibility and assistance

The accompanying check.py uses exact rational examples to test the reconstruction, span bound and second-derivative identity. The proof applies independently of these checks. OpenAI Codex assisted with the mathematical derivation, source comparison, writing and verification.
