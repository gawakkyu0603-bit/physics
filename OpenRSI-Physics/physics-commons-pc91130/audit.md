The labels proof.md and higher.md refer to the two parts of [solution.md](solution.md), combined after review.

# Independent review of the all-width correction for PC-91130

Review date 2026-12-27 UTC. I checked [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978), the [fixed proposal manuscript](https://github.com/DelicateNorman/wire-mass/blob/d8bc100fab9cece64972b9ace10b72da4da7e2b8/proof.md) and the [earlier solution manuscript](https://github.com/sultan11th/physics-commons-research/blob/0439ad0fb14da44b09384fef632b7f9176e17e02/pc-91130/proof.md) (SA), including the hypotheses and normalizations of the half-line inputs. The earlier manuscript supplies the affirmative answer and $B$, and already identifies the triangle wave. Its §8 explicitly leaves the uniform improvement open. The two texts reviewed here give that improvement in (1) and a further term in (17). I found no required mathematical correction to either text. This review concerns the signed static problem, without any inference about nonlinear ring dynamics.

## The scalar stability estimate

With $m=2r+1$, the contribution of $v_{n-1-l}$ to the first identity of (3) is $1/(l+r+1)+1/(l-r)$, omitting the second summand for $l=r$. These are precisely the two entries after odd reflection. In the second identity, multiplying the two sines gives the difference of the adjacent odd cosines. This gives the stated factor $1/2$ for the Legendre coefficients and the sum $v_j+v_{j-1}$ for $E$. The endpoint $j=0$ contributes only $v_0$. Since the ramp vanishes from index $n$ onward, the backward substitution using $\eta$ has no right endpoint defect even at $p=N/2$.

The multiplication by each $y^{2k}$ can be performed in the full Legendre basis before projecting onto the odd degrees below $N$. All intermediate coefficients are nonnegative. Evaluation at one therefore bounds the weighted column sum after projection, including when intermediate degrees are even. The diagonal bound $2/\pi$ gives the operator norm estimate $2-4/\pi<1$ for $I-A$.

Here is an independent calculation making (2) explicit. For fixed odd $m<N$, put $R=(N-1-m)/2$. The relevant column sum in (4) telescopes to
$$
 2\sum_{r=0}^{R}(4r+2m+1)b_r b_{r+m}
 =2(2R+1)(2R+2m+1)b_R b_{R+m}.
$$
Subtract successive right sides using $2r b_r=(2r-1)b_{r-1}$. Induction gives $(2r+1)b_r^2\le1$, so the sum is at most $2\sqrt{N^2-m^2}\le2N$. For $l=N-1-2i$, summation by parts against $c_j(P_l)$ yields half a sum of $B_{j-i}(\eta_j-\eta_{j+1})$, bounded by $1/2$. Consequently the implied constant in (2) may be taken as $2\pi/(4-\pi)$.

As a separate rational check, for each even $2\le N\le64$ I formed the $n$ by $n$ matrix
$$
 K_{ij}=H_{ij}+\frac1{N-1-i-j},\quad 0\le i,j<n.
$$
For each of $p=1,n$ and every interior breakpoint $i+1/2$, I evaluated $(2/N)\|h^T K^{-1}\|_\infty$ with exact rational matrices. Between breakpoints the row is affine, so endpoints suffice. The largest ratio among all 559 tested rows was $1/2$. I also checked all 528 column sum identities for these sizes. The bound for general $N$ follows from the analytical argument above.

## Half-line normalization and the two reflected edges

* The generating function for $Z$ cancels the pole at $-1$. In the leading binomial coefficient the change from $j$ to $t_j$ leaves $+1/(8\sqrt{t_j})$ inside the bracket. With $\psi(3/2)-\psi(1/2)=2$ this gives the constant $+2$ in $P'$. In the first difference of the regularized sum (6) one must retain the shifted index $-1$, which contributes $W_0/(2(j+1))$. Including it gives half the sum of the two zero transforms at $j,j+1$, up to a vanishing upper endpoint. The additive constant is fixed by the large-$j$ test. For the leading square root the remaining constant-numerator discrepancy is $\sqrt{t_j}(H_j-\gamma_E-\log t_j)$ with $H_j$ the harmonic number. The monotone quotient and the omitted central cell each cost $O(t_j^{-1/2})$. This leaves zero, with no free constant.
* The $x$ coefficient after removing $x^{-1/2}/\pi$ from $U_0$ is $-3/4$. In $4\pi^3 N x^{3/2}U_1$ it is $2K-1-\tfrac32(\Lambda+\log t)$. The correction from $\alpha(P'-\sqrt t/\pi)+\beta S_0$ produces $2\alpha(\Lambda+\log t+2)+2\pi^2\beta$, the same value. The next analytic and logarithmic Taylor terms give (8) through three derivatives, retaining the separate $|\log(t/N)|$ near zero.
* With denominator $t-\tau$, the half-line log transform at exponent $-1/2$ has sign minus and coefficient $\pi^2$. Hence $\mathcal H_+P'=-S_0$ and $(\mathcal H_++\partial_t)P'=S_1$. Both the change of denominator under reflection and the derivative of the reflected argument carry a minus sign. The changes to (9) therefore agree. Each exterior square-root tail in $F_*$ contributes $+2\alpha\sqrt{M+N}/(\pi\sqrt N)$ to the divergent integral.
* If $a=(\sqrt N+\beta/\sqrt N)/2$, put $T_k=V_k+a(-1)^k$ on the nonnegative half-line and zero elsewhere. The full-line sequence $T_k-T_{N-1-k}-a(-1)^k$ has exactly the profile in (10) before adding $F_*$ inside, and exterior values $V_k$ on the right and $-V_{N-1-k}$ on the left. The bilateral alternating transform vanishes, also for cutoffs differing by a fixed number of terms. Moving the exterior contributions to the other side gives exactly the signed errors used in (13) and (23).

## Uniformity of the residual and the ramp

In (13) a separation $d$ across a corner occurs at most $\min(d,N)$ times, so the range $1\le d\le2N$ costs $O(N)$ after division by $d$. For larger indices the kernel sum is at most $2N/k$. This gives $O(L^2/N)$ without a pointwise logarithmic loss. Removing the constant numerator in the continuous and discrete transforms leaves the omitted midpoint $-F_*'(t)$, so that the derivative in (14) is subtracted on the left.

For (14), the first positive cell is treated by integration when $t=1/2$. At the other sampled points $t\ge3/2$ it is separated by at least $t/3$. The remaining cells meeting $(t/2,3t/2)$ have positive coordinate at least $t/4$, allowing the third derivative estimate. The cells near the other endpoint are separated by at least $N/8$ for $N\ge16$, including an integer cell crossing $3N/4$. Summation of the remote second derivative bounds costs $O(LN^{-2})$. Since $\sum_{j<n}t_j^{-1/2}=O(\sqrt N)$, the continuous and midpoint errors together cost $O(L/N)$. The two scales in (15) and (23) are uniform because $(1+\log z)^q/\sqrt z$ stays bounded for $z=N/p\ge2$, $q=1,2$.

In (16), the identity $\sum_{j<M}Z_j=Q(M)$ gives the half-weight at the final integer. For real $p=M+f$ the extra term $(f-1/2)_+ Z_M$ switches on at exactly the midpoint. The ramp error from $R$ has normalized size $O(Lp/N^2)$ even for a fractional last cell. The leading integral and both logarithmic terms agree with SA Lemma 6.2. The two signs of the wave at $\delta=1/4$ follow from $N=8k+2,8k+6$.

## The quadratic logarithm

SA Lemma 3.2 bounds the remainder of $D$ by a quadratic term with only one logarithm. Thus the highest quadratic logarithm of $e^{-D}$ comes solely from half the square of the linear logarithm. For $W^s,Z,Q$ the three transfer constants are $1/(4\pi^4\sqrt\pi\,\Gamma(\nu))$ at $\nu=-3/2,-1/2,1/2$. They are $6,-4,8$ in units of $c_*$. In (19) the $x^{-3/2}$ coefficient receives $3$ from $\alpha Z$ and $-8$ from $\beta S_1$. The remaining $N^{-3}L^3$ terms are absorbed by $N^{-2}L$, and the extra squared logarithm in $x$ is integrable with the stated tail weight.

In (21) the branch of $q$ gives $q^5=i[x(1-x)]^{5/2}$ inside. Near zero the first analytic term is $i c_*(6z^{-5/2}-5z^{-3/2})+O(|z|^{-1/2})$, canceled by $-iD_2$. Reflection cancels the other endpoint. Only integrable singularities remain.

An independent real-variable argument verifies (21). Extend $a(x)=1/\sqrt{x(1-x)}$ and $b(x)=(x-1/2)a(x)$ by zero outside $(0,1)$, and put $g(x)=x_+^{-1/2}$ with zero extension. With distributional derivatives,
$$
 \frac{U_2}{c_*}=16(a'-b''),\qquad
 \frac{D_2}{c_*}=8g''+10g'
$$
on their supports, with the homogeneous finite parts at the endpoints. These extensions have no point masses because the local powers are half-integers. The singular powers cancel in the combination defining $G$, leaving its ordinary integrable representative. On $(0,1)$ the transforms of $a,b$ are respectively $0,-\pi$ by the arcsine integral, while the transform of $g$ is zero on $(0,\infty)$ by the half-line identity. Differentiation commutes with these transforms, for example by testing against smooth functions supported away from the endpoints and passing to infinity with a cutoff. This proves the claimed zero transform for $G$.

In (22) the exceptional endpoint cells contribute $O(\sqrt N)$ in total before the harmonic factor. The kernel error $b_m$ is odd, so subtracting $f_j$ costs nothing and leaves a summable bound using $\sum |m b_m|<\infty$. This makes the added residual $O(L^3N^{-3/2})=O(L/N)$. The integrated coefficients in §9 then give $16c_*/p$ and $(64-24)c_*/N$ multiplying $\log^2p$. The finite parts of the ramp against $x^{-5/2},x^{-3/2}$ are $4/(3\sqrt\delta),-4\sqrt\delta$. Only the integrable difference $U_2-D_2$ permits the exchange of logarithms at this step, at cost $O(\log(2p)/p)$. Integrating $16c_*(a'-b'')$ twice gives $J(\delta)$ as stated.

## Numerical replay and file identification

I ran both diagnostic scripts with Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1. All assertions passed. At $N=8192$ the three successive absolute residual sums were about $0.021205462$, $4.72445126\cdot10^{-6}$ and $3.97034362\cdot10^{-6}$. The four second-difference estimates through 16384 agreed with the work log. These estimates are diagnostics only. A uniform $O(\log(2p)/p)$ remainder alone does not imply small enough second differences to recover $J$ by that procedure.

Reviewed SHA-256 digests follow.

    3D658C67D2DC1B3D30F52BA46CF44231208F7D5A211DC2584D3E50640B94DCA7  proof.md
    3F6E609C455AF1C24909142967E84181974ABA3B548CFE0F5983C0955956B939  higher.md
    FC19BE585A45AED6A30C7A87678FD0E2BFD70468B77D2C6052D53A563AE1E54A  check.py
    FBECDD522D2B68594D0E0EF8929E4A7B2DABAA840AF21D7616867DBD0994F676  check_higher.py
