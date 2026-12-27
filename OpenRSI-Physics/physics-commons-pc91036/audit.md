# Independent AI review and response

The proof uses the cofactor calculation to fix all constants. We changed the background pointer to Eq. (2.15) and Lemmas 3.1 and 3.2 rather than relying on a printed normalization. This review precedes external review.

# Independent mathematical review of PC-91036

**Verdict.** The proof establishes uniqueness for every finite $L>0$ and integer $N\ge 2$ in [Zhang and Cui's stated optimization problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9244). I found no missing case in the argument. The important distinction is between a spectrum that can be realized within the interval and one that forces its realization to occupy the entire interval. Only the latter is needed for the final uniqueness step.

This is an AI-assisted mathematical audit of *Uniqueness of the optimal thin scattering screens by spectral interpolation*. It carries no implication of a decision by the organizers.

## Cardinality and the comparison at fixed frequency

The compactification by zero weights and repeated sites preserves the positive spectrum by the Gram representation. At the optimal root $t_*$ a strict decrease in $F$ would strictly increase the root. The sign of this comparison is essential. The two-site test gives $t_*>1$, so any optimizer has at least two sites. In the product defining $t_*$ each factor is then strictly less than two.

Allowing one additional site probes a feasible one-sided derivative when the cap is slack. The Gram operator varies linearly in the new mass, avoiding the square root singularity of the enlarged matrix at mass zero. Existing masses have equal first derivatives by two-sided transfers. On a gap the derivative function satisfies $D''=2D+2t_*^2(v')^TWv'>0$ because $v\ne0$ and $W$ is positive definite. Equal endpoint values force a strict improvement on inserting any interior point and reducing an existing mass. Thus the midpoint comparison later in the proof always involves lists of equal length.

## Inverse problem and equality in the width bound

I checked both directions of the correspondence. Consecutive innovations for the exponential kernel have diagonal covariance after normalization. Positive diagonal mass scaling preserves the negative off-diagonals of the tridiagonal inverse. Conversely the inverse of a positive definite tridiagonal matrix with strictly negative adjacent entries is strictly positive entrywise by a convergent nonnegative geometric series and connectivity. Taking the Schur complement at a separating index gives multiplicative correlations. Strict positivity of two-by-two principal minors makes all recovered gaps positive. Trace one fixes the normalization of the masses.

An independent way to check the equality case is to write the entire excess in squared exponential span as a sum of squares. Use the manuscript's endpoint components $u_j,v_j$, span $\ell$, and put

$$
\alpha_j=\lambda_j u_j^2/T_{11},\qquad
\beta_j=\lambda_j v_j^2/T_{nn}.
$$

Both lists are positive probabilities, since the endpoint components cannot vanish by the tridiagonal recurrence. The corner cofactor has constant numerator $\prod_i|A_{i,i+1}|$ in the resolvent of $A-zI$. Dividing the absolute pole coefficients by the value at zero gives

$$
H_j=\frac{\lambda_j|u_jv_j|}{T_{1n}}
    =e^\ell\sqrt{\alpha_j\beta_j}.
$$

Consequently, with $H=\sum_j H_j$,

$$
e^{2\ell}-H^2
=\sum_j\frac{(H_j-H\alpha_j)^2}{\alpha_j}.
$$

Equality fixes every $\alpha_j=H_j/H$. This determines $u_j^2$ by normalizing $H_j/\lambda_j$, which is proportional to $1/|P'(1/\lambda_j)|$. Conversely these weights force the displayed excess to vanish in the reconstructed array. This rules out any extra freedom from an unknown product of off-diagonals.

The alternating monomials form a basis on the distinct reciprocal nodes by Vandermonde invertibility. In a candidate matrix the coefficient of $e_{k+1}$ in $(-A)^k e_1$ is the product of the first $k$ absolute adjacent entries and is strictly positive. All later coefficients vanish. Gram–Schmidt therefore recovers the coordinate basis with fixed signs. The multiplication matrix construction supplies existence, and the coordinate argument rules out a second matrix with the same first-row weights, even one obtained by reversal.

## Convexity and global uniqueness

Along a trace-preserving line the ratio $H_j(\lambda+\epsilon h)/H_j(\lambda)$ equals

$$
(1+\epsilon u)^{n-1}
\prod_{k\ne j}(1+\epsilon(u-z_k))^{-1}
$$

near zero. The denominator signs stay fixed in the ordered chamber. The second derivative of this ratio is $s^2+\sum z_k^2-2us$. The trace equation removes $u$, and completing the square gives the manuscript's expression. The final coefficient is at least $1+2\lambda_j-(1-\lambda_j)^2=\lambda_j(4-\lambda_j)>0$. A zero direction of this quadratic form would have $s=0$, all $z_k=0$, then $u=0$ and $h=0$. Convexity is established on the ordered trace-one chamber, which suffices for every interpolation used.

All coordinates of either optimal spectrum are strictly below $1/t_*$. So are those of their midpoint. Strict convexity of $f$ on this interval excludes distinct optimal spectra by the feasible midpoint. A common spectrum with slack width would admit a small move toward the equal list, decreasing $F$ by strict Jensen convexity. Every difference of entries scales by $1-\epsilon$ and remains nonzero for $0<\epsilon<1$. Only sufficiently small $\epsilon$ is needed for feasibility. Hence $H=e^L$ and all optimal realizations attain the width bound. The equality analysis fixes the gaps and masses and the interval fixes the origin. This comparison covers disconnected sets of candidate supports and needs no continuation in $L$.

## Source comparison and verification

- The [proposers' pinned note](https://github.com/DelicateNorman/scintillation-screen-optima/blob/307ce74f33be151ed36ae4ffd67d645fb9d64545/proof.tex) contains the fixed-root and site-insertion arguments in Sections 2–3, the reflection result and special regimes in Sections 4–8, and the obstruction to joint convexity in Section 11. Its optimizer results are properly credited. The spectral proof avoids the coordinate Hessian obstruction and is independent of the prior special-case certificates.
- [Genest, Tsujimoto, Vinet and Zhedanov, Section 3](https://arxiv.org/pdf/1605.00708) give the classical endpoint-weight dependence and uniqueness for persymmetric Jacobi matrices. For citation precision one can refer to Lemmas 3.1–3.2 and Eq. (2.15), taking weights proportional to $1/|P'|$ and normalizing to sum one. The manuscript derives its own normalization and requires no external prefactor. This comparison does not assess worldwide priority.
- I reran the supplied checker with Python 3.14.11 and assertions enabled. All 54 reconstructed arrays, 4,122 directional derivatives and 27 midpoint tests agreed with the recorded output.
- As a separate numerical test I formed the original symmetric matrix from Section 8's decimal $a_0,y_0$ using masses $(a_0+d,1/2-a_0,1/2-a_0,a_0-d)$ and adjacent correlations $(\sqrt{y_0},1/(4y_0),\sqrt{y_0})$. With 90-digit decimal arithmetic, Jacobi rotations and Newton iteration on the product, $d=0$ gave $H\approx4$ and $t\approx1.426042447598686214$. At $d=0.01$ I obtained $H\approx3.995572639922633389$ and $t\approx1.425831184112708808$. The squared-span identity above had absolute residual below $10^{-78}$ in both tests. These are finite consistency checks. The general conclusion rests on the analytic argument.
