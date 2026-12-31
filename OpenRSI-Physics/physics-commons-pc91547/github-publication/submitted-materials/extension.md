# An explicit large-time comparison at arbitrary contrast

This is a second partial result for [PC-91547](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648). We use the definitions and equation numbers of [the preceding proof](proof.md). The waiting means may now have arbitrarily large ratios.

Define

$$
 S_0=0,\quad S_j=\sum_{i=0}^{j-1}(m_i-1)\quad(1\le j\le n),\qquad
 P=\max_{0\le j\le n}S_j-\min_{0\le j\le n}S_j .
$$

**Theorem.** Every nonconstant normalized positive periodic sample satisfies

$$
 t\ge 10^{13} P^2,\qquad 1\le k\le\sqrt t
 \quad\Longrightarrow\quad F_k(t)>0
$$

for integer $k$. In particular $t\ge 10^{13} n^2$ suffices simultaneously for all samples of period $n$ and all integer thresholds in that range. Indeed $P\le\sum_i(m_i-1)_+\le n-1$ for nonconstant samples. This gives an explicit cutoff uniform over the samples, including the limit in which one or more waiting means approach zero through positive values. The constant is deliberately loose.

The [fixed source by Zhang and Cui, Theorem 2](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md) establishes eventual strictness for **all** thresholds, with a non-explicit sample-dependent cutoff. Our uniform cutoff concerns the central range through $\sqrt t$. In a large-time assertion the first-passage recursion alone does not extend this conclusion to arbitrary thresholds, since its convolution includes earlier times.

## Proof

The case $k=1$ is covered by ZC Theorem 1. For $k\ge2$, (11) of the preceding proof holds for the quadratic term without any bound on the amplitudes. We replace the small-contrast estimate in (12)–(14) by an estimate for low frequencies that depends on the size of a primitive.

Work on the finite cyclic cell and let $\nabla_\theta x_j=e^{\mathrm i\theta}x_{j+1}-x_j$. Put

$$
 E=r I-D_\theta,\qquad J=r M-D_\theta,\qquad
 r=|s|>0,\qquad |\arg s|\le 2\pi/3 .
$$

These are positive Hermitian matrices, defining norms $\|x\|_E,\|x\|_J$ by their quadratic forms. In both forms the gradient term is $\|\nabla_\theta x\|^2/2$. Since $S_n=S_0=0$, there is a periodic $W$ with $v_j=W_j-W_{j-1}$ and $\max|W_j|\le P/2$, obtained by centering the primitive $S_{j+1}$ between its extremes. Periodic summation by parts and Cauchy–Schwarz give

$$
 |\langle x,V y\rangle|
 \le\frac P2\left(\|\nabla_\theta x\|\|y\|+
                  \|x\|\|\nabla_\theta y\|\right).
 \tag{15}
$$

The phases cancel in $\overline{x_{j+1}}y_{j+1}$, so the same bound works for every twist. In particular, by a two-dimensional Cauchy–Schwarz inequality between the mass and gradient components,

$$
 \|E^{-1/2}sV E^{-1/2}\|\le P\sqrt{r/2}.
$$

Also, using (15) with $y=x$,

$$
 \|x\|_E^2
 \le \|x\|_J^2+rP\|\nabla_\theta x\|\|x\|
 \le \|x\|_J^2+\sqrt{2r}\,P\|x\|_J\|x\|_E .
$$

Solving this quadratic inequality gives $\|x\|_E\le(1+\sqrt{2r}P)\|x\|_J$.

Recall $T=(sM-D_\theta)^{-1}$ and $T_0=(sI-D_\theta)^{-1}$. The real part of $e^{-\mathrm i\arg(s)/2}(sM-D_\theta)$ as a form is $\cos(\arg(s)/2)J\ge J/2$. Hence $\|J^{1/2}T J^{1/2}\|\le2$, with the same assertion for $E,T_0$. The norm comparison and $T-T_0=-T_0 sV T$ imply

$$
 \begin{aligned}
 \|E^{1/2}(T-T_0)E^{1/2}\|
 &\le4P\sqrt{r/2}\,(1+\sqrt{2r}P)^2,\\
 |\langle v,(T-T_0)v\rangle|
 &\le4P\sqrt{r/2}\,(1+\sqrt{2r}P)^2
       \sum_q\frac{|b_q|^2}{r+\lambda(\theta+q)} .
 \end{aligned}
$$

Insert this into (12). With $A=r+\lambda(\theta)$, the other factors in the integrand have absolute value at most $8k/A$. The circle integral estimate used in (13) gives

$$
 |\widetilde F_k(s)-\widetilde Q_k(s)|
 \le\frac{128}{\sqrt2}kP(1+\sqrt{2r}P)^2
              \sum_q\frac{|b_q|^2}{r+\lambda_q}.
 \tag{16}
$$

The large-arc justification in the preceding proof needs one detail here. Estimate (16) is too coarse at infinity. For each fixed positive sample one has $\|T\|=O(r^{-1})$ uniformly in $\theta$ and in this sector by the form bound and $\min m_i>0$. The same holds for $T_0$. Thus (12) is $O(r^{-3})$ there, sufficient to move the contour. The sample-dependent constant is used only in the vanishing limit at infinity. All integrals on the actual inversion path are estimated by (16).

Use the same two rays and connecting arc of radius $1/t$ as for (14). Write $y=rt\ge1$ and $a=P/\sqrt t$. We have

$$
 (1+\sqrt{2r}P)^2\le y(1+\sqrt2 a)^2,\qquad
 (r+\lambda_q)^{-1}\le t/(1+t\lambda_q).
$$

The ray integral contains $\int_1^\infty y e^{-y/2}dy=6e^{-1/2}$. Hence

$$
 \begin{aligned}
 |F_k-Q_k|
 &\le \frac{128}{\sqrt2}(1+\sqrt2 a)^2
 \left(\frac{6e^{-1/2}}{\pi}+\frac{2e}{3}\right)
 kP\sum_q\frac{|b_q|^2}{1+t\lambda_q}\\
 &\le 320 kP\sum_q\frac{|b_q|^2}{1+t\lambda_q}
 \le 2764800\, a\, Q_k .
 \end{aligned}
$$

For the middle bound it suffices that $a\le10^{-6}$, and the last step is (11). Under the stated hypothesis $2764800\,a\le2764800/\sqrt{10^{13}}<1$. Thus the remainder cannot change the strictly positive sign of $Q_k$, proving the theorem.
