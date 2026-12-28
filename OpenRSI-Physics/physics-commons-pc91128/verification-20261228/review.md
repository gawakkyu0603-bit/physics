# Verification of the three limiting steps in PC-91128

I compared [the supplement](supplement.md) with §§2–6 of the [submitted solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/10526) and the [request for verification](https://github.com/OpenRSI-Foundation/physics-commons/issues/10526#issuecomment-8128497194). I find the compactness, lower limit and transport density arguments sufficient. The following details give explicit checks at possible failure points. The angular reduction and the fixed ellipse result remain inputs from [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905).

## 1. Remote components and a common center

For independent uniform points in sets $U,V$ with area radii $r,s\le1$, let $D$ be the excess expected squared distance capped at $128^2$, measured against concentric disks. If $D<1$, the expected capped cost is at most 2, so the probability of distance at least 4 is at most $1/8$. Conditioning on the second point supplies a center with first-set fraction at least $7/8$ inside radius 4. Independence then bounds the second-set fraction outside radius 8 by $(1/8)/(7/8)=1/7$. In either replacement the retained fraction of the opposite set is at least $6/7$. The first replacement can only increase its own retained fraction. The worst decrease per replaced fraction is bounded below by
$$
\gamma=\frac{6(56^2-10^2)-128^2}{7}=\frac{1832}{7}.
$$
This survives capping because $56<128$. After replacement all pair distances are at most 128, permitting the ordinary variance decomposition.

For the edited sets $U',V'$ with centers of mass $z,w$, write $e_U,e_V$ for their symmetric differences from disks at these centers. In the area coordinate $\pi|x-z|^2$, removing and adding equal mass $e_U/2$ has minimum moment cost $(e_U/2)^2/\pi$, by filling the closest layers. Dividing by the area gives
$$
D\ge\gamma(p+q)+|z-w|^2+e_U^2/(4\pi |U|)+e_V^2/(4\pi |V|),
$$
where $p,q$ are the removed fractions. In particular $D\ge0$. At common center $z$ the sum of the two original mismatches is at most
$$
2\pi(p+q)+e_U+e_V+4s|z-w|
\le (2\pi/\gamma+4\pi+4)\sqrt D<17\sqrt D .
$$
For $D\ge1$ the trivial bound $4\pi$ suffices. This controls the sum before squaring.

For $128\le\rho\le256$, ordinary rearrangement at each ball layer gives a Gaussian deficit at least $|U||V|D/(256^2 e)$. Indeed $\int_0^{128}2l\,{\bf1}_{d<l}\,dl=128^2-\min(d^2,128^2)$. The scale weight has positive integral on this interval. Area lower bounds for interior levels therefore suffice. Choosing a reference level on one fixed interval and using the translate discrepancy comparable to $\min(1,|z-w|)$ fixes one translation. For larger intervals one must average over **all** reference levels using the already fixed translation. A single good level chosen initially need not work on every larger interval. The supplement uses the valid averaging order.

## 2. Weak compactness and the lower limit

On a fixed interior product of level and scale intervals, the integrated symmetric difference is $O(|t|)$ and the discarded shell mass is $O(t^2/\eta)$ for $\eta=\sqrt{|t|}$. The first moment in the area coordinate bounds the squared signed mass even when a ray has many disjoint components. Dividing the area balance by $tr$ leaves an angular mean error $O(|t|/\eta)$ in integrated absolute value. These facts give zero-mean weak limits on a single diagonal subsequence.

After division by $t^2$, the discarded part of the Gaussian product costs $O(|t|/\eta)$ by the product of the two integrated mass bounds. Projecting the retained part costs $O(\eta)$. On this compact product the scale-integrated kernels converge in Hilbert–Schmidt norm. For the corresponding operators $T_t\to T$ and weakly convergent bounded shell densities $A_t\rightharpoonup A$,
$$
\|T_t A_t-TA\|\le \|T_t-T\|\,\|A_t\|+\|T(A_t-A)\|\longrightarrow0 .
$$
Hence the product converges. The local squared terms require only lower semicontinuity. The linear perturbation kernel is Lipschitz on these fixed scales even at zero, since its angular factor is multiplied by a quadratic zero. The one-shell projection and discarded errors thus vanish as stated.

As a separate check of mode removal, prescribe two pure angular modes on the disks using the exact area coordinates $w_r=t r a\cos(j\theta)$ and $w_s=t s b\cos(j\theta)$ at their boundaries, for $j\ge1$. The modes integrate to zero, so area is fixed exactly. Ordinary isotropic rearrangement forces the quadratic form with diagonal $g_1$ and off-diagonal $-g_j$ to be nonnegative for every $a,b$. This also works for sine modes. Only the fourth cosine couples to the linear kernel. Its full quadratic polynomial including the constant is nonnegative by the anisotropic rearrangement deficit. Thus one can exhaust the compact products **after** taking the lower bound, by monotone convergence of this projected cost. There is no uniform expansion of the minimizing sequence at arbitrarily small scale in this argument.

## 3. Boundary trace and recovery

[Ros-Oton and Serra, Corollary 1.6(a,b)](https://arxiv.org/pdf/1207.5985#page=6) applies to a bounded weak disk solution with $s=1/2$ and $f(x,u)=\lambda u$. On a segment of length comparable to boundary distance $x$, the finite difference costs $O(x^{-1/2})$ by global Hölder continuity. For $1<\beta<3/2$ the derivative error costs $O(x^{1/2-\beta}x^{\beta-1})$ by the interior estimate. The barrier identity follows from [Dyda, Kuznetsov and Kwaśnicki, Theorem 3](https://arxiv.org/pdf/1509.08529#page=12) with dimension two, order one and both polynomial degrees zero. It gives $|D|\sqrt{(1-r^2)_+}=\pi/2$ in the disk. The interior bump has strictly negative image uniformly on the comparison annulus, yielding a positive limiting quotient.

In particular $u(1-x)=b_*\sqrt x+o(\sqrt x)$ with $b_*>0$. Subtracting endpoint values on a dyadic shell gives mass asymptotic to $b_*(1-2^{-1/2})2^{-j/2}$ for $d\nu=r(-u')\,dr$. The shell difference kernel is bounded below by a constant times $2^{2j}$ on same and adjacent shells for large $j$. This gives the factor $2^j$ in the variance and mean-increment sum. The summable geometric convolution taking increments to the limiting trace has norm at most $2+\sqrt2$ on $\ell^2$. The residual after subtracting a smooth extension of the trace is therefore square integrable with weight $x^{-3/2}d\nu$. This is precisely enough for the edge cutoff estimate, including the region $4\delta<x<1/4$ where $\sqrt\delta/x^2\le x^{-3/2}/2$. At the center the comparable-radius cost integrates as $\delta^{-2}\int_0^{4\delta}R^4\,dR=O(\delta^3)$. For separated radii above $4\delta$ the larger-radius integral near zero adds at most a logarithm. Interior smoothing then follows on a slightly larger annulus with the exterior separated.

For a fixed smooth test, change variables by the area-preserving flow before taking scale derivatives. The absolute integral over levels of the product of two differences of nested level indicators equals $(u(X)-u(Y))^2$. This verifies domination by the finite isotropic energy after integrating the differentiated Gaussian bounds in scale. The upper argument fixes the test before taking the limit and only then takes the infimum. For the disk, inward dilation is continuous in the whole-space $H^{1/2}$ norm and gives room for smoothing. An interior smooth fourth cosine coefficient and its radial derivative vanish to orders at least four and three at zero, so removal of the center costs $o(1)$ in $H^1$. Strict radial decrease then permits division by $-u'$ on the remaining annulus.

**Scope.** I reran the [finite checker](check.py) and matched its recorded output after newline normalization, including the gain $1832/7$ and 24,470 finite tests. The compactness and density conclusions follow from the analytic estimates above. This review does not evaluate the penalty numerically or audit the separate effective search of §7.
