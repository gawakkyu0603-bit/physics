# Independent AI review and response

The proof uses the integrated cost and prior upper example as attributed inputs. The asymptotic conclusion is one-sided. We do not infer a positive limiting gap.

# Independent adversarial review of the neutral-coating bound

Internal AI review of PC-91060. I checked the draft with SHA-256 prefix b4381a503c1d and its Python checker d1811f41fa7d against [proposal #9405](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405) and [Zhang and Cui, §§1–5 and 10–12](https://github.com/DelicateNorman/neutral-coating-contrast/blob/21635d2a6edbb0ca807dea9f2ebd88e0b2105106/proof.tex).

**Assessment.** I found no blocking error in the partial result. The infimum need not be attained. The lower bound quantifies a necessary excess even if this excess tends to zero. Both a vanishing excess and a positive limiting gap remain consistent with the result.

## Spectral and analytic checks

For the shear products write $r=w_m/w_N$. Subtraction of the two spectral costs gives $w_N(r-1)-\log r$, which equals $w_N\psi(r)+(1-w_N)\log(1/r)$. The sign of the weighted log term is needed only after integration and passage to the lower limit. For an individual conjugate pair with normalized quadratic $1+bz+cz^2$ and $b,c>0$, the difference of its squared boundary modulus from one is $y^2(b^2-2c+c^2y^2)$. Thus the single sign change has the required direction. Removing the roots in the indicated disks leaves a nonnegative weighted integral for the remaining factors. The paired logs for the retained roots have a locally uniform quadratic bound near zero and an integrable majorant after division by $y^2$ at infinity. Additional multiplicity can only increase the limit. Fatou's lemma applies to the other term separately.

For the exact matrix, the terminal condition gives $P u(0)-Q p(0)=0$ with $p=-v$. The inward combinations $ku+p$ and $ku-p$ gain opposite exponential factors. The ratio of the latter to the former contracts in the closed right half-plane during each inward step. A fixed finite sequence of disk automorphisms and such contractions keeps it uniformly inside the disk for each coating, even on the imaginary axis. This controls $Q/P$ and excludes an extra unbounded harmonic term in the Poisson representation. No bound uniform in the number of layers is required.

Both test functions satisfy $0\le h<1$ at every finite frequency. In particular $h/(1-h)=y^4/[s(s+2y^2)]$ for the second test. Differentiation is with respect to $s=x^2$. The second moment is finite for $N\ge2$. I checked the two moment formulas by rational partial fractions for $2\le N\le129$, using coefficients $b_j=2(-1)^{j-1}(N!)^2/((N-j)!(N+j)!)$. The moments are $\sum b_jj$ and $-\sum b_j j^3$, the latter using $\sum b_jj^2=0$ before integrating.

## Spatial variation and constants

Normalizing $u(0)=1$ makes its parameter variation vanish at zero. Integrating $\sigma(u')^2$ by parts cancels the bulk term against $s\sigma u^2$. The resulting outer endpoint contribution is $-xu(1)^2$ before division by $s$. This cancels the added endpoint term, leaving $Y/x$. The same cancellation in the first variation makes the envelope derivative exact. The spatial estimate follows directly from
$$
 \int_0^1 p^2/\sigma\,dt
 \ge K^{-2}\int_0^1 p^2\sigma\,dt
 \ge (Y^3-p(1)^3)/(3xK^2).
$$
The remaining positive endpoint term absorbs the subtraction because $p(1)=u(1)\le1$. This yields $g g'\ge 1/(3K^2)$ with the claimed sign.

Replacing the integrated excess by the larger contrast excess preserves the product bound. Taking a feasible sequence down to the infimum first, with $x$ fixed, is legitimate. Then $x=K_N^{2/3}$ sends the two error scales to zero on bounded subsequences of the scaled excess. Since $A_N\to1/2$, the limiting product is the scaled excess itself. The prior leading estimate gives the factor $1/4$ on changing to logarithmic normalization.

The supplied checker reproduced its saved output. At $N=40$, $x=4$, $D=0.00458$, $K=7.075$, the right side of (1) minus the tested left side is exactly $5142127070453/644319133476562500>0$. This uses the witness reported in §12 of the proposal. I did not independently recertify that witness or the earlier synthesis theorem.

## Additional finite check

The same method even gives $C_{40}-L_{40}>0.00474$. To see this, define
$$
 G(r)=\frac2\pi\int_0^\infty \frac{r^2}{r^2+y^2}w_N(y)\,dy
     =\sum_{j=1}^N b_j\,\frac{jr}{r+j}.
$$
For the first test use $\log(1+q)\le q-q^2/[2(1+q)]$ with $q=y^2/s$, verified by differentiation. This replaces $A_N$ by $(A_N+G(x))/2$. For the second use the exact expression for $h/(1-h)$ above, giving $(A_N-G(x/\sqrt2))/(2s)$ in place of $B_N/s^2$. Since $G$ is increasing, replacing $x/\sqrt2$ by $707x/1000$ is conservative. With $N=40$, $x=7/2$, $D=474/100000$ and $K=7075/1000$, exact rational substitution into this modified product multiplied by $3K^2$ puts it strictly between $0.9991$ and $0.9992$. This improves only the finite example.

The spectral formula and stable-root comparison come from the proposal. The retained convexity loss combined with the differential constraint supplies additional information. Both identifier spellings yielded only the proposal in my repository search. That limited comparison does not establish worldwide priority.
