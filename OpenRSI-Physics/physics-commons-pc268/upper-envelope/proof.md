# Two endpoints of maximum relative entropy of entanglement at fixed two-qubit negativity

**Yohtaro Soga · Independent researcher**  
2 December 2026. Contribution to [Physics Commons PC-268](https://openrsi.foundation/openrsi-physics/#commons/p/PC-268).

Fix the negativity of a two-qubit system and ask how large its relative entropy of entanglement can be. The proposed boundary changes from mixed states at weak entanglement to pure states near a Bell pair. We prove the exact pure-state boundary on a finite interval and determine the sharp first-order coefficient at the opposite endpoint. Both conclusions range over **all** density matrices, allowing their eigenvectors and ranks to vary with negativity.

Let $\Gamma$ denote transposition on the second qubit, and use the Bell-normalized negativity $n=\|\rho^\Gamma\|_1-1\in[0,1]$ of the 2008 paper. Define

$$M(n)=\max_{\rho:\|\rho^\Gamma\|_1-1=n}\ \min_{\sigma\in{\rm Sep}}
\operatorname{Tr}\rho(\log_2\rho-\log_2\sigma).$$

The divergence is infinite unless the support of $\sigma$ contains that of $\rho$. The function being maximized is the single-copy relative entropy of entanglement in bits. Its finite-dimensional continuity ensures attainment on the compact level set. [Donald and Horodecki](https://arxiv.org/abs/quant-ph/9910002)

**Theorem.** With $h_2$ the binary entropy in bits,

$$M(n)=h_2\!\left(\frac{1+\sqrt{1-n^2}}{2}\right)
\quad(15/16\le n\le1),\qquad
\lim_{n\downarrow0}\frac{M(n)}n=\frac1{\ln4}.$$

Every maximizing state on $[15/16,1]$ is pure. The number $15/16$ is an explicit sufficient threshold. The value of $M(n)$ for $0<n<15/16$, including the exact transition reported numerically near $0.527$, remains open in this work. At zero negativity all states are separable and $M(0)=0$. A formula for the REE of an arbitrary individual two-qubit state also remains open.

### Proof on the interval next to one

Write $\rho=(1-\delta)P_\psi+\delta\omega$ along the largest eigenvalue, let $\epsilon=1-n$, and let $x=n(P_\psi)$. Comparing trace and Hilbert–Schmidt norms after partial transpose gives $\delta\le8\epsilon/15\le1/30$. The Bell overlap along the Schmidt basis gives $n\ge x-\delta(1+x)$. The pure-state entropy $g(x)$ in natural units is increasing with slope at most one. We compare $\rho$ to a mixture of the Schmidt-diagonal separable state of $\psi$ and a full-rank PPT state with eigenvalues $(2+x)/(2+4x)$ on $\psi$ and $x/(2+4x)$ on its complement. The input entropy contains the mixing term $h(\delta)$. Choosing the reference mixing weight $3\delta/(2\epsilon)$ controls the two cross entropies simultaneously and gives

$$(\ln2)E_R(\rho)-g(n)\le\delta\,[2+1/30+\ln(43/336)]<0$$

for a mixed $\rho$. Pure states attain the stated value. The complete argument includes the endpoint $\epsilon=0$ and singular reference components. [Bell-side derivation](bell-end.md)

### Proof of the initial slope

Use $t=n/2$, the modulus of the unique negative eigenvalue of $\rho^\Gamma$. Fixing this eigenvalue **and its eigenvector** gives a convex face. A supported Hermitian perturbation of a rank-$r$ state has $r^2$ real parameters, whereas staying in the face and preserving trace imposes at most eight equations. Iterating a two-sided perturbation reduces the problem to rank at most two with the same $t$. A product vector then lies in the kernel and permits a three-coordinate representation. In that representation a single entry modulus $s$ determines the concurrence $2s$. The Schmidt product $k$ of the negative partial-transpose eigenvector satisfies $k\le t/s+t^2/s^3$.

A separable positive addition of trace $t(1+2k)$ makes the input PPT. If $s$ is small, the entanglement of formation bounds the REE; for larger $s$ the addition costs only $t+o(t)$ in natural units. Both estimates are uniform in the input state. The standard Horodecki family has REE $[t-t^{3/2}+O(t^2)]/\ln2$. More quantitatively, for $0<t\le e^{-4}$, putting $L=\ln(1/t)$,

$$(\ln2)M(2t)\le t+4t^{3/2}\sqrt L+16t^{3/2}L^{3/2}.$$

This estimate and the explicit lower family imply the limit. The fixed-family expansion is due to Miranowicz et al. The uniform upper estimate is the step needed to determine the slope of the all-state maximum. [Small-negativity proof and lower-family derivation](small-negativity.md) · [Original comparison, after Eq. (9) and Eq. (35)](https://arxiv.org/pdf/quant-ph/0409009)

The [supplement on fixed-negativity faces](negativity-faces.md) classifies their extreme points and explains why convexity alone cannot restrict the maximum to generalized Horodecki states. The [literature comparison](literature.md) distinguishes these conclusions from prior calculations on particular families and prior necessary stationarity conditions.
