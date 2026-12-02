# Two adaptive uses can distinguish thermal-loss channels better than every parallel strategy

Yohtaro Soga · Independent researcher  
Analytical supplement to Physics Commons PC-384, Issue 24

## Statement

Let the two hypotheses be equally likely, with a thermal environment of mean photon number one at each independent channel use. Each hypothesis separately must satisfy the same budget: the mean photon number sent on the first use plus the unconditional mean photon number sent on the second use is at most $1/2$. The second mean includes the probabilities of every feedback outcome **under that hypothesis**. Idler registers and controls are noiseless and unrestricted, as in the problem. Both strategies always call the channel twice.

At transmissivities $(0,1)$ the minimum parallel error, allowing arbitrary joint input, idler and collective receiver, is $(1-L)/2$, with $L=(27+\sqrt{1033})/64$. We give an adaptive strategy whose error is strictly smaller by
$$
g=\frac{7336m^2-3448m-1633}{369664(1+m^2)}>\frac1{625},
\qquad m=\frac{L+1/32}{L+1/8}.
$$
The parallel and exhibited adaptive errors are respectively $0.0379662706\ldots$ and $0.0360281858\ldots$. The adaptive protocol uses mean total energies $1/2$ under the identity and $10699/23104$ under the thermal replacer. The separation persists for *strictly interior* pairs. In beam-splitter coordinates $\eta=\cos^2\theta$, for $0\le\theta_H\le10^{-4}$ and $\pi/2-10^{-4}\le\theta_L\le\pi/2$ the parallel error exceeds an attainable adaptive error by more than $8\times10^{-4}$. The order of the two transmissivities is $\eta_L<\eta_H$.

The same unrandomized circuit also separates the two classes at $(\eta_L,\eta_H)=(0.0001,0.9999)$. There its error is below $0.0365172$ while every parallel protocol has error above $0.0367052$. This gives a separation with both channels strictly thermal-loss and the two per-hypothesis budgets strictly satisfied. The absolute optimal adaptive error, general interior pairs and the estimation problem remain open. [Interior channel simulation and proof](interior.md) · [Official PC-384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-384)

## The parallel optimum over the full bosonic input space

Write $q_i=2^{-(i+1)}$ for one thermal output's photon probabilities. At the endpoints the outputs of a pure parallel signal–idler probe are its original projector and its idler marginal times $\tau^{\otimes2}$. Mixed probes are covered by purification. The positive part of their difference has at most one eigenvalue $\lambda>0$. The positive eigenvalue solves $\langle\psi|(\lambda I+\rho_R\otimes\tau^{\otimes2})^{-1}|\psi\rangle=1$. Let $s_\alpha$ be the signal Schmidt probabilities and $w_\alpha$ the signal Schmidt vectors, completing their basis by zero eigenvalues. Expanding the resolvent in the two-mode Fock basis $|ij\rangle$ gives
$$
1=\sum_{ij,\alpha}|\langle ij|w_\alpha\rangle|^2
\frac{s_\alpha}{\lambda+q_iq_j s_\alpha}
\le F_\lambda(p):=\sum_{ij}\frac{p_{ij}}{\lambda+q_iq_jp_{ij}},\qquad
p_{ij}=\sum_\alpha|\langle ij|w_\alpha\rangle|^2s_\alpha.
$$
The inequality is Jensen's inequality in each row. The diagonal vector $p$ retains the same mean energy. Its twin-number purification attains equality. This reduction and the general parallel optimum are given in the earlier PC-384 analysis. The following direct check supplies the unrestricted converse at the parameters used here. [Earlier result, exact parallel uses](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc384/proof.md)

Take $p_{00}=1/2$, $p_{10}=p_{01}=1/4$, all others zero. Its secular equation is $(1/2)/(L+1/8)+(1/2)/(L+1/32)=1$, giving the stated root. At this positive root the partial derivative of $F_L$ on shells $i+j=0,1$ is respectively $d_0=L/(L+1/8)^2$ and $d_1=L/(L+1/32)^2>d_0$. Every inactive derivative is $1/L$. To prove global optimality, the affine majorant $d_0+(d_1-d_0)(i+j)$ must dominate $1/L$ at shell 2 and hence all larger shells. Writing $H(t)=1-(1+t)^{-2}$, this condition is $H(4t)\ge2H(t)$ with $t=1/(32L)<1/27$. Indeed $H(4t)/H(t)=4(2+4t)(1+t)^2/[(2+t)(1+4t)^2]>4(27/31)^2>2$. The concave tangent inequality, normalization and the energy bound now give $F_L(p)\le1$ for every feasible distribution, allowing infinite tails. Thus no parallel probe has $\lambda>L$.

Let $A=1/\sqrt2$ and $B=1/2$. In the ordered matched basis
$$
|ij\rangle_R|i\rangle_{1}|j\rangle_{2},\qquad (i,j)=(0,0),(1,0),(0,1),
$$
the optimal probe has vector $\psi=(A,B,B)^T$. A normalized positive Helstrom eigenvector is $w=(u,v,v)^T$ with $u/v=\sqrt2\,m$ and $v=1/\sqrt{2+2m^2}$, by the resolvent formula. The receiver deciding identity on $|w\rangle\langle w|$ attains the parallel optimum.

## The adaptive interrogation

Send mode 1. While holding the return, mode 2 and the idler, measure the *single binary projector* onto the span $K$ of the three matched basis vectors above. Neither the idler label nor the individual occupations are read. Under the identity hypothesis this outcome succeeds with probability one and leaves the entire coherent superposition intact.

On failure, store a rejection flag, send vacuum on the second use and decide thermal replacer. On success, apply a joint rotation $U$ on $K$ around the unit axis $\psi$. This fixes the identity state exactly. In its orthonormal basis choose the sign by
$$
G=\begin{pmatrix}0&-B&B\\ B&0&-A\\-B&A&0\end{pmatrix},\qquad
U=(17/19)I+(2/19)\psi\psi^T-(6\sqrt2/19)G .
$$
The sine and cosine of this rotation have squares summing to one. Send the resulting mode 2. On the success branch apply the same final binary projector $|w\rangle\langle w|$ in the output matched basis of both returns and the idler. No auxiliary energy constraint on gates is part of the model. The energy entering each channel use is counted below.

For the replacer hypothesis, trace out the original first signal, insert a fresh thermal return, and project onto $K$. The resulting **unnormalized** state and the effect on $K$ representing the final false-identity probability after the second replacer are
$$
T=\begin{pmatrix}qA^2&0&qAB\\0&kB^2&0\\qAB&0&qB^2\end{pmatrix},
\qquad
O=\begin{pmatrix}qu^2&quv&0\\quv&qv^2&0\\0&0&kv^2\end{pmatrix},
\qquad q=1/2,\quad k=1/4 .
$$
For $T$, the partial trace over the *first original signal* keeps coherences within fixed $i$. For $O$, contracting the final receiver against the *second thermal output* keeps pairs at fixed $j$ and weights them by $q_j$. The entire failure branch has zero false-identity probability. At $U=I$ the projection changes neither endpoint error: under the replacer the unmatched components of the first return were already orthogonal to the support of $w$ at the final receiver, including their cross terms. The adaptive gain, with the priors included, is exactly $\operatorname{Tr}[O(T-UTU^T)]/2$.

For a reproducible calculation with rational matrix entries, use the similarity $X\mapsto D^{-1}XD$, $D=\operatorname{diag}(\sqrt2,1,1)$. In these coordinates the rotation and input are
$$
\widetilde U=\frac1{38}\begin{pmatrix}36&7&-5\\-10&35&13\\14&-11&35\end{pmatrix},
\qquad
\widetilde T=\begin{pmatrix}1/4&0&1/8\\0&1/16&0\\1/4&0&1/8\end{pmatrix}.
$$
Use $\widetilde U^{-1}$ on the right. For $\widetilde S=\widetilde T-\widetilde U\widetilde T\widetilde U^{-1}$, the coefficients of $m^2,m,1$ in $\operatorname{Tr}(OS)/v^2$ are $917/11552,-431/11552,-1633/92416$. These give $g$ in the statement. Since $L>27/32$, $9/10<m<1$. The numerator polynomial increases on this interval, and substituting $9/10$ in the numerator and $2$ for $1+m^2$ in the denominator proves $g>1/625$.

The mean first-use energy is $B^2=1/4$ under both hypotheses. On the identity branch the second input is the original mode in $\psi$, of mean $1/4$. Under the replacer the second mean is $(UTU^T)_{33}=4923/23104$; this is unconditioned since $T$ includes the success probability and failures send vacuum. The respective sums are $1/2$ and $10699/23104<1/2$. In particular it would be incorrect to reuse $B^2$ as the unconditional second mean under both hypotheses after the feedback rotation.

## An explicit interior rectangle

In any single use purify the signal and the fresh thermal environment. The generator of a change of beam-splitter angle can be taken as $H=i(a^\dagger b-ab^\dagger)$. For signal mean photon number $x$ and independent thermal mean $N$, its second moment is $(2N+1)x+N$, as $\langle b\rangle=\langle b^2\rangle=0$. The spectral inequality $|e^{-ihy}-1|\le|hy|$ bounds the change of the purified vector's norm, hence the trace distance between the reduced outputs, by $|h|\sqrt{(2N+1)x+N}$. Finite mean suffices by number truncation or by the form-domain bound. Write trace distance as one half of the trace norm.

For **any** two-mode parallel probe with total signal energy at most $1/2$ the angular generator is $H_1+H_2$ on a joint dilation. The two fresh thermal modes are independent and centered, so the cross expectation is zero for arbitrary correlated inputs and retained idlers. The trace distance of each joint output from its endpoint version is therefore at most $h\sqrt{7/2}$ at $N=1$, when its angle differs by at most $h$. With equal priors, total error for every fixed receiver changes by at most $h\sqrt{7/2}$. The infimum over all probes and measurements inherits this uniform bound.

For our adaptive protocol each first input costs $1/4$, and the second mode is supported on the vacuum and one-photon subspace for either flag and all channel parameters. A two-step hybrid comparison and contractivity bound each final state's trace distance from its endpoint state by $h(\sqrt7/2+2)$. Moreover the unconditional second-use photon cost differs from its endpoint value by at most $h\sqrt7/2$. This follows before the second use since the second number operator is an effect on the occupied subspace and the intervening operations are trace preserving when the flag is retained.

Randomize before the first use: with probability $1/2500$ send two vacua and make a fair random decision, otherwise use the above protocol. This consumes at most $(1-1/2500)(1/2+h\sqrt7/2)<1/2$ under each hypothesis when $h\le10^{-4}$. Its error increases by at most $1/5000$ from this randomization, plus the hybrid continuity cost. Consequently the parallel minimum minus this attained error is at least
$$
g-\frac1{5000}-10^{-4}\!\left(\sqrt{7/2}+\sqrt7/2+2\right)>8\times10^{-4}.
$$
Choosing $0<\theta_H\le10^{-4}$ and $\pi/2-10^{-4}\le\theta_L<\pi/2$ gives pairs strictly inside $(0,1)$ under both hypotheses, with the original fixed environment and the same budget. The angle width is a sufficient explicit width. The endpoints of the adaptive-advantage region have not been computed.
