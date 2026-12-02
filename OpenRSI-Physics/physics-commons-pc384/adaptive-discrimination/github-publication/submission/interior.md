# A parallel converse and a strictly interior two-use example

The adaptive circuit, notation and endpoint benchmark are specified in the [main proof](proof.md). At bath occupancy one and total budget $E=1/2$, the same circuit and the same fixed receiver work, without any randomization, at $\eta_L=1/10000$ and $\eta_H=9999/10000$. Its error is below $0.0365172$. Every parallel strategy has error above $0.0367052$, allowing arbitrary joint input, collective measurement and retained memory. Both costs are strictly below $1/2$. The gap exceeds $0.00018$.

## Simulating the two channels by endpoints

Let $\mathcal L_{\eta,N}$ be the attenuator mixing the signal with a fresh independent thermal mode of mean $N$, and let $0\le\eta_L<\eta_H\le1$. Put $c=\sqrt{\eta_L/\eta_H}$. On each use split the signal with another independent thermal mode at the same $N$, sending the fraction $1-c$ of signal intensity to the queried endpoint box and keeping the other mode. The box is either identity or the thermal replacer of occupancy $N$. Recombine the two paths by the inverse of the first beam splitter, keep the original signal port and finally apply the fixed channel $\mathcal L_{\eta_H,N}$.

Under identity the splitters cancel. Under the replacer the original signal annihilator has amplitude coefficient $c$ in the reconstructed signal port. Specifically, use query $a_Q=\sqrt{1-c}\,a+\sqrt c\,e$ and bypass $a_B=\sqrt c\,a-\sqrt{1-c}\,e$. Under the replacer the retained output is $\sqrt{1-c}\,e'+\sqrt c\,a_B=ca+\sqrt{1-c}\,e'-\sqrt{c(1-c)}\,e$. Its two noise terms have squared coefficients summing to $1-c^2$. Their normalized linear combination is an independent thermal mode of mean $N$ because $e,e'$ are independent thermal modes of identical temperature. Thus the effective transmissivity is $c^2$ before the last beam splitter and $c^2\eta_H=\eta_L$ after it. This gives equality of channels for all inputs and retained idlers, including inter-use entanglement.

The mean photon cost paid at the endpoint query is $(1-c)x+cN$ for original signal mean $x$. Running the simulation in parallel for all $n$ slots therefore gives the bound
$$
P_{\parallel}(\eta_L,\eta_H;E,N,n)\ \ge\
P_{\parallel}(0,1;(1-c)E+ncN,N,n).
$$
The same channel construction can be applied one slot at a time with arbitrary memory. The corresponding budget accounting must then be made under each hypothesis. Only its parallel application is needed for the present converse.

Here $n=2$, $N=1$, and the right-hand energy $e'=1/2+(3/2)\sqrt{\eta_L/\eta_H}$ is about $0.515000750056$. For a trial with vacuum mass $1-e'$ and each one-photon configuration of mass $e'/2$, put $a=(1-e')/4$, $b=e'/16$. The secular root is
$$
\ell=\tfrac12\left[1-a-b+\sqrt{(1-a-b)^2+4e'(1-e')\,(19/64)}\right].
$$
With $H(x)=1-(1+x)^{-2}$ the affine tangent check from the main proof applies if $H(a/\ell)\ge2H(b/\ell)$, which also implies positive energy slope. At the stated interior pair the difference is above $0.086$, certified by rational intervals. The endpoint benchmark at $e'$ therefore equals $(1-\ell)/2$ exactly and is above $0.0367052$.

## Exact response of the adaptive circuit

The first and second control stages require only the four matched channel matrix elements
$$
K_{ij}(\eta)=\langle i|\mathcal L_{\eta,1}(|i\rangle\langle j|)|j\rangle,\quad i,j\in\{0,1\}.
$$
Set $G=2-\eta$. The elements are $K_{00}=1/G$, $K_{01}=K_{10}=\sqrt\eta/G^2$ and $K_{11}=[\eta+2(1-\eta)^2]/G^3$. For example, the channel is vacuum loss of transmissivity $t=\eta/G$ followed by a quantum-limited amplifier of intensity gain $G$. Their composition has amplitude $\sqrt\eta$ and sends vacuum to a thermal state of mean $G-1=(1-\eta)N$ at $N=1$, which verifies the phase-insensitive Gaussian channel identity. Vacuum-to-vacuum and single-photon-to-single-photon probabilities of the amplifier are $1/G$ and $1/G^2$, while the vacuum-to-one probability is $(G-1)/G^2$. The vacuum/one off-diagonal matched coefficient is $G^{-3/2}$. Combining these with vacuum loss gives the stated $K$. These elementary Gaussian channel identities can also be obtained from the Kraus matrices. [Ivan, Sabapathy and Simon](https://arxiv.org/abs/1012.4266)

Index the three matched histories by $\alpha$ with occupations $(i_\alpha,j_\alpha)=(0,0),(1,0),(0,1)$. In the orthonormal matched basis the two compressions are
$$
(T_\eta)_{\alpha\beta}=\psi_\alpha\psi_\beta K_{i_\alpha i_\beta}(\eta),\qquad
(O_\eta)_{\alpha\beta}=w_\alpha w_\beta K_{j_\alpha j_\beta}(\eta).
$$
The first expression follows by projection onto $K$ after the first actual channel. For the second, contract the actual second channel against the rank-one output effect. Failed histories always decide the lower transmissivity. With $Z_\eta=UT_\eta U^T$, the probability of reporting the higher transmissivity is $f(\eta)=\operatorname{Tr}(O_\eta Z_\eta)$, so the symmetric error is $(1-f(\eta_H)+f(\eta_L))/2$. The unconditional total cost at that same $\eta$ is $1/4+(Z_\eta)_{33}$. No finite cutoff on thermal occupations is taken: the projection annihilates every unlisted first return and the final high decision effect has the stated support.

The rational interval calculation gives an error between $0.0365170$ and $0.0365172$, with respective mean costs below $0.462625$ and $0.499997$. Each bound has strict slack. The adaptive error and both costs are continuous functions of the two transmissivities by the finite matrix formulas. The explicit parallel lower bound $(1-\ell)/2$ is continuous while the two-shell condition holds, and that condition has strict slack here. These inequalities therefore separate the two strategies in an open neighborhood of the stated interior pair.

The [certificate](check_interior.py) uses the standard library with rational endpoints. Each square root of a positive rational $x$ is bracketed by two rationals of denominator $10^{20}$ using the integer square root, and the endpoints are checked by squaring. Interval arithmetic is then applied to every matrix product, the proposed circuit's error and energies, the two-shell feasibility test and the parallel lower bound. The code also checks an independent, weaker converse using the endpoint supporting tangent.
