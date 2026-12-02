# Local projective measurements of global inclusive work at arbitrary coupling

**Yohtaro Soga · Independent researcher**  
Partial result for [OpenRSI-Physics, Physics Commons PC-349](https://openrsi.foundation/openrsi-physics/#commons/p/PC-349).

## Physical question

PC-349 asks to what extent an observer who can manipulate a system $S$ can recover the two-point total-energy work distribution of $S+R$ with an inaccessible reservoir $R$. Strong coupling matters because an eigenvalue of the interacting total Hamiltonian cannot generally be inferred by measuring the bare energy of $S$. Campisi et al. already showed that two delayed local drives coherently controlled by a protected probe qubit recover precisely this characteristic function. We use the same pair of drives. Here a classical clock and a sequence of binary projective measurements on $S$ suffice, with a second-moment bound that depends only on the known local drive. [Campisi et al., Secs. 2 and 3.1, Eqs. (7)–(16)](https://arxiv.org/pdf/1307.2371)

Granet and Dreyer already used Poisson-timed operations with known statistical normalization to simulate continuous Hamiltonian evolution, including time-dependent rates. Dressel et al. obtained nested anticommutators from sequential signed measurement records. Wang, Xiong, Cai and Yuan developed an ancilla-free measurement of multitime correlators by extracting nested commutators and anticommutators from pulse responses. We combine these ingredients with the delayed-drive identity to measure global inclusive work when only the driven subsystem is accessible, and derive its sampling and observation-time costs. [Granet and Dreyer, pp. 2–3](https://arxiv.org/pdf/2308.03694) [Dressel et al., Eq. (5a)](https://arxiv.org/pdf/1805.00667) [Wang et al., pp. 2–3, Eqs. (1)–(4)](https://arxiv.org/pdf/2504.12975v2)

## Measurement model and result

Let $H(t)=G+h(t)\otimes I_R$, for any fixed reservoir and interaction Hamiltonian combined in $G$. Assume a finite-dimensional composite, an arbitrary known bounded piecewise continuous Hermitian local protocol of duration $\tau$, and repeatable preparation of a joint state $\rho$ commuting with $H_i$. This includes the *global* Gibbs state, even when initially correlated. Set $\hbar>0$. Endpoint values $h_i,h_f$ specify the energy measurements, and can include jumps at the endpoints. Extend $h$ as $h_i$ before 0 and $h_f$ after $\tau$. A zero-duration quench is allowed. We require implementation of the local average of two shifted schedules and ideal binary Lüders measurements at prescribed times. In higher-dimensional $S$, Lüders measurements preserve coherence within each of the two outcome subspaces. An apparatus may be used for each local measurement. No coherent ancillary memory is carried between them. No bath model, bath operation or global energy measurement is used by the estimator.

For a Gibbs experiment, each independent shot consumes a fresh copy of the interacting $S+R$ Gibbs state, supplied by preparation or joint re-equilibration. Merely resetting $S$ between shots does not guarantee that input. The classical control model supplies the full calibrated $h(t)$, including changes in endpoint energy offset, the ability to compute the spectral thresholds and rates and to implement the midpoint drive on the same time axis. Measurements act instantaneously and locally as $P_\pm\otimes I_R$. Exact Poisson times may be arbitrarily close. A finite average event count alone imposes no upper bound on required switching and readout bandwidth. State preparation, time synchronization, and actual pulse and measurement durations have experimental costs beyond the shot count.

Write $U$ for the original evolution and $P(dW)$ for its global TPM work law. At a time delay $s\ge0$ the target is
$$
 \chi(s)=\int e^{isW/\hbar}P(dW)
 ={\rm Tr}\{e^{isH_f/\hbar}Ue^{-isH_i/\hbar}\rho U^\dagger\}.
$$
Negative delays follow by complex conjugation. On $0\le t\le\tau+s$ define the two local drives $a(t)=h(t-s)$, $b(t)=h(t)$, their average $\bar h=(a+b)/2$, and $D=a-b$. If $\lambda_{\min},\lambda_{\max}$ are the extreme eigenvalues of $D(t)$, set
$$
 m=(\lambda_{\max}+\lambda_{\min})/2,\qquad
 r=(\lambda_{\max}-\lambda_{\min})/2,\qquad
 \Gamma=\hbar^{-1}\int r(t)\,dt,\qquad
 \phi=\hbar^{-1}\int m(t)\,dt .
$$

**Experiment.** Evolve under $G+\bar h(t)\otimes I_R$. Independently draw event times from the inhomogeneous Poisson process of rate $r(t)/\hbar$. At each event with $r>0$, independently draw $y$ uniformly from $(-1,1)$, form $B=(D-mI)/r$, and perform the binary Lüders measurement on $S$ of $F_y=2\mathbf1_{[y,\infty)}(B)-I$. Record its sign $\epsilon=\pm1$. Zero-rate times require no measurement. From the classical sign record of one run compute
$$
 Z(s)=e^{\Gamma-i\phi}(-i)^J\prod_{j=1}^{J}\epsilon_j .
$$
For every allowed $G$, including noncommuting and arbitrarily strong interactions,
$$
 {\mathbb E} Z(s)=\chi(s),\qquad
 {\mathbb E}|Z(s)-\chi(s)|^2=e^{2\Gamma}-|\chi(s)|^2,\qquad {\mathbb E}J=\Gamma .
$$
For a two-level system $B$ has eigenvalues $+1,-1$ whenever $r>0$. The same two projectors work for every threshold at that time. Independent repetitions give mean-square error $(e^{2\Gamma}-|\chi|^2)/n$ for $n$ shots. These are ensemble statistics. A measured sequence of signs is not a single TPM work value.

## Proof

1. Let $K_a,K_b$ be the joint unitaries for the delayed and early schedules. Their endpoint values are $K_a=Ue^{-isH_i/\hbar}$ and $K_b=e^{-isH_f/\hbar}U$. Hence $X=K_a(t)\rho K_b(t)^\dagger$ has final trace $\chi(s)$. With system operators extended by the reservoir identity its equation is
   $$
   \dot X=-i[G+\bar h,X]/\hbar-i\{D,X\}/(2\hbar).
   $$
   No factorization of $\rho$ or weak-coupling approximation occurs.
2. For any Hermitian involution $F$ with projectors $P_\pm=(I\pm F)/2$, the signed difference of its two physical Lüders outcome maps is $P_+XP_+-P_-XP_-=\{F,X\}/2$, also on non-Hermitian or correlated joint operators. The spectral theorem gives $\mathbb E_y F_y=B$ since $\mathbb E_y {\rm sgn}(\lambda-y)=\lambda$ on $[-1,1]$. Let $\mathcal J$ denote the threshold-averaged signed outcome map. The noncommutator term in the preceding equation equals $-imX/\hbar-i(r/\hbar)\mathcal J(X)$. Sequential signed outcomes therefore supply exactly the desired nonphysical map in expectation, using physical conditional states on each run. The corresponding identity for involutions and nested anticommutators has a direct antecedent in Dressel et al. [Dressel et al., Eq. (5a) and subsequent sequential measurement equations](https://arxiv.org/pdf/1805.00667)
3. Remove the deterministic scalar phase $e^{-i\phi(t)}$. Expand the resulting equation in its time-ordered Duhamel series around the actual evolution under $G+\bar h$. The order-$j$ term integrates the interleaved $\mathcal J(t_k)$ and common propagators over ordered times with coefficient $\prod_k[-ir(t_k)/\hbar]$. The trace of each such composition is the conditional mean of the product of measurement signs, because the probability of each outcome string is the trace of its unnormalized composed instrument. The ordered point-process density is $e^{-\Gamma}\prod_k[r(t_k)/\hbar]$. Multiplying the sampled record by $e^{\Gamma}(-i)^j$ gives each term with its correct weight, including $j=0$. The series is absolutely trace-norm convergent since $\mathcal J(X)=\{B,X\}/2$ has induced trace norm at most one. Restoring the scalar phase proves the mean formula. Every record has modulus $e^\Gamma$, proving the exact variance.

The rate has a restricted optimality. In any instantaneous representation using a scalar phase $c(t)$, a common Hamiltonian commutator and a rate times a signed instrument with outcome weights of modulus at most one, the magnitude of the weighted trace on a density operator is at most one. Test the desired differential generator on each of the extremal eigenstates of $D$ and take its trace. The commutator drops out, giving $\hbar\lambda\ge\max(|\lambda_{\max}-c|,|\lambda_{\min}-c|)$. Minimizing over $c$ yields $r$. The construction saturates this single-insertion bound. It imposes no lower bound on the cost of an arbitrary collective estimator.

## Cyclic drives and a quantity an experiment can read

Write $r(A)=(\lambda_{\max}(A)-\lambda_{\min}(A))/2$. This is a seminorm on Hermitian matrices, invariant under scalar shifts. For $h_f=h_i$, the centered pulse $q(t)=h(t)-h_i$ is supported in the drive interval. The triangle inequality gives, for every delay,
$$
 \Gamma(s)\le\Gamma_*=\frac{2}{\hbar}\int_0^\tau r(q(t))\,dt .
$$
For $s\ge\tau$ the two pulse supports are disjoint and equality holds. For noncyclic drives the same separation gives $\Gamma(s)=\Gamma(\tau)+(s-\tau)r(h_i-h_f)/\hbar$ for $s\ge\tau$, which can grow. In either case the laboratory time per shot is $\tau+s$.

For a cyclic drive, fix an energy $w$ and resolution $\sigma>0$, and draw an independent real delay $s$ from a centered Gaussian of standard deviation $\hbar/\sigma$. Measure the positive delay $|s|$ and conjugate the result for $s<0$. The real score ${\rm Re}[e^{-isw/\hbar}Z(s)]$ directly estimates the Gaussian-filter response of the actual work law,
$$
 {\mathbb E}\,{\rm Re}[e^{-isw/\hbar}Z(s)]
 =\int \exp[-(W-w)^2/(2\sigma^2)]\,P(dW).
$$
Its variance is at most $e^{2\Gamma_*}$, uniformly in the energy resolution, while the expected physical duration is $\tau+\sqrt{2/\pi}\,\hbar/\sigma$. This bound concerns the absolute error in an unnormalized window response. Determining a small probability to fixed relative accuracy or estimating a normalized density has a different cost. The equality follows by the Fourier transform of a Gaussian and bounded integration.

The weight $\exp[-(W-w)^2/(2\sigma^2)]$ is a smooth Gaussian of unit peak. Every energy can contribute, so its integral generally differs from the probability of a sharp energy interval. To impose a maximum delay $S_{\max}$, draw the same unrestricted Gaussian delay and assign a zero score whenever $|s|>S_{\max}$, without running that schedule. Equivalently, sample the conditional truncated Gaussian and multiply its score by the known acceptance probability. Since $|\chi(s)|\le1$, the absolute bias in the *mean* response is bounded by
$$
 \Pr\{|s|>S_{\max}\}=
 \operatorname{erfc}\!\left(\frac{S_{\max}\sigma}{\sqrt{2}\hbar}\right).
$$
There is no exponential sampling multiplier in this bias estimate: the omitted conditional mean already equals the true characteristic function. The time bound for an executed shot becomes $\tau+S_{\max}$, excluding state preparation and readout overhead.

One timing limitation admits a separate bound. Suppose a detector has dead time $\delta$ between otherwise ideal instantaneous measurements. One may check the presampled schedule and assign zero if any pair of event times differs by less than $\delta$. With $\lambda(t)=r(t)/\hbar$, the expected number of such ordered-in-time pairs is $\int dt\,\lambda(t)\int_t^{t+\delta}du\,\lambda(u)\le\Gamma\|\lambda\|_\infty\delta$, extending the rate by zero outside the run. The probability of dropping a shot is at most the smaller of one and this bound. Because $|Z|=e^\Gamma$, the resulting extra bias is at most $e^\Gamma\min(1,\Gamma\|\lambda\|_\infty\delta)$ at a fixed delay. This estimates missed schedules only. Errors in the evolution during a finite-duration pulse require an instrument and drift model.

## Scope, energy offsets, and heat

- Exact real-delay characteristic functions determine the global TPM probability law. For global Gibbs preparations this includes the standard identity $\int e^{-\beta W}P(dW)=Z_{SR,f}/Z_{SR,i}=e^{-\beta\Delta F_S^*}$ for a fixed bare reservoir. The fluctuation identity follows by canceling the initial Boltzmann factor inside the exponential work average and using $\sum_n|\langle m_f|U|n_i\rangle|^2=1$ for each final state. The protocol samples real delays. A statistically stable procedure for reconstructing exponentially rare tails or performing imaginary-frequency continuation requires additional information.
- The local drive is calibrated including changes of scalar energy offset. Replacing $h(t)$ by $h(t)+f(t)I$ changes no local measurement probability under classical controls. It shifts every work value by $f(\tau)-f(0)$. Our scalar phase supplies the shift when it is known. With unknown endpoint offset difference, absolute work is not identifiable from these data.
- Different runs use deliberately modified control histories and, typically, several intermediate measurements. A single unperturbed record or a pair of fixed system-energy readouts provides a strictly different resource. Complete agreement of two microscopic implementations on the statistics of all allowed local schedules and instruments implies the same work law for the same calibrated drive, by the displayed local estimator.
- The derivation infers inclusive work. A joint fluctuating internal-energy change and heat requires a convention for $H_S^*$ and its temporal measurement and correlations with work. A work marginal does not specify that joint law. The [companion derivation](heat.md) supplies one using mean-force energies, ordered measurements and additional calibration, and determines when it preserves the original work marginal. Statements about genuine infinite reservoirs require specifying an equilibrium representation and an appropriate definition of full counting statistics. The finite-volume theorem makes no mixing, memorylessness or reservoir-size assumption.

## Test case

In units $\hbar=1$, take two spins, the first accessible, with Pauli matrices
$$
 H_i=0.51 Z_S+0.67 Z_R+0.83 X_SX_R+0.29 Z_SY_R,\qquad
 H_f=H_i+0.84X_S+0.15 I,\qquad \beta=1.21.
$$
At a sudden quench the propagator is the identity. For delay $s=1.15$ the actual experiment holds the midpoint Hamiltonian and makes Poisson-timed measurements of $-X_S$ at rate $0.84$. The two-spin spectrum gives $\chi=0.629892530+0.029931941i$. In 80,000 seeded simulated shots of actual Born-rule outcomes the estimator gave $0.629709170+0.027371753i$, with component standard errors $0.00662911,0.00611402$. The predicted average count was 0.966, and the sample average was 0.96655. The theoretical complex variance was 6.505642529 and the sample value 6.506020199. Independent spectral summation of the TPM probabilities gives the Jarzynski factor $1.247800909$, equal to the partition-function ratio. This last check uses full Hamiltonian data for validation, not the Monte Carlo record.

The accompanying Python check also tests threshold averaging on a joint non-Hermitian operator with system dimensions 2, 3 and 5, and overlapping delayed controls for a genuinely driven cyclic protocol with two noncommuting local pulses. For six delays from 0 to 100, the signed-instrument propagation agreed with independent direct spectral work sums within $8.4\times10^{-15}$. Its integrated rate saturated at 0.9842 once the pulses separated. All numbers here come from simulation.
