# A measurement-order dependent heat convention for strongly coupled quantum systems

**Yohtaro Soga · Independent researcher**  
Partial result for [OpenRSI-Physics, Physics Commons PC-349](https://openrsi.foundation/openrsi-physics/#commons/p/PC-349).

This paper uses the [local work protocol](proof.md). Every statement below concerns a finite-dimensional composite and $0<\beta<\infty$. The result specifies which measurements define the joint law. Inserting them can change the work distribution even for an idle system. A useful exception occurs when the initial local energy commutes with the initial total energy and the final local readout follows the final total-energy readout.

## 1. Calibrating the internal-energy convention

Choose the spectral outcomes of $H_x^*(\beta)$ as the internal-energy values at endpoints $x=i,f$, with heat absorbed defined as $Q=\Delta u^*-W$. For a fixed bare reservoir partition function and separate, repeatable equilibrium preparations at each endpoint,
$$
 H_x^*=-\beta^{-1}\log\pi_{S,x}+F_x^* I,\qquad
 \pi_{S,x}=\operatorname{Tr}_R e^{-\beta H_x}/Z_x,\qquad
 F_f^*-F_i^*=-\beta^{-1}\log(Z_f/Z_i).
$$
Local equilibrium tomography gives the eigenprojectors and eigenvalues $p_{x,a}>0$ of the reduced Gibbs states. The *original* inclusive work law gives $Z_f/Z_i=\langle e^{-\beta W}\rangle$. Hence the energy assigned to a pair of readouts is
$$
 d_{ba}=\Delta F^*-\beta^{-1}\log[p_{f,b}/p_{i,a}].
$$
An independent calibration is possible by tracing the equilibrium reduced state against the known infinitesimal local Hamiltonian change along a smooth equilibrium path and integrating. This follows by differentiating $-\beta^{-1}\log Z$ and cyclically tracing the derivative of the exponential. These calibrations require either additional equilibrium preparations or reliable exponential work averages. Tomography on the driven final state generally gives different projectors. Absolute endpoint energy constants are unnecessary. An unknown scalar drive difference shifts both $d_{ba}$ and $W$ by the same amount, leaving $Q$ invariant if the same gauge is used for both. This construction chooses $H^*(\beta)$ itself at fixed $\beta$. The convention assigning $H^*(\beta)+\beta\partial_\beta H^*(\beta)=\partial_\beta(\beta H^*)$ can have different eigenprojectors when the two operators do not commute. Its reconstruction requires temperature-dependent information. [Strasberg and Esposito, Eqs. (2), (13)–(14)](https://arxiv.org/pdf/2001.08917) [Davoudi et al., comparison of strong-coupling energy conventions](https://arxiv.org/abs/2502.19418)

## 2. Four positive joint laws

Let $P_n,Q_m$ denote total-energy spectral projectors of $H_i,H_f$, for distinct energies $E_n,E'_m$, allowing arbitrary degeneracies. Let $A_a,B_b$ denote the two local mean-force spectral projectors, tensored with $I_R$. Use Lüders instruments for all four observables. The initial joint state is $\rho=e^{-\beta H_i}/Z_i$, the intervening driven evolution is $U$, and $W=E'_m-E_n$. Sharp outcomes within a degenerate subspace do not resolve individual eigenvectors.

At the initial endpoint choose $L_{na}=A_a P_n$ if the global readout is first and $L_{na}=P_n A_a$ if it is second. At the final endpoint choose $R_{mb}=Q_m B_b$ if the global readout is last and $R_{mb}=B_b Q_m$ if it is first. Each specified order defines the normalized positive array
$$
 p(n,a,b,m)=\operatorname{Tr}[R_{mb}UL_{na}\rho L_{na}^\dagger U^\dagger R_{mb}^\dagger].
$$
Push this array forward by $(n,a,b,m)\mapsto(W,d_{ba}-W)$ to obtain the convention's work–heat law. Sharp total energy and sharp local mean-force energy admit a simultaneous joint POVM on *all* input states exactly when their spectral projectors commute. Indeed each joint effect is supported within each of its two sharp marginal projections. Summation yields their product in either order. This compatibility theorem permits different positive **sequential** laws for incompatible observables. [Heinosaari, Reitzner and Stano, pp. 2 and 4](https://arxiv.org/pdf/0811.0783)

Talkner, Campisi and Hänggi already derived characteristic functions for the joint changes of two commuting observables and treated work, heat and internal energy in the weak-coupling limit using separate system and bath energies. That construction covers a physically important compatible case. The question here is the order dependence of generally noncommuting local mean-force and global interacting energies, including which orders can be inferred by accessing $S$ alone and which preserve the full work law. [Talkner, Campisi and Hänggi](https://arxiv.org/abs/0811.0973)

Define the labeled characteristic function $\chi_{ab}(s)=\sum_{mn}e^{is(E'_m-E_n)/\hbar}p(n,a,b,m)$ and the pinching map $\mathcal D_H(X)=\sum_E P_EX P_E$. All four orders obey
$$
 \chi_{ab}(s)=\operatorname{Tr}[Y_b(s)U X_a(s)U^\dagger].
$$

| Endpoint and chronological order | Operator in the trace |
| --- | --- |
| Initial global, then local | $X_a=A_a e^{-isH_i/\hbar}\rho A_a$ |
| Initial local, then global | $X_a=e^{-isH_i/\hbar}\mathcal D_{H_i}(A_a\rho A_a)$ |
| Final local, then global | $Y_b=B_b e^{isH_f/\hbar} B_b$ |
| Final global, then local | $Y_b=e^{isH_f/\hbar}\mathcal D_{H_f}(B_b)$ |

These identities follow by summing the two global energy labels, using $P_n\rho P_n=P_n\rho$ **before** an initial local measurement. In the reverse order $A_a\rho A_a$ can contain global energy coherence even though $\rho$ was Gibbs.

## 3. Exact local implementation with the global measurements outermost

Choose the order global $i$, local $a$, drive, local $b$, global $f$. For $s\ge0$ the labeled trace is an overlap of two nonunitary histories. The delayed left history is $K_\ell=B_b U A_a e^{-isH_i/\hbar}$. The early right history is $K_r=e^{-isH_f/\hbar}B_b U A_a$. Then $\chi_{ab}=\operatorname{Tr}(K_\ell\rho K_r^\dagger)$. In laboratory time the two histories run over $[0,\tau+s]$. The right local projectors occur at times $0,\tau$, and the left projectors at $s,\tau+s$. Between them the midpoint drive and the signed Poisson-timed binary instruments of the [local work protocol](proof.md) reproduce the differing Hamiltonian arms. These instruments represent a linear evolution on every joint trace-class operator, including a non-Hermitian inserted operator.

Multiplication by a projector on only one arm is also implementable as a signed average. For $P=A_a$ or $B_b$, put $F=2P-I$, $\mathcal J_F(X)=PXP-(I-P)X(I-P)$, $V_\pm=(I\pm iF)/\sqrt2$, and $\mathcal V_\pm(X)=V_\pm X V_\pm^\dagger$. Direct expansion gives
$$
 PX=\tfrac12X+\tfrac12\mathcal J_F(X)+\tfrac1{4i}(\mathcal V_+-\mathcal V_-)(X),\qquad
 XP=\tfrac12X+\tfrac12\mathcal J_F(X)-\tfrac1{4i}(\mathcal V_+-\mathcal V_-)(X).
$$
Sample the four operations with probabilities proportional to the absolute coefficients. The identity and local phase kicks are physical channels. The signed Lüders outcome realizes $\mathcal J_F$. Multiply the outcome by the complex coefficient phase and $3/2$. Each insertion then has exactly its required mean map. Insert left and right operations at their own times, keeping the indicated order on each arm if endpoint times coincide. Left and right multiplications commute with each other at coincidences. Repeatedly applying the law of total expectation yields a record with mean $\chi_{ab}(s)$ and absolute value at most $(3/2)^4 e^{\Gamma(s)}$, where $\Gamma$ is the work protocol's action. All required kicks and projectors act on $S$. They require calibrated instantaneous local control in addition to the original midpoint drive and binary readouts. There is no joint-energy measurement or global dephasing to implement in this order. Each fixed-delay shot takes finite ideal evolution time with almost surely finitely many interventions. Recovering the exact joint law from the complete family of real-delay transforms is an identifiability result. A finite list of delays at finite precision gives limited spectral resolution.

The nonnegative target law describes a virtual sequence of **four** measurements. The complex score for one shot estimates a characteristic function. It does not report a sampled pair $(W,Q)$ for that shot. Only $W$, the endpoint labels, and their functions are identified here. Separate absolute total-energy outcomes $E_n,E'_m$ would require more information.

## 4. Global pinching for the other orders

For initial local-then-global, perform local $A_a$ on both arms by ordinary recorded postselection, apply the same global energy dephasing to its outcome state, then start the delayed drive. For final global-then-local, apply the same final energy dephasing to the propagated overlap and then read out $B_b$ locally. In the latter case self-adjointness of the pinching map and its commutation with multiplication by $e^{isH_f/\hbar}$ give the final row of the table. Either dephasing is redundant if its input state or measured effect already commutes as appropriate. Local-then-global at the initial endpoint cannot in general use the unperturbed Gibbs commutation to omit it.

A physical common hold under the fixed endpoint Hamiltonian $H$ for a random nonnegative duration gives a local-control implementation of the pinching in a limit. A uniform time on $[0,T]$ multiplies the energy block $P_E X P_{E'}$ by $T^{-1}\int_0^T e^{-it(E-E')/\hbar}\,dt$. At fixed finite dimension this converges to the exact pinching as $T\to\infty$. If the minimum nonzero energy gap is $g>0$, Hilbert–Schmidt orthogonality of the blocks bounds the channel error on $X$ by $\min(1,2\hbar/(Tg))\|X-\mathcal D_H(X)\|_2$. In a composite with known distinct positive gaps $\Delta_j$, choose independent equiprobable holds of either $0$ or $\pi\hbar/\Delta_j$ and add their durations. The characteristic multiplier has a zero at every nonzero gap, giving exact pinching after a bounded time for this specific spectrum. For unrestricted unknown gaps, no single probability distribution of finite-valued hold times can vanish at every nonzero gap: its characteristic function is continuous and equals one at zero. This rules out a universal **random-hold implementation** under that assumption. It does not rule out other inference methods or models with identifiable spectra. [Boixo, Knill and Somma, phase randomization](https://arxiv.org/abs/0903.1652)

## 5. Exact work-preservation test and a universal classification

For a fixed $U$, the following test handles even degenerate work gaps. Put $c_n=e^{-\beta E_n}/Z_i$, $\mathcal A(X)=\sum_a A_a X A_a$, $\mathcal B(X)=\sum_b B_b X B_b$. Set
$$
 C_n=\begin{cases}c_n\mathcal A(P_n)&\text{initial global first},\\P_n\mathcal A(\rho)P_n&\text{initial local first},\end{cases}
 \quad D_m=\begin{cases}\mathcal B(Q_m)&\text{final local first},\\Q_m&\text{final global first}.\end{cases}
$$
Summing the local labels gives $\widetilde p_{mn}=\operatorname{Tr}(D_m U C_n U^\dagger)$. The original work marginal is preserved if and only if for each distinct gap $w$,
$$
 \sum_{E'_m-E_n=w}\operatorname{Tr}[D_m U C_n U^\dagger-Q_m U(c_nP_n)U^\dagger]=0 .
$$
This criterion applies to the actual locally driven $U$. Accidental cancellations are possible for a single protocol.

**Theorem.** Suppose each endpoint total Hamiltonian has at least two distinct eigenvalues. For any of the four specified orders, the work marginal is preserved for **every** composite unitary $U$ exactly under the following conditions.

1. At the initial endpoint every $A_a$ commutes with $H_i$.
2. If the final local measurement precedes the final global one, every $B_b$ commutes with $H_f$. If the final global measurement comes first, the final local observable is unrestricted.

The necessity also applies to any dense reachable family of unitaries for the fixed endpoints, by continuity. No controllability of an arbitrary bath is assumed. The theorem's universal sufficiency holds for every actual drive, while its necessity for a restricted family is governed by the preceding fixed-$U$ test.

**Proof.** Sufficiency follows from $C_n=c_nP_n$, $D_m=Q_m$. For necessity consider equality of the characteristic functions for all $U$. Write $C^0(s)=e^{-isH_i/\hbar}\rho$, $D^0(s)=e^{isH_f/\hbar}$. For initial global-first the inserted $C(s)=\mathcal A(C^0(s))$; for initial local-first it is $e^{-isH_i/\hbar}\mathcal D_{H_i}\mathcal A(\rho)$. The final matrix $D(s)$ is either $\mathcal B(D^0(s))$ or $D^0(s)$. Its trace always equals $\operatorname{Tr}D^0(s)$.

First consider initial local-first. Haar averaging $\operatorname{Tr}(D U C U^\dagger)$ gives $\operatorname{Tr}D\,\operatorname{Tr}C/d$ for composite dimension $d$. Since $\operatorname{Tr}D^0(s)\ne0$ near zero, equality implies $\operatorname{Tr}C(s)=\operatorname{Tr}C^0(s)$ on an interval. Uniqueness of finite exponential polynomials gives $\operatorname{Tr}(P_n\mathcal A(\rho))=\operatorname{Tr}(P_n\rho)$ for every $n$. Multiply by $c_n$ and sum. This yields $\operatorname{Tr}[\rho\mathcal A(\rho)]=\operatorname{Tr}\rho^2$, which forces $\mathcal A(\rho)=\rho$ by orthogonal projection in Hilbert–Schmidt norm. The distinct Gibbs weights imply $[A_a,H_i]=0$ for every $a$. Consequently $C(s)=C^0(s)$ in this case.

For both initial orders the remaining factors are now either the original factors or their orthogonal pinchings. Denote the traceless part of $M$ by $M_0$. For possibly complex matrices,
$$
 \int |\operatorname{Tr}(D_0 U C_0 U^\dagger)|^2\,dU
 =\|D_0\|_2^2\|C_0\|_2^2/(d^2-1).
$$
Indeed the Haar-average covariance of the vector $U C_0 U^\dagger$ on traceless matrices commutes with every unitary conjugation. That representation is irreducible: an invariant complex subspace is stable under commutators by differentiation, hence is an ideal of the simple Lie algebra $\mathfrak{sl}_d(\mathbb C)$. Taking the trace fixes the scalar covariance. Apply this identity after subtracting the common Haar mean. Choose sufficiently small $s>0$ that the distinct endpoint energy phases of $D^0(s)$ are separated. Both original traceless factors are nonzero, and the initial factor has distinct values on its distinct eigenspaces by $\beta>0$. Equality for every $U$ forces equality of the product of the two norms. A pinching cannot increase either norm, so every pinched factor equals its original. Commutation with $D^0(s)$ or $C^0(s)$ then implies commutation with their respective energy projectors. This proves necessity without assuming distinct work gaps.

The scalar cases complete the classification. When $H_i$ is scalar, $\rho=I/d$, every nonselective projective measurement is unital, and global work is determined entirely by the final total-energy readout. Every order preserves it for every $U$. When $H_f$ is scalar and $H_i$ is nonscalar, work identifies the initial energy. If global energy is read first initially its marginal is preserved for any $A$. If local energy is read first, preservation is equivalent to $\operatorname{Tr}(P_n\mathcal A(\rho))=\operatorname{Tr}(P_n\rho)$ for every $n$. The preceding purity argument makes this equivalent to $[A_a,H_i]=0$ for every $a$. In both scalar cases the final local order imposes no restriction. A useful asymmetric application with nonscalar endpoints is final global-then-local: when the initial local energy commutes, the measured joint law retains the original work marginal even with a noncommuting final observable. Such a final readout generally requires the final dephasing from Section 4 for local inference.

## 6. Idle two-spin counterexample and a misleading fluctuation check

Let $H_i=H_f=H=vZ_S+gX_SX_R$, $v,g>0$, and consider an idle protocol of zero duration, $U=I$. Put $E=\sqrt{v^2+g^2}$, $t=\tanh(\beta E)$. The total-energy projectors are $P_\pm=(I\pm H/E)/2$ and $\rho=(I-tH/E)/4$. Local Gibbs eigenprojectors are those of $Z_S$ because $\pi_S=(I-tvZ_S/E)/2$. Thus the mean-force and global energies do not commute.

With the global measurements outermost, the two local readouts immediately repeat. Their values agree, so $\Delta u^*=0$ in each virtual trajectory. Their nonselective action projects $P_\pm$ to $(I\pm v Z_S/E)/2$. The conditional probability of flipping either total-energy sign is $k=g^2/(2E^2)$. The modified marginal is
$$
 P(W=2E)=k(1+t)/2,\quad P(W=-2E)=k(1-t)/2,\quad P(W=0)=1-k .
$$
Each conserved $X_R=\pm1$ sector gives the single-spin Hamiltonian $vZ_S\pm gX_S$, with a $Z_S$ measurement. Yi and Kim already give that spin work law for one intervention, with their $\Lambda=v^2/E^2$ and $k=(1-\Lambda)/2$. In the present application the same measurement is singled out by the interacting composite's actual reduced Gibbs state. The spin distribution and its Jarzynski equality are established results. [Yi and Kim, Eqs. (13)–(16)](https://arxiv.org/pdf/1211.4395)
The original work is identically zero, and the measured convention assigns $Q=-W$. Apparent heat and work in this ideal idle protocol are produced by measurement backaction. Continuity gives nonzero disturbance also at sufficiently small positive idle durations. More generally for $U=I,\,H_i=H_f,\,A=B$, the outer order yields positive probability of nonzero work exactly when at least one $P_m A_a P_n$ with $m\ne n$ is nonzero. This is exactly the failure of endpoint commutation, since the Gibbs weights are strictly positive.

This idle experiment also gives a local test of the commutation condition in Section 5 for a single equilibrium endpoint with unknown $H$. The transition weights of its virtual outer-order law are $c_n\|P_m A_a P_n\|_2^2$. In particular,
$$
 \langle W^2\rangle_{\rm idle}=
 \sum_a\operatorname{Tr}\!\left(\rho[H,A_a]^\dagger[H,A_a]\right).
$$
For a test with a strict maximum hold time $T>0$, sample $s$ uniformly on $[0,T]$ and infer the real idle characteristic by the procedure of Section 3. Here the midpoint Hamiltonian is constant, $\Gamma=0$, and the two equal local projectors on each arm simplify to a single projector. Summing their labeled characteristic functions gives $\chi_{\rm idle}$. Then
$$
 M_T=1-\frac1T\int_0^T\operatorname{Re}\chi_{\rm idle}(s)\,ds
 =\sum_{m,n,a}c_n\|P_mA_aP_n\|_2^2
 \left[1-\operatorname{sinc}((E_m-E_n)T/\hbar)\right],
 \qquad \operatorname{sinc}(x)=\sin(x)/x,\quad\operatorname{sinc}(0)=1 .
$$
Every nonzero gap has a strictly positive coefficient for every $T>0$. Thus $M_T=0$ if and only if every $A_a$ commutes with $H$. Its definition requires local operations, an equilibrium supply and bounded evolution times. Unlimited ensemble precision enters the equivalence at zero. Arbitrarily small gaps or off-diagonal matrix elements can make a noncommuting endpoint arbitrarily hard to distinguish with finite statistics.

**Two-readout realization of the witness.** The independent review found a simpler physical measurement of $M_T$ that uses only ordinary probabilities. Choose one of the $k$ distinct projectors $A_a$ uniformly, measure the binary observable $F_a=2A_a-I$ at 0, hold under the actual endpoint Hamiltonian for $s$, then measure that same binary observable again. Its two-outcome Lüders instrument preserves the full complement of $A_a$, including any degeneracy. For $k>2$, resolving every other energy label at the first time generally realizes a different instrument.

Let $D_a(s)$ be the probability of discordant binary outcomes, $p_a=\operatorname{Tr}(\rho A_a)$, and $A_a(s)=e^{isH/\hbar}A_a e^{-isH/\hbar}$. The sequential sign product has mean $\tfrac12\operatorname{Tr}[\rho\{F_a(s),F_a\}]$ by the signed Lüders identity. Stationarity gives $\operatorname{Tr}(\rho A_a(s))=p_a$, so $D_a(s)=2[p_a-\operatorname{Re}\operatorname{Tr}(\rho A_a(s)A_a)]$. Taking the real part removes any ordering ambiguity in the product of the two Hermitian projectors. Summing over $a$ shows
$$
 1-\operatorname{Re}\chi_{\rm idle}(s)=\tfrac12\sum_a D_a(s),\qquad
 M_T=\mathbb E\!\left[\tfrac{k}{2}\mathbf1_{\{\text{two binary readouts disagree}\}}\right],
 \qquad s\sim{\rm Uniform}[0,T].
$$
Every record has a nonnegative score. In the ideal measurement model, even one discordant pair certifies failure of commutation. Zero discordances in $N$ independent shots give the one-sided binomial $1-\alpha$ upper confidence bound $\tfrac{k}{2}(1-\alpha^{1/N})$ on $M_T$. This does not prove exact commutation from finitely many identical results. The use of the sequential Jordan-product identity itself is established. [Dressel et al., Eq. (5a)](https://arxiv.org/pdf/1805.00667)

Writing $\mu_j=\langle W^j\rangle_{\rm idle}$, the fixed-delay signal starts at $s^2\mu_2/(2\hbar^2)$. The uniform-delay average starts at $T^2\mu_2/(6\hbar^2)$, so $6\hbar^2 M_T/T^2\to\sum_a\operatorname{Tr}(\rho[H,A_a]^\dagger[H,A_a])$. The absolute error in approximating $M_T$ by $T^2\mu_2/(6\hbar^2)$ is at most $T^4\mu_4/(120\hbar^4)$, by the Taylor remainder of cosine averaged over $[0,T]$.

When the binary experiment is repeated across all delays, the real characteristic function identifies the symmetrized idle law $P_{\rm sym}(dw)=[P_{\rm idle}(dw)+P_{\rm idle}(-dw)]/2$. Equilibrium detailed balance recovers the orientation of the energy change. Exchanging $m,n$ leaves $\|P_m A_aP_n\|_2^2$ invariant and changes its Gibbs weight by $e^{-\beta w}$, so $P_{\rm idle}(-dw)=e^{-\beta w}P_{\rm idle}(dw)$. Thus $P_{\rm idle}(dw)=2P_{\rm sym}(dw)/(1+e^{-\beta w})$, including a possible atom at zero. The use of equilibrium spectral detailed balance is standard; the application here is to the recorded binary discordances of the calibrated local energy. [Kubo, equilibrium fluctuations and spectral relations](https://doi.org/10.1143/JPSJ.12.570)

Nevertheless the measured marginal obeys the original Jarzynski equality whenever the initial global measurement occurs first, for *either* final order. Indeed $C_n=c_n\mathcal A(P_n)$, $\sum_n\mathcal A(P_n)=I$, and $\operatorname{Tr}D_m=\operatorname{Tr}Q_m$. The exponential average is therefore $Z_f/Z_i$ even when the actual work distributions differ. Campisi, Talkner and Hänggi proved preservation of the fluctuation equality for intervening projective measurements. Watanabe, Venkatesh, Talkner, Campisi and Hänggi derived conditions for generalized intermediate measurements, including the unital nonselective-map criterion for universal Jarzynski preservation. Our projective example instantiates those established identities. Equality of the entire distribution is the stronger criterion tested in Section 5. [Campisi et al., Phys. Rev. E 83, 041114](https://arxiv.org/abs/1101.2404) [Watanabe et al., Eq. (15) and summary](https://arxiv.org/pdf/1312.7104)

## 7. Numerical checks and scope

The reproducible check is `python heat_check.py` from this directory, using NumPy and SciPy. Its printed output is saved under `heat_check.py` in [verification.txt](verification.txt). The two-spin example uses $G=0.70Z_R+0.67 Z_SX_R+0.43X_SY_R$, $H_i=G+0.46Z_S$, $H_f=G+0.15Z_S+0.82X_S$, $\beta=1.27,\hbar=1$. Starting from the $H_i$ Gibbs state, switch instantaneously to $G+0.60X_S$ for 0.27 time units, then $G+0.38Y_S$ for 0.43, then switch to $H_f$. For an endpoint $x=i,f$, the local readout is the spectral projection of $\operatorname{Tr}_R(e^{-\beta H_x}/Z_x)$; the final one uses a separately supplied equilibrium state. The phase kicks are those of Section 3. Their simulation assumes zero duration. The known-spectrum hold check uses independent fair choices of zero or $\pi\hbar/\Delta_j$ for all distinct initial total-energy gaps. The random non-Hermitian operator check uses seed 349204.

At $s=0.57$ the original work characteristic was $0.9091974104+0.0445230464 i$. Four-projector enumeration for each order agreed with its operator-trace formula within $10^{-15}$, and each distribution normalized within $3\times10^{-15}$. Absolute changes in the work characteristic, in the order (global first initially, global last finally) $=(1,1),(1,0),(0,1),(0,0)$, were $0.23049834,0.09827047,0.17340953,0.01305507$. Five additional delay choices $0,0.15,0.57,0.70,1.28$ check the time-ordered, one-sided insertion maps, including coincident and nonoverlapping events, against both closed-form endpoint arms. The finite random holds reproduce the global pinching with Hilbert–Schmidt error below $2\times10^{-13}$. For the idle example $v=0.61,\ g=0.91,\ \beta=1.27,\ T=0.75$, evaluation gives $P(W\ne0)=0.344984169305$ both directly and from the formula. The script tests the zero-coupling control, the commutator second moment, and the finite-time witness in both cases.

Directly enumerating the two local binary outcomes and integrating over the delay gives $M_{0.75}=0.135602598356$ for the spin example. The three-outcome control uses a qutrit with $H=D\otimes I+C\otimes X+0.42 I\otimes Z$, $D=\operatorname{diag}(-0.72,0.18,0.85)$, and Hermitian $C$ with zero diagonal and upper entries $C_{12}=0.37,C_{13}=0.20i,C_{23}=-0.48$. At $\beta=1.27$ its three measured projectors are the distinct local mean-force spectral projectors. Choose a projector uniformly and perform the same binary test twice. Direct probabilities and the global work formula give $M_{0.75}=0.041560377325$. At $T=0.04$ the scaled value $6M_T/T^2=0.488089949$ approaches the independently computed second moment $0.488226263$. Both examples obey the explicit fourth-moment remainder. The code also checks the scalar final endpoint using the spin example.

The heat is defined by the chosen pair of mean-force Lüders energies and an explicitly ordered work measurement. It is neither an observation of the bare bath energy change nor an intrinsically measurement-independent heat law. An unlimited-data reconstruction at known calibration supplies the positive joint law for the specified convention. The no-go results concern simultaneous sharp marginal measurements and universal preservation under the specified four sequential orderings. Arbitrary couplings of two classical marginals or different operational definitions are outside those claims.
