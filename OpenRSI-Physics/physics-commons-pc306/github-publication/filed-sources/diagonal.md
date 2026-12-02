# Coherence is necessary for the dephrasure capacity gap

**Yohtaro Soga · 2 December 2026 · PC-306**

Let the survival probability be $1-q$, the phase-flip probability be $0<p<1/2$, and the overlap of the two environment tags be $c=1-2p$. All channels below are independent and memoryless. Use the same logarithm for every entropy. Write $I_c(\rho)=S(B^n)-S(E^n)$ for a normalized signal input and $\Delta$ for complete pinching in its computational product basis.

## Result

For every blocklength and every probability distribution on binary words,

$$
 I_c\!\left(\sum_x P(x)|x\rangle\langle x|\right)\le0
 \quad\text{when}\quad q\ge g(p)=\frac{c^2}{1+c^2}.
$$

For the physical range $0<p<1/2$, every diagonal input supported on at least two words gives a strict inequality throughout this closed range of $q$. At $q<g(p)$, a sufficiently biased single diagonal bit gives positive coherent information. Thus $g(p)$ exactly delimits positivity on the union of these families over *all* finite blocklengths. Arbitrary classical correlations, biased priors, and classical linear and nonlinear codes used as diagonal mixtures are included. The coherent superposition defining a purification may entangle the reference with the signal even when the reduced signal is diagonal.

For an arbitrary quantum signal, the following coherence bound holds at all $p,q,n$, including below the threshold. With $C_Z(\rho)=S(\Delta\rho)-S(\rho)$,

$$
 I_c(\rho)\ \le\ I_c(\Delta\rho)+q\, C_Z(\rho).
$$

In particular a strictly positive witness in the open capacity gap requires a nondiagonal signal. Its coherence must satisfy $q C_Z(\rho)\ge I_c(\rho)-I_c(\Delta\rho)$. This leaves open the existence of any such witness and the unassisted capacity in the gap.

## Conditional binary pure tags

For positive subnormalized conditional states $A,B$ on a finite-dimensional register $C$ with total trace one, append the respective pure tags $|t_0\rangle,|t_1\rangle$ to a classical bit $X$. Choose tag phases so the overlap is $c\in[0,1]$. Then

$$
 H(X|CT)\le c^2 H(X|C).
 \tag{1}
$$

This is an application of the complete relative-entropy contraction of two-block pinching. To see the precise specialization, set $D=\operatorname{diag}(A,B)$ and let $K$ have upper off-diagonal block $\sqrt A\sqrt B$, its adjoint below, and zero diagonal blocks. Put $G_s=D+sK$. The Gram operator of the row with columns $|t_0\rangle\otimes\sqrt A, |t_1\rangle\otimes\sqrt B$ is $G_c$ and has the nonzero spectrum of the quantum marginal on $CT$. For identical tags the Gram operator is $G_1$. Hence $H(X|CT)=S(D)-S(G_c)=D_{\rm rel}(G_c\|D)$, and $H(X|C)=D_{\rm rel}(G_1\|D)$. The two-block pinching semigroup takes $G_1$ to $G_{e^{-t}}$. Its relative entropy decays by at least $e^{-2t}$, by Wirth and Zhang, Theorem 5 for one projection and Corollary 1. [Wirth and Zhang (2021)](https://doi.org/10.1007/s00220-021-04199-4)

Here is a finite-dimensional proof also giving strictness. On the support of $D$, $G_s\succeq(1-s)D>0$ for $0\le s<1$. For $h(s)=S(D)-S(G_s)$ in nats, $h(0)=h'(0)=0$. Twice differentiating the trace entropy via the integral derivative of the matrix logarithm gives

$$
 h''(s)=\int_0^\infty\mathrm{Tr}\big[M_z^2(I+sM_z)^{-2}\big]dz,
 \qquad M_z=(D+zI)^{-1/2}K(D+zI)^{-1/2}.
$$

Conjugating $M_z$ by the block sign negates it. Moreover $D\pm K\succeq0$, giving $\|M_z\|\le1$. Each nonzero pair of eigenvalues $\pm x$ contributes $x^2[(1+sx)^{-2}+(1-sx)^{-2}]$, strictly increasing for $s>0$. Consequently $h(s)/s^2=\int_0^1(1-u)h''(su)\,du$ increases, strictly if $K\ne0$. Take the limit at 1 by entropy continuity to get (1), strict for $0<c<1$ whenever $\sqrt A\sqrt B\ne0$. For vanishing $K$ the two conditional supports are orthogonal and both conditional entropies are zero. The coefficient is sharp even without $C$, by a bit of probability tending to zero.

## Hybrid comparison at all blocklengths

Conditioned on a basis word, the joint physical Bob–environment output is pure. Their corresponding conditional marginal entropies agree. Subtracting the two Holevo informations gives exactly $I_c=I(X^n;B^n)-I(X^n;E^n)$. For a word bit $x$, Bob receives its value with probability $1-q$, or an erasure flag. The environment, with independent-of-input flagged branches, receives its value with probability $q$, or the tag
$|t_x\rangle=\sqrt{1-p}|0\rangle+(-1)^x\sqrt p|1\rangle$.
These identities follow from a Stinespring dilation of the two flagged summands.

Replace $B_i$ successively by $E_i$, taking $C_i=E_{<i}B_{>i}$. The channel at position $i$ is prepared from $X_i$, conditionally independent of the other registers given $X_i$, even though the conditional states of $C_i$ for different words can fail to commute. The chain rule, orthogonality of the flags, and the fact that $X_i$ is a function of $X^n$ give exactly

$$
 I(X^n;B_i|C_i)=(1-q)H(X_i|C_i),\qquad
 I(X^n;E_i|C_i)=H(X_i|C_i)-(1-q)H(X_i|C_i T_i).
$$

Their difference is at most $((1-q)c^2-q)H(X_i|C_i)$ by (1). The latter entropy is nonnegative because $X_i$ is classical. Sum the $n$ inequalities to obtain the claim. If two possible words differ at bit $i$, the sector in which every earlier environment position carries a tag and every later Bob position is erased has weight $(1-q)^{i-1}q^{n-i}>0$ when $0<q<1$. In this sector these two words produce vectors with nonzero overlap since $c>0$. Thus the two conditional support spaces for $X_i$ are nonorthogonal, and (1) is strict for that term. For $q=1$, the coherent information is simply $-S(\rho)$.

For a single bit of smaller probability $a\downarrow0$, the exact expression is
$$
 (1-2q)h_2(a)-(1-q)h_2\!\left(\frac{1-\sqrt{1-4a(1-a)(1-c^2)}}2\right).
$$
The coefficient of $a\log_2(1/a)$ is $(1-q)c^2-q$. Positivity below $g(p)$ and the weighted-repetition threshold were already proved in Leditzky, Leung and Smith. [Original paper, §§V–VI and Appendix F](https://arxiv.org/abs/1806.08327)

## Coherence cost of a general witness

Independent $Z$-signs implement full pinching on the input. On a fixed erasure pattern they act on the surviving qubits at Bob and on the erased input qubits at the environment; the pure-tag marginal for a surviving site is phase invariant. Therefore the outputs at $\Delta\rho$ are group pinchings of the corresponding outputs at $\rho$. The entropy gain from each pinching equals the corresponding relative entropy. It follows that

$$
 I_c(\rho)-I_c(\Delta\rho)
 =D_{\rm rel}(E^n\rho\|E^n\Delta\rho)-D_{\rm rel}(B^n\rho\|B^n\Delta\rho).
$$

In an erasure sector $S\subseteq[n]$, the environment receives the erased inputs on $S$ and the output of the computational-basis measure-and-prepare pure tag channel on $S^c$. Its branch depends only on $\Delta_{S^c}\rho$, where $\Delta_T$ pinches the sites in $T$. Data processing and the direct-sum identity for relative entropy bound the first divergence by $\mathbb E_S f(S)$, where
$$
 f(S)=D_{\rm rel}(\Delta_{S^c}\rho\|\Delta\rho)
 =S(\Delta\rho)-S(\Delta_{S^c}\rho).
$$
For $i\notin T$, the increment of $G(T)=S(\Delta_T\rho)$ is $D_{\rm rel}(\Delta_T\rho\|\Delta_{T\cup\{i\}}\rho)$. Applying additional commuting pinchings decreases this divergence. Thus $G$ is submodular, $f$ is supermodular, and $f(\varnothing)=0$. In a fixed coordinate order each increment when building $S$ is bounded by that same increment with *all* preceding coordinates present. Its probability of inclusion is $q$. Taking expectations and telescoping the deterministic full-set increments gives $\mathbb E f(S)\le q f([n])=q C_Z(\rho)$. Dropping the nonnegative Bob divergence finishes the proof.
