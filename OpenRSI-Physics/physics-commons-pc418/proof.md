# Local spin anisotropy in an SU(2)-invariant ladder at matched thermal energy

**Yohtaro Soga · Independent researcher**  
2 December 2026 · Physics Commons PC-418

## Physical question and observable

For $N$ spins of size $1/2$, let $S=\sum_i s_i$ with $\hbar=1$, and choose two distinct nearby spins. Murthy et al. propose that the diagonal reduced matrix element of the rank-two observable
$$
 O_{ij}=3s_i^zs_j^z-\mathbf s_i\cdot\mathbf s_j
$$
can have a nonzero term linear in $s/N$, where $s$ is the total spin quantum number. In a multiplet with $s\asymp\sqrt N$, a state with zero mean magnetization can then have a local thermal deviation of order $N^{-1/2}$. Their Eq. (22) and Supplemental Note 5 motivate the hypothesis with bound clusters of spin charge. Their assertion is conditional on the matrix-element behavior. [Primary paper, Eqs. (14), (21)–(22) and Suppl. Note 5](https://arxiv.org/pdf/2206.05310)

We distinguish a sector-uniform bulk prediction at infinite temperature from the behavior of selected eigenstates. Section 1 derives a restriction on a nonzero linear term at the infinite-temperature energy. Section 2 builds a two-leg system with that linear term in an explicitly invariant family, and proves that its positive energy-matching inverse temperature vanishes in the limit. Section 3 gives a locally detuned model in which exactly the same dynamics has a strictly positive, finite limiting inverse temperature. It also constructs one pure, nonstationary state whose same-rung and neighboring-rung anisotropies have different powers of $N$. Typical eigenstate behavior of the full ladder remains open.

## 1. A restriction on a smooth coefficient at infinite temperature

Let $H_N$ be SU(2) invariant on an even number $N$ of spins. It is a sum of $O(N)$ local terms of uniformly bounded norm. Assume the support-intersection graph of the terms can be colored using a constant number $C$ of colors. This includes bounded-strength finite-range interactions on a lattice of bounded degree. Subtract its infinite-temperature mean so $2^{-N}\operatorname{Tr}H_N=0$. This chooses the zero of energy separately at each size.

Let $P_{s,m}$ project on **all multiplicities** of total spin $s$ and magnetization $m$, and let $\omega_{s,m}=P_{s,m}/\operatorname{Tr}P_{s,m}$. Permutation invariance of this projector gives, for any $i\ne j$,
$$
 \operatorname{Tr}(\omega_{s,m}O_{ij})=
 \frac{3m^2-s(s+1)}{N(N-1)}. \tag{1}
$$
Indeed the onsite contribution $3(s_i^z)^2-\mathbf s_i^2$ vanishes and summing over ordered pairs gives $3(S^z)^2-\mathbf S^2$. For $m=0$ this is precisely the previously derived sector mean, including for a single pair by permutation invariance. We use it as input. [Prior result, Eqs. (13) and (C2)–(C6)](https://arxiv.org/pdf/2503.01846)

**Central energy window.** For $s_N/\sqrt N\to c\in(0,\infty)$ and any allowed $m$, there is a constant $b>0$ for which
$$
 \Pr_{\omega_{s_N,m}}(|H_N|>u)\ \le\ O(N)e^{-b u^2/N}. \tag{2}
$$
Here the probability is an energy measurement in the indicated sector. To prove it, center each local term separately. A color Hamiltonian $H_r$ is a sum on disjoint supports. In the normalized trace its exponential moment factorizes, and Hoeffding's bound for the spectral distribution of each bounded centered term gives $\log\operatorname{tr}_\infty e^{tH_r}\le c_0 n_r t^2$, with $n_r$ the number of terms. Convexity of $X\mapsto\log\operatorname{tr}_\infty e^X$, obtained from the Gibbs variational principle, gives
$$
 \log\operatorname{tr}_\infty e^{tH_N}
 \le C^{-1}\sum_r \log\operatorname{tr}_\infty e^{CtH_r}
 \le c_1 Nt^2.
$$
Optimizing both Chernoff tails gives $2e^{-u^2/(4c_1N)}$. The rank of $P_{s,m}$ is $\binom{N}{N/2-s}-\binom{N}{N/2-s-1}$ since a spin-$s$ multiplet contributes one vector to each allowed $m$. Dividing by $2^N$ and using Stirling's formula at $s_N\sim c\sqrt N$ gives $\Theta(1/N)$. Conditioning the tracial tail on this sector proves (2). The concentration method is standard; finite-temperature extensions require additional input. [General concentration and ensemble equivalence, Kuwahara and Saito](https://arxiv.org/abs/1906.10872)

For any chosen $p>0$, take $u_N=K_p\sqrt{N\log N}$ with $K_p$ large enough in (2). Discarding all energies outside this window changes the normalized average of the bounded $O_{ij}$ by $O(N^{-p})$. Thus (1) also gives the central-window mean to $o(N^{-1/2})$, even when the energy and spin constrain the same eigenstates. The window's energy density shrinks to zero. This need not hold for arbitrarily narrow windows.

**Smoothness test.** In the highest-weight sector $m=s_N$, suppose the diagonal elements of this fixed observable, averaged in absolute error over the above central window, are $g(E_\alpha/N,s_N/N)+o(N^{-1/2})$ in the following precise sense: the mean absolute difference is $o(N^{-1/2})$. Suppose a size-independent $g$ has a partial derivative in its second argument that is jointly continuous in both arguments near $(0,0)$, with $g(e,0)=0$ throughout a neighborhood. Then
$$
 \partial_2g(0,0)=0. \tag{3}
$$
Indeed $x_N=s_N/N\asymp N^{-1/2}$, and $g(e,x_N)/x_N=\int_0^1\partial_2g(e,tx_N)\,dt\to\partial_2g(0,0)$ uniformly for $|e|\le u_N/N$. Yet the true central-window mean from (1) is $s_N(2s_N-1)/[N(N-1)]+o(N^{-1/2})=O(N^{-1})+o(N^{-1/2})$. Dividing by $x_N$ proves (3). The same proof holds at $m=0$. The highest-weight rank-two Clebsch–Gordan factor tends to a nonzero constant; with the normalization of Eq. (13) in the cited ETH paper its magnitude is $\sqrt{s(2s-1)/[(s+1)(2s+3)]}$. Thus a common smooth nonzero linear term in the reduced matrix element would give one in $g$ as well. The little-o precision of the smooth approximation is essential. A signed trace alone permits individual matrix elements of either sign, and the result makes no claim about a single eigenstate.

## 2. A finite-range spin ladder with mobile bound triplets

Put two spin-$1/2$ sites on each of $L\ge5$ periodic rungs, so $N=2L$. Write $|o\rangle$ for the rung singlet, $|t_\mu\rangle$ for the three triplets, $n_j$ for the triplet projector, and $\mathbf T_j=\mathbf s_{j1}+\mathbf s_{j2}$. The scalar hopping
$$
 K_{jl}=\sum_{\mu=-1}^1\bigl(|t_\mu,o\rangle\langle o,t_\mu|+|o,t_\mu\rangle\langle t_\mu,o|\bigr)_{jl}
$$
exchanges a whole triplet with a singlet. For $r=1,2$ choose bounded couplings $t_r,J_r$ and consider
$$
 H=\sum_{j,r}\{-t_rK_{j,j+r}+J_r\,\mathbf T_j\cdot\mathbf T_{j+r}\}
 +\eta\sum_j V_{j,j+1,j+2}. \tag{4}
$$
On three rungs define $|u_\mu\rangle=|(tt)_{1,\mu}\rangle|o\rangle$ and $|v_\mu\rangle=|(tt)_{0,0}\rangle|t_\mu\rangle$, using ordinary Clebsch–Gordan coupling of two spin-one triplets. Let
$$
 V=\sum_\mu (|u_\mu\rangle\langle v_\mu|+|v_\mu\rangle\langle u_\mu|).
$$
It interchanges two copies of the spin-one representation and is an SU(2) scalar. For $\eta\ne0$, the total triplet number fails to commute with $H$, since one term interconverts two and three triplets. In a fixed matrix element changing the occupancy of rung $j+2$ while preserving the others, only that translate of $V$ from the sum can contribute. Every term in (4) is traceless.

For $k$ occupied rungs take the maximum total spin $s=k$ of their $2k$ constituent spin halves. For each occupation configuration $X$ there is a unique fully symmetric $|k,m\rangle_X$, with singlets on all unoccupied rungs. Let $\mathcal K_{k,m}$ be the span over all $X$. The maximal-weight vectors have all $k$ triplets polarized up. On those vectors $V$ vanishes, the hopping exchanges occupation without changing spin, and $\mathbf T_j\cdot\mathbf T_l=n_jn_l$. Commutation of (4) and each scalar term with global lowering extends this representation to every $m$. Thus $\mathcal K_{k,m}$ is invariant, of dimension $\binom Lk$, and (4) acts there as the hard-core particle Hamiltonian
$$
 H_{\rm pos}=\sum_{j,r}\{-t_r(b^\dagger_j b_{j+r}+b^\dagger_{j+r}b_j)+J_r n_jn_{j+r}\}.
$$
The invariant family includes genuinely mobile interacting triplets. Rung-singlet ladders with propagating triplet excitations, annihilator embeddings of atypical eigenstates, and next-neighbor hard-core chains with finite-size chaos diagnostics all have substantial prior literature. Our application concerns the two different finite-size anisotropy signals within the same encoded states. Rung pairing is exact by the local representation and the invariant-subspace design; (4) does not establish a binding gap in an unmodified Heisenberg ladder. The conclusions below need no assumption of chaotic motion. [Rung-dimerized ladders, Bibikov](https://arxiv.org/abs/0902.1335) [Annihilator embeddings, Shiraishi and Mori](https://arxiv.org/abs/1702.08227) [Hard-core dynamics, Santos and Rigol](https://arxiv.org/abs/0910.2985)

For two distinct physical spins among the occupied $2k$, full exchange symmetry gives a common expectation
$$
 f(k,m)=\frac{3m^2-k(k+1)}{2k(2k-1)}
$$
of $O_{ij}$ by the same summation as (1), now in the symmetric constituent representation. The **same-rung** observable $O_j=3s_{j1}^zs_{j2}^z-\mathbf s_{j1}\cdot\mathbf s_{j2}=[3(T_j^z)^2-\mathbf T_j^2]/2$ preserves occupancy and annihilates a singlet. The **different-rung** control $B_{jl}=[3T_j^zT_l^z-\mathbf T_j\cdot\mathbf T_l]/4$ preserves both occupancies and vanishes unless both rungs are occupied. Within $\mathcal K_{k,m}$ their compressions are exactly
$$
 O_j\mapsto f(k,m)n_j,\qquad B_{jl}\mapsto f(k,m)n_jn_l. \tag{5}
$$
This holds for coherent occupation amplitudes as well as mixed states. It follows by orthogonality of the different occupation configurations, and by averaging over the four constituent spin pairs in $B_{jl}$.

Every positional translation eigenstate has $\langle n_j\rangle=k/L$. Since translation commutes with (4), all joint energy–momentum eigenstates in the family obey
$$
 \langle O_j\rangle_{m=k}=\frac{k}{2L},\qquad
 \langle O_j\rangle_{m=0}=-\frac{k(k+1)}{2L(2k-1)}. \tag{6}
$$
The first identity realizes the hypothesis of the physical Eq. (22) with coefficient one in $s/N=k/(2L)$. At $m=0$, $\langle\mathbf S\rangle=0$, ${\rm Var}(S_x)={\rm Var}(S_y)=k(k+1)/2$, and ${\rm Var}(S_z)=0$. With $k=\lfloor c\sqrt L\rfloor$ the last local expectation is $-c/(4\sqrt L)+O(L^{-1})$. Any SU(2)-invariant Gibbs state at zero magnetic field has zero quadrupole expectation, by averaging its traceless rank-two tensor over rotations. A finite-temperature comparison can match the energy of an interior eigenstate without changing the zero thermal prediction. For a translation eigenvector that is a superposition of energies within $\mathcal K_{k,0}$, (6) persists at all times even while position correlations can evolve.

The normalized identity over the positions in $\mathcal K_{k,0}$ is stationary and has $\langle n_jn_l\rangle=k(k-1)/[L(L-1)]$ for $j\ne l$. At identical $H,\rho,k,m$, the different-rung observable on neighboring rungs therefore has exactly $(k-1)/(L-1)$ times the same-rung signal. The first scales as $O(L^{-1})$, the second as $\Theta(L^{-1/2})$. This control also follows by averaging pure eigenstates in the band. An individual positional eigenstate can have a different pair occupancy, which (5) retains.

The hypergeometric one- and two-position probabilities here are elementary. Equal-weight fixed-pair states, including Yang's eta-pairing states, already exhibit this occupancy arithmetic. Equation (5) connects it to physical-spin quadrupoles in a mobile, invariant rung-triplet subspace. [Yang, Phys. Rev. Lett. 63, 2144](https://doi.org/10.1103/PhysRevLett.63.2144)

An explicit **pure, nonstationary** energy-matched input can be prepared mathematically as the equal-amplitude superposition of the positions in $\mathcal K_{k,0}$. Its energy expectation is
$$
 E_{\rm in}=\frac{-2(t_1+t_2)k(L-k)+(J_1+J_2)k(k-1)}{L-1}.
$$
This follows by counting occupied-to-empty ordered hops and jointly occupied pairs. At $(t_1,t_2,J_1,J_2,\eta)=(1,0.47,1.137,0.67,0.39)$, $E_{\rm in}<0$ for $k\asymp\sqrt L$ at large $L$. Clustering the $k$ occupied positions changes the row sum of $H_{\rm pos}$ from that of a configuration separated by at least three rungs, since the coefficients of the pair counts in that row sum are $2t_r+J_r>0$. Thus the equal-amplitude state is not stationary. It remains a translation eigenstate, its energy variance is $O(k^2)=O(L)$, and its same-rung expectation (6) is exact at all times. For even $L$, an alternating product of polarized $+1,-1$ triplets on every rung has energy expectation $(J_2-J_1)L$, strictly below $E_{\rm in}$ at large $L$. Hence the initial state's energy lies strictly between the ground energy and the infinite-temperature energy zero. At every such finite size there exists $\beta_L>0$ with $\operatorname{Tr}(H e^{-\beta_L H})/\operatorname{Tr}e^{-\beta_L H}=E_{\rm in}$. The matching thermal local quadrupole is exactly zero. This verifies a genuine long-time versus positive-temperature comparison for a family of evolving pure states while preserving the stated restriction to the embedded band.

**Limit of the matching temperature.** Along these even sizes the unique matching inverse temperature obeys $\beta_L=\Theta(k/L)=\Theta(L^{-1/2})$. Let $p_L(\beta)=L^{-1}\log[4^{-L}\operatorname{Tr} e^{-\beta H}]$. By the colored local-term estimate above, $p_L(\beta)\le A\beta^2$, with $A$ independent of $L$. For the converse tile the ring by $L/2$ disjoint nearest-rung pairs. On each tile use the density matrix $(I+\theta K)/16$ for $|\theta|<1$, with $K$ its triplet hopping operator. Its single-rung marginals are $I/4$; $\operatorname{Tr}K^2=6$. In the tensor product trial state, hopping inside the tiles gives energy per rung $-3t_1\theta/16$. Across tiles each two-rung marginal is maximally mixed, the intratile spin-dot term has zero trace against $K$, and the three-rung interaction changes total triplet number while the trial state commutes with that number. Its entropy cost relative to the tracial state per rung is at most $3\theta^2/16$, by $\log(1+x)\le x$ on the spectrum of $\theta K$. The Gibbs variational formula with $\theta=t_1\beta/2$ gives $p_L(\beta)\ge c_0\beta^2$ for small positive $\beta$, with $c_0=3t_1^2/64$.

Convexity, $p_L(0)=0$, and $p_L(\beta)\ge0$ now imply $c_0\beta\le p_L'(\beta)\le4A\beta$. For the lower bound use the secant from zero, and for the upper bound use the secant to $2\beta$. Since $p'_L(\beta)=-\langle H\rangle_\beta/L$ is strictly increasing for the nonscalar Hamiltonian, the matching point lies in this small-$\beta$ range for all large $L$, as $-E_{\rm in}/L=\Theta(k/L)$. This proves the claimed order. The example on a sequence of finite systems therefore approaches the infinite-temperature energy density. It provides no example at a size-independent positive inverse temperature.

**Where the band sits.** For fixed couplings $\|H_{\rm pos}\|\le C_2 k$: each row of the hopping matrix has at most $2k$ allowed moves per range, and each interaction potential has modulus at most $k$ per range. These states lie within $|E|=O(\sqrt L)$. Since (4) is traceless and local, the same central-density window in Section 1 contains them as well as the overwhelming majority of their full $s,m$ sector. But the embedded fraction there is exponentially small. For $k\asymp\sqrt L$, $\log\binom Lk=O(\sqrt L\log L)$, while a fixed-$(s=k,m)$ sector of $2L$ spin halves has dimension $\Theta(4^L/L)$. This explains how (6) and the sector constraint (3) coexist. The result gives a positive local bound-cluster example and an obstruction to identifying it with ordinary smooth, sector-typical ETH at infinite temperature. It does not establish the requested anomaly for typical states of a physical nonintegrable chain or prove full-spectrum nonintegrability of (4).

## 3. A model with a positive, finite limiting inverse temperature

Keep the couplings in (4) and set $H_\lambda=H+\lambda\sum_j n_j$, with a fixed $0<\lambda<J_1-J_2$, for example $0.10$. The triplet number still fails to commute with the full Hamiltonian for $\eta\ne0$. On $\mathcal K_{k,m}$ the added term is the constant $\lambda kI$, so every result about band dynamics and local quadrupoles survives. The energy density of the equal-amplitude input tends to zero while the infinite-temperature energy density of $H_\lambda$ is $3\lambda/4>0$, because each rung has three triplet states among four. Thus zero energy density has a different thermodynamic meaning in the two models.

For even $L$, the alternating all-triplet trial energy for $H_\lambda$ is $(J_2-J_1+\lambda)L$. Hence the same input energy, $E_{{\rm in},\lambda}=E_{\rm in}+\lambda k=O(\sqrt L)$, lies extensively above the ground energy and extensively below the infinite-temperature energy for large $L$. Let $\beta_{L,\lambda}$ give exact Gibbs energy matching. It lies in a compact subinterval of $(0,\infty)$ independent of $L$. To see the lower bound, center $H_\lambda$ by its trace and apply the color estimate and convex secant argument of Sections 1–2. They give $E_{\infty,\lambda}-E_{\beta,\lambda}\le 4AL\beta$. For the upper bound the Gibbs variational principle and $S(\rho)\le L\log4$ give $E_{\beta,\lambda}-E_{{\rm ground},\lambda}\le L\log4/\beta$. At the matching energy, each left side is bounded below by a positive constant times $L$.

In fact $\beta_{L,\lambda}\to\beta_*(\lambda)\in(0,\infty)$, characterized by zero **uncentered** Gibbs energy density. Araki's one-dimensional finite-range quantum-spin theorem gives a thermodynamic pressure analytic in the interaction, hence in finite $\beta$. Periodic and open chains have the same limiting pressure since their boundary terms differ by bounded norm. The centered limiting pressure is convex and nonaffine: the variational tile of Section 2 has maximally mixed single-rung marginals, leaving both its entropy cost and its centered energy unchanged by detuning, so the same two-sided positive quadratic bounds hold near zero. Its derivative is strictly increasing: an affine interval of a real analytic function would imply global affinity on the connected finite-temperature domain. The derivatives of the convex finite-size pressures converge at every fixed positive $\beta$, by bounding them between secant slopes and taking the interval width to zero. For any subsequential limit of the compact sequence of matching inverse temperatures, bracketing by neighboring fixed temperatures shows its limiting uncentered energy density is zero. Strict monotonicity makes the limit unique. The argument characterizes the limiting inverse temperature without assigning it a numerical value. [Araki, Commun. Math. Phys. 14, 120–157](https://doi.org/10.1007/BF01645134)

**Two long-time averages on one pure input.** For a specified rung $j$ and neighboring rung $l$, one can realize both mixed positional averages from Section 2 as time averages of a single nonstationary pure state in $\mathcal K_{k,0}$. Let $D=\binom Lk$. In each energy eigenspace $\Pi_E$ of the positional Hamiltonian, of dimension $d_E$, choose a vector $w_E$ that gives the normalized trace of both compressed observables $\Pi_E O_j\Pi_E$ and $\Pi_E B_{jl}\Pi_E$. An elementary construction diagonalizes the first observable on $\Pi_E$ in a basis $v_a,\ 0\le a<d_E$. The unit vector $w(\theta)=d_E^{-1/2}\sum_a e^{ia\theta}v_a$ has the desired first expectation at every $\theta$. The $d_E$ vectors at $\theta=2\pi r/d_E$ form an orthonormal basis. Their second expectations average to the desired second trace. Continuity in $\theta$ then yields the required $w_E$, also when $d_E=1$. This is a special case of convexity of the joint numerical range of two Hermitian matrices. [Damm and Fassbender](https://arxiv.org/abs/1910.08813)

Prepare $\Psi=\sum_E\sqrt{d_E/D}\,w_E$. The long-time Cesàro average removes the terms with unequal energies and retains all degeneracies within each eigenspace. Each of the two expectations equals its trace on $\mathcal K_{k,0}$ divided by $D$, giving exactly (6) and its different-rung multiple $(k-1)/(L-1)$. Hopping gives at least two distinct eigenenergies for $0<k<L$, so $\Psi$ is nonstationary. Its energy mean for $H_\lambda$ is $\lambda k+(J_1+J_2)k(k-1)/(L-1)$. Its energy variance is $O(k^2)$, and all spin means vanish. This mean energy also has limiting density zero, so the same compactness and pressure argument gives the same finite $\beta_*(\lambda)$ for the energy-matched Gibbs sequence. That ensemble gives zero for both local observables. This preparation depends on the positional eigenvectors and the two chosen observables. The equal-amplitude preparation has a simpler prescription and gives the same-rung result for every rung at all times. The two pure preparations serve different measurements.

**Size of a detuned energy shell.** The central-window statement of Section 1 refers to the infinite-temperature energy of the Hamiltonian being used. The detuned band lies an extensive distance from that center. There is nevertheless an independent exponential lower bound for the number of states at the band's energy and spin. For any target $E_{\rm target}=O(\sqrt L)$ and sufficiently large constant $K$, the joint sector $s=k,m=0,\ |H_\lambda-E_{\rm target}|\le K\sqrt L$ has dimension at least $\exp(cL)$ for some $c>0$. This bound makes the selected band exponentially rare *within that shell*. It does not quantify individual spacings or the number of states in a fixed-width interval.

To prove it, reserve $O(k)$ rungs for $k$ polarized $+1$ triplets separated by at least two singlets. Leave two blank rungs at each interface and partition the rest into $M=L/7+O(k+1)$ seven-rung cells, filling any unused rungs with singlets. In each cell put two triplets in their spin-zero singlet, with all other rungs in singlets. Type A occupies positions 1 and 2. Type B occupies positions 1 and 4. Distinct cells' occupied rungs are separated beyond interaction range two. A cell of type A has spin-dot interaction energy $-2J_1$, and a type B cell has zero. The fixed occupancies make the hopping expectation zero. Fixed total triplet number makes the expectation of $V$ vanish. These product-over-cells trial states have $s=m=k$. Their mean energy, for $a$ type A cells, is $\lambda k+2\lambda M-2J_1a$. Choose $a$ as the nearest integer giving $E_{\rm target}$. Then $a/M\to\lambda/J_1\in(0,1)$, and the discrepancy in energy is at most $J_1$.

Each of the $\binom Ma$ choices is orthogonal to all the others by a local occupancy measurement. Its variance of $H_\lambda$ is $O(L)$ uniformly: terms on disjoint sets of cells have zero covariance in the product state, and each bounded-range term shares a cell with at most a fixed number of terms. The reserve can be treated as product singletons. Normalized global lowering from $m=k$ to $m=0$ is an isometry on that fixed-spin subspace. It commutes with $H_\lambda$, hence preserves the orthogonality and energy distributions. Chebyshev's inequality puts at least half the measurement probability of each lowered state in the indicated energy shell for sufficiently large $K$. The trace of the shell projector, bounded below by the sum over these orthonormal trial states, is at least $\frac12\binom Ma=\exp(\Omega(L))$. The embedded band has dimension $\binom Lk=\exp(o(L))$. Neither temperature matching nor the level-statistics checks establish typicality.

## 4. Reproducible finite-size checks

Run `python verify.py` in this directory with NumPy and SciPy. The [recorded output](verification.txt) includes all three pure-state dephasing runs and the large-size formula evaluations. The program independently constructs the $4^5$-dimensional physical ladder, uses global lowering to build the $m=0$ band for $k=2,3$, and checks the full intertwining equation and both compressions in (5). The largest Frobenius residual was $1.70\times10^{-15}$. The three-rung mixing term commuted with each total-spin generator within $1.6\times10^{-16}$ while its commutator with triplet number had norm $\sqrt6$. Spin-space traces and the pure-state energy formula are tested separately.

Exact diagonalization of the full six-rung ladder, including the complement of the embedded band, gives the equal-amplitude input's matching inverse temperatures $0.458908375$ at $\lambda=0$ and $0.504537093$ at $\lambda=0.10$ for $k=2$. The corresponding Gibbs quadrupoles have magnitude below $10^{-15}$. The program checks the tile free-energy inequalities against the full finite-size pressure. It also constructs the two-observable pure preparation at $L=7,8,9$ with $k=3$ and $\lambda=0.10$. The three runs resolve 20, 35 and 47 distinct positional energies. For seven rungs the time averages are $-0.171428571$ on a rung and $-0.057142857$ between neighboring rungs, with energy variance $5.275551600$. The [verification tables](log.md) give the complete three-size comparison and separate evaluations of the exact formulas for $k=\sqrt L$. The two positive six-rung values are equal-amplitude preparation checks. The three distinct dephasing targets for $L=7,8,9$ are respectively $2.107000000$, $1.848857143$, and $1.655250000$. The comparator is the **full zero-field Gibbs ensemble** on all $4^L$ physical states. The fixed-spin, fixed-magnetization shell counts states when bounding the fraction occupied by the constructed family. For this dephasing preparation, $E_*=\lambda k+(J_1+J_2)k(k-1)/(L-1)$, while $E_{\beta=0}=3\lambda L/4$. Since $d\langle H_\lambda\rangle_\beta/d\beta=-\operatorname{Var}_\beta H_\lambda<0$, all three rows, including the eight-rung example, have negative matched inverse temperature. The finite positive limiting inverse temperature is a large-size result along $k\asymp\sqrt L$.

As a diagnostic of motion within the band, the script diagonalizes $H_{\rm pos}$ on the zero-momentum, even-reflection subspace. This reflection symmetry is needed for the positional Hamiltonian only. The mean adjacent-gap ratios in the central half of each ordered spectrum were

| $(L,k)$ | Block dimension | Nearest-neighbor chain | Extended chain |
| --- | ---: | ---: | ---: |
| $(20,4)$ | 145 | 0.45354 | 0.48367 |
| $(22,5)$ | 621 | 0.38672 | 0.55111 |
| $(25,5)$ | 1096 | 0.38642 | 0.52367 |

Both use $t_1=1,J_1=1.137$; the extension adds $t_2=0.47,J_2=0.67$. The small first block shows substantial finite-size variation. The larger blocks give a separation consistent with known integrability-breaking level statistics in hard-core chains, without establishing chaos of the full spin Hamiltonian or tests of ETH for its typical eigenstates. The main identities hold also if the position model is integrable.
