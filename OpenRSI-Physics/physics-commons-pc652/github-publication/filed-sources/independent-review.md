# Independent reconstruction of the discrete-time PC-652 forest comparison

3 December 2026. The direct discrete-time update-budget argument below was proposed by a different reviewer. I independently reconstructed it and checked the sign, spectral support, summation, constants, and integer boundaries. It proves the proposed factor 10. Retaining the exact one-spin lower bound in the final rounding step gives factor 8. The universal all-graphs problem is outside this proof.

## Center test on a fixed number of updates

Assume \(n\ge1\). Write \(V_i\) for component \(i\), \(s_i=|V_i|\), \(h_i\) for its center spin, \(\pi_i\) for its Gibbs law and \(Z_i\) for all its leaves. Each \(h_i\) has equilibrium mean zero and variance one. Write \(\theta_i=\mathbb E_{\pi_i}[\mathbb E_{\pi_i}(h_i\mid Z_i)^2]\). Each single-site conditional-expectation kernel \(K_v\) is an orthogonal projection. Set \(D_i=\sum_{v\in V_i}(I-K_v)\); its spectrum lies in \([0,s_i]\). On the tensor product \(P=I-\sum_iD_i/n\), in the usual lifted notation. Let \(\nu_i\) be the spectral measure of \(D_i\) for \(h_i\). This is a probability measure with mean \(1-\theta_i\), since the center is the only update changing \(h_i\).

Start from independent component equilibrium measures conditioned on positive centers, with joint density \(\prod_i(1+h_i)\) relative to \(\pi=\bigotimes_i\pi_i\). In an inner product against \(P^m h_i\) or \(P^m(h_i h_j)\), the factors in the remaining coordinates integrate to one. Orthogonality to constants holds in every active factor. The single-spin center bias and its joint second moment are consequently
\[
 b_i=\int (1-\lambda/n)^m\,d\nu_i(\lambda),\qquad
 \mathbb E_m[h_i h_j]=\iint (1-(\lambda+\eta)/n)^m\,d\nu_i(\lambda)d\nu_j(\eta)\quad(i\ne j).
\]
For distinct components \(s_i+s_j\le n\). All bases are nonnegative and \(1-(\lambda+\eta)/n\le(1-\lambda/n)(1-\eta/n)\); hence the unequal-component covariances at time \(m\) are nonpositive. This conclusion concerns these specific center observables under this starting measure. The full fixed-step law generally couples different components.

Let \(S=\sum_i b_i h_i\), \(B=\sum_i b_i^2\). The initial-condition law evolved to time \(m\), denoted by \(\mu\), gives \(\mathbb E_\mu S=B\) and \(\operatorname{Var}_\mu S\le B\). Equilibrium gives mean zero and variance \(B\). For TV in the supremum-over-sets convention, let \(\delta=d_P(m)\), so \(\|\mu-\pi\|_1\le2\delta\) by convexity over deterministic starts. By Cauchy–Schwarz for the variation measure \(|\mu-\pi|\) and the bound \(|\mu-\pi|\le\mu+\pi\),
\[
 B^2 \le 2\delta\!\left(\mathbb E_\mu(S-B/2)^2+
 \mathbb E_\pi(S-B/2)^2\right)
 \le 2\delta(2B+B^2/2).
\]
Thus \(B\le4\delta/(1-\delta)\) for \(\delta<1\), including the trivial case \(B=0\).

## From the bias bound to the mixing bound

Write \(T=t_P(1/4)\). For \(m=4T\), \(d_P(m)\le(1/4)(1/2)^3=1/32\) by the pairwise total-variation contraction. Thus \(B\le4/31\). Jensen for \(x\mapsto(1-x/n)^m\) on \([0,n]\) gives \(b_i\ge[1-(1-\theta_i)/n]^m\). Weighted arithmetic–geometric mean gives \(1-(1-\theta_i)/n\ge\theta_i^{1/n}\), including \(\theta_i=0\). In particular \(\sum_i\theta_i^{8T/n}\le4/31<\log(5/4)\).

For a sweep count \(t\ge 3\), the previously derived one-star binary channel contracts the \(\chi^2\) error from any deterministic starting state to at most \(\theta_i^{2(t-2)}\). Distinct components are independent under a fixed sweep and fixed start. Multiplying \(1+\chi^2\) over components and applying TV Cauchy–Schwarz gives \(d_Q(t)\le\frac12\sqrt{\exp(\sum_i\theta_i^{2(t-2)})-1}\). At \(t=2+\lceil4T/n\rceil\) this is strictly less than \(1/4\). The inclusion of isolated sites and zero couplings causes no difficulty, even if every \(\theta_i=0\). Since \(T\ge n/2\), one obtains \(n t_Q\le4T+3n\le10T\). The first assertion uses the same one-spin test derived below and also follows directly from Bernoulli's inequality.

## A sharper constant from the same evidence

For \(n\ge2\), choose any vertex spin \(h\), start from \(\pi(\cdot\mid h=+1)\) and use the positive semidefinite kernel \(P\). As \(\langle h,(I-P)h\rangle_\pi\le1/n\), spectral Jensen gives
\[
 (1-1/n)^T\ \le\ \langle h,P^T h\rangle_\pi\ \le\ 2d_P(T)\ \le\ 1/2.
\]
The upper bound tests the event \(h=+1\) under this starting law. Thus \(T\ge\lceil\log 2/[-\log(1-1/n)]\rceil\). For \(n\ge11\), \(-\log(1-1/n)\le 1/(n-1)\), so \(T/n\ge(10/11)\log2>5/8\). For \(3\le n\le10\) the integer lower bounds are respectively \(2,3,4,4,5,6,6,7\). They can all be checked by comparing the integer powers \((n-1)^j\) and \(n^j/2\), and all give \(T/n\ge5/8\).

Put \(c=T/n\). If \(5/8\le c\le3/4\), then \(2+\lceil4c\rceil\le5\le8c\). For \(c>3/4\), \(2+\lceil4c\rceil\le3+4c\le8c\). For \(n=2,T=1\) the previously proved sweep bound gives \(t_Q\le4\) and \(n t_Q\le8T\); for \(n=2,T\ge2\) the \(c>3/4\) bound applies. For \(n=1\), both kernels redraw a fair spin and have mixing time one. This proves \(n t_Q\le8t_P\) on all the stated star forests. Eight is a certified upper bound; its optimality is open in this work.

## Optional symmetric version using three mixing times

Take starts with all component centers conditioned positive and conditioned negative. Their laws at time \(m\) are global spin reversals, so \(S\) has means \(B,-B\) and variance at most \(B\) in each. Their TV distance is at most \(\Delta=\bar d_P(m)\), by convexity. Cauchy–Schwarz against the variation measure now gives \(4B^2\le 2\Delta(2B+2B^2)\) and \(B\le\Delta/(1-\Delta)\). At \(m=3T\), \(\Delta\le\bar d_P(T)^3\le1/8\), so \(B\le1/7<\log(5/4)\). The same product and rounding argument gives \(t_Q\le 2+\lceil3T/n\rceil\). In particular, for \(n\ge3\) and \(c=T/n\ge5/8\), the ratio \(nt_Q/T\) is at most \(15/2\): for \(c\le2/3\) use \(2+\lceil3c\rceil\le4\), for \(2/3<c\le1\) use \(2+\lceil3c\rceil\le5\), and for \(c>1\) use \(2+\lceil3c\rceil\le3+3c\). For \(n=2\), the only case left is \(T=1\). Starting at \(++\), one random update has TV distance \((1+\tanh J)/4\) from equilibrium for any finite \(J\ge0\), including an absent edge as \(J=0\). Hence \(T=1\) forces \(J=0\) and one deterministic sweep reaches equilibrium. For \(n=1\), both times equal one. This optional refinement and the eight-bound rounding arose within this audit and should receive a separate reader's check if used in a filing.

## Official verification scope

I inspected the verifier copy pinned at dataset revision d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9. Its exact terminal declaration is **ising_systematic_scan_mixing_comparison**. It asks for the existence of one positive real constant working for all finite nonempty vertex types, every simple graph, every edgewise nonnegative coupling family and every scan permutation. The single-site heat bath, row-matrix sweep, TV distance, and threshold \(1/4\) appear in its definitions. The YAML specifies the affirmative full problem. There is exactly one target and its weight is one. With the unchanged checker a passing proof earns A/L4; the L3 fallback cannot be reached because the first satisfied milestone already assigns L4. An analytic forest proof, a Lean theorem restricted to forests, or an all-graphs counterexample proves a different declaration. [Official comparator](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000652/tests/verifier/check.py) · [Exact Lean declaration](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000652/tests/verifier/lean/Challenge.lean)

Running the unchanged comparator on the current research directory returned `valid=false` with level, milestone and score all null, because no Solution.lean was present. This was the input-presence check, before Lean elaboration. SHA-256 for check.py was 9914df588969b11f0faa93b82ec7e57aa79371bed3ff9d856cb9bfe0207ecc11 and for Challenge.lean e57a00d1c632e3820a2fe49f88a23c48b0d938bb393467a39dd465a83faeafbc.

