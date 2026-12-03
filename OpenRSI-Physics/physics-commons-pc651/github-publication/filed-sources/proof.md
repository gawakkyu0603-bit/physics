# Monotonicity of the Ising heat-bath spectral gap on bridge edges

Yohtaro Soga · Independent researcher · 3 December 2026

Fix a finite graph with zero external field, free spins, finite nonnegative couplings and independent rate-one single-site heat-bath updates. Let \(\gamma\) be the smallest positive eigenvalue of minus the continuous-time generator. A bridge is an edge whose removal disconnects its endpoints.

**Theorem.** Increasing the coupling of a bridge, while holding every other coupling fixed, cannot increase \(\gamma\). If the positive-coupling edges connect the entire graph when the bridge strength is positive, each increase from \(0\le J_1<J_2\) strictly decreases the gap. In particular the comparison applies to every edge of every finite tree, with arbitrary inhomogeneous ferromagnetic couplings. Disconnected graphs and zero couplings are included in the weak comparison.

**Additional conclusion.** For an arbitrary edge, including one lying on a cycle, the gap as a function of that edge's nonnegative coupling has interval superlevel sets. In particular if \(0\le J_1<J_2<J_3\), then \(\gamma(J_2)\ge\min\{\gamma(J_1),\gamma(J_3)\}\). This property alone allows an initial increase.

Consequently, the full coupling-monotonicity conjecture on all graphs is equivalent to its **edge-deletion comparison**: for each graph, choice of other couplings and \(J\ge0\), it suffices to prove \(\gamma(0)\ge\gamma(J)\). Indeed, taking \(0<s<J\) in the three-point inequality yields \(\gamma(s)\ge\min\{\gamma(0),\gamma(J)\}=\gamma(J)\) under that comparison. The converse follows by taking the first coupling equal to zero. The unrestricted edge-deletion comparison itself remains unproved here.

### Alignment coordinates

Write \(X=\{-1,1\}^{V}\) and distinguish the edge \(uv\). Under the model with this edge removed, let \(a,b>0\) be the total unnormalized weights of configurations with \(\sigma_u\sigma_v=1,-1\), respectively. Let \(\mu_+,\mu_-\) be the corresponding normalized conditional laws. For any real value \(J\) at the distinguished edge the Gibbs law is

\[
\pi_p=p\mu_++(1-p)\mu_-, \qquad p=\frac{ae^J}{ae^J+be^{-J}}.
\]

The coordinate \(p\) is strictly increasing in \(J\). The conditional laws are independent of \(J\), and both are invariant under global spin reversal \(R\sigma=-\sigma\).

### Concavity for a fixed observable

For an unoriented pair \(x,y\in X\) differing at exactly one vertex, the rate from \(x\) to \(y\) is \(\pi_p(y)/(\pi_p(x)+\pi_p(y))\). Detailed balance gives

\[
\mathcal E_p(f)=\sum_{\{x,y\}:\ d(x,y)=1}
 h(\pi_p(x),\pi_p(y)) (f(x)-f(y))^2,\qquad
 h(s,t)=\frac{st}{s+t}.
\]

For \(s,t>0\), \(h(s,t)=\inf_{z\in\mathbb R}\{sz^2+t(1-z)^2\}\), attained at \(t/(s+t)\). An infimum of affine functions is concave. All masses are affine in \(p\), so \(\mathcal E_p(f)\) is concave on \(0<p<1\) for every fixed real \(f\).

Restrict to the fixed space of functions with \(f(Rx)=-f(x)\). Such functions have mean zero for every \(p\), and \(N_p(f)=\sum_x\pi_p(x) f(x)^2\) is affine. For \(f\ne0\) this is positive. Define \(\gamma_o(p)=\min_{f\ne0,\ f\ {\rm odd}}\mathcal E_p(f)/N_p(f)\). For any real \(c\), its \(c\)-superlevel set is

\[
\bigcap_{f\ {\rm odd},\, f\ne0}
\{p:\mathcal E_p(f)-cN_p(f)\ge0\}.
\]

Each set in this intersection is an interval, hence the intersection is convex. This proves quasiconcavity of the odd gap even for negative \(J\). The proof uses the difference of the two forms, and does not assume that the Rayleigh quotient is concave.

### Why the odd sector realizes the gap

For nonnegative couplings, the discrete-time random-site heat-bath operator \(P\) preserves increasing functions. Peres's lemma, proved as Lemma 3 of Nacu, gives a nonconstant increasing real eigenfunction \(g\) for its second eigenvalue. This lemma applies on general finite graphs. For completeness, \(P\) is an average of orthogonal conditional-expectation projections in \(L^2(\pi_p)\) and has nonnegative spectrum. Increasing functions span the real functions on the cube (the indicators of increasing principal sets form a basis). Some increasing function therefore has nonzero projection onto the second eigenspace. Center it and apply repeated powers of \(P\), dividing by the corresponding power of the second eigenvalue. If that eigenvalue is positive the limit is a nonzero increasing eigenfunction. If the second eigenvalue is zero the entire centered space lies in its eigenspace, so a centered spin suffices. These facts also cover disconnected graphs with finite couplings because single-site updates give an irreducible configuration chain.

Since \(R\) commutes with \(P\), \(g-g\circ R\) is an odd eigenfunction for the same eigenvalue. It is nonzero because a nonconstant increasing function has different values at the all-plus and all-minus configurations. The continuous-time negative generator is \(|V|(I-P)\), so its gap is \(\gamma_o(p)\) whenever \(J\ge0\). This proves the additional conclusion. [Nacu, Lemma 3 and Theorem 1](https://arxiv.org/pdf/math/0305056)

### Reflection at a bridge

Remove the bridge and reverse every spin in the resulting component that contains \(u\). This bijection \(T\) preserves every other edge energy and the single-site adjacency on \(X\), commutes with \(R\), and exchanges the aligned and antialigned strata. Thus \(a=b\), \(p(0)=1/2\), \(T_*\pi_p=\pi_{1-p}\) and \(\gamma_o(p)=\gamma_o(1-p)\). For \(1/2\le p_1\le p_2<1\), the point \(p_1\) belongs to \([1-p_2,p_2]\). The whole interval is in the superlevel set at \(\gamma_o(p_2)\), by quasiconcavity and equal endpoint values. Therefore \(\gamma_o(p_1)\ge\gamma_o(p_2)\). Both positive-coupling gaps are the odd gaps, as shown above. Every edge of a forest is a bridge.

The same proof works if deleting the distinguished edge disconnects its endpoints in the subgraph of edges with strictly positive fixed couplings. It requires no assertion about increasing eigenfunctions for a model with a negative bond.

### Strict comparison when the interaction graph is connected

At a positive bridge strength with connected positive-coupling support, take the increasing odd eigenfunction constructed above. It increases strictly along each covering pair of configurations. Indeed, start the two heat-bath chains from configurations differing at just one spin and use the same update sites and uniform random choices in both chains. Starting with that disagreement, prescribe in order the remaining sites along a spanning tree of positive bonds, each site after its parent. Once a parent disagrees, the conditional probability of a plus update at the child is strictly larger in the upper configuration; a choice of uniform in that nonempty interval gives a disagreement there, without updating earlier sites. With positive probability, after exactly \(|V|-1\) steps the endpoints are all-minus and all-plus. Attractiveness preserves order on every other realization. Thus the two expectations of a nonconstant increasing function are strictly separated; applying this to the eigenfunction proves the claim by the eigenfunction relation.

For a fiber where one of the two endpoint spins is updated, the pair of masses is \(pa,(1-p)b\) in one of the two orders, with \(a,b>0\). Here \(h\) has strictly negative second derivative \(-2a^2b^2/[pa+(1-p)b]^3\). The corresponding observable difference is nonzero. For this particular minimizing eigenfunction at any interior positive \(J_1<J_2\), \(\mathcal E_p(f)-\gamma_o(p_2)N_p(f)\) is therefore strictly concave between \(1-p_2\) and \(p_2\), with nonnegative endpoint values. This makes \(\gamma_o(p_1)>\gamma_o(p_2)\). At \(J_1=0\) combine the weak comparison with strict comparison at any intermediate positive strength. The same argument for an arbitrary edge gives a strict three-point inequality in the additional conclusion whenever the positive-coupling support is connected at the middle parameter.

An independent spin component can determine the gap of a disconnected product chain, allowing equality as a bridge in a different component is strengthened. For example, an isolated dimer at coupling 2 has gap \(1-\tanh 2\), while a separate varying dimer has gap \(1-\tanh J\). Their product has constant gap for \(0\le J\le2\).

### A previously posed tree question

Apply the tree conclusion successively to the edges of each finite rooted \(b\)-ary tree with free boundary and homogeneous inverse temperature. The finite-volume relaxation time is nondecreasing in inverse temperature. If \(n\) denotes the tree depth, \(\log \tau_2(n,b,\beta)/n\) is therefore nondecreasing in \(\beta\) at each fixed \(n\). The limit exists by Theorem 1.4(i) of Berger, Kenyon, Mossel and Peres. Passing to the limit answers their monotonicity question in §6, Problem 2, without computing the exponent. General finite graphs with a varying edge on a cycle remain outside the bridge theorem. [Berger, Kenyon, Mossel and Peres, Theorem 1.4 and §6, Problem 2](https://arxiv.org/pdf/math/0308284)
