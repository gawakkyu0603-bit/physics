# Exact maximum number of weight-one terms in a faithful square Hubbard encoding

**Yohtaro Soga** · Independent researcher · 3 December 2026.

 Set \(N=L^2\) and use the open-square spinful Hubbard monomials of [OpenPhysics-Bench Problem 5](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost). Count nonidentity Pauli factors, keep the two density terms and the quartic term at every site, and use exactly \(2N\) qubits.

**Theorem.** Over all faithful Majorana-to-Pauli mappings, the maximum number of Hamiltonian terms simultaneously of weight one is exactly

\[
\left\lfloor\frac{8N}{3}\right\rfloor .
\]

More precisely, if \(s\) quartic terms have weight one, the total number of weight-one terms is at most \(\lfloor(8N-s)/3\rfloor\). In particular, for the total weight \(C\) of any encoding,

\[
C\geq 2(11N-8L)-\left\lfloor\frac{8N}{3}\right\rfloor .
\]

This lower bound on total weight follows from a sharp extremum for the number of weight-one terms. It does not assert simultaneous attainability of weight two for all remaining terms.

## The obstruction on one physical qubit

Write every Pauli as a binary symplectic vector and ignore its scalar phase. The Majorana images are independent. Thus monomial supports add by symmetric difference and distinct Hamiltonian monomials give distinct nonzero vectors.

No three pairwise anticommuting Hamiltonian terms have vector sum zero. For three bilinears with zero sum, their three Majorana edges would form a triangle. The graph is bipartite, with the two types of Majoranas as its parts: both on-site and hopping edges join opposite types. If one quartic and two bilinears sum to zero, the two bilinears have disjoint endpoints comprising exactly the four Majoranas at a single site. The only such Hamiltonian bilinears are the two commuting on-site number terms at that site. Two distinct quartics have disjoint four-element supports and their sum is neither a bilinear nor a third quartic.

On a qubit, the three nonidentity single-qubit Pauli vectors sum to zero and pairwise anticommute. Consequently at most two weight-one Hamiltonian terms live on a given qubit. A weight-one term anticommutes with at most one other weight-one term, because any such term must live on the same qubit. Distinct commuting weight-one terms live on different qubits.

## Counting quadratic and quartic terms together

Form the graph \(H\) on the \(4N\) Majorana labels whose edges are exactly the weight-one bilinears of both spins. Two distinct bilinears anticommute if and only if they share one endpoint. Therefore each edge of \(H\) touches at most one other selected edge. Every nontrivial component is either an isolated edge or a path on three vertices. Write \(i\) for the number of isolated edges and \(u\) for the number of unused vertices, including isolated Majorana labels of both spins. If \(E\) is the number of selected bilinears then

\[
3E=8N-2u-i .
\]

Let \(S\) be the \(s\) sites whose quartic \(Q_v\) has weight one. At such a site at most one of the two on-site bilinears has weight one. Indeed the two commute, and their product is \(Q_v\); if both had weight one, they would occupy different qubits and their product would have weight two. At most one incident hopping term has weight one: each incident hopping term anticommutes with \(Q_v\). A weight-one hop cannot connect two sites of \(S\), because that would give it two distinct anticommuting weight-one partners.

Let \(t\leq s\) count the selected on-site bilinears in \(S\), and let \(h\leq s\) count the selected hopping terms incident to \(S\). Each of the latter has one endpoint in \(S\). Each such hopping edge is isolated in \(H\), as the hopping term already has \(Q_v\) as its sole possible anticommuting weight-one partner. Every selected on-site bilinear in \(S\) is also isolated in \(H\). Its only possible incident quadratic edges are hopping edges at the same site, and all the selected ones were just shown to be isolated. It follows that \(i\geq t+h\). At most \(2t+h\) Majorana vertices at sites of \(S\) are incident to a selected edge, so \(u\geq4s-2t-h\). Substituting gives

\[
3(E+s)\leq 8N-5s+3t+h\leq 8N-s .
\]

Each remaining term has weight at least two by faithfulness, which proves the bound on \(C\).

## Attainment

For a fixed spin, relabel the two Majorana types by XOR with the parity of the site's checkerboard coordinate \(x+y\). Under this relabelling the hopping graph is two disjoint copies of the square grid. The on-site edges join corresponding vertices of the two copies. Follow a snake Hamiltonian path through the first grid, cross by the on-site edge at its last site, and follow the reverse path through the second grid. This is a Hamiltonian path on the \(2N\) Majoranas for that spin.

Break the ordered path into successive groups of three vertices and a final residual group of size zero, one or two. In each triple select its two consecutive edges. In a two-vertex residual group select its single edge. This gives \(\lfloor4N/3\rfloor\) bilinears for that spin. Repeat for both spins. The two edges in each triple anticommute, all different groups commute, and the chosen bilinears are independent over \(\mathbf F_2\): incidence vectors of edges of a forest are independent, for example by repeatedly deleting a degree-one vertex.

In an initial faithful Jordan–Wigner mapping these vectors form orthogonal hyperbolic pairs and at most one residual isotropic vector per spin. Map each hyperbolic pair to physical \(X,Z\) on a fresh qubit, and map each isotropic residual to \(Z\) on its own fresh qubit. This prescription extends to a symplectic automorphism: remove the nondegenerate orthogonal sum of the specified hyperbolic pairs, extend the independent isotropic residuals in the nondegenerate complement to a symplectic basis by choosing duals, and complete the basis. Conjugating the original Pauli representation accordingly gives a faithful ancilla-free mapping. Hence at least \(2\lfloor4N/3\rfloor\) terms attain weight one. For a square, \(N\bmod 3\) is either zero or one, so this equals \(\lfloor8N/3\rfloor\).

At \(L=8,16\) the maxima are 170 and 682. The resulting unrestricted total-weight lower bounds are 1110 and 4694, respectively. The finite optimization benchmarks are considerably higher. This is a structural extremal result for all admissible mappings.


## Finite total-cost comparison

Our independently generated finite mappings attain total weights 2108 at L=8 and 10090 at L=16. Relative to the organizer-verified Issue 43 costs of 2108 and 10094, the L=8 costs agree and our L=16 cost is lower by four. The unmodified official checker run locally returned A/L3, score 35.1817. The published benchmark includes 12 of 23 runs with higher aggregate scores. Our proposed analytic contribution is the extremal weight-one theorem. The two finite tables can be reproduced separately. The post-cutoff public figures were consulted solely to assess prior evidence. [Organizer verdict for Issue 43](https://github.com/OpenRSI-Foundation/physics-commons/issues/43#issuecomment-7356390246), [published runs](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/1a9ebcd958a81f0d172afd17220515cd7bf29cd6/data/runs.json), [reproduction](finite-search.md) The published Carbon run has official costs 2108 and 10058, score 35.6797. Our size-16 cost is 32 higher. [Carbon run metrics](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-trajectories-main/blob/afd8014f75189cb583b3b57109931c365f37ca95/runs/gc1-hub-carbon-1/metrics.json)

## Prior work

Jiang, Kalev, Mruczkiewicz and Neven prove an optimal bound for the mean weight of a family of mutually anticommuting **individual Majorana operators**. A Hubbard Hamiltonian term instead consists of a pair or a quartet of Majoranas. Their ternary path encoding is used in the separate finite-cost tables supplied here. [Jiang et al., Quantum 4, 276 (2020)](https://quantum-journal.org/papers/q-2020-06-04-276/)

Havlíček, Troyer and Whitfield analyze the support of mapped fermionic operators. Chiew and Strelchuk determine optimal Jordan–Wigner labelings of square hopping graphs. O'Brien and Strelchuk combine cell encodings and compare Pauli weights with their associated qubit counts. The Bonsai and HATT constructions optimize choices of tree mappings. These papers specify the mapping families and cost criteria to which their results apply. [Havlíček et al.](https://arxiv.org/abs/1701.07072), [Chiew and Strelchuk](https://arxiv.org/abs/2110.12792), [O'Brien and Strelchuk](https://arxiv.org/abs/2211.16389), [Bonsai](https://arxiv.org/abs/2212.09731), [HATT](https://arxiv.org/abs/2409.02010)

Chiew et al. formulate an assignment optimization. Yu et al. optimize Hubbard mappings by Clifford circuits, and Yang et al. use randomized subsystem descent. Their subspace constructions and finite benchmarks provide comparisons for total measurement weight. We searched the primary papers for a sharp count of single-qubit terms simultaneously obtainable among the hopping, quadratic density and quartic Hubbard monomials. We found no instance of the stated formula in this search. [Chiew et al.](https://arxiv.org/abs/2504.21636), [Yu et al.](https://arxiv.org/abs/2502.11933), [Yang et al.](https://arxiv.org/abs/2604.17630v2)

Danilo Hernandez, on 2 December 2026 at 17:41 UTC, reported total weights 2108 and 10112 for the open \(8\times8\) and \(16\times16\) Hubbard models. The organizer's first checker run could not find its required filenames. Andrew Ivory subsequently reported 2108 and 10094 at 17:59 UTC. The organizer verified those values and posted A/L3, score 35.1196. Ivory's submission claims constructive linear scaling in the number of sites, lower bounds in single-spin ternary-tree encodings, and the conditional total-cost obstruction \(\Omega(L^3)\) when **every number operator** has weight one, with bounds 2408 and 16596 at the two benchmark sizes. Our theorem counts every weight-one Hamiltonian monomial and maximizes this count over all faithful encodings. The post-cutoff submissions were checked for priority. Their tables and optimizer code were never downloaded or used. [Hernandez, Issue 41](https://github.com/OpenRSI-Foundation/physics-commons/issues/41), [Ivory, Issue 43](https://github.com/OpenRSI-Foundation/physics-commons/issues/43)

The published benchmark trajectory directly records the Carbon costs 2108 and 10058, A/L3, score 35.6797. At size 16 this is 32 units lower than our independent finite witness. We used this information to assess priority. [Carbon run metrics](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-trajectories-main/blob/afd8014f75189cb583b3b57109931c365f37ca95/runs/gc1-hub-carbon-1/metrics.json)
