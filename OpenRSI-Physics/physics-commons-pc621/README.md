# Quantitative Griffiths inequalities for paths in classical rotor networks

Yohtaro Soga · Independent researcher · 3 December 2026

For a finite ferromagnet with unit O(n) spins, the second Griffiths question asks whether two products of pairwise spin correlations always have nonnegative covariance. The organizer has already reported a qualitative forest result. We give quantitative expressions for two classes of observations and specify which interactions and paths they allow. [PC-621](https://openrsi.foundation/openrsi-physics/#commons/p/PC-621) · [Earlier Frontier 64 report](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-on-rotor-griffiths2/blob/2d5e5cb5229a8ce46d588cfaaef114460d076615/README.md)

- On a tree, allow arbitrary powers of local bond dot products and one endpoint dot product on each member of a path family. In each of two observables the selected paths are edge-disjoint. Paths of opposite colors may share edges freely. One-dimensional moments give a covariance lower bound, necessary and sufficient conditions for strict positivity, and an exact two-state formula for the joint moment. [Tree theorem and proof](rotor-path-monomials.md)
- Replace each tree edge by any finite ferromagnetic network with two terminals and private internal vertices. The same bound and two-state formula hold for observations on the terminal skeleton, including when the physical interaction graph contains cycles. The cost of evaluating a block's two-terminal moments is separate. [Two-terminal extension](two-terminal-blocks.md)
- For ordinary tree interactions, place a normalized zonal spherical harmonic of any degree on each observed path. If the graph of red–blue path pairs sharing an edge is a forest, the joint moment factors into one term per shared segment and factors for the remaining edges. This yields a covariance bound for finite or absolutely summable nonnegative zonal expansions, including repeated powers of nonlocal dot products. [Harmonic theorem and proof](path-harmonics/proof.md)

The official Lean target allows all interaction graphs and all products. This analytical partial result has no separate milestone in that checker. [Prior work and scope](literature.md) · [Independent mathematical checks](independent-review.md) · [Recorded numerical and verifier results](verification.txt)

## Reproduce the checks

Use Python 3.14.7 with NumPy 2.4.2 and SciPy 1.17.1 for the direct quadrature programs. The rational and decimal implementations use the Python standard library. From this directory run the following commands.

~~~sh
python tree_moments.py
python check_tree_moments.py
python pc621-independent-check.py
python check_terminal_blocks.py
python pc621-decorated-check.py
python path-harmonics/independent-sphere-check.py
python path-harmonics/verify_harmonics.py
python path-harmonics/verify_blocks.py
~~~

The tests include Cartesian sphere integration with certified rational remainder bounds, an exact long-chain check, an example that violates the proposed harmonic product formula when a cycle of path overlaps is introduced, and direct quadrature in three spin dimensions. Compare with [verification.txt](verification.txt). Last-place floating-point digits can depend on the numerical libraries.

OpenAI Codex assisted with the derivations, literature searches, computational work, drafting and independent adversarial reviews. The text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The programs are licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt).
