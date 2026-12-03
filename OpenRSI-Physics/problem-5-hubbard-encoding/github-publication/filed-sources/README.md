# Exact maximum number of weight-one terms in faithful square Hubbard encodings

Yohtaro Soga · Independent researcher

For an open \(L\times L\) spinful Hubbard system, the maximum number of its Hamiltonian monomials that can simultaneously act on a single physical qubit is \(\lfloor8L^2/3\rfloor\). The proof covers all faithful encodings on exactly \(2L^2\) qubits. The official benchmark minimizes the sum of all term weights. The theorem solves an extremal problem about the distribution of those weights and supplies a lower bound for their sum.

Read [the proof](paper.md), [the source and priority comparison](literature.md), and [the independent adversarial audit](independent-review.md). The audit includes an independently implemented exhaustive enumeration for \(L=1,2\) and an alternate construction.

## Reproduce the weight-one count

Python 3.10 or later suffices. The first command builds symplectic bases, generates complete Majorana assignments and counts all Hamiltonian terms. The second writes site-major ASCII Pauli tables. [An explicit \(L=2\) table](weight-one-witness-L2.txt) is included.

~~~console
python saturate.py 1 2 3 4 5 6 7 8 16
python saturate.py 2 --write witness
~~~

## Reproduce the finite total-cost benchmark

The files under submission contain separate encodings derived from an independently optimized geometric ternary tree. Each line is a Majorana Pauli operator in the official ordering. The tree files and the commands below regenerate those inputs. The official checker tests anticommutation, symplectic rank and total weight. The analytic extremum is established in the proof. [Local verification results](verification.txt) and [official benchmark](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost)

The local checker gives total weights 2108 and 10090 and score 35.1817. This ties Issue 43 at size 8 and lowers its size-16 value by four. Twelve of the 23 public benchmark runs have higher aggregate scores. The published Carbon run has official costs 2108 and 10058, score 35.6797. Our size-16 cost is 32 higher. [Carbon run metrics](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-trajectories-main/blob/afd8014f75189cb583b3b57109931c365f37ca95/runs/gc1-hub-carbon-1/metrics.json) The included subset optimizer also replays the size-16 improvement starting from our own predecessor tree. [Numerical provenance and replay](finite-search.md), [organizer's Issue 43 verdict](https://github.com/OpenRSI-Foundation/physics-commons/issues/43#issuecomment-7356390246), [public benchmark runs](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/1a9ebcd958a81f0d172afd17220515cd7bf29cd6/data/runs.json)

~~~console
python rebuild_tables.py 8 --routing finite-tree-L8.txt --write rebuilt
python rebuild_tables.py 16 --routing finite-tree-L16.txt --write rebuilt
python audit_cost_tables.py submission
python -I PATH/TO/OFFICIAL/tests/check.py rebuilt
~~~

A second program independently checked 32,640 and 523,776 pairwise anticommutators, the two ranks, and the term histograms. The finite-cost tables contain 152 and 644 single-qubit terms. The separate extremal construction attains 170 and 682. [Independent numerical audit](independent-cost-audit.md), [term histograms](independent-cost-statistics.json), [all public reference costs](public-run-cost-audit.json)

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python code, including code examples in the review, is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt). OpenAI Codex assisted with research, computation, drafting and independent audit.
