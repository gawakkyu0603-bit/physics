# Prior work and public-record comparison

The three claims concern the normalized difference between the permanent and the specified degree-one subgroup function on real planar Gram matrices of order five. Each claim includes a rational bracket for the mathematical optimum and an obstruction to an unmultiplied sum of squares in the four chart variables. The precise optimum remains open in all three cases.

## Earlier mathematical results

- Elliott H. Lieb's 1966 paper established permanent inequalities for Hermitian positive-semidefinite matrices and motivates the broader dominance problem. [Proofs of some conjectures on permanents](https://www.jstor.org/stable/24901474)
- Siwei Zeng reports the full order-four subgroup result in August 2026. Yinjie Li reports results through order fifteen for ordinary irreducible immanants of the symmetric group in September 2026. These results provide the respective dimension and group context. [Zeng](https://arxiv.org/abs/2608.21749) · [Li](https://arxiv.org/abs/2609.13412)
- The September 2026 manuscript *Permanent-on-top holds for real matrices of rank two* gives the permanent-on-top inequality in every dimension and the resulting zero-margin dominance for every subgroup and character on real matrices of rank at most two. [Author's theorem statement](https://github.com/blueberryvertigo/permanent-on-top-rank-two)
- Jon McBee's 28 November 2026 preprint reports zero-margin dominance for every subgroup of the symmetric group on five letters, including complex Hermitian matrices of arbitrary rank. This is a post-cutoff priority comparison. We used the published statement to credit its scope. Our rational construction and verification are independent of the preprint and of its ancillary material. [McBee, version 1](https://hexagonmath.org/pdf/2611.01248v1)

## Prior public quantitative records

The benchmark sets 6 November 2026 as the cutoff for mathematical sources. We used subsequent organizer verdicts and the later order-five preprint for attribution. The public task index identifies this problem as number 20. The competition's graded format fixes a squarefree Gram matrix. The published scalar verdicts at revision afd8014f75189cb583b3b57109931c365f37ca95 give the following best margins among the 23 listed runs. All 23 received L4 and a score of 100. The Astra run attains the largest raw margin in all three columns, even though the scores are equal. [Official task registry](https://github.com/OpenRSI-Foundation/openphysics-bench) · [Astra verdict metadata](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-trajectories-main/blob/afd8014f75189cb583b3b57109931c365f37ca95/runs/as1-liebp-astra-1/metrics.json)

| Case | Best published squarefree margin as an exact fraction |
|---|---:|
| C5 | 17109265467245308734738762584558545039 / 2658455991569831745807614120560689152 |
| D5+ | 14249694668489455894005088118260986555 / 2658455991569831745807614120560689152 |
| F20_2 | 1475136953364012564345046465419520667 / 332306998946228968225951765070086144 |

The attached comparison records the 23 run identifiers, individual source URLs, exact margins, scores and checker hashes. We independently re-read those scalar records on 3 December 2026. All maxima were computed as rational numbers. The reference data used to construct the certificates contain no third-party trajectory or proof matrices. [Full comparison](public-run-comparison.json)

The organizer repository had 144 Issues in all states at the recorded check. Searches of the titles for Problem 20 and permanent/permanental, and of their bodies for the exact task identifier, returned zero matches. This search measures discoverable overlapping submissions under those terms. It cannot certify worldwide priority. [Organizer Issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) · [Search timestamp and terms](public-run-comparison.json)
