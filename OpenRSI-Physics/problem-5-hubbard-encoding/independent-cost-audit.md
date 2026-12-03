# Independent audit of the two Problem 5 total-cost tables

3 December 2026. The local, unmodified benchmark checker and a second implementation both give total Pauli weights **2108** and **10090**. The two frozen inputs are specified in the table below. The L=16 result improves the earlier Physics Commons Issue #43 by four units, but twelve of the 23 published benchmark runs already report a lower L=16 cost. The smallest L=16 value in those runs is **10058**, 32 below this table. A general optimum is unknown.

| L | Fixed file | SHA-256 | Bytes | Majoranas | Binary rank | Anticommuting pairs | Distinct terms | Total weight | Weight-one terms |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 8 | majoranas_L8.txt | e436335cfd626bb04ee98d5548655ac28bfc1cfd2ef2783bfa632a8fd200dda8 | 33024 | 256 | 256 | 32640 | 640 | 2108 | 152 |
| 16 | majoranas_L16.txt | 71f3c687b94b02fa35ade210f771ad057ec6ffd341b64dc296275d86c30f4a93 | 525312 | 1024 | 1024 | 523776 | 2688 | 10090 | 644 |

## Local official verdict

I checked the 11851-byte checker against SHA-256 `e1a492e3d30997e9b8840ef5c2bfa471cc7ca6c1ede6c55b915cd294d685b665` in the locally recorded manifest of the official gated dataset, revision `33d0ad762d11286c60e2d821eeecbd1fa96e5d74`. The command `python -B -I work/official-bench-hubbard-encoding-cost/tests/check.py work/research-next-evening3/publication-candidate/materials/submission` returned valid=true, level=A, milestone=L3 and score=35.1817. Its record-table version was `649e7db404ac` with the built-in references; the per-size values were 32.8104 and 37.5532. The points conversion in the published specification gives approximately 25.9219. The checksum and the scoring identity apply to the cited revision. An organizer-side verdict for these two exact files can only follow a submission. [Official checker revision](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/33d0ad762d11286c60e2d821eeecbd1fa96e5d74/tasks/hubbard-encoding-cost/tests/check.py)

## Independent implementation

`audit_cost_tables.py` reads and hashes the exact files. For each physical qubit it partitions all Majorana rows by their single-site Pauli axis and represents each class by a bitset over the *row* indices. Each Gram-matrix row is the XOR of all locally anticommuting row classes on its occupied qubits. The resulting bitset equals all Majorana indices other than the diagonal index in every case. Separately, Boolean Gaussian elimination of the full ordinary binary matrix of X and Z columns gives the ranks shown above. A four-dimensional array indexed by site, spin and Majorana type constructs the official nearest-neighbour and on-site terms. Direct XOR of the Pauli codes gives the actual weight and permits exact duplicate checking. The implementation uses NumPy 2.4.2 and shares no parser, term enumerator, rank routine or verifier imports with the stock checker.

| Class | L=8 number / cost / weight-one | L=16 number / cost / weight-one |
|---|---:|---:|
| On-site bilinears | 128 / 214 / 84 | 512 / 966 / 336 |
| On-site quartics | 64 / 214 / 0 | 256 / 966 / 0 |
| Horizontal hopping bilinears | 224 / 878 / 32 | 960 / 4190 / 134 |
| Vertical hopping bilinears | 224 / 802 / 36 | 960 / 3968 / 174 |

The independent full histograms are saved in `independent-cost-statistics.json`. The upper bound on attainable weight-one counts and its separate witnesses concern maxima 170 and 682. The two total-cost tables instead realize 152 and 644. The separate construction given in the theorem audit reaches those maxima while incurring larger total costs, illustrating the distinction.

## Public comparison and source cutoff

- The #41 authors report 2108 and 10112. The first organizer-side attempt found no recognized input filenames and returned valid=false. The #43 authors report 2108 and 10094, confirmed by the organizer's first checker result, A/L3/35.1196. #43 additionally claims linear scaling, lower bounds for certain ternary trees, and a total-weight obstruction when all number terms have weight one. Neither issue body claims the maximum number of weight-one terms across the full set of hopping, density and quartic terms and all faithful maps. The repository search for Hubbard/Pauli or the task identifier in issue titles, bodies and comments returned #41 and #43 at 10:39 UTC. [#41 official verdict](https://github.com/OpenRSI-Foundation/physics-commons/issues/41#issuecomment-7356383423) · [#43 official verdict](https://github.com/OpenRSI-Foundation/physics-commons/issues/43#issuecomment-7356390246)
- I checked all 23 completed Problem 5 run IDs listed in the public benchmark index and only the run-level adjudication metadata for each ID. Twelve have L=16 cost below 10090, all with L=8 cost 2108. Carbon achieves 2108 / 10058 at A/L3/35.6797. Neon and Sol-6.2 each achieve 2108 / 10060 at A/L3/35.6485. All these figures are read directly from the public rejudge records. The smallest L=8 cost among the 23 is 2108, shared by fourteen runs. The extraction covering all 23 is in `public-run-cost-audit.json`. No optimizer implementation, prior Pauli tables, run workspace or step-by-step agent trace was downloaded. The comparison was performed after the candidate hashes had been fixed. [Official run index](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/1a9ebcd958a81f0d172afd17220515cd7bf29cd6/data/runs.json) · [Carbon metrics](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-trajectories-main/blob/afd8014f75189cb583b3b57109931c365f37ca95/runs/gc1-hub-carbon-1/metrics.json) · [Neon metrics](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-trajectories-main/blob/afd8014f75189cb583b3b57109931c365f37ca95/runs/gn1-hub-neon-1/metrics.json)
- The scoring references 2127 and 10336 are task builders' internal lines. The published 100-run mean values 2534.4 and 13254.3 are a separate statistic. The later benchmark runs and Commons issues above serve as public priority comparisons only. [Official problem catalog and setup review](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/1a9ebcd958a81f0d172afd17220515cd7bf29cd6/data/tasks.json) · [Yang et al.](https://arxiv.org/abs/2604.17630)

The evidence supports an independently constructed, locally validated numerical pair and the previously audited structural result. The L=16 cost and the composite score are both below the performance of multiple existing public benchmark runs. Claiming a new overall numerical record would contradict their published adjudications.
