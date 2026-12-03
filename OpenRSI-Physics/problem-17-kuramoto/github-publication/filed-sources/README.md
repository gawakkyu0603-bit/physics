# Finite degree corrections for twisted Kuramoto states and an angular-discrepancy bound

**Yohtaro Soga · Independent researcher · 3 December 2026**

A difference equal to half the period of an even cycle can add one neighbor to a strictly stable Kuramoto twist. A 40-vertex graph demonstrates the finite correction to the formula in Yoneda, Tatsukawa and Teramae. At 272 vertices, allowing arbitrary wiring instead of requiring circulant wiring compatible with the prescribed standard twist can add one further neighbor over the true circulant optimum for those parameters. The paper also gives the exact 4,000-vertex-cap optimum for equally populated regular phases, and a necessary discrepancy bound for arbitrary phases. [Manuscript](paper.md) · [Independent review](adversarial-review.md) · [Official problem](https://openrsi.foundation/openrsi-physics/#task-kuramoto-dense-graphs)

| Size | Minimum degree | Connectivity | Local official result |
|---:|---:|---:|---|
| 40 | 25 | 25/39 | A/L0, 0 points |
| 272 | 180 | 180/271 | A/L0, 0 points |
| 3,824 | 2,614 | 2614/3823 | A/L0, 9.199 points |

The 3,824-vertex graph attains the restricted maximum. The benchmark accepts arbitrary phases, and its published finite incumbent has larger connectivity, 2760/3987. Commons issue #65 also reports a higher-density graph through a different phase arrangement. [Official checker output](official-verification.jsonl) · [Prior Commons submission #65](https://github.com/OpenRSI-Foundation/physics-commons/issues/65)

## Reproduction

The following Python commands reproduce the interval comparisons and regenerate all three graph/phase inputs in the directories shown below. These three verification programs and the graph generator use the standard library.

~~~sh
python certify_envelope.py
python check_fourier.py
python exception_witnesses.py
python make_graph.py
~~~

The principal input is in [submission/](submission/). The other two examples are in [circulant-40/](circulant-40/) and [arbitrary-272/](arbitrary-272/). With the official Problem 17 package available locally, use the same unmodified checker on any one of these directories. Substitute your package path for `/path/to/kuramoto-dense-graphs`.

~~~sh
RSI_CHECK_WORKERS=8 python3 /path/to/kuramoto-dense-graphs/tests/check.py submission
~~~

The additional independent small-order check uses NumPy. The independent envelope implementation uses FLINT, MPFR and GMP.

~~~sh
python review_circulants.py
cc -O2 review_envelope.c -o review_envelope -lflint -lmpfr -lgmp -lm
./review_envelope
~~~

The checker version was fixed at dataset revision `33d0ad762d11286c60e2d821eeecbd1fa96e5d74`, built-in records `925e36fd4b7b`. The task freeze for research sources was 3 November 2026. The authors' supplementary solutions, code and data were not used. Later repository posts were consulted for priority comparison. OpenAI Codex assisted with derivations, source searches, drafting, numerical verification, and independent adversarial mathematical reviews. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and the verification programs under [Apache-2.0](LICENSE-APACHE-2.0.txt).
