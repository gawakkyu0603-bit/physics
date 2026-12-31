# A two-end variational limit for a contact-limited thermal window

Yohtaro Soga · Independent researcher

The limit exists, is strictly positive and is below $1/10$. Its exact value is
$$
 \frac c4\big(e(a_+)+e(a_-)\big),
 \qquad c=4\exp\left(\frac12\int_{-1}^1\log w\right),\qquad
 a_\pm=\frac{|w'(\pm1)|}{2c}.
$$
Here $e(a)$ is the infimum in equations (1) and (2) of proof.md over odd entire edge profiles with allowed root moves. It has no chain length parameter.

[Zhang and Cui, #15813](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813) and their [fixed proof](https://github.com/DelicateNorman/contact-limited-thermal-window/blob/3d2630e561a103d4f9a6f4e3916d9a26654cb29d/proof.md) establish the reference loss, a positive lower bound and a finite upper bound at the requested scale. I use their real-root projection and contour comparison. The [related #12491](https://github.com/OpenRSI-Foundation/physics-commons/issues/12491) addresses [a different constraint, #9216](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216).

## Reading order

1. [Statement, chain comparison, lower bound and final adjustment](proof.md)
2. [Edge functions](edge.md)
3. [Finite synthesis](finite.md)
4. [Truncation](truncation.md)
5. [Improved trial and upper bound](trial.md)

[Work record](log.md) · [Lower review](review-lower.md) · [Upper review](review-upper.md) · [Trial review](review-trial.md)

## Reproduction

The convergence theorem is analytic. The optional trial has a computer-assisted upper bound using 100-bit Arb arithmetic and explicit tails. Internal reviews checked the lower bound, recovery sequence and trial, including a second independent partition.

Use CPython 3.14 with NumPy 2.4.2, SciPy 1.17.1 and python-flint 0.9.0 installed in the interpreter environment. Run in this directory.

~~~text
python -I -B check.py
python -I -B trial.py
python -I -B trial_bound.py
~~~

The [reference comparison](check_output.txt) and [search](search_output.txt) are numerical diagnostics, with possible rounding variation. Only the last script is used to certify the optional numerical upper bound. Its [output](trial_output.txt) encloses an upper sum. Neither the search value nor the upper sum identifies the optimum.

The review refers to the following SHA-256 digests before math formatting. To recover the checked proof bytes change every literal `\mathrm` in the proof files back to `\operatorname`. For all five files also change the paired double-dollar delimiters back to opening and closing backslash brackets. The inverse conversion was checked byte for byte. SHA256SUMS refers to the distributed files.

~~~text
6d3916662d7d9829b908da5fa8d24058479d38e9748439b0b3759ca531c4d1a3  proof.md
5f48f324f3c120579e22f84fa67f2142ea6b04dd73606892f6e13de5f3dff7d3  edge.md
08893c4f6f0710e1dcc267f11a5780e85f4358648367c5f34b87aab4c961d5bd  finite.md
efdfc62c4d6808bd297913214edb5655321baea1e7b51a23d2f9c71098e19207  truncation.md
5e010e52b136c4ccfabb6e32f292afa27c61c91a5c0b57168198c4e147fd217d  trial.md
~~~

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
