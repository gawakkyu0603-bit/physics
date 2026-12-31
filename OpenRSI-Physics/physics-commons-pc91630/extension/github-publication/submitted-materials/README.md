# Sharp local minima and waiting times for the 27-cycle

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Windows](windows.md) · [Audit](audit.md) · [Work record](log.md)

For the 27-cycle walk there is a sharp local minimum within $3\cdot 10^{-8}$ radians of the phase witness in #16067, with value $d_*$ near 0.001261651362987003. I certify ten active constraints, linear growth and 54 distinct symmetry copies including the original. The orbit reaches none of these points at any finite time. In the specified neighborhoods the long-run fraction of time with error at most $d_*+e$ is
$$
C e^9+O(e^{10}),\qquad 388513289837<C<388513289840.
$$
Here $e$ denotes a small positive tolerance. The supremum of the gaps between these visits has order $e^{-8}$. The leading time fraction also holds uniformly in the start time for windows of length $W$ with $W e^8\to\infty$.

What local geometry produces the upper witness and how long can a close approach take? A rational certificate isolates the local optimum. For the global optimum as well, every interval of length $4\cdot 2^{11}(36\lceil80/e\rceil)^8$ contains a visit within tolerance $e$, for $0<e\le1$.

## Attribution

[Xiaotian Li, #15876](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) gives the phase constraints. Gradina already excludes arbitrarily accurate uniform mixing. [Cao #16067](https://github.com/OpenRSI-Foundation/physics-commons/issues/16067) gives a stronger global lower bound than my earlier note. I start from the upper witness in Section 6 of that submission. My claim concerns local minima and visits, not a new global exclusion.

- [Proposal #15876](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876).
- [Ilia Gradina, saturation theorem, part (4)](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/paper/sections/linear.tex#L1388-L1407).
- [Cao, #16067, Section 6](https://github.com/gitchw/physics-commons-contributions/blob/3eedc777e2429847a508fd4c866061a9d387f750/pc91630/proof.md#6-upper-certificate).
- [Earlier note](https://github.com/gawakkyu0603-bit/physics/tree/b325befea22bfc67d765cfcd743b9c4270a12d08/OpenRSI-Physics/physics-commons-pc91630). [Bounemoura on filling times](https://arxiv.org/abs/1506.06469).

## Checks

Python 3.14.11, standard library for the local certificate.

No data download is needed for the local certificate. Its input is given in check.py.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). The independent local certificate uses rational arithmetic. The waiting bounds use the algebraic norm and a Fourier estimate.

Global optimality of these points and finite-time attainment of the global minimum are open here. The lower waiting bound concerns visits to these neighborhoods only.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The work record is log.md. See trace/session.jsonl for 2 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
