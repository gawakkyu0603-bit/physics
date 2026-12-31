# A logarithmic penalty for every perfect quantum mirror on a path

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Independent internal review](audit.md) · [Work record](log.md)

Yes. For every sufficiently long allowed mirror,
$$
 W(H,T)\ge c\,n\log n
$$
with an absolute positive constant $c$. Together with the known upper estimate this gives $W_n=\Theta(n\log n)$.

[Zhang and Cui, #15814](https://github.com/OpenRSI-Foundation/physics-commons/issues/15814) establish the need for logarithmic loss under spatial hypotheses and give the matching order for the square-root chain. I use the coefficient identities and speed penalty in [their fixed note](https://github.com/DelicateNorman/quantum-mirror-static-detunings/blob/301a5cce6608af0b3127a33e230c4c9e04bfb9f4/proof.md), as well as spectral binning and finite propagation. The new argument replaces the periodic comparison with cut estimates and a nested partition for arbitrary bonds.

## Verification

Run the following with CPython 3.14 and its standard library in this folder.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). Independent internal review checked the unrestricted proof. Exact finite tests include 15,592 cuts, 2,368 cutoff identities and 1,532 nested-bin comparisons. These verify parts of the algebra. The general bound is analytic.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
