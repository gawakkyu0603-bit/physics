# Five stiff layers and heat bounds for a chain with one damper

Yohtaro Soga · Independent researcher

Partial answer to the [revised question #14382](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382). [Zhang and Cui](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md) proved the bounds 1 and e/2. We also credit the [earlier finite three-layer calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382#issuecomment-8212351693).

The [main proof](proof.md) gives an exact asymptotic formula for every fixed finite stack as defined there. It proves a lower bound of 1.16638 and a two-time upper estimate below 1.339611. The [four-time argument](four.md) strengthens this to
$$
     1.16638\le C_-\le C_+<1.31584 .
$$
The sharp limits for arbitrary arrangements and their equality remain unknown.

**Comparison to one stiff layer.** A single stiff plateau at level $a\in(0,1]$ following soft scaled length $s\ge0$ begins with state $(s,1)$ at zero energy. The quantity $u'^2+a u^2$ is conserved there. At terminal resonance $V(0)=0$ this gives $W(0)=s^2+1/a\ge1$, so (2) bounds the normalized rate by one. Without resonance the rate is zero. The comparison concerns the fixed scaled lengths and rounding in §2.

## Verification

Run the following with CPython 3.13 in this directory. Only the standard library is required.

~~~text
python -I -B check.py
python -I -B four.py
~~~

Compare [the stack and two-time output](check_output.txt) and [the four-time output](four_output.txt). The certificate uses exact rational bounds. The displayed decimals from the second script are descriptive only. The analytic asymptotic proof is separate.

[Lower verification](audit-lower.md) · [Upper verification](audit-upper.md) · [Work record](log.md). The lower reviewer suggested the reverse inequality in the fixed-stack formula. The upper reviewer suggested a refinement to the test of heat losses. Their roles are internal to the project.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
