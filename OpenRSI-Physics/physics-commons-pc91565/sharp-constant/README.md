# The sharp force derivative bound for two conducting spheres

Yohtaro Soga · Independent researcher

Supplement to [#15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806). The [AI-checked acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8250161979) applies only to the [earlier submission](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md). This separate computer-assisted result addresses the best constant. The hypotheses of [Zhang and Cui, #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720) apply throughout.

[Proof](proof.md) · [Independent internal audit](audit.md) · [Work record](log.md)

## Reproduce the compact estimates

Use CPython 3.13 and python-flint 0.9.0. In this folder, run with assertions enabled.

~~~text
python -I -B contact.py
python -I -B audit_contact.py
~~~

Compare [the main output](contact_output.txt) and [the second output](audit_contact_output.txt). Counts in the first are cumulative. A failed enclosure at the depth cap is an error. Both calculations use ball arithmetic. Floating-point choices guide the truncation length or the trial projection only. The proofs of the small-radius bound and the passage to contact are analytic.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
