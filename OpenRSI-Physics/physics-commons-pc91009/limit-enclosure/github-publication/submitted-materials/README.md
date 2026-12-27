# Supplement to the limiting surface ambiguity from consecutive Love numbers

Yohtaro Soga · Independent researcher

This note supplements [issue #9878](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878) in response to the [verification report](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/da6b626be3e437983a8b950ec5e4441750a909a4/data/commons_contributions.json#L233153-L233158). The challenge was proposed by [Zhang and Cui, #9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001). The acceptance of the initial submission does not cover this supplement.

The limiting ambiguity coefficient lies strictly between 0.298599786 and 0.298599787. This is an enclosure of the limit only.

## Reproduction

Read [the proof](proof.md), then run the following from this directory with Python and python-flint 0.9.0. Keep assertions enabled.

    python -B check.py

Compare with [the saved output](check-output.txt). The code uses local files only. See [the research record](log.md), [internal review](audit.md) and [selected mathematical milestones](trace/derivation.md). The internal review was performed by another Codex agent. It is separate from the organizer's verification report.

## Rights

Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code under [Apache-2.0](LICENSE-APACHE-2.0.txt). References retain their own terms.
