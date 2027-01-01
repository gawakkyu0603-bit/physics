# PC-91556 · Timing of the numerical check and scope of the audits

Yohtaro Soga · Supplement to [#15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915)

The [original log](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/log.md) gives 10:03 for the numerical work. The [published verification excerpt](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/trajectory/session.jsonl) records a specific run from **10:04:46 to 10:04:48 UTC on 31 December 2026**. I should have distinguished these records. The latter times apply to the invocation in the excerpt. The difference exceeds ordinary rounding of that invocation to the nearest minute.

## What the records establish

The excerpt has two linked events. The first calls `python -I -B check.py`. The result matches [check.txt](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/check.txt) exactly, including the NumPy version and final newline. The [manifest](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/trajectory/manifest.json) declares a partial extract, with times to seconds including wrapper overhead. The retained replay record agrees on the command, script digest, interval and output. It is another record of the same run.

For context, the retained working copies have the same file hashes as the release. Their modification times on that date, truncated to whole UTC seconds, are as follows.

| Working copy | UTC |
| --- | --- |
| Manuscript | 10:02:37 |
| Numerical program | 10:03:28 |
| Saved output | 10:03:52 |
| Work note | 10:03:53 |

This ordering is consistent with a later replay of an earlier calculation. File times can change. They cannot authenticate an additional run or verify the minutes allocated to the derivation. Treat 09:56–10:03 in the work note as the author's approximate chronology. The original two events record verification only. The issue was filed at 10:14:19 UTC, after the note.

## What was checked

Both internal AI audits cite the released [proof.md](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/proof.md) with SHA-256 `b63ad12eb79c5f777e19713d97d361844a84867d2f617cc6b418cdbc450fec82`. The [lower-bound review](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/audit-lower.md) covers §§1–5. The [upper-bound review](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/audit-upper.md) covers the construction and cancellation in §§6–7 and cites the released [check.py](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/check.py) with SHA-256 `ac769970628ec2254258971c7d6dc5d08613ac16f6ad0dc6a803be1db68534d6`.

Use [check_supplement.py](check_supplement.py) with the original ZIP or its unpacked root.

~~~text
python -I -B check_supplement.py PC-91556-reproducibility.zip
~~~

This verifies the [original manifest](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/SHA256SUMS), hashes, event times, output and audit references. To rerun the numerical program, use `python -I -B check.py` from the unpacked original directory with NumPy 2.4.2 and assertions enabled. On 1 January 2027 a fresh run under CPython 3.14.11 and NumPy 2.4.2 matched the saved output after newline normalization.

| Range $R$ | Scaled fourth moment of the trial at $t=R^2$ |
| ---: | ---: |
| 192 | 0.52237379 |
| 256 | 0.51767674 |
| 384 | 0.51271654 |
| 512 | 0.50994573 |

The table gives floating-point values of specific trials. The lower bound on the infimum and the matching asymptotic coefficient $1/\pi$ rely on the analytic proof. The claim concerns the revised single-time question in [#13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960), with hopping coefficients allowed to vary with $R$. It makes no uniqueness assertion.
