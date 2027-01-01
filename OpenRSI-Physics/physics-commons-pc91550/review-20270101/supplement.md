# PC-91550 · Verification times and the reviewed manuscript

Yohtaro Soga · Supplement to [#15916](https://github.com/OpenRSI-Foundation/physics-commons/issues/15916)

## Which check does the excerpt record?

The verification recorded in the [released excerpt](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/trajectory/session.jsonl) ran from **09:57:35 to 09:57:36 UTC on 31 December 2026**. The 09:47 entry in [log.md](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/log.md) is an earlier, minute-level author note. I should have identified the later verification separately. Please use the excerpt times for the recorded command.

The two events share a call identifier and record `python -I -B check.py` and its result. The three output lines match [check_output.txt](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/check_output.txt) byte for byte and appear in the earlier note. The [manifest](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/trajectory/manifest.json) marks the extract incomplete. Its times include wrapper overhead. The retained replay record agrees on the command, times, script digest and output. It documents the same verification.

The retained source copies of [check.py](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/check.py) and the work note have the published hashes and local modification times of 09:47:05 and 09:47:26 UTC respectively, truncated to seconds. These mutable file times are consistent with an earlier calculation. They cannot establish the time of a separate execution or the duration of the derivation. The published extract alone documents one invocation. Subsequent publication of [the issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15916) at 10:14:30 UTC followed the work note.

## Which proof was reviewed?

The [internal AI review](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/review.md) cites the prefix `5427fab83152`. Comparing the retained manuscript with [the release](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/proof.md) shows two insertions.

| Version | Bytes | SHA-256 |
| --- | ---: | --- |
| Reviewed | 16,726 | `5427fab831526776ae57f80d5488166e129a630d0e8f8f6d422cee6952588642` |
| Released | 16,986 | `57233f70570060160d390e27638b5881abfa194030c7913f54cc0a0e99a4b1ca` |

At line 77 the release assigns zero to the quotient on the nonnegative diagonal in (7). At line 183 it explains differentiability of the old clusters along the budget-preserving variation in (13). This matters because those clusters stay separated from the threshold, even if new spectrum appears near zero. Removing just the two sentences with their following spaces recovers the earlier bytes. The [comparison script](check_supplement.py) specifies both strings exactly.

## Reproduction and scope

Run from the supplement directory with the original archive as the argument, or substitute its unpacked root.

~~~text
python -I -B check_supplement.py PC-91550-reproducibility.zip
~~~

The script checks [the pinned manifest](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/SHA256SUMS), file hashes, event pair, output and manuscript comparison in memory. To repeat the calculation itself, run `python -I -B check.py` from the unpacked original directory. On 1 January 2027 a fresh run under CPython 3.14.11 with assertions enabled reproduced the saved text after newline normalization. For the **particular two-atom trial** the rational bounds remain

$$
 0.2518279928<J<0.2518279929,\qquad 0.0569650<D<0.0569651 .
$$

The criterion in the paper requires a positive derivative **at a maximizer**. The trial supplies a lower bound on the optimum. Its optimality and the strict sign at a unit-budget maximizer are unproved here. This supplement clarifies the verification record and leaves the analytic claims unchanged.
