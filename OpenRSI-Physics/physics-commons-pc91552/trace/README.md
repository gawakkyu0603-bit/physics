# PC-91552 | Research session for the unrestricted grating estimate

This is the time-stamped public extract requested in [the review of #15914](https://github.com/OpenRSI-Foundation/physics-commons/issues/15914#issuecomment-8252422480). See [session.jsonl](session.jsonl) and the [manifest](manifest.json) for the events and omissions. The public proof, log and checks are unchanged.

## Navigating the evidence

All times are UTC on 31 December 2026. The solver, reviewer and coordinator were Codex agents. Event numbers are for this export.

* 09:38–09:48, events 1–16. Problem statement, fixed work by Zhang and Cui, prior submission searches, literature queries and the return to the source before writing. References are in [the original log](../log.md). Search results are excerpts.
* 09:49:20, event 17. The tool input writes the entire [proof](../proof.md) in one operation. Section 2 gives the ordered split and the additional covariance partition. Section 3 replaces a count of children by the entropy estimate. Section 4 uses the previous displacement when choosing the next child. Section 5 adds the costs over scales. The file digest in event 20 matches the submitted proof, SHA-256 5a3755e427ea68f08125b3313794a3bd10ecf4927b792185bb1bfac2358d9d5b.
* 09:49–09:50, events 21–30. The reviewer reads the draft and checks constants. There is a further literature query. The solver tries ordered vector lists to test the bias under reversal, followed by the reviewer's [audit](../entropy-review.md). The finite example tests the ordering step after the proof was written.
* 09:51–09:53, events 31–42. The solver writes and runs [check.py](../check.py), repeats the precedence search, saves the log and checks the outputs and file hashes. The coordinator replays the test and checks further sources. Events 37–38 duplicate the earlier [verification extract](../trajectory/session.jsonl).

## Limits

The recorded alternative of counting children pays a logarithmic cost at each step. It is documented in the original log write at event 35. The tool record has no separately saved earlier draft or timed write of each idea before event 17. No intermediate attempts are inferred from later files. The manifest marks the export incomplete. No private deliberations or other projects are included. This index was written for the current response and is separate from the original events.

From the parent directory, run the [format checker](https://openrsi.foundation/openrsi-physics/trace/pc_trace.py) with:

~~~text
python -I -B pc_trace.py check trace
~~~

The [materials licenses](../README.md) apply to the original contributions. External references remain attributed to their authors.
