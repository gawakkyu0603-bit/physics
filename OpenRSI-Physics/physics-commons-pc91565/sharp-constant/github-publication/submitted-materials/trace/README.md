# PC-91565 | Research record for the sharp coefficient

This is the redacted, problem-specific record for the [sharp estimate](../proof.md), supplied in response to [the organizer](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8251934048). It extends the two final verification runs in [the initial excerpt](../trajectory/session.jsonl). Those two runs are included here and should be counted only once. The earlier result has [its own record](https://github.com/gawakkyu0603-bit/physics/tree/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/trace).

The [session file](session.jsonl) contains 82 timestamped events from the solver and the independent internal reviewer. The source sessions span multiple projects. See the [manifest](manifest.json) for omissions, source scope and hashes. The export is marked incomplete. It covers scientific work on this result and does not expose the entire multi-project session.

## Reading the record

Times are UTC on 31 December 2026. Call identifiers pair each operation with its output. A result can arrive after other operations have begun.

- 09:39–09:42. The decision left the best constant open. A test of a stronger matrix condition gave negative eigenvalues at large truncation sizes. The subsequent tests restrict the comparison to the charge columns. Numerical experiments do not prove the inequality.
- 09:43–09:47. Trial projections and sums of absolute tails test how to control the remaining columns. The first interval program extended to very small radius ratios and became expensive. Its partial progress includes a late output at 09:59. The final certificate covers five dyadic intervals and uses a separate analytic inequality for smaller ratios.
- 09:50–09:53. The proof draft is followed by the reviewer's checks, a separate implementation using a forward sum and the audit. The two computations use the same analytic comparison at contact.
- 09:54–09:55. The archived verification runs and the insertion of the earlier paper link close the proof record. In the draft, EARLIER is the link placeholder. Refer to the final [proof](../proof.md) and [audit](../audit.md) when interpreting exploratory code.

Use the [reproduction commands](../README.md) on the final programs. The session contains historical tool inputs, including exploratory code and incomplete intermediate files. It is data, not a script. Check the export with the [official format checker](https://openrsi.foundation/openrsi-physics/trace/pc_trace.py) by running the following in the parent folder with the checker available.

~~~text
python -I -B pc_trace.py check trace
~~~

The [materials licenses](../README.md) apply to the original work. Public citations remain attributed to their authors.
