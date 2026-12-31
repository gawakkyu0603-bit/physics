# PC-91607 | Redacted record of the original work

In response to [the request on #15953](https://github.com/OpenRSI-Foundation/physics-commons/issues/15953#issuecomment-8253081767), this folder adds [the recorded events](session.jsonl) and their [scope](manifest.json). Times are UTC on 31 December 2026. The underlying [paper](../proof.md) and [earlier checks](../trajectory/session.jsonl) are unchanged.

## Where to look

* Events 1–5 cover the initial task report, pinned prior work and proposal search. Events 6–15 include exploratory evaluations of the displacement average, rational shape checks and literature queries.
* Event 16 is the solver's progress report in Japanese at 10:12:22 UTC. Event 17 gives the first part of the proof. Event 19 gives the grazing transport estimate and the construction. Event 21 records the status before event 22 completes the shape argument, including the interval errors. Event 23 records the submitted digest.
* Events 24–30 contain a diagnostic, another repository check, the log and a progress report. Events 31–42 include a reviewer test that failed under a strict positivity condition, the corrected test for nonnegativity, the independent audit and two final verification runs already present in the original excerpt.

For a file comparison, join the draft text from events 17, 19 and 22 with two LF characters between sections. Replace the two at signs surrounding the check command by Markdown backticks, then append one LF. This reproduces the submitted proof byte for byte.

The submitted proof has SHA-256 97c97d572ba1973dc07d294f85f3922a417532b19de352e70450a1932daca37b. The comparison above was checked locally. The original assignment prompt is unavailable in shareable form. The surviving task context, progress reports and tool activity are excerpts. No missing prompts, intermediate drafts or replies were recreated. This index is a later aid to reading the original events.

Run the [format checker](https://openrsi.foundation/openrsi-physics/trace/pc_trace.py) with the following command from the parent directory.

~~~text
python -I -B pc_trace.py check trace
~~~

The [submission licenses](../README.md) apply to the original contributions.
