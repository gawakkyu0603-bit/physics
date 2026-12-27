# PC-91114 selected mathematical milestones

27 December 2026. These are manually selected results with approximate times. See [the work log](../log.md) for the sources, [the review](../audit.md) for independent checks and [the output](../check-output.txt) for the numerical record.

05:33–05:35 UTC. The proposed chord condition and the four-turn exception were checked against the original construction. The previous unconditional coefficient was 8.

05:35–05:48 UTC. The sign-word tests and the two complementary chord lengths isolated the cases where a single global minimum does not suffice. The argument distinguishes a dominant component with two turns from the case where both components have up to four turns.

05:48–05:52 UTC. The unrestricted nesting argument remained incomplete. Review clarified the four-turn count, the angle argument and inclusion of the prior example. The final lower coefficient 12 holds without the extra hypotheses. The inverse-square-root estimate is conditional.

Exact diagnostic output from python -B -X utf8 check.py follows.

    PASS. Primitive tests 1214, paired tilings 92, two-root tests 1122.
