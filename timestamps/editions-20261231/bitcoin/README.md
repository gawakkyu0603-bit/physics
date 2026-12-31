# PC-90992 v1.2 timestamp verification

The [PDF](../../../docs/downloads/editions-20261231/PC-90992.pdf) and the [distribution checksum list](pc-90992-v2-assets.sha256) have upgraded OpenTimestamps proofs in [pc-90992-v2.pdf.ots](pc-90992-v2.pdf.ots) and [pc-90992-v2-assets.sha256.ots](pc-90992-v2-assets.sha256.ots). The checksum list refers to the original calendar receipt. The upgraded proofs are separate copies.

On 31 December 2026 at 07:02 UTC, both paths verified against Bitcoin block 982406. Two independent header sources agreed on the block and chain tip 982411, giving six confirmations. See the [headers and proof digests](results.json). To check independently, download the PDF as `pc-90992-v2.pdf`, place each proof beside its input, and run `ots verify` on each proof with a synchronized Bitcoin node.

The proofs establish that the input bytes existed by the time of the block. They do not establish authorship, submission time or publication of a fixed release.
