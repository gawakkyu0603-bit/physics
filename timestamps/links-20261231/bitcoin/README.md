# Standalone link corrections · Bitcoin timestamp verification

These two PDFs contain the corrected source links for PC-91136 and PC-91098. The [original PC-91136 v1.0 submission](https://aixiv.science/abs/aixiv.261231.000040v1.0) has a separate [timestamp record](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/openrsi-physics/20261231/bitcoin/README.md). The checksum list has its own proof. The [original receipts](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/links-20261231/README.md) are unchanged.

On 1 January 2027, every proof below verified against Bitcoin block [982416](https://blockstream.info/block/00000000000000000000c20053e3bda3ba57ecdfe7ac74f9f2f50b494ad0b641) with 177 confirmations at height 982592. Blockstream and mempool.space returned identical headers. The file digests, Merkle paths and proof of work were checked locally. The [verification data](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/links-20261231/bitcoin/verification.json) include the headers and hashes of the upgraded proofs.

| File | SHA-256 | OpenTimestamps |
| --- | --- | --- |
| [PC-91098.pdf](https://gawakkyu0603-bit.github.io/physics/downloads/links-20261231/PC-91098.pdf) | `f095fae75564cc22a04802350f6a5adec35e3f60868e6bc129d03c84d0c0d258` | [Proof](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/links-20261231/bitcoin/PC-91098.pdf.ots) |
| [PC-91136.pdf](https://gawakkyu0603-bit.github.io/physics/downloads/links-20261231/PC-91136.pdf) | `302e0d7e9c75163038799f4dcc328c5e6f3f88ad12a74fb56d10b40575c8434b` | [Proof](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/links-20261231/bitcoin/PC-91136.pdf.ots) |
| [SHA256SUMS](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/links-20261231/SHA256SUMS) | `a09408e624f1ea5da4a0b1c6ac661adb715ab2c236d7404a269288c7e21fa515` | [Proof](https://github.com/gawakkyu0603-bit/physics/blob/main/timestamps/links-20261231/bitcoin/SHA256SUMS.ots) |

To verify independently, download the file and its proof, then run `ots verify -f <file> <proof.ots>` with a synchronized Bitcoin node. A timestamp establishes that the bytes existed by the time of the block. It does not identify the author or establish the time of submission.
