# Bitcoin timestamps for OSTQD and D-CTC

Checked on 28 December 2026 UTC. [Download the upgraded proofs](OSTQD-DCTC-Bitcoin-20261228.tar.gz) · [File index](index.tsv) · [Block headers](blocks.tsv)

The archive contains 91 detached OpenTimestamps proofs. They cover 15 current repository PDFs, 28 earlier repository PDFs, five aiXiv submission PDFs for Papers 13 and 14, and 43 release asset manifests. Each source matched its SHA-256 digest, including the five edition-specific downloads from aiXiv. A manifest proof covers the list of asset hashes. It can be used for a particular asset after checking that asset against the list.

The original receipts, signed release assets and tags remain unchanged. The paths under `proofs/` mirror those under `timestamps/` at the time of verification. The [index](index.tsv) lists both receipt hashes and the source of each file. For previous repository PDFs the source has the form `tag:path`.

## Verification

OpenTimestamps 0.5.0 processed 302 Bitcoin attestations across eight blocks. Each path from the file digest reached the Merkle root in the corresponding header. For each height, Blockstream and mempool.space reported the same block hash. We checked the serialized header hash and proof of work with python-bitcoinlib. Both services reported a tip of 982004, giving at least 291 confirmations at the time of the check.

This check relies on the two services for active-chain membership. To check against your own synchronized Bitcoin Core node, install the [OpenTimestamps client](https://github.com/opentimestamps/opentimestamps-client) and run these commands from the repository root at this revision.

```sh
cd timestamps/bitcoin/2026-12-28
echo '6b9c6981466378a5881f5813af8ea9ae6168bb777c869f099daf1352be994e96  OSTQD-DCTC-Bitcoin-20261228.tar.gz' | sha256sum -c -
tar -xzf OSTQD-DCTC-Bitcoin-20261228.tar.gz
ots verify -f ../../../docs/downloads/ostqd.pdf proofs/ostqd.pdf.ots
```

For another file, use the source and matching proof listed in the index. For older copies, first obtain the exact bytes from the listed distribution tag. For a PDF downloaded from aiXiv, compare its SHA-256 digest with the indexed value before verification.

Block times are approximate evidence of prior existence for specific bytes. They do not identify the author or establish an exact creation or submission time.
