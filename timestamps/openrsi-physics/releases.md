# OpenRSI Physics Commons distributions

The three tags below identify the first archived distributions, each with an aiXiv v1.1 paper, a guide, sources, checks and provenance. The original submissions and the new editions have separate PDF receipts. The site ZIP is a smaller replication bundle. The GitHub Release ZIP contains additional records.

| Paper | Tag | Reading notes | SHA-256 and OpenTimestamps |
|---|---|---|---|
| [PC-90967](https://aixiv.science/abs/aixiv.261227.000001) | [pc-90967-v1](https://github.com/gawakkyu0603-bit/physics/releases/tag/pc-90967-v1) | [Guide](../../OpenRSI-Physics/physics-commons-pc90967/aixiv/v1.1/guide.md) | [Manifests](../releases/pc-90967-v1/) |
| [PC-90983](https://aixiv.science/abs/aixiv.261227.000002) | [pc-90983-v1](https://github.com/gawakkyu0603-bit/physics/releases/tag/pc-90983-v1) | [Guide](../../OpenRSI-Physics/physics-commons-pc90983/aixiv/v1.1/guide.md) | [Manifests](../releases/pc-90983-v1/) |
| [PC-90984](https://aixiv.science/abs/aixiv.261227.000003) | [pc-90984-v1](https://github.com/gawakkyu0603-bit/physics/releases/tag/pc-90984-v1) | [Guide](../../OpenRSI-Physics/physics-commons-pc90984/aixiv/v1.1/guide.md) | [Manifests](../releases/pc-90984-v1/) |

[Paper receipts](README.md) · [Archived pages](wayback.md)

## Verification

Use a fresh checkout of the tag. For example, run the following at the repository root with Python 3.10+, gh, gitsign, GNU coreutils and the OpenTimestamps client installed. The signing identity is the GitHub Actions publisher. The certificate identifies a workflow rather than a personal key.

```sh
set -eu
tag=pc-90967-v1
git checkout --detach "$tag"
gitsign verify-tag --certificate-identity=https://github.com/gawakkyu0603-bit/physics/.github/workflows/pc-record.yml@refs/heads/pc-records-20261227 --certificate-oidc-issuer=https://token.actions.githubusercontent.com "$tag"
gh release verify "$tag"
python3 timestamps/openrsi-physics/build.py dist
for asset in "dist/$tag/"*; do gh release verify-asset "$tag" "$asset"; done
cd "dist/$tag"
sha256sum -c "$tag-assets.sha256"
unzip -q "$tag.zip" -d check
cmp "$tag-files.sha256" check/SHA256SUMS
(cd check && sha256sum -c SHA256SUMS)
ots verify "$tag.pdf.ots"
ots verify "$tag-assets.sha256.ots"
```

The two detached receipts start as calendar submissions. Upgrade local copies if required and verify the Bitcoin attestations independently before relying on a block time. The immutable receipts preserve their original bytes.
