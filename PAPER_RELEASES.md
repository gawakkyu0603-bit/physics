# Signed research releases

Each paper has its own distribution number. The first OSTQD paper starts at `ostqd-01-v1`, its next distribution is `ostqd-01-v2`, and the separate D-CTC letter starts at `dctc-v1`. A distribution number is independent of the edition hosted on aiXiv.

## Verify a download

Choose a published tag and download its six assets into an empty directory. For example, use the following commands with the [GitHub CLI](https://cli.github.com/manual/gh_release_verify). The example assumes the first release has been published.

```sh
repo=gawakkyu0603-bit/physics
tag=ostqd-01-v1
gh release verify "$tag" --repo "$repo"
gh release download "$tag" --repo "$repo"
for f in "$tag".pdf "$tag".pdf.ots "$tag".zip "$tag"-files.sha256 "$tag"-assets.sha256 "$tag"-assets.sha256.ots
do
  gh release verify-asset "$tag" "$f" --repo "$repo" || exit 1
done
sha256sum -c "$tag-assets.sha256"
unzip -q "$tag.zip" -d unpacked
cmp "$tag-files.sha256" unpacked/SHA256SUMS
(cd unpacked && sha256sum -c SHA256SUMS)
```

The PDF matches the manuscript in the repository. The ZIP includes the paper's research directory, original citation file, detached timestamp, public archive links in `PUBLICATION.json` and checksums. The asset manifest covers the ZIP, PDF, PDF receipt and file manifest. GitHub's release attestation also covers the asset manifest and its timestamp receipt. The automatically generated source archives contain the entire repository at the tag.

For either receipt, use the [OpenTimestamps instructions](timestamps/README.md#verification) on a separate local copy. Calendar receipts can be pending. Upgrading a local receipt can change its bytes. Keep the published original to verify the release. Neither the Git commit date nor the tag date independently proves a publication date.

## Verify the release identity

From a checkout with the corresponding tags, inspect the target commit and use [Gitsign](https://github.com/sigstore/gitsign) to verify the annotated tag against this repository's workflow and GitHub Actions issuer.

```sh
tag=ostqd-01-v1
git fetch origin "refs/tags/$tag:refs/tags/$tag"
gh api "repos/gawakkyu0603-bit/physics/commits/$(git rev-parse "$tag^{}")" --jq .commit.verification.verified
gitsign verify-tag \
  --certificate-identity=https://github.com/gawakkyu0603-bit/physics/.github/workflows/paper-release.yml@refs/heads/main \
  --certificate-oidc-issuer=https://token.actions.githubusercontent.com "$tag"
```

The commit check must return `true`. Check the Git signature, transparency log entry and certificate identity in the Gitsign result. The signature identifies the publication workflow. It does not represent a personal signature by a researcher. GitHub's badge for the tag may differ from this verification.

## Publish a new distribution

1. Check the approved materials on the latest main branch. Update the [aiXiv and PDF index](timestamps/README.md) and Wayback snapshots. Confirm every new paper's title, edition, source PDF, download digest and detached timestamp.
2. Choose unused paper tags. In a clean checkout, install `opentimestamps-client==0.8.0` and `opentimestamps==0.5.0` in an isolated Python environment. Run `python3 tools/prepare_paper_batch.py ostqd-01-v2` with the intended tags. This builds each package twice, timestamps the asset manifests and writes the batch record. Preserve prior tag directories.
3. Review the batch file and the new folders under `timestamps/releases/`. Include them in a signed main commit. Pushing a change to `timestamps/release-batch.txt` triggers **Signed paper releases** in staging mode. If needed, run the workflow manually with **stage** and the exact signed commit. The job checks the commit, builds the packages, signs tags and stages drafts. It refuses to replace existing files or move existing tags.
4. Confirm the matching commit, tag signatures, all six uploaded digests per paper and the release notes. In repository **Settings → General → Releases**, check **Enable release immutability** before publication. Only after approval, run **Signed paper releases** on main with **publish**, the same full commit SHA and the confirmation checkbox. Verify the immutable flag and the native GitHub attestation for the release and each asset. Use a fresh tag for corrections. Do not treat a draft as a public release.
5. Request [Software Heritage Save Code Now](https://archive.softwareheritage.org/save/) for the public Git origin `https://github.com/gawakkyu0603-bit/physics` after publication. Check the completed visit, the exact tagged revision and each paper directory. Record the request status, snapshot, revision and directory SWHIDs. An identifier computed from Git or an accepted request alone does not demonstrate archival. The archived Git history covers the repository. The paper ZIP and GitHub release assets are separate distributions.

## Supplemented editions of 29 December 2026

The [distribution map](timestamps/editions-20261229/distributions.json) assigns new tags to those papers. Each file set includes the underlying research directory, its supplemental sources, the distributed PDF and distinct receipts for that file and its aiXiv source. The supplied aiXiv URLs identify the edition used. The guide links lead to the living reading site. Listed captures can predate the supplement. Refer to the [dated replay log](timestamps/editions-20261229/guide-captures.md) for checks of the updated guides. The same build, signature and verification steps apply to the Physics Commons tags.
