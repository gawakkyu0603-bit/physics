#!/usr/bin/env python3
"""Sign and stage a release, or publish a previously checked draft on GitHub."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time
import zipfile


def require(test, detail):
    if not test:
        raise RuntimeError(detail)


def cmd(*args, capture=False):
    result = subprocess.run(list(map(str, args)), check=True, text=True,
                            stdout=subprocess.PIPE if capture else None)
    return result.stdout.strip() if capture else ""


repo = os.environ["GITHUB_REPOSITORY"]
ref = os.environ["GITHUB_SHA"]
identity = f"https://github.com/{repo}/.github/workflows/paper-release.yml@refs/heads/main"
out = Path(os.environ["RUNNER_TEMP"]) / "release-build"


def api(route):
    return json.loads(cmd("gh", "api", f"repos/{repo}/{route}", capture=True))


def inventory():
    result = cmd("gh", "api", "--paginate", f"repos/{repo}/releases?per_page=100",
                 "--slurp", capture=True)
    entries = [item for page in json.loads(result) for item in page]
    require(len(entries) == len({r["tag_name"] for r in entries}), "Duplicate releases")
    return {r["tag_name"]: r for r in entries}


def check_assets(tag, release):
    info = api(f"releases/{release['id']}")
    require(info["tag_name"] == tag, "Tag mismatch")
    expected = {file.name: "sha256:" + hashlib.sha256(file.read_bytes()).hexdigest()
                for file in (out / tag).iterdir()}
    actual = {a["name"]: a["digest"] for a in info["assets"] if a["state"] == "uploaded"}
    require(len(info["assets"]) == len(expected) == 6 and expected == actual,
            f"Check the existing assets for {tag}. Nothing will be overwritten.")
    return info


def verify_tag(tag):
    require(cmd("git", "cat-file", "-t", "refs/tags/" + tag, capture=True) == "tag", tag)
    require(cmd("git", "rev-parse", "refs/tags/" + tag + "^{}", capture=True) == ref, tag)
    # Rekor search may lag a successful signature. Recheck the same tag,
    # identity and issuer, and fail closed on any persistent error.
    for delay in (0, 3, 6, 12, 24):
        if delay:
            time.sleep(delay)
        try:
            cmd("gitsign", "verify-tag", "--certificate-identity=" + identity,
                "--certificate-oidc-issuer=https://token.actions.githubusercontent.com", tag)
            return
        except subprocess.CalledProcessError:
            if delay == 24:
                raise
            print("Retrying tag verification", tag, flush=True)


def stage(tag):
    directory = out / tag
    with zipfile.ZipFile(directory / (tag + ".zip")) as z:
        record = json.loads(z.read("PUBLICATION.json"))
    links = record["public_pages"]
    title = record["title"]
    source = ""
    if "paper_id" in record:
        source = f"{record['heading']} ({record['date']}), based on {record['aiXiv']}. "
        if "corrected_aiXiv" in record:
            source += f"The PDF matches [{record['corrected_aiXiv']}]({record['corrected_aiXiv_url']}). "
    message = (
        f"{title}\n\n"
        f"[Reading guide]({links[0]['url']}) · [aiXiv]({links[1]['url']}) · "
        f"[Verification instructions](https://github.com/{repo}/blob/{ref}/PAPER_RELEASES.md)\n\n"
        f"{source}The attached PDF is the repository manuscript. Its SHA-256 digest is `{record['sha256']}`. "
        "The ZIP contains the paper, research materials, archive links and per-file checksums. "
        "The version in the tag applies to this distribution. aiXiv has its own edition numbers. "
        "The automatically generated source archives cover the full repository. "
        "The workflow signature identifies the release process. It is not an author signature."
    )
    cmd("gh", "release", "create", tag, "--draft", "--verify-tag", "--target", ref,
        "--title", tag + " · " + title[:100], "--notes", message, *sorted(directory.iterdir()))
    return inventory()[tag]


def publish(tag, info):
    if info["draft"]:
        cmd("gh", "release", "edit", tag, "--draft=false")
    info = check_assets(tag, info)
    require(not info["draft"] and info.get("immutable") is True, "Release immutability missing")
    for n in range(5):
        try:
            cmd("gh", "release", "verify", tag)
            break
        except subprocess.CalledProcessError:
            if n == 4:
                raise
            time.sleep(12)
    for file in sorted((out / tag).iterdir()):
        cmd("gh", "release", "verify-asset", tag, file)
    print("VERIFIED", tag, info["html_url"], flush=True)


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["stage", "publish"])
    ap.add_argument("tags", help="Comma-separated release tags")
    args = ap.parse_args()
    tags = args.tags.split(",")
    require(1 <= len(tags) <= 35 and len(tags) == len(set(tags)), "Invalid batch")
    require(repo == "gawakkyu0603-bit/physics" and os.environ["GITHUB_REF"] == "refs/heads/main", repo)
    require(cmd("git", "rev-parse", "HEAD", capture=True) == ref, "Checkout mismatch")
    commit = api("commits/" + ref)
    require(commit["commit"]["verification"]["verified"] is True, "Unsigned release commit")
    require(api("branches/main")["commit"]["sha"] == ref, "Stale release commit")
    current = inventory()
    fresh = []
    for tag in tags:
        require(re.fullmatch(r"(?:ostqd-\d{2,}|dctc|pc-\d{5})-v[1-9]\d*", tag), "Invalid tag")
        cmd("python3", "tools/paper_release.py", tag, out / tag)
        with (out / tag / (tag + "-assets.sha256")).open() as f:
            print(tag, f.read(), flush=True)
        remote = "refs/tags/" + tag
        if cmd("git", "ls-remote", "--refs", "origin", remote, capture=True):
            cmd("git", "fetch", "--no-tags", "origin", remote + ":" + remote)
            verify_tag(tag)
        else:
            require(args.mode == "stage" and tag not in current, "Missing tag " + tag)
            fresh.append(tag)
        if tag in current:
            check_assets(tag, current[tag])
        else:
            require(args.mode == "stage", "Draft is required for " + tag)
    # No remote change before every candidate has been built and checked.
    for tag in fresh:
        digest = hashlib.sha256((out / tag / (tag + "-assets.sha256")).read_bytes()).hexdigest()
        cmd("git", "tag", "-s", "-m", f"{tag}\n\nAsset manifest SHA-256 {digest}", tag, ref)
        verify_tag(tag)
    if fresh:
        cmd("git", "push", "--atomic", "origin", *("refs/tags/" + t for t in fresh))
    for tag in tags:
        record = current.get(tag) or stage(tag)
        info = check_assets(tag, record)
        if args.mode == "publish":
            publish(tag, info)
        else:
            print("CHECKED", tag, len(info["assets"]), "assets", flush=True)


if __name__ == "__main__":
    run()
