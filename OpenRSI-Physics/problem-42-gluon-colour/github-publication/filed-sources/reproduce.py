"""Regenerate both submitted files, compare every byte and optionally run the official checker."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "generator"))
import five_gluon
import six_gluon

targets = {
    "n5.slp": (90, "73cb22228c27f3086b942e91dbec59e7e25ee1cbb7509ccefd7f4984a32d9749", five_gluon.generate),
    "n6.slp": (4038, "c97a06c73f316a85aa342ba008977aa9da427c0fd7798253af1a1bc546306c0a", six_gluon.generate),
}
checker_sha256 = "7c7844111af7237112d80ca8e0c332070adf8645084e51c7cc18adee1cd278a2"


def regenerate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    result = {}
    for name, (count, expected, generate) in targets.items():
        data = generate()
        actual = hashlib.sha256(data).hexdigest()
        lines = data.decode("ascii").splitlines()
        if (actual != expected or not lines[-1].startswith("return ") or len(lines)-1 != count
                or data != (root / "submission" / name).read_bytes()):
            raise ValueError(f"Generated circuit differs from the archived {name}")
        (folder / name).write_bytes(data)
        result[name] = {"instructions": count, "sha256": actual}
    return result


def check(path, folder):
    path = path.resolve()
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != checker_sha256:
        raise ValueError("The supplied checker differs from the version used for the archived verdict")
    proc = subprocess.run([sys.executable, "-B", str(path), str(folder)],
                          check=True, capture_output=True, text=True, encoding="utf8")
    result = json.loads(proc.stdout.splitlines()[-1])
    if not (result.get("valid") and result.get("cost_n5")==90 and result.get("cost_n6")==4038):
        raise ValueError("Official checker did not validate the two frozen circuits")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="a directory for a persistent regenerated copy")
    parser.add_argument("--checker", type=Path, help="an authorized local copy of the official tests/check.py")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        result = {"generated": regenerate(folder)}
        if args.checker:
            result["official_checker_sha256"] = checker_sha256
            result["official_local_result"] = check(args.checker, folder)
        if args.output:
            args.output.mkdir(parents=True, exist_ok=True)
            for name in targets:
                target = args.output / name
                data = (folder/name).read_bytes()
                if target.exists() and target.read_bytes() != data:
                    raise ValueError(f"Existing file {target} has different bytes")
                target.write_bytes(data)
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
