"""Rerun the local certificates in a fresh directory. Optionally check the official input."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checker", type=Path, help="official tests/check.py from the pinned revision")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="problem34-") as name:
        tmp = Path(name)
        for script, outfile in (
            ("verify_transverse.py", "transverse-lemma-check.json"),
            ("certify_four_collinear.py", "four-collinear-certified.json"),
            ("make_reference_box.py", "submission/ccs.json"),
        ):
            output = tmp / outfile
            output.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / script, tmp / script)
            cmd = [sys.executable, "-B", str(tmp / script)]
            if script == "make_reference_box.py":
                cmd.append(str(output))
            subprocess.run(cmd, check=True, cwd=tmp, stdout=subprocess.PIPE)
            assert read(output) == read(ROOT / outfile), f"Mismatch in {outfile}"
            print(f"Reproduced {outfile}")
        if args.checker is not None:
            checker = args.checker.resolve()
            meta = read(ROOT / "checker-metadata.json")
            assert hashlib.sha256(checker.read_bytes()).hexdigest() == meta["files"]["tests/check.py"]
            official = subprocess.run(
                [sys.executable, "-B", str(checker), str(tmp / "submission")],
                cwd=tmp, text=True, capture_output=True, check=True,
            )
            verdict = json.loads(official.stdout.strip().splitlines()[-1])
            for key in ("valid", "level", "milestone", "score", "certified", "complete", "records_version"):
                assert verdict[key] == meta["local_output"][key], key
            print("Official verdict reproduced", json.dumps(verdict, ensure_ascii=True))


if __name__ == "__main__":
    main()
