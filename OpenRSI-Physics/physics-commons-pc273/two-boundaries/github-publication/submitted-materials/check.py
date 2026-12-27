"""Run all eleven PC-273 checks from an unpacked submission."""
from pathlib import Path
import sys
import subprocess

root = Path(__file__).resolve().parent
jobs = {
    "three": ["shear.py", "shear_upper.py"],
    "structure": ["contact.py", "diagonal.py", "saddle.py", "inertia.py"],
    "exclusion": ["check.py"],
    "four": ["elementary.py", "check.py", "analytic.py"],
    "defect": ["check.py"],
}

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable assertions")
    for folder, scripts in jobs.items():
        for name in scripts:
            print(f"[{folder}] python -B {name}", flush=True)
            subprocess.run([sys.executable, "-B", "-X", "utf8", name],
                           cwd=root / folder, check=True)
    print("All eleven local checks passed.")
