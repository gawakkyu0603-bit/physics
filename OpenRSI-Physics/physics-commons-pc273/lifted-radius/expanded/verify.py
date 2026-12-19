"""Run both independent arithmetic implementations and the supplemental tests.
Python 3.10+, NumPy. No optimizer, network calls or writes.
SPDX-License-Identifier: Apache-2.0
"""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

BASE = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    manifest = BASE/'SHA256SUMS'
    if manifest.exists():
        lines = manifest.read_text(encoding='ascii').splitlines()
        for line in lines:
            expected, name = line.split('  ', 1)
            path = (BASE/name).resolve()
            assert path.is_relative_to(BASE) and path.is_file()
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError("Checksum mismatch for " + name)
        print("Verified SHA-256 for",len(lines),"files.")
    print("Python",sys.version.split()[0],"NumPy",np.__version__)
    from sites import SITES
    from lower27 import SITES as RANK_SITES
    assert SITES == RANK_SITES
    tests = [
        ['certificate.py'],
        ['limits.py'],
        ['lower27.py'],
        ['upper.py'],
        ['conditional.py'],
        ['refined.py', '.', '--pole-radius', '.09442174'],
        ['reference/certificate.py'],
        ['reference/interpolate.py'],
        ['reference/rank.py'],
        ['transfer_limits.py', 'reference/frame.json'],
    ]
    env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    for cmd in tests:
        print('\npython -B '+' '.join(cmd), flush=True)
        subprocess.run([sys.executable, '-B', '-u', *cmd], cwd=BASE, check=True, env=env)
    print('\nAll arithmetic checks passed.')


if __name__=='__main__':
    main()
