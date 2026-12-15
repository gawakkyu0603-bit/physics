# SPDX-License-Identifier: Apache-2.0
"""Encode the unnormalized Choi matrix 3 J_4 from Horodecki et al., Eq. (15).
Supply the same channel twice as a feasibility control for the official checker.
"""
import json
from pathlib import Path
import sys

from pc99_horodecki_exact import PAIRS, target


def numerator(row, col):
    i, b = divmod(row, 3)
    j, c = divmod(col, 3)
    if i == b and j == c:
        return 2
    if row != col:
        return 0
    return 4 if (b-i) % 3 == 1 else 1


def control():
    for r, p in enumerate(PAIRS):
        for s, q in enumerate(PAIRS):
            if numerator(r,s) != 21*target(4,p,q):
                raise ValueError("Inconsistent Choi convention")
    triangle = [[numerator(r,c) for c in range(r+1)] for r in range(9)]
    channel = {"scale":7, "lower":triangle}
    return {"dimension":3, "first":channel, "second":channel}


if __name__ == "__main__":
    path = Path(__file__).with_name("submission") / "certificate.json"
    data = (json.dumps(control(), indent=2)+"\n").encode()
    if sys.argv[1:] == ["--write"]:
        path.write_bytes(data)
    elif sys.argv[1:] or path.read_bytes() != data:
        raise SystemExit("Expected no arguments and a matching control")
    print("Both checker inputs encode 3 J_4. No nonextendibility witness is submitted.")
