"""Cutoff-two rank tests using the Fock-basis specialization in check.py."""
from pathlib import Path
import runpy

check = runpy.run_path(str(Path(__file__).with_name("check.py")))["check"]
if not __debug__:
    raise RuntimeError("Enable assertions.")
orders = (1, 2, 3, 4, 5, 6, 7, 8, 12, 24)
for m in range(1, 9):
    dim = 2*m*m + 3*m + 1
    for h in orders:
        k = (m-1)//h
        assert check(m, 2, h) == dim-k*(k-1)//2
    for z in ((2,0,1), (1,0,2), (1,1,1), (2,1,2)):
        assert check(m, 2, 1, z) == dim
print("Cutoff two, 80 unit-root examples and 32 off-circle examples. All matched.")
