"""Run the PC-091084 certificate under Linux or WSL with Python 3 and g++."""
import argparse
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def identities():
    # The three primitive polynomials are CDFs of quartic Bernstein forms.
    rows = ((0, 0, 10, -20, 15, -4), (0, 0, 0, 10, -15, 6),
            (0, 0, 0, 0, 5, -4))
    for j, p in enumerate(rows, 1):
        assert sum(p) == 1
        for k in range(5):
            coefficient = 0 if k < j else 5 * comb(4, j) * comb(4-j, k-j) * (-1)**(k-j)
            assert (k+1)*p[k+1] == coefficient
    # Imaginary coefficients on the tilted rays.
    x, y = F(1), F(0)
    for k, v in enumerate((F(2, 3), F(2, 3), F(46, 81), F(10, 27), F(122, 1215)), 1):
        x, y = x - F(2, 3)*y, y + F(2, 3)*x
        assert y/k == v
    assert F(1, factorial(20)) < F(1, 2**60)
    assert F(2, 2**14*factorial(14)) < F(1, 2**49)
    # Outer tail past 8s and uniform strip quadrature, with e > 8/3 and pi > 3.
    e = F(8, 3)
    assert 1/(4*e**16) < F(1, 2**24)
    assert F(400000)/(e**48-1)+F(1250)/(e**42) < F(1, 2**24)
    print("Exact identity and constant checks passed", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--both", action="store_true", help="repeat with nextafter rounding")
    both = parser.parse_args().both
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    identities()
    here = Path(__file__).resolve().parent
    subprocess.run(["g++", "-dumpfullversion"], check=True)
    with TemporaryDirectory(dir=here) as tmp:
        exe = Path(tmp) / "checker"
        for flags in ([[], ["-DONE_ULP"]] if both else [[]]):
            print("nextafter" if flags else "padded binary64", flush=True)
            subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                            "-ffp-contract=off", "-fno-fast-math", *flags,
                            str(here / "check.cpp"), "-o", str(exe)], check=True)
            subprocess.run([str(exe)], check=True)


if __name__ == "__main__":
    main()
