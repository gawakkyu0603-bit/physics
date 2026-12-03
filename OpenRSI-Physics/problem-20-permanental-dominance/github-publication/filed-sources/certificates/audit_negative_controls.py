"""Demonstrate rejection of deliberately wrong inputs without changing the originals."""
import argparse
import json
from fractions import Fraction
from pathlib import Path
from unittest.mock import Mock

from audit_lifts import DATA, dual, physical, upper_examples, verify


def changed(path, edit):
    data = json.loads(path.read_bytes())
    edit(data)
    dummy = Mock()
    dummy.name = path.name
    dummy.read_bytes.return_value = json.dumps(data).encode()
    return dummy


def must_reject(label, test):
    try:
        test()
    except AssertionError:
        print("rejected", label)
        return
    raise ValueError("accepted corrupted input: " + label)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=DATA)
    directory = parser.parse_args().directory
    certificate = directory / "C5-lift012.json"
    ceiling = directory / "C5-ceiling.json"
    examples = directory / "upper-examples.json"
    p = physical("C5")
    altered = changed(certificate, lambda d: d.update(margin="7"))
    must_reject("wrong target coefficient", lambda: verify(altered, p))
    def negate_pivot(data):
        data["gram"][0][0] = "-1"
    altered = changed(certificate, negate_pivot)
    must_reject("indefinite Gram", lambda: verify(altered, p))
    def break_symmetry(data):
        data["gram"][0][1] = str(Fraction(data["gram"][0][1]) + 1)
    altered = changed(certificate, break_symmetry)
    must_reject("asymmetric Gram", lambda: verify(altered, p))
    altered = changed(ceiling, lambda d: d.update(upper="6"))
    must_reject("incorrect dual quotient", lambda: dual(altered, p))
    altered = changed(ceiling, lambda d: d["moments"].update({"0,0,0,0": "-1"}))
    must_reject("indefinite moment matrix", lambda: dual(altered, p))
    def replace_slope(data):
        data["C5"]["slopes"][2] = "1"
    altered = changed(examples, replace_slope)
    must_reject("incorrect physical witness", lambda: upper_examples(altered))


if __name__ == "__main__":
    main()
