"""Test the shift identity on both branches and at their common endpoint.

These exact samples check the algebra on page 10, not convergence of the costs.
"""
from fractions import Fraction
from itertools import product


def check_shift():
    constants = [Fraction(n, 3) for n in range(-5, 6)]
    displacements = [-100, -1, -Fraction(1, 7), 0, Fraction(1, 7), 1, 100]
    count = 0
    for c1, c2 in product(constants, repeat=2):
        shift = c2 - 2 * c1
        crossing = -shift
        values = []
        for step in displacements:
            offset = crossing + step
            cost = min(2 * c1, offset + c2)
            value = cost - 2 * c1 - offset
            if value != min(-offset, shift) or (value == shift) != (offset <= crossing):
                raise ArithmeticError((c1, c2, offset, value))
            values.append(value)
            count += 1
        if max(values) != shift or min(values) >= shift:
            raise ArithmeticError((c1, c2, values))
    print(f"Shift identity and attainment: {count} exact rational checks")


if __name__ == "__main__":
    check_shift()
