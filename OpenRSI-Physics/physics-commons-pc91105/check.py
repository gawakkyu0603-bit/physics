"""PC-91105. Exact weak-region part of the proof. Run verify.cpp as well."""
from fractions import Fraction as F
from math import comb


def power_table(lo, hi, degree):
    """Enclose Fourier coefficients of U^j in nonnegative intervals."""
    table = [{0: (F(1), F(1))}]
    terms = {1: (lo, hi), -1: (lo, hi), 2: (1-hi, 1-lo), -2: (1-hi, 1-lo)}
    for _ in range(degree):
        row = {}
        for i, (left, right) in table[-1].items():
            for j, (a, b) in terms.items():
                c, d = row.get(i+j, (0, 0))
                row[i+j] = c + left*a/2, d + right*b/2
        table.append(row)
    return table


def contributions(table, j, k):
    """Lower bounds for the two functionals, omitting z^j s^k."""
    d = 2 + j + 2*k
    # Coefficients of (-1)^(k+1) (U-V)^(2+2k) (U+V)^j.
    coeff = [0]*(d+1)
    for a in range(3+2*k):
        for b in range(j+1):
            coeff[a+b] += (-1)**(a+k+1)*comb(2+2*k, a)*comb(j, b)
    result = [F(0), F(0)]
    for n in range(1, d+1):
        weights = (1 if n == 1 else -3 if n == 3 else 0,
                   1 if n == 3 else 2-n if n >= 4 else 0)
        for i, c in enumerate(coeff):
            for h, weight in enumerate(weights):
                w = c*weight
                if not w:
                    continue
                side = 0 if w > 0 else 1
                x = table[i].get(n, (0, 0))[side]
                y = table[d-i].get(n, (0, 0))[side]
                result[h] += w*x*y
    factor = F(comb(j+k, k), 2**(j+k))
    return tuple(v*factor for v in result)


def certificate(lo, hi):
    z, s, degree = F(1, 8), F(1, 32), 20
    table = power_table(lo, hi, degree)
    g = 2*(lo/2)**2
    delta = (lo*(1-hi)/2)**2 - 2*((1-lo)**2/4)**2
    z2, linear = delta/2, 3*delta
    for d in range(3, degree+1):
        for k in range((d-2)//2+1):
            j = d-2-2*k
            g0, d0 = contributions(table, j, k)
            g += min(g0, 0)*z**j*s**k
            if d <= 4:
                continue
            if k:
                linear += min(d0, 0)*s**(k-1)*z**j
            else:
                z2 += min(d0, 0)*z**(j-2)
    q = z + 2*s
    start = degree//2
    remainder = 8*q**start*((start+1)/(1-q) + q/(1-q)**2)
    return g-remainder, z2-remainder/z**2, linear-remainder/s


def main():
    for i in range(18, 22):
        bounds = certificate(F(i, 32), F(i+1, 32))
        # Display floors, not rounded decimals.
        print(i, "lower bounds x 10^6", *(x*10**6//1 for x in bounds))
        if not all(isinstance(x, F) and x > 0 for x in bounds):
            raise ArithmeticError("weak-region proof failed")
    print("PASS (complement requires verify.cpp)")


if __name__ == "__main__":
    main()
