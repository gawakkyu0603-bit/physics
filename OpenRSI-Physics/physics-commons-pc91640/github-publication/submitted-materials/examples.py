"""Finite diagnostics for the singular examples in Theorem 1. Requires NumPy."""
import numpy as np


def inputs(a):
    b = np.sqrt(1-a*a)
    x = np.diag([a,b,0])
    y = np.array([[0,0,a],[0,0,b],[a,b,0]]) / np.sqrt(2)
    return x, y, b


def run():
    rows = 0
    mixed = 0
    for a in [.2,.4,.6,1/np.sqrt(2),.8,.93]:
        x, y, b = inputs(a)
        for p in [1.1,1.25,1.5,1.8,1.95]:
            q = a**p + b**p
            # B tensor B has a nonzero null-null corner, though B itself has none.
            P = np.diag([1,1,0])
            N = np.eye(9) - np.kron(P,P)
            assert abs(np.linalg.norm(N @ np.kron(y,y) @ N)**2 - .5) < 2.e-14
            mixed += 1
            for t in [.004, .002, .001]:
                for c in np.exp(2j*np.pi*np.arange(12)/12):
                    z = t*c
                    m = x + z*y
                    assert abs(np.linalg.det(m) + a*b*(a+b)*z*z/2) < 2.e-17
                    s = np.linalg.svd(m/np.sqrt(1+t*t), compute_uv=False)
                    assert abs(s[-1]/(t*t) - (a+b)/2) < .0002
                    assert abs(np.sum(s[:2]**p)-q) < 4*t**4
                    assert np.sum(s**p)>q
                    rows += 1
    print("Normalized singular lines:", rows)
    print("Mixed corner checks:", mixed)


if __name__ == "__main__":
    run()
