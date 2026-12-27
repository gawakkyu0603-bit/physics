"""Optional floating-point cross-checks, separate from check.py."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import BSpline


def longitudinal():
    errs = []
    for a in (0.01, 0.1, 0.5, 1, 3, 8):
        # Fit the four matching conditions without using d, P or U.
        root = np.sqrt(2)
        c, s = np.cosh(root*a), np.sinh(root*a)
        A, B, D, E = np.linalg.solve(
            [[1, c, -1, 0], [0, root*s, 1, -1],
             [0, 2*c, -1, 2], [0, 2*root*s, 1, -3]],
            [a*a/4, a/2, 0.5, 0])
        value = quad(lambda x: A-x*x/4+B*np.cosh(root*x), 0, a)[0]/a
        ref = 5*a/8-0.25+a*a/6+(2+a)**2/(16*a*(1.5+root/np.tanh(root*a)))
        errs.append(abs(value-ref))
    print("maximum error in the mean of the ODE solution", max(errs))
    assert max(errs) < 1e-11


def transverse(rows):
    # Direct section integration of the shifted profiles at sample heights.
    h = np.linspace(1e-5, 0.9, 20001)
    k = np.pi*np.arange(1, 6)
    phase = np.outer(h, k)
    margins = []
    for l, r, lam, *tt in rows:
        t = np.array(tt)/1e6
        z = np.dot(t, [-1, 1, -1, 1, -1])
        V = 1+np.cos(phase)@t-z*(3*h*h-1)/2
        integral = h+np.sin(phase)@(t/k)-z*(h**3-h)/2
        g = 6*(integral/h-V)**2/h+2*V*V/(1-h)+24*(integral+V*(1-h)/2)**2/(1-h)**3
        for L in np.linspace(l, r, 41)/1000:
            a = k*L/2
            b = np.sqrt(2)/np.tanh(np.sqrt(2)*a)
            d = (0.5+0.25*a)/(1.5+b)
            R = 0.75*a-d/2+a*a/6+d/(2*a)-d*b/2
            W = np.dot(k*k*t*t, 1+R)-6*z*z
            margins.append(L*(np.min(g-2*h*lam)-W)+lam/8-12.5)
    print("smallest sampled excess in the lower bound", min(margins))
    assert min(margins) > 0.03


def quadrature(x):
    knots = np.r_[[x[0]]*3, x, [x[-1]]*3]
    spline = BSpline(knots, np.eye(len(x)+2), 3)
    u, w = np.polynomial.legendre.leggauss(5)
    d = np.diff(x[:, None], axis=0)/2
    nodes = (x[:-1, None]+(u+1)*d).ravel()
    return [spline(nodes, i) for i in range(3)], (w*d).ravel()


def upper(u):
    X = np.array(u["X"])/1e8
    Y = np.array(u["Y"])/1e8
    C = np.array(u["C"])/3e14
    J, N = u["J"], u["N"]
    height = Y[J+np.arange(N-1, 0, -1)]-Y[J-np.arange(N-1, 0, -1)]
    X /= 16*np.dot(np.diff(X)[:N-1], height)
    x, wx = quadrature(X)
    y, wy = quadrature(Y)
    e = sum(m*wx@((x[i]@C@y[2-i].T)**2)@wy
            for i, m in enumerate([2, 4, 2]))
    d = wy@((y[2]@C[0])**2)/height[0]
    print("direct Gauss energy", e, "increment per area", d)
    assert abs(e-12.4362579720) < 1e-7 and abs(d-42.8712251112) < 1e-7


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("certificate.json").read_bytes())
    longitudinal()
    transverse(data["lower"])
    upper(data["upper"])
