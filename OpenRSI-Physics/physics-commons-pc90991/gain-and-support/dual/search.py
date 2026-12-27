"""Floating point search and convergence diagnostics for the dual in upper.md.

Uses NumPy and SciPy. Optional --emit candidate.txt writes a new file.
The rigorously verified integer witness is coeffs.txt.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def whiten(t, power):
    gram = (2*np.sqrt(t[:, None]*t)/(t[:, None]+t))**power
    d, E = np.linalg.eigh(gram)
    keep = d > max(d)*1e-12
    return E[:, keep]/np.sqrt(d[keep])


class Model:
    def __init__(self, s, step=.2, tail=70):
        # Infinite trapezoid in r=log x, truncated symmetrically.
        n = round(tail/step)
        x = np.exp(np.arange(-n, n+1)*step)
        T = 1j*x
        self.w = (2/pi)*step*x/(1+x**2)
        self.W = np.exp(-.25j*pi)/np.sqrt(x)
        self.Q = (1-T[:, None])*np.sqrt(s)/(s+T[:, None])
        self.C = whiten(s, 1.)
        self.Z = self.Q  @  self.C
        self.B = (2*s[:, None])**.25*whiten(s, .5)
        self.A = 1/np.sqrt(T[:, None]+s)
        self.H = T[:, None, None]+(s[:, None]+s)
        np.sqrt(self.H, out=self.H)
        np.reciprocal(self.H, out=self.H)
        self.shape = self.C.shape[1], self.B.shape[1]

    def fun(self, z):
        b = self.Z  @  z.reshape(self.shape)  @  self.B.T
        hb = (self.H  @  b[..., None])[..., 0]
        D = self.W + np.sum(b*(hb-2*self.A), axis=1)
        f = z @ z + self.w @ np.abs(D)
        r = self.w*D.conj()/np.abs(D)
        g = z + ((self.Z.T  @  (r[:, None]*(hb-self.A))).real  @  self.B).ravel()
        return f, 2*g

    def solve(self):
        v = minimize(self.fun, np.zeros(np.prod(self.shape)), jac=True,
                     method="L-BFGS-B", options={
                         "gtol": 1e-11, "ftol": 1e-15, "maxiter": 100})
        return v, self.C  @  v.x.reshape(self.shape)  @  self.B.T


def run(k, spacing=None, certificate=False):
    j = np.arange(-k, k+1)
    s = 2.**(j+j**3/3200 if spacing is None else j*spacing)
    model = Model(s, tail=85)
    v, coeff = model.solve()
    del model
    fine = Model(s, step=.125, tail=88)
    amp, grad = fine.fun(v.x)
    label = "cubic" if spacing is None else f"{spacing:5.2f}"
    print(f"{label} {len(s):3d} {v.nit:2d} {3/pi*v.fun**2:.13f} "
          f"{3/pi*amp**2:.13f} {np.linalg.norm(grad):.3e}", flush=True)
    if certificate:
        rounded = np.loadtxt(Path(__file__).with_name("coeffs.txt"))/2.**68
        b = fine.Q  @  rounded
        hb = (fine.H  @  b[..., None])[..., 0]
        D = fine.W + np.sum(b*(hb-2*fine.A), axis=1)
        gram = 2*np.sqrt(s[:, None]*s)/(s[:, None]+s)
        cost = np.sum((rounded.T  @  gram  @  rounded) / np.sqrt(s[:, None]+s))
        print("Fixed witness", cost, 3/pi*(cost+fine.w @ np.abs(D))**2)
    return coeff


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--emit", type=Path)
    args = parser.parse_args()
    print("step dim it   log mesh .2      log mesh .125    gradient norm")
    for k in (4, 8, 12, 16, 20, 24, 28):
        run(k, 1.5)
    for k in (28, 32, 36, 40):
        C = run(k, certificate=(k == 40))
    if args.emit:
        with args.emit.open("x", encoding="ascii", newline="\n") as stream:
            for row in C:
                print(*(round(c*2.**68) for c in row), file=stream)
