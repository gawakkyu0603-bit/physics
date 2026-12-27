"""Diagnostics for PC-91118. Run python -B check.py with NumPy and SciPy.

Checks the Fourier identity (8) exactly on integer data, then (5), (6) and (12)
by quadrature on a stationary interior patch in Landau gauge. No square
minimizer is computed. None of these diagnostics is used in the proof.
"""
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre


def projection():
    # Multiply (8) for a single real Fourier vector by |xi|^2 * den^2.
    # Real and imaginary parts of a complex vector separate. Each t is
    # a test Fourier multiplier num / den.
    count = 0
    for x, y, a, b in product(range(-3, 4), repeat=4):
        if (x, y) == (0, 0):
            continue
        for num, den in [(-2, 5), (0, 1), (1, 3), (1, 1)]:
            m = den - num
            projections = (x*a-y*b)**2 + (x*b+y*a)**2
            lhs = (2*den*m - m*m) * projections
            rhs = (den*den - num*num) * (x*x+y*y) * (a*a+b*b)
            if lhs != rhs:
                raise ArithmeticError("projection identity")
            count += 1
    print("integer Fourier tests", count)


EPS = 0.5
CX, CY, R = 0.33, 0.47, 0.30


def state():
    # A=(0,x), u=a(x) real. The ODE gives a critical field for compact
    # interior variations, which is all the two differential identities use.
    def rhs(x, y):
        a, p = y
        return [p, (x*x-1+a*a)*a/EPS**2]
    sol = solve_ivp(rhs, (0, 1), [0.68, 0.05], rtol=5e-14, atol=1e-15,
                    method="DOP853", dense_output=True, max_step=1/64)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.sol


def integrals(sol, n):
    t, wt = roots_legendre(n)
    radius = R * (1+t[:, None])/2
    theta = np.pi*np.arange(2*n)/n
    co, si = np.cos(theta), np.sin(theta)
    dx, dy = radius*co, radius*si
    x, y = CX+dx, CY+dy
    measure = radius * (R/2) * wt[:, None] * (np.pi/n)

    def integrate(val):
        return float(np.sum(measure * val))

    a, p = sol(x.ravel()).reshape(2, *x.shape)
    pp = (x*x-1+a*a)*a/EPS**2
    e = 0.5*((EPS*p)**2 + (x*a)**2) + 0.25*(1-a*a)**2
    jy = -x*a*a
    q = 1-(radius/R)**2
    f = q**6
    f1 = -12*q**5/R**2
    f2 = 120*q**4/R**4
    fx, fy = f1*dx, f1*dy
    fxx, fxy, fyy = f1+f2*dx**2, f2*dx*dy, f1+f2*dy**2

    # Stress identity (5) with Y=(f,0).
    stress_error = abs(integrate(jy*f)-integrate((e-(EPS*p)**2)*fx))

    # Extra transported phase h, deliberately not radial.
    polynomial = 0.23 + 0.5*x + x*y - 0.3*y*y
    h = f*polynomial
    hx = fx*polynomial + f*(0.5+y)
    hy = fy*polynomial + f*(x-0.6*y)

    # Direct Hessian from v = X.Du + i(f-h)u.
    phase = f-h-x*fx
    v = -EPS*fy*p + 1j*phase*a
    vx = -EPS*(fxy*p+fy*pp) + 1j*((-hx-x*fxx)*a+phase*p)
    vy = -EPS*fyy*p + 1j*(fy-hy-x*fxy)*a
    direct = integrate(abs(EPS*vx)**2 + abs(EPS*vy-1j*x*v)**2
                       - (1-a*a)*abs(v)**2 + 2*(a*v.real)**2)

    # Independent angular formula in (6).
    shear = (radius**2*f2)**2 * ((si*EPS*p)**2 + (co*x*a)**2)
    cost = a*a*(hx**2+hy**2)
    coupling = -2*jy*((fxx-fyy)*hx+2*fxy*hy)
    exact = EPS**2 * integrate(shear + cost + coupling)
    wrong = EPS**2 * integrate(shear + cost - coupling)

    # Oscillatory pair in (12) with a nonradial model phase. Keep f as the
    # radial envelope eta and use F, H here for the individual generators.
    nx, ny, T = 3/5, 4/5, 13.5
    tx, ty = -ny, nx
    angle = T*(nx*x + ny*y)
    grad = tx*fx + ty*fy
    # Diagonal entries of grad div sum X_rho tensor X_rho.
    c11 = (2*tx*(grad*fx + f*(tx*fxx+ty*fxy))/T**2
           - (f1*f1 + 2*f1*f2*dx**2)/T**4)
    c22 = (2*ty*(grad*fy + f*(tx*fxy+ty*fyy))/T**2
           - (f1*f1 + 2*f1*f2*dy**2)/T**4)
    g1, g2 = (EPS*p)**2, (x*a)**2
    flow = -integrate(c11*g1 + c22*g2)
    osc = 0.
    for b, db in [(np.cos(angle), -np.sin(angle)),
                  (np.sin(angle), np.cos(angle))]:
        F = f*b/T**2
        Fx = (fx*b+T*nx*f*db)/T**2
        Fy = (fy*b+T*ny*f*db)/T**2
        Fxx = fxx*b/T**2+2*nx*fx*db/T-nx*nx*f*b
        Fxy = fxy*b/T**2+(ny*fx+nx*fy)*db/T-nx*ny*f*b
        Fyy = fyy*b/T**2+2*ny*fy*db/T-ny*ny*f*b
        H, Hx, Hy = -h*b, -hx*b-h*T*nx*db, -hy*b-h*T*ny*db
        phase = F-H-x*Fx
        v = -EPS*Fy*p + 1j*phase*a
        vx = -EPS*(Fxy*p+Fy*pp) + 1j*((-Hx-x*Fxx)*a+phase*p)
        vy = -EPS*Fyy*p + 1j*(Fy-Hy-x*Fxy)*a
        osc += integrate(abs(EPS*vx)**2 + abs(EPS*vy-1j*x*v)**2
                         - (1-a*a)*abs(v)**2 + 2*(a*v.real)**2)
        flow += integrate(g1*(Fxy**2+Fyy**2) + g2*(Fxx**2+Fxy**2)
                          + 2*(g1+g2)*(Fxy**2-Fxx*Fyy)
                          - 2*jy*((Fxx-Fyy)*Hx+2*Fxy*Hy)
                          + a*a*(Hx**2+Hy**2))
    return stress_error, direct, exact, wrong, osc, EPS**2*flow


if __name__ == "__main__":
    projection()
    sol = state()
    for n in (24, 48, 96):
        err, lhs, rhs, wrong, osc, flow = integrals(sol, n)
        print(f"n={n:2d} stress error {err:.3g}  direct {lhs:.13g}  "
              f"corrected shear {rhs:.13g}  reversed cross term {wrong:.13g}")
        if err > 1e-10 or abs(lhs-rhs) > 1e-9 or abs(lhs-wrong) < 1e-5:
            raise ArithmeticError("quadrature check")
        print(f"oscillatory pair direct {osc:.13g}  flow {flow:.13g}")
        if abs(osc-flow) > 1e-10:
            raise ArithmeticError("oscillatory identity")
