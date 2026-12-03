"""Direct O(3) quadrature for a cyclic block and four triangles with crossing observations."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from verify_harmonics import sphere_rule


def sinhc(x):
    return np.divide(np.sinh(x), x, out=np.ones_like(x), where=x != 0)


def bridge_density(t, points, weights, strengths):
    # Integrate one private spin by the O(3) one-spin formula and the other
    # directly. The edges are xu, yu, xv, yv and uv.
    a, b, c, d, h = strengths
    x = np.array([0., 0., 1.])
    y = np.array([np.sqrt(max(0., 1-t*t)), 0., t])
    norms = np.linalg.norm(c*x + d*y + h*points, axis=1)
    return weights @ (np.exp(points @ (a*x+b*y)) * sinhc(norms))


def crossed_triangles():
    # Spoke i: center--leaf (c), center--private (a), private--leaf (b).
    # Direct 3D integration uses the angular private-spin quadrature and the
    # leaf quadrature. The comparison uses independently integrated k(t).
    points, weights = sphere_rule(12)
    z = points[:, 2]
    dots = points @ points.T
    t, wt = leggauss(80)
    moments = []
    mixed_matrices = []
    means = []
    for a, b, c in [(0.4,1.2,0.3),(0.85,0.5,0.2),(0.7,0.8,0.4),(1.4,0.6,0.0)]:
        density = np.exp(c*z) * (np.exp(b*dots) @ (weights*np.exp(a*z)))
        mass = weights*density
        mass /= mass.sum()
        means.append(mass @ points)
        mixed_matrices.append((points.T*mass) @ points)
        k = np.exp(c*t)*sinhc(np.sqrt(a*a+b*b+2*a*b*t))
        moments.append([(wt @ (k*t**degree))/(wt @ k) for degree in (1,2)])
    # F=(1 dot 2)(3 dot 4); G=(2 dot 3)(4 dot 1).
    m = mixed_matrices
    direct_joint = np.trace(m[0] @ m[1] @ m[2] @ m[3])
    r = means
    direct_product = (r[0]@r[1])*(r[2]@r[3])*(r[1]@r[2])*(r[3]@r[0])
    first, second = np.array(moments).T
    lower = np.prod(second) - np.prod(first**2)
    predicted = lower + 2*np.prod((1-second)/2)
    actual = direct_joint-direct_product
    assert abs(actual-predicted) < 2e-13 and actual > lower > 0
    print(f"Four triangles: covariance={actual:.12g}, lower={lower:.12g}, "
          f"error={abs(actual-predicted):.2e}")


def run():
    p, w = sphere_rule(14)
    grid = np.linspace(-1, 1, 41)
    for strengths, active in [
        ((.3,.7,.9,.2,.6), True),
        ((.3,0,0,.2,.6), True),
        ((.3,0,0,.2,0), False),
    ]:
        values = np.array([bridge_density(t, p, w, strengths) for t in grid])
        if active:
            assert np.min(np.diff(values)) > 1e-6
        else:
            assert np.ptp(values) < 2e-14
        print(f"Bridge {strengths}: active={active}, "
              f"k(-1)={values[0]:.10g}, k(1)={values[-1]:.10g}")
    crossed_triangles()


if __name__ == "__main__":
    run()
