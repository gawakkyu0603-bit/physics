"""Independent adversarial checks of the negativity face and small-negativity proof."""
from decimal import Decimal, localcontext

import numpy as np


rng = np.random.default_rng(26820261202)
spin = np.kron([[0, -1j], [1j, 0]], [[0, -1j], [1j, 0]])


def pt(m):
    return m.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def outer(v):
    return np.outer(v, v.conj())


def gaussian(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def local_rotation():
    return np.kron(np.linalg.qr(gaussian((2, 2)))[0],
                   np.linalg.qr(gaussian((2, 2)))[0])


def perturbation_basis(frame):
    for i, vi in enumerate(frame.T):
        yield outer(vi)
        for vj in frame.T[:i]:
            op = np.outer(vi, vj.conj())
            yield op + op.conj().T
            yield 1j * (op - op.conj().T)


def split(m, v):
    eig, frame = np.linalg.eigh(m)
    eig, frame = eig[eig > 1e-10], frame[:, eig > 1e-10]
    if len(eig) <= 2:
        return [(1., m)]
    basis = list(perturbation_basis(frame))
    cols = []
    for h in basis:
        hv = pt(h) @ v
        cols.append(np.r_[np.trace(h).real, hv.real, hv.imag])
    _, _, vt = np.linalg.svd(np.array(cols).T, full_matrices=True)
    h = sum(c * b for c, b in zip(vt[-1], basis))
    inverse = frame / np.sqrt(eig)
    radii = np.linalg.eigvalsh(inverse.conj().T @ h @ inverse)
    left, right = -1 / radii[-1], -1 / radii[0]
    w = right / (right - left)
    return [(w * p, k) for p, k in split(m + left * h, v)] + [
        ((1 - w) * p, k) for p, k in split(m + right * h, v)]


face_err = barycentric_err = 0.
for _ in range(100):
    psi = gaussian(4)
    psi /= np.linalg.norm(psi)
    t0 = -np.linalg.eigvalsh(pt(outer(psi)))[0]
    white_weight = rng.uniform(.15, .88) * t0 / (t0 + .25)
    full = (1 - white_weight) * outer(psi) + white_weight * np.eye(4) / 4
    # Complex, generically nonmaximally entangled negative vectors.
    noise = gaussian((4, 4))
    full += 0.02 * noise @ noise.conj().T / np.linalg.norm(noise) ** 2
    full /= np.trace(full)
    values, vecs = np.linalg.eigh(pt(full))
    if values[0] >= 0:
        continue
    v = vecs[:, 0]
    leaves = split(full, v)
    assert len(leaves) <= 4
    barycentric_err = max(barycentric_err, np.linalg.norm(sum(p*z for p,z in leaves) - full))
    for prob, leaf in leaves:
        assert prob > 0 and np.linalg.eigvalsh(leaf)[0] >= -1e-10
        face_err = max(face_err, np.linalg.norm(pt(leaf) @ v - values[0] * v))
print("fixed-vector splitting worst barycenter and eigenvector residual", barycentric_err, face_err)


min_ppt = min_majorization = 0.
concurrence_err = max_k_ratio = 0.
branch_counts = [0, 0]
tested = 0
for _ in range(3500):
    g = gaussian((3, 2)) * 10 ** rng.uniform(-3, 0, (3, 1))
    g /= np.linalg.norm(g)
    factor = np.zeros((4, 2), dtype=complex)
    factor[[0, 2, 3]] = g
    m = factor @ factor.conj().T
    s = abs(m[0, 3])
    ev, vec = np.linalg.eigh(pt(m))
    t = -ev[0]
    if t < 1e-11:
        continue
    k = abs(np.linalg.det(vec[:, 0].reshape(2, 2)))
    takagi = np.linalg.svd(factor.T @ spin @ factor, compute_uv=False)
    concurrence_err = max(concurrence_err, abs(takagi[0]-takagi[1]-2*s))
    max_k_ratio = max(max_k_ratio, k / (t/s+t*t/s**3))
    if t <= np.exp(-4):
        branch_counts[int(s >= .5*np.sqrt(t/-np.log(t)))] += 1
    rot = local_rotation()
    rp = rot @ m @ rot.conj().T
    vals, vecs = np.linalg.eigh(pt(rp))
    v = vecs[:, 0]
    ul, sv, vr = np.linalg.svd(v.reshape(2, 2))
    sep = sum(t*sum(sv)*w*outer(np.kron(ul[:, j], vr[j].conj()))
              for j,w in enumerate(sv))
    min_majorization = min(min_majorization, np.linalg.eigvalsh(pt(sep)-t*outer(v))[0])
    min_ppt = min(min_ppt, np.linalg.eigvalsh(pt(rp+sep))[0])
    tested += 1
assert max_k_ratio <= 1+1e-7 and concurrence_err <= 1e-13
assert min_ppt >= -1e-12 and min_majorization >= -1e-12
print("random rank-two states", tested, "small-t branch counts", branch_counts)
print("C error, max k/bound, most negative majorization and PPT eigenvalues",
      concurrence_err, max_k_ratio, min_majorization, min_ppt)


with localcontext() as ctx:
    ctx.prec = 180
    for exponent in [8, 16, 32, 48]:
        t = Decimal(10)**-exponent
        p = 2*((t+2*t*t).sqrt()-t)
        entropy = (1-p)*(1-p).ln()-(2-p)*(1-p/2).ln()
        print(f"Horodecki t=1e-{exponent}: E_nats/t={float(entropy/t):.15g}, "
              f"(E_nats-t)/t^(3/2)={float((entropy-t)/(t*t.sqrt())):.15g}")
