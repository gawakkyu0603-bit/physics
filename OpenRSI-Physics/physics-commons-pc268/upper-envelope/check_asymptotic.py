"""Check the analytic small-negativity reduction without optimizing an REE.

Run with Python and NumPy. The Horodecki slope table uses 100 decimal digits.
"""
from decimal import Decimal, localcontext
import numpy as np


def pt(r):
    return r.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def density(rng, rows, rank):
    m = rng.normal(size=(rows, rank)) + 1j*rng.normal(size=(rows, rank))
    m /= np.linalg.norm(m)
    return m, m @ m.conj().T


def hermitian_basis(r):
    out = []
    for i in range(r):
        h = np.zeros((r, r), dtype=complex)
        h[i, i] = 1
        out.append(h)
        for j in range(i):
            for val in [1, 1j]:
                h = np.zeros((r, r), dtype=complex)
                h[i,j], h[j,i] = val, val.conjugate()
                out.append(h)
    return np.array(out)


def split(rho, v):
    w, u = np.linalg.eigh(rho)
    ok = w > 1e-9
    b = u[:, ok] * np.sqrt(w[ok])
    if len(w[ok]) <= 2:
        return [(1., rho)]
    ops = hermitian_basis(len(w[ok]))
    directions = [b @ h @ b.conj().T for h in ops]
    vectors = np.stack([pt(h) @ v for h in directions])
    system = np.column_stack(([h.trace().real for h in directions],
                              vectors.real, vectors.imag)).T
    _, _, vh = np.linalg.svd(system, full_matrices=True)
    z = np.einsum("i,ijk->jk", vh[-1], ops)
    h = b @ z @ b.conj().T
    low, high = np.linalg.eigvalsh(z)[[0,-1]]
    tmin, tmax = -1/high, -1/low
    seq = []
    for factor, pos in [(tmax/(tmax-tmin), tmin), (-tmin/(tmax-tmin),tmax)]:
        seq.extend((factor*p, state) for p,state in split(rho+pos*h,v))
    return seq


def main():
    rng = np.random.default_rng(268)
    flip = np.array([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])
    tested, chart, split_count = 0, 0, 0
    worst_gram = worst_eigen = 0.
    for rank in (1,2,3,4):
        for _ in range(180):
            _, rho = density(rng,4,rank)
            vals, vectors = np.linalg.eigh(pt(rho))
            t, v = -vals[0], vectors[:,0]
            if t < 1e-8:
                continue
            # V=U diag(s) Vh: columns of U and rows of Vh are Schmidt factors.
            ua, s, vh = np.linalg.svd(v.reshape(2,2))
            products = [np.kron(ua[:,i], vh[i].conj()) for i in range(2)]
            j = t*s.sum()*sum(si*np.outer(x,x.conj()) for si,x in zip(s,products))
            assert np.linalg.eigvalsh(pt(j)-t*np.outer(v,v.conj()))[0] >= -5e-13
            assert np.linalg.eigvalsh(pt(rho+j))[0] >= -5e-13
            assert abs(j.trace().real-t*(1+2*s.prod())) < 5e-13
            tested += 1
            if rank > 2:
                pieces = split(rho,v)
                assert len(pieces) <= 4 and all(p > 0 for p,_ in pieces)
                gram = sum(p*piece for p,piece in pieces)
                worst_gram = max(worst_gram,np.linalg.norm(gram-rho))
                for _,piece in pieces:
                    assert np.linalg.eigvalsh(piece)[0] >= -5e-13
                    assert sum(np.linalg.eigvalsh(piece) > 1e-8) <= 2
                    worst_eigen = max(worst_eigen,np.linalg.norm(pt(piece)@v+t*v))
                split_count += 1
    for rank in (1,2):
        for _ in range(600):
            z,_ = density(rng,3,rank)
            # Apply a near-product filter to explore small negativities.
            z[0] *= 10.**rng.uniform(-4,0)
            z /= np.linalg.norm(z)
            a = np.zeros((4,rank),complex); a[[0,2,3]] = z
            rho = a@a.conj().T
            vals, vec = np.linalg.eigh(pt(rho))
            t = -vals[0]
            y = abs(rho[0,3])
            sing = np.linalg.svd(a.T@flip@a,compute_uv=False)
            concurrence = 2*sing[0]-sum(sing)
            assert abs(concurrence-2*y)<5e-12
            k = abs(np.linalg.det(vec[:,0].reshape(2,2)))
            assert k <= t/y + t*t/y**3 + 3e-9
            chart += 1
    assert worst_gram < 2e-12 and worst_eigen < 5e-12
    print("PPT trial checks:",tested,"; chart checks:",chart,"; decompositions:",split_count)
    print("maximum reconstruction/eigenvector residuals:",worst_gram,worst_eigen)
    with localcontext() as ctx:
        ctx.prec = 100
        one=Decimal(1)
        print("t, Horodecki E_R(nats)/t, [1-E_R(nats)/t]/sqrt(t)")
        for n in (2,4,8,12,20,32):
            t=one/(Decimal(10)**n)
            p=2*((t+2*t*t).sqrt()-t)
            val=(one-p)*(one-p).ln()-(2-p)*(one-p/2).ln()
            print(f"1e-{n}, {val/t:.18f}, {(1-val/t)/t.sqrt():.18f}")


if __name__=="__main__":
    main()
