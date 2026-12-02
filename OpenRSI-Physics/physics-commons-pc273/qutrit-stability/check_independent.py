"""Read only the physical input from ball.md, then test the critical code independently."""

import itertools
import math
import re
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.linalg import null_space


def determinant(rows):
    """Bareiss on integer rows. Includes independent row swaps."""
    matrix = [list(row) for row in rows]
    order = len(matrix)
    sign = previous = 1
    for k in range(order - 1):
        row = next((j for j in range(k, order) if matrix[j][k]), None)
        if row is None:
            return 0
        if row != k:
            matrix[k], matrix[row] = matrix[row], matrix[k]
            sign = -sign
        pivot = matrix[k][k]
        for j in range(k + 1, order):
            for h in range(k + 1, order):
                v = pivot * matrix[j][h] - matrix[j][k] * matrix[k][h]
                matrix[j][h], rem = divmod(v, previous)
                assert rem == 0
        previous = pivot
    return sign * matrix[-1][-1]


def exact_solution(labels, groups):
    n, k, m = 11, 3, 4
    coordinates = [(x*x+y*y, z*z+t*t, x*z+y*t, x*t-y*z) for x,y,z,t in labels]
    # One normalization and four moment equations for every group,
    # simultaneously solving for all weights and the four shared means.
    matrix, right = [], []
    for group in range(k):
        for a in range(m + 1):
            matrix.append([int(g == group) * (1, *pt)[a] for pt,g in zip(coordinates,groups)]
                          + [-int(a == j+1) for j in range(m)])
            right.append(int(a == 0))
    den = determinant(matrix)
    answer = [Q(determinant([row[:j]+[v]+row[j+1:] for row,v in zip(matrix,right)]),den)
              for j in range(n+m)]
    weights, means = answer[:n], answer[n:]
    assert min(weights) > 0
    centered = [[z-mu for z,mu in zip(pt,means)] for pt in coordinates]
    assert max(abs(z) for pt in centered for z in pt) < 14
    assert max(max(pt[:2]) for pt in coordinates) <= 18
    print("Cramer absolute determinant", abs(den), "moments", ", ".join(map(str, means)))
    minor = [[1,*pt] for pt in coordinates[:5]]
    aug_minor = determinant(minor)
    assert aug_minor != 0
    print("D=5 verified by first five physical rows; affine determinant", aug_minor)
    inverse_inf = max(sum(Q(abs(determinant([row[:i]+row[i+1:] for t,row in enumerate(minor)
                                           if t!=j])), abs(aug_minor)) for j in range(5))
                      for i in range(5))
    assert inverse_inf * 4 / 8192 < 1
    print("D=5 persists throughout ball; first minor inverse infinity norm",inverse_inf)
    return weights, centered, means


def certify_blocks(weights, centered, groups):
    covs = []
    for group in range(3):
        covs.append([[sum(w*p[j]*p[l] for w,p,g in zip(weights,centered,groups) if g == group)
                     for l in range(4)] for j in range(4)])
    grams = [[[2*(a+b) for a,b in zip(row_i,row_j)] for row_i,row_j in zip(covs[i],covs[j])]
             for i,j in itertools.combinations(range(3),2)]
    grams.append([[4*covs[i//4][i%4][j%4]*int(i//4==j//4)+int(i%4==j%4)
                   for j in range(12)] for i in range(12)])
    signs = []
    for gram in grams:
        shifted = [[z - Q(int(i == j),16) for j,z in enumerate(row)] for i,row in enumerate(gram)]
        multiples = [math.lcm(*(z.denominator for z in row)) for row in shifted]
        integer = [[int(z*d) for z in row] for d,row in zip(multiples,shifted)]
        leading = [determinant([row[:j] for row in integer[:j]]) for j in range(1,len(gram)+1)]
        assert min(leading) > 0
        signs.append(len(leading))
    print("Independent integer Sylvester leading minors positive", signs)
    return np.concatenate([np.linalg.eigvalsh(np.array(g,dtype=float)).repeat(2 if i < 3 else 1)
                           for i,g in enumerate(grams)])


def physical_hermitians(a,b):
    cross = a.conj().T @ b
    return np.array([a.conj().T@a,b.conj().T@b, (cross+cross.conj().T)/2,
                     (cross-cross.conj().T)/(2j)])


def pack(hermitians):
    all_coords = []
    for h in hermitians:
        all_coords.extend(h.diagonal().real)
        for i,j in itertools.combinations(range(3),2):
            all_coords.extend([math.sqrt(2)*h[i,j].real, math.sqrt(2)*h[i,j].imag])
    return np.array(all_coords)


def test_horizontal_map(labels, groups, weights, means, expected_spectrum):
    codes = np.zeros((11,3), dtype=complex)
    codes[np.arange(11), groups] = np.sqrt(np.array(weights,dtype=float))
    complement = null_space(codes.conj().T)
    a = np.diag([complex(x,y) for x,y,_,_ in labels])
    b = np.diag([complex(z,t) for _,_,z,t in labels])
    identity = np.eye(11)
    base = physical_hermitians(a,b) - np.array(means,dtype=float)[:,None,None]*identity
    def unpack(v):
        return complement @ (v[:24]+1j*v[24:48]).reshape(8,3), v[48:]
    def differential(v):
        z, sigma = unpack(v)
        term = codes.conj().T @ base @ z
        return pack(term + term.conj().transpose(0,2,1) - sigma[:,None,None]*np.eye(3))
    jac = np.array([differential(v) for v in np.eye(52)]).T
    eigs = np.linalg.eigvalsh(jac @ jac.T)
    assert np.max(np.abs(eigs-np.sort(expected_spectrum))) < 1e-10
    assert eigs[0] > 1/16
    print(f"Direct 36x52 Jacobian and 36 block eigenvalues agree; min {eigs[0]:.10f}")
    rng = np.random.default_rng(7501)
    for case in range(3):
        errors = []
        for h in (a,b):
            if case == 0:
                noise = rng.normal(size=h.shape) + 1j*rng.normal(size=h.shape)
            elif case == 1:
                noise = np.roll(np.eye(11),int(rng.integers(1,11)),axis=1)
            else:
                noise = np.outer(rng.normal(size=11)+1j*rng.normal(size=11),
                                 rng.normal(size=11)+1j*rng.normal(size=11))
            errors.append(h + noise / (80000*np.linalg.norm(noise,ord=2)))
        permuted = physical_hermitians(*errors) - np.array(means,dtype=float)[:,None,None]*identity
        deltas = permuted-base
        assert max(np.linalg.norm(h,2) for h in deltas) < 1/8192
        def residual(p):
            z, sigma = unpack(p)
            frame = codes + z
            return pack(frame.conj().T @ (permuted - sigma[:,None,None]*identity) @ frame)
        initial = np.zeros(52)
        v = initial.copy()
        start = np.linalg.norm(residual(v))
        for step in range(1,12):
            v = -jac.T @ np.linalg.solve(jac @ jac.T, residual(v)-jac@v)
            assert np.linalg.norm(v) < 1/256
            if np.linalg.norm(residual(v)) < 1e-12:
                break
        assert start > 1e-8 and np.linalg.norm(residual(v)) < 1e-12
        frame = codes + unpack(v)[0]
        iso,_ = np.linalg.qr(frame)
        physical = physical_hermitians(*errors)
        comp = iso.conj().T @ physical @ iso
        tf = comp - comp.trace(axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
        assert np.linalg.norm(tf)<1e-12
        assert np.linalg.norm(physical[0]@physical[1]-physical[1]@physical[0]) > 1e-9
        s = identity - (physical[0]+physical[1])/49
        evals, evecs = np.linalg.eigh(s)
        assert evals[0] > 0
        root = (evecs*np.sqrt(evals)) @ evecs.conj().T
        zero = np.zeros_like(root)
        ks = [np.vstack((h/7,zero)) for h in errors] + [np.vstack((zero,root))]
        assert np.linalg.norm(sum(h.conj().T@h for h in ks)-identity) < 1e-12
        for s1,s2 in itertools.product(ks,repeat=2):
            compressed = iso.conj().T @ s1.conj().T @ s2 @ iso
            assert np.linalg.norm(compressed-compressed.trace()*np.eye(3)/3) < 1e-12
        print(f"Physical boundary sample {case+1}; initial {start:.3e}, "
              f"iteration {step}, final {np.linalg.norm(residual(v)):.3e}")
    r,eps = Q(1,256),Q(1,8192)
    lip = 4*(56*r+4*eps*(1+r)+3*r*r)
    assert lip < Q(878,1000)
    assert 4*(Q(7,2)*eps+28*r*r+2*eps*(2*r+r*r)+r**3) < r
    print(f"Contraction bound {lip} = {float(lip):.10f}")


def main():
    here = Path(__file__).resolve().parent
    paper = here / "ball.md"
    if not paper.is_file():
        paper = here.parent / "pc273-higher-rank" / "ball.md"
    rows = [ln for ln in paper.read_text(encoding="utf-8").splitlines() if re.match(r"^\| [123] \|",ln)]
    labels, groups = [], []
    for g,line in enumerate(rows):
        block = [tuple(map(int,x)) for x in re.findall(r"\((-?\d+),(-?\d+),(-?\d+),(-?\d+)\)",line)]
        groups.extend([g]*len(block))
        labels.extend(block)
    assert len(labels)==11 and len(rows)==3
    weights,centered,means = exact_solution(labels,groups)
    expected = certify_blocks(weights,centered,groups)
    test_horizontal_map(labels,groups,weights,means,expected)


if __name__ == "__main__":
    main()
