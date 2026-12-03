# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Yohtaro Soga
"""Direct physical spin checks, finite-size scaling, and a symmetry-resolved positional spectrum."""

from itertools import combinations
from math import lgamma, sqrt

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq
from scipy.sparse import coo_matrix


def operators():
    # Local basis t+, t0, t-, singlet.
    z = np.diag([1., 0., -1., 0.])
    raising = np.sqrt(2) * (np.eye(4)[:, [0]] @ np.eye(4)[[1]] + np.eye(4)[:, [1]] @ np.eye(4)[[2]])
    spins = [(raising + raising.T) / 2, (raising - raising.T) / (2j), z]
    dot = sum(np.kron(t, t) for t in spins)
    hopping = np.zeros((16, 16))
    for m in range(3):
        hopping[4*m+3, 12+m] = hopping[12+m, 4*m+3] = 1
    def pair(a, b):
        return np.kron(np.eye(4)[a], np.eye(4)[b])
    triplets = [(pair(0, 1)-pair(1, 0))/sqrt(2), (pair(0, 2)-pair(2, 0))/sqrt(2),
                (pair(1, 2)-pair(2, 1))/sqrt(2)]
    singlet = (pair(0, 2)-pair(1, 1)+pair(2, 0))/sqrt(3)
    mixing = np.zeros((64, 64))
    for m, t in enumerate(triplets):
        u = np.kron(t, np.eye(4)[3])
        v = np.kron(singlet, np.eye(4)[m])
        mixing += np.outer(u, v) + np.outer(v, u)
    return spins, raising.T, dot, hopping, mixing


def apply(operator, sites, vectors, length):
    remaining = [s for s in range(length) if s not in sites]
    axes = [*sites, *remaining, length]
    tensor = vectors.reshape((4,)*length + (-1,)).transpose(axes)
    updated = (operator @ tensor.reshape(4**len(sites), -1)).reshape(tensor.shape)
    return updated.transpose(np.argsort(axes)).reshape(vectors.shape)


def positions(length, particles):
    return [sum(1 << j for j in occupied) for occupied in combinations(range(length), particles)]


def trace_check(n=8, s=2):
    for m in (0,s):
        basis = positions(n, n//2+m)
        labels = {mask:i for i,mask in enumerate(basis)}
        casimir = np.eye(len(basis))*(m*m+n/2)
        obs = np.zeros_like(casimir)
        for col, mask in enumerate(basis):
            differ = bool(mask & 1) != bool(mask & 2)
            obs[col,col] = -0.5 if differ else 0.5
            if differ:
                obs[labels[mask ^ 3],col] = -0.5
            for i,j in combinations(range(n),2):
                if bool(mask & (1 << i)) != bool(mask & (1 << j)):
                    casimir[labels[mask ^ (1<<i) ^ (1<<j)],col] += 1
        values, vectors = np.linalg.eigh(casimir)
        block = vectors[:,abs(values-s*(s+1)) < 1e-9]
        actual = np.trace(block.T @ obs @ block)/block.shape[1]
        exact = (3*m*m-s*(s+1))/(n*(n-1))
        np.testing.assert_allclose(actual,exact,atol=1e-14)
        print(f"sector N={n}, s={s}, m={m}, rank {block.shape[1]}, direct quadrupole {actual:.10f}")


def entries(mask, length, t, interaction):
    potential = 0
    for j in range(length):
        if not mask & (1 << j):
            continue
        for r in (1, 2):
            nxt = (j+r) % length
            if mask & (1 << nxt):
                potential += interaction[r-1]
            for dest in (nxt, (j-r) % length):
                if not mask & (1 << dest):
                    yield mask ^ (1 << dest) ^ (1 << j), -t[r-1]
    yield mask, potential


def full_check(length=5, particles=2):
    spins, lower, dot, hopping, mixing = operators()
    unit, n = np.eye(4), np.diag([1., 1., 1., 0.])
    def three_site_sum(a):
        return np.kron(np.kron(a, unit), unit) + np.kron(np.kron(unit, a), unit) + np.kron(np.kron(unit, unit), a)
    def comm_norm(a, b):
        return np.linalg.norm(a@b - b@a)
    max_comm = max(comm_norm(mixing, three_site_sum(axis)) for axis in spins)
    broken = comm_norm(mixing, three_site_sum(n))
    assert max_comm < 1e-12 and broken > 1
    occ = positions(length, particles)
    lookup = {mask: i for i, mask in enumerate(occ)}
    embed = np.zeros((4**length, len(occ)), complex)
    for col, mask in enumerate(occ):
        index = tuple(0 if mask & (1 << j) else 3 for j in range(length))
        embed[np.ravel_multi_index(index, (4,)*length), col] = 1
    for m in range(particles, 0, -1):
        embed = sum(apply(lower, [j], embed, length) for j in range(length)) / sqrt((particles+m)*(particles-m+1))
    np.testing.assert_allclose(embed.conj().T @ embed, np.eye(len(occ)), atol=2e-14)
    t, inter = (1., 0.47), (1.137, 0.67)
    acting = np.zeros_like(embed)
    for j in range(length):
        for r in (1, 2):
            acting += apply(-t[r-1]*hopping + inter[r-1]*dot, [j, (j+r)%length], embed, length)
        acting += 0.39 * apply(mixing, [j, (j+1)%length, (j+2)%length], embed, length)
    compact = np.zeros((len(occ),len(occ)))
    for col, mask in enumerate(occ):
        for other, val in entries(mask, length, t, inter):
            compact[lookup[other],col] += val
    residual = np.linalg.norm(acting - embed@compact)
    uniform = np.ones(len(occ))/sqrt(len(occ))
    energy = uniform @ compact @ uniform
    predicted = (-2*sum(t)*particles*(length-particles)+sum(inter)*particles*(particles-1))/(length-1)
    np.testing.assert_allclose(energy,predicted,atol=1e-13)
    q = (3*spins[2]@spins[2] - sum(axis@axis for axis in spins))/2
    b = (3*np.kron(spins[2], spins[2])-dot)/4
    factor = -(particles+1)/(2*(2*particles-1))
    err_rung = np.linalg.norm(embed.conj().T @ apply(q, [0], embed, length)
                              - factor*np.diag([int(bool(mask & 1)) for mask in occ]))
    err_pair = np.linalg.norm(embed.conj().T @ apply(b, [0, 1], embed, length)
                              - factor*np.diag([int((mask & 3)==3) for mask in occ]))
    assert max(residual,err_rung,err_pair) < 2e-12
    print(f"physical L={length}, k={particles}, maximal SU(2) commutator {max_comm:.2e},"
          f" number commutator {broken:.8f}, band residual {residual:.2e},"
          f" rung/pair residuals {err_rung:.2e}/{err_pair:.2e}")


def symmetry_orbits(length, basis):
    """Orthonormal equal-weight orbit vectors span momentum zero, reflection even."""
    group_of, sizes = {}, []
    for mask in basis:
        if mask in group_of:
            continue
        reflected = sum(1 << ((-j) % length) for j in range(length) if mask & (1 << j))
        orbit = set()
        for seed in (mask, reflected):
            x = seed
            for _ in range(length):
                orbit.add(x)
                x = ((x << 1) & ((1<<length)-1)) | (x >> (length-1))
        group_of.update({x: len(sizes) for x in orbit})
        sizes.append(len(orbit))
    return group_of, np.array(sizes)


def spectral_check(length, particles):
    basis = positions(length, particles)
    groups, sizes = symmetry_orbits(length, basis)
    for name, t, inter in [('nearest', (1.,0.), (1.137,0.)), ('extended', (1.,0.47), (1.137,0.67))]:
        matrix = np.zeros((len(sizes),len(sizes)))
        for mask in basis:
            col = groups[mask]
            for other, val in entries(mask, length, t, inter):
                matrix[groups[other], col] += val
        matrix /= np.sqrt(np.outer(sizes,sizes))
        np.testing.assert_allclose(matrix,matrix.T,atol=2e-13)
        energies = eigvalsh(matrix)
        quarter = len(energies)//4
        gaps = np.diff(energies[quarter:-quarter])
        assert min(gaps)>1e-10
        ratios = np.minimum(gaps[:-1],gaps[1:])/np.maximum(gaps[:-1],gaps[1:])
        print(f"position L={length}, k={particles}, q=0 parity=+, dim={len(sizes)},"
              f" {name}, central-half gap ratio {ratios.mean():.7f} ({len(ratios)} ratios)")


def thermal_check(length=6, particles=2, detuning=0.0):
    """Match an exact finite-volume Gibbs state using the full ladder, including the omitted band complement."""
    spins, _, dot, hopping, mixing = operators()
    t, inter, eta = (1., 0.47), (1.137, 0.67), 0.39
    all_sites = list(range(length))
    weights = 4**np.arange(length-1, -1, -1)
    def offsets(sites):
        digits = np.array(np.unravel_index(np.arange(4**len(sites)), (4,)*len(sites)))
        return weights[sites] @ digits
    def term(block, sites):
        left, right = np.nonzero(np.abs(block) > 1e-13)
        local_offsets = offsets(sites)
        other = offsets([j for j in all_sites if j not in sites])[:, None]
        return coo_matrix((np.tile(block[left, right].real, len(other)),
                           ((other+local_offsets[left]).ravel(), (other+local_offsets[right]).ravel())),
                          shape=(4**length, 4**length)).tocsr()
    h = sum(term(-t[r-1]*hopping+inter[r-1]*dot, [j,(j+r)%length])
            for j in all_sites for r in (1,2))
    h += sum(term(eta*mixing, [j,(j+1)%length,(j+2)%length]) for j in all_sites)
    if detuning:
        h += sum(term(detuning*np.diag([1,1,1,0]), [j]) for j in all_sites)
    digits = np.array(np.unravel_index(np.arange(4**length), (4,)*length))
    mag = np.array([1,0,-1,0])[digits].sum(axis=0)
    rung = np.diag((3*spins[2]@spins[2]-sum(axis@axis for axis in spins))/2).real[digits[0]]
    energies, diagonals = [], []
    for m in range(length+1):
        indices = np.flatnonzero(mag==m)
        block = h[indices][:,indices].toarray()
        vals, vecs = eigh(block)
        local_values = rung[indices] @ (vecs**2)
        copies = 1 if m==0 else 2  # spin reversal leaves the measured quadrupole invariant
        energies.extend(np.tile(vals,copies))
        diagonals.extend(np.tile(local_values,copies))
    energies, diagonals = np.array(energies), np.array(diagonals)
    center = 3*length*detuning/4
    assert len(energies)==4**length and abs(np.mean(energies)-center) < 1e-12
    target = detuning*particles + (-2*sum(t)*particles*(length-particles)+sum(inter)*particles*(particles-1))/(length-1)
    def probabilities(beta):
        boltzmann = np.exp(-beta*(energies-energies.min()))
        return boltzmann/boltzmann.sum()
    beta = brentq(lambda x: probabilities(x)@energies-target, 0, 4, xtol=1e-13)
    q_thermal = probabilities(beta) @ diagonals
    assert beta>0 and abs(q_thermal)<1e-12
    theta = t[0]*beta/2
    tile = (np.eye(16)+theta*hopping)/16
    pvals = eigvalsh(tile)
    trial_energy = np.trace(tile @ (-t[0]*hopping+inter[0]*dot)).real/2
    np.testing.assert_allclose(trial_energy,-3*t[0]*theta/16,atol=1e-13)
    entropy_cost = np.dot(pvals,np.log(16*pvals))/2
    pressure = np.log(np.exp(-beta*(energies-center)).mean())/length
    lower = 3*t[0]**2*beta**2/64
    assert pressure+1e-12 >= -beta*trial_energy-entropy_cost >= lower-1e-12
    print(f"equal-amplitude check, full zero-field Gibbs L={length}, k={particles}, detuning={detuning:.2f}, E_in={target:.9f}, beta={beta:.9f},"
          f" Gibbs quadrupole={q_thermal:.2e}, centered pressure/rung={pressure:.9f}, lower bound={lower:.9f}")


def two_local_means(length=7, particles=3, detuning=0.10):
    basis = positions(length,particles)
    lookup = {mask:i for i,mask in enumerate(basis)}
    h = np.eye(len(basis))*detuning*particles
    for col,mask in enumerate(basis):
        for dest,val in entries(mask,length,(1.,0.47),(1.137,0.67)):
            h[lookup[dest],col] += val
    energies,vectors = eigh(h)
    groups = np.split(np.arange(len(energies)),np.flatnonzero(np.diff(energies)>1e-9)+1)
    f = -(particles+1)/(2*(2*particles-1))
    a = f*np.array([float(bool(mask&1)) for mask in basis])
    b = f*np.array([float((mask&3)==3) for mask in basis])
    psi = np.zeros(len(basis),complex)
    for g in groups:
        subspace = vectors[:,g]
        _,rot = eigh(subspace.T@(a[:,None]*subspace))
        e = subspace@rot
        d = len(g)
        target = np.trace(e.T@(b[:,None]*e))/d
        def wave(theta):
            return e@np.exp(1j*theta*np.arange(d))/sqrt(d)
        def residual(theta):
            return np.dot(b,abs(wave(theta))**2)-target
        points = np.arange(d)*2*np.pi/d
        vals = np.array([residual(angle) for angle in points])
        near = np.argmin(abs(vals))
        if abs(vals[near]) < 1e-13:
            theta = points[near]
        else:
            lo,hi = sorted([points[np.argmin(vals)],points[np.argmax(vals)]])
            theta = brentq(residual,lo,hi)
        psi += sqrt(d/len(basis))*wave(theta)
    average_a = average_b = 0
    for g in groups:
        projected = vectors[:,g]@(vectors[:,g].T@psi)
        average_a += np.dot(a,abs(projected)**2)
        average_b += np.dot(b,abs(projected)**2)
    variance = np.linalg.norm(h@psi)**2 - np.vdot(psi,h@psi).real**2
    assert variance>1e-6
    energy = np.vdot(psi,h@psi).real
    band_trace = detuning*particles + (1.137+0.67)*particles*(particles-1)/(length-1)
    zero_beta_mean = 3*detuning*length/4
    np.testing.assert_allclose([energy, np.trace(h).real/len(basis)], band_trace, atol=1e-12, rtol=0)
    # The mean energy of the full zero-field Gibbs ensemble decreases strictly with beta.
    beta_sign = "negative" if band_trace>zero_beta_mean else ("positive" if band_trace<zero_beta_mean else "zero")
    np.testing.assert_allclose([np.vdot(psi,psi),average_a,average_b],
                               [1,f*particles/length,f*particles*(particles-1)/(length*(length-1))],
                               rtol=0,atol=1e-12)
    print(f"two-observable pure input L={length}, k={particles}, detuning={detuning:.2f},"
          f" levels={len(groups)}, target mean energy={energy:.9f}, full zero-field beta sign={beta_sign},"
          f" energy variance={variance:.9f},"
          f" time-averaged rung={average_a:.9f}, neighbor={average_b:.9f}")


def shell_check(length=65536, detuning=0.10, j1=1.137):
    _, _, dot, _, _ = operators()
    singlet = np.zeros(16)
    singlet[[2,5,8]] = np.array([1,-1,1])/sqrt(3)
    np.testing.assert_allclose(dot @ singlet, -2*singlet, atol=1e-14)
    k = int(sqrt(length))
    cells = (length-3*k-8)//7
    target = -sqrt(length)
    a = round((detuning*k+2*detuning*cells-target)/(2*j1))
    actual = detuning*k+2*detuning*cells-2*j1*a
    assert 0<a<cells and abs(target-actual)<=j1
    def log_choose(n,q):
        return lgamma(n+1)-lgamma(q+1)-lgamma(n-q+1)
    print(f"shell trial count L={length}, k={k}, cells={cells}, adjacent pairs={a},"
          f" mean energy difference={actual-target:.6f}, log trial count={log_choose(cells,a):.3f},"
          f" log embedded dimension={log_choose(length,k):.3f}")

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--dephasing-only", action="store_true",
                        help="verify only the three dephasing rows and their matched beta signs")
    if parser.parse_args().dephasing_only:
        for length in (7, 8, 9):
            two_local_means(length, particles=3)
        raise SystemExit(0)
    trace_check()
    full_check(5,2)
    full_check(5,3)
    thermal_check()
    thermal_check(detuning=0.10)
    for length in (7, 8, 9):
        two_local_means(length, particles=3)
    shell_check()
    for length in (16,64,256,1024,4096):
        k = int(sqrt(length))
        rung = -k*(k+1)/(2*length*(2*k-1))
        pair = rung*(k-1)/(length-1)
        sector = -k*(k+1)/(2*length*(2*length-1))
        print(f"exact formula L={length}, k={k}, sqrt(L)*rung {sqrt(length)*rung:.8f},"
              f" L*inter {length*pair:.8f}, L*full-sector {length*sector:.8f}")
    spectral_check(20,4)
    spectral_check(22,5)
    spectral_check(25,5)
