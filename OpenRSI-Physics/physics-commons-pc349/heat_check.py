"""Independent finite matrix checks for the heat extension. Run with Python, numpy and scipy."""

from itertools import combinations, product

import numpy as np
from scipy.linalg import expm


I = np.eye(2)
I4 = np.eye(4)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0])


def gibbs(hamiltonian, beta):
    weights = expm(-beta * hamiltonian)
    return weights / weights.trace()


def spectral_projectors(hamiltonian):
    """Group equal energies so the instrument preserves each degenerate subspace."""
    energies, basis = np.linalg.eigh(hamiltonian)
    groups = np.split(np.arange(len(energies)), np.flatnonzero(np.diff(energies) > 1e-10) + 1)
    return [(energies[group].mean(), basis[:, group] @ basis[:, group].conj().T) for group in groups]


def local_projectors(endpoint, beta):
    rho = gibbs(endpoint, beta).reshape(2, 2, 2, 2)
    reduced = np.trace(rho, axis1=1, axis2=3)
    return [np.kron(p, I) for _, p in spectral_projectors(reduced)]


def pinch(projectors, operator):
    return sum(p @ operator @ p for p in projectors)


def characteristic_tables(hi, hf, drive, beta, delay):
    initial, final = spectral_projectors(hi), spectral_projectors(hf)
    pi = [p for _, p in initial]
    pf = [q for _, q in final]
    rho = gibbs(hi, beta)
    a_projectors = local_projectors(hi, beta)
    b_projectors = local_projectors(hf, beta)
    initial_phase = expm(-1j * delay * hi)
    final_phase = expm(1j * delay * hf)
    unperturbed = np.trace(final_phase @ drive @ initial_phase @ rho @ drive.conj().T)
    ratio = (expm(-beta * hf).trace() / expm(-beta * hi).trace()).real
    print(f"original characteristic {unperturbed:.12f}, Zf/Zi {ratio:.12f}")
    for initial_global_first, final_global_last in product((True, False), repeat=2):
        total = 0
        tilted = 0j
        exponential_average = 0
        max_error = 0
        for a, b in product(a_projectors, b_projectors):
            enumerated = 0j
            for en, p in initial:
                first = a @ p if initial_global_first else p @ a
                for em, q in final:
                    last = q @ b if final_global_last else b @ q
                    kraus = last @ drive @ first
                    probability = np.trace(kraus @ rho @ kraus.conj().T).real
                    assert probability >= -1e-14
                    total += probability
                    work = em - en
                    enumerated += probability * np.exp(1j * delay * work)
                    exponential_average += probability * np.exp(-beta * work)
            left = a @ initial_phase @ rho @ a if initial_global_first else initial_phase @ pinch(pi, a @ rho @ a)
            right = b @ final_phase @ b if final_global_last else final_phase @ pinch(pf, b)
            formula = np.trace(right @ drive @ left @ drive.conj().T)
            max_error = max(max_error, abs(formula - enumerated))
            tilted += enumerated
        assert max_error < 2e-13 and abs(total - 1) < 2e-13
        if initial_global_first:
            np.testing.assert_allclose(exponential_average, ratio, atol=2e-13, rtol=0)
        print(f"global-first initial {int(initial_global_first)}, global-last final {int(final_global_last)}"
              f" | total {total:.15f} | max label error {max_error:.2e}"
              f" | change in characteristic {abs(tilted-unperturbed):.9f}"
              f" | exp-work average {exponential_average:.12f}")


def one_sided_projection(projector, operator):
    involution = 2 * projector - I4
    plus = (I4 + 1j * involution) / np.sqrt(2)
    minus = plus.conj().T
    signed = projector @ operator @ projector - (I4 - projector) @ operator @ (I4 - projector)
    kicks = plus @ operator @ minus - minus @ operator @ plus
    return ((operator + signed) / 2 + kicks / (4j),
            (operator + signed) / 2 - kicks / (4j))


def branched_outer_protocol(hi, hf, first_drive, second_drive, beta, delay):
    # Include every switching time in either arm. Carry one-sided local interventions
    # at the four separate physical times, including cases where the times coincide.
    switch, duration = 0.27, 0.70
    drive = expm(-1j * second_drive * (duration-switch)) @ expm(-1j * first_drive * switch)
    rho = gibbs(hi, beta)
    switches = sorted({0.0, switch, duration, delay, switch + delay, duration + delay})
    def arm_hamiltonian(t):
        if t < 0:
            return hi
        if t < switch:
            return first_drive
        if t < duration:
            return second_drive
        return hf

    max_error = 0
    for a, b in product(local_projectors(hi, beta), local_projectors(hf, beta)):
        propagated = rho.copy()
        for k, time in enumerate(switches):
            if time == 0:
                propagated = one_sided_projection(a, propagated)[1]
            if time == duration:
                propagated = one_sided_projection(b, propagated)[1]
            if time == delay:
                propagated = one_sided_projection(a, propagated)[0]
            if time == delay + duration:
                propagated = one_sided_projection(b, propagated)[0]
            if k + 1 < len(switches):
                dt = switches[k + 1] - time
                mid = time + dt / 2
                u_left = expm(-1j * dt * arm_hamiltonian(mid - delay))
                u_right = expm(-1j * dt * arm_hamiltonian(mid))
                propagated = u_left @ propagated @ u_right.conj().T
        left = b @ drive @ a @ expm(-1j * delay * hi)
        right = expm(-1j * delay * hf) @ b @ drive @ a
        max_error = max(max_error, np.linalg.norm(propagated - left @ rho @ right.conj().T))
    assert max_error < 2e-13
    print(f"outer delayed histories, delay {delay:g}, max full-operator discrepancy {max_error:.2e}")


def hold_and_projection_checks(hi, hf, beta):
    rng = np.random.default_rng(349204)
    raw = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    max_error = 0
    for p in local_projectors(hi, beta) + local_projectors(hf, beta):
        left, right = one_sided_projection(p, raw)
        max_error = max(max_error, np.linalg.norm(left - p @ raw), np.linalg.norm(right - raw @ p))
    assert max_error < 1e-13
    print(f"one-sided insertion maximum error {max_error:.2e}")

    spectral = spectral_projectors(hi)
    gaps = sorted({round(float(high-low), 13) for (low, _), (high, _) in combinations(spectral, 2)})
    averaged = raw.copy()
    for gap in gaps:
        hold = expm(-1j * np.pi * hi / gap)
        averaged = (averaged + hold @ averaged @ hold.conj().T) / 2
    error = np.linalg.norm(averaged - pinch([p for _, p in spectral], raw))
    assert error < 2e-12
    print(f"exact random holds for {len(gaps)} distinct positive gaps, pinching residual {error:.2e}")


def idle_counterexample(v, g, beta, max_delay):
    h = v * np.kron(Z, I) + g * np.kron(X, X)
    energy = np.hypot(v, g)
    spectral = spectral_projectors(h)
    observables = local_projectors(h, beta)
    rho = gibbs(h, beta)
    work, weights = [], []
    for (en, p), (em, q) in product(spectral, repeat=2):
        weights.append(np.trace(q @ pinch(observables, p @ rho @ p)).real)
        work.append(em - en)
    work = np.array(work)
    weights = np.array(weights)
    prob_flip = weights[np.abs(work) > 1e-12].sum()
    prediction = g**2 / (2 * energy**2)
    second_moment = np.sum(weights * work**2)
    comm_moment = 0
    for a in observables:
        comm = h @ a - a @ h
        comm_moment += np.trace(rho @ comm.conj().T @ comm).real
    witness = np.sum(weights * (1 - np.sinc(work * max_delay / np.pi)))
    expected_witness = prediction * (1 - np.sinc(2 * energy * max_delay / np.pi))
    np.testing.assert_allclose([prob_flip, second_moment, witness, np.sum(weights * np.exp(-beta * work))],
                               [prediction, comm_moment, expected_witness, 1.0], rtol=0, atol=2e-14)
    print(f"idle v={v:g}, g={g:g}, beta={beta:g}, T={max_delay:g}: P(nonzero W) {prob_flip:.12f},"
          f" formula {prediction:.12f}, E[W^2] {second_moment:.12f}, finite-time witness {witness:.12f}")


def check_binary_witness(h, system_dim, beta, max_delay):
    rho = gibbs(h, beta)
    reduced = np.trace(rho.reshape(system_dim, 2, system_dim, 2), axis1=1, axis2=3)
    measured = [np.kron(p, I) for _, p in spectral_projectors(reduced)]
    joint_spectrum = spectral_projectors(h)
    identity = np.eye(len(h))
    energy_change, probabilities = [], []
    for (en, p), (em, q) in product(joint_spectrum, repeat=2):
        energy_change.append(em - en)
        probabilities.append(np.trace(q @ pinch(measured, p @ rho @ p)).real)
    energy_change = np.array(energy_change)
    probabilities = np.array(probabilities)
    ng = len(joint_spectrum)
    transition_table = probabilities.reshape(ng, ng)
    np.testing.assert_allclose(transition_table.T.ravel(), np.exp(-beta * energy_change) * probabilities,
                               rtol=0, atol=2e-14)
    moment2 = np.dot(probabilities, energy_change**2)
    moment4 = np.dot(probabilities, energy_change**4)

    def indicator_mean(t):
        evolution = expm(-1j * h * t)
        sum_discord = 0.0
        for p in measured:
            q = identity - p
            yes_no = q @ evolution @ p
            no_yes = p @ evolution @ q
            sum_discord += np.trace(yes_no @ rho @ yes_no.conj().T + no_yes @ rho @ no_yes.conj().T).real
        return sum_discord / 2  # uniform choice from k projectors, score k/2 on each discordance

    nodelay, gauss = np.polynomial.legendre.leggauss(24)
    for horizon in (max_delay, 0.04):
        recorded = sum(weight * indicator_mean((point + 1) * horizon / 2) for point, weight in zip(nodelay, gauss)) / 2
        spectral = np.dot(probabilities, 1 - np.sinc(energy_change * horizon / np.pi))
        np.testing.assert_allclose(recorded, spectral, atol=2e-14, rtol=0)
        assert abs(recorded - horizon**2 * moment2 / 6) <= horizon**4 * moment4 / 120 + 2e-14
        print(f"binary discordance score, k={len(measured)}, T={horizon:g}, mean {recorded:.12f},"
              f" work-spectrum difference {abs(recorded-spectral):.2e},"
              f" scaled coefficient {6*recorded/horizon**2:.9f}, true second moment {moment2:.9f}")


def check_scalar_endpoints(h, beta):
    rho = gibbs(h, beta)
    _, spectrum = zip(*spectral_projectors(h))
    measured = local_projectors(h, beta)
    true_initial = np.array([np.trace(p @ rho).real for p in spectrum])
    altered_initial = np.array([np.trace(p @ pinch(measured, rho)).real for p in spectrum])
    # Final total energy scalar, so distinct original work values label precisely the initial energies.
    tv = np.sum(abs(true_initial - altered_initial)) / 2
    assert tv > 1e-3
    # Initial total energy scalar, so the initial Gibbs state is maximally mixed and remains so.
    mixed = np.eye(4) / 4
    np.testing.assert_allclose(pinch(measured, mixed), mixed, atol=1e-14)
    print(f"scalar final endpoint, initial local-first versus global-first work total variation {tv:.9f}")


if __name__ == "__main__":
    beta = 1.27
    drift = 0.70 * np.kron(I, Z) + 0.67 * np.kron(Z, X) + 0.43 * np.kron(X, Y)
    hi = drift + 0.46 * np.kron(Z, I)
    hf = drift + 0.15 * np.kron(Z, I) + 0.82 * np.kron(X, I)
    first_drive, second_drive = drift + 0.60 * np.kron(X, I), drift + 0.38 * np.kron(Y, I)
    drive = expm(-0.43j * second_drive) @ expm(-0.27j * first_drive)
    characteristic_tables(hi, hf, drive, beta, 0.57)
    for delay in (0.0, 0.15, 0.57, 0.70, 1.28):
        branched_outer_protocol(hi, hf, first_drive, second_drive, beta, delay)
    hold_and_projection_checks(hi, hf, beta)
    idle_counterexample(0.61, 0.91, beta, 0.75)
    idle_counterexample(0.61, 0.0, beta, 0.75)
    check_binary_witness(0.61 * np.kron(Z, I) + 0.91 * np.kron(X, X), 2, beta, 0.75)
    qutrit_diagonal = np.diag([-0.72, 0.18, 0.85])
    qutrit_coupling = np.array([[0, 0.37, 0.20j], [0.37, 0, -0.48], [-0.20j, -0.48, 0]])
    qutrit_h = np.kron(qutrit_diagonal, I) + np.kron(qutrit_coupling, X) + 0.42 * np.kron(np.eye(3), Z)
    check_binary_witness(qutrit_h, 3, beta, 0.75)
    check_scalar_endpoints(0.61 * np.kron(Z, I) + 0.91 * np.kron(X, X), beta)
