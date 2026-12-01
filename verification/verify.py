"""Reproduce the matrix, threshold, and large-dimension checks with NumPy."""

from fractions import Fraction
from itertools import product

import numpy as np


def swap_matrix(d):
    return np.eye(d * d).reshape(d, d, d, d).swapaxes(0, 1).reshape(d * d, d * d)


def trace_first(matrix, d):
    return np.trace(matrix.reshape(d, d, d, d), axis1=0, axis2=2)


def trace_norm(matrix):
    return np.abs(np.linalg.eigvalsh(matrix)).sum()


def positive_payoff(matrix):
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    positive = eigenvectors[:, eigenvalues > 0]
    effect = positive @ positive.conj().T
    return np.trace(effect @ matrix).real


def spectral_scores(eigenvalues):
    d = len(eigenvalues)
    left, right = np.triu_indices(d, k=1)
    x, y = eigenvalues[left], eigenvalues[right]
    survive = 1 - 1 / d + np.sqrt(((x - y) / d) ** 2 + 4 * x * y).sum()
    erase = np.abs(eigenvalues - 1 / d).sum()
    return survive, erase


def grouped_scores(d, k, low_mass):
    deficit = 1 - k / d - low_mass
    cross = np.sqrt(deficit**2 + 4 * k * (d - k) * low_mass * (1 - low_mass))
    survive = k - 1 / d + (d - 2 * k) * low_mass + cross
    return survive, 2 * deficit


def optimal_grouped_scores(d, survival):
    """Maximize over the high-group size and total mass of the low group."""
    k = np.arange(1, d, dtype=float)
    cap = 1 - k / d
    lower = np.zeros_like(k)
    upper = cap.copy()
    cross_weight = 4 * k * (d - k)

    # The square root of the positive concave quadratic is concave in low_mass.
    for _ in range(60):
        midpoint = (lower + upper) / 2
        deficit = cap - midpoint
        cross = np.sqrt(deficit**2 + cross_weight * midpoint * (1 - midpoint))
        cross_derivative = (cross_weight * (1 - 2 * midpoint) - 2 * deficit) / (2 * cross)
        derivative = survival * (d - 2 * k + cross_derivative) - 2 * (1 - survival)
        increase = derivative > 0
        lower = np.where(increase, midpoint, lower)
        upper = np.where(increase, upper, midpoint)

    masses = np.stack((np.zeros_like(k), (lower + upper) / 2, cap))
    survive, erase = grouped_scores(d, k, masses)
    objective = survival * survive + (1 - survival) * erase
    row, column = np.unravel_index(np.argmax(objective), objective.shape)
    return objective[row, column], int(k[column]), masses[row, column]


def check_haar_states():
    for d in range(2, 5):
        eye = np.eye(d * d)
        swap = swap_matrix(d)
        rho_same = (eye + swap) / (d * (d + 1))
        rho_orthogonal = (eye / d - rho_same) / (d - 1)

        # A finite second-moment design. The phase average kills precisely the
        # monomials whose two multisets of coordinate indices differ.
        basis_moment = np.zeros_like(eye)
        for coordinate in np.eye(d):
            ket = np.kron(coordinate, coordinate)
            basis_moment += np.outer(ket, ket) / d

        roots = np.exp(2j * np.pi * np.arange(3) / 3)
        flat_moment = np.zeros_like(eye, dtype=complex)
        for phases in product(roots, repeat=d):
            state = np.asarray(phases) / np.sqrt(d)
            ket = np.kron(state, state)
            flat_moment += np.outer(ket, ket.conj()) / 3**d

        design_moment = (basis_moment + d * flat_moment) / (d + 1)
        np.testing.assert_allclose(design_moment, rho_same, atol=1e-13)
        np.testing.assert_allclose(rho_orthogonal, (eye - design_moment * d) / (d * (d - 1)), atol=1e-13)
        np.testing.assert_allclose(rho_same - rho_orthogonal, (swap - eye / d) / (d**2 - 1))


def check_instruments():
    rng = np.random.default_rng(2718)
    for d in range(2, 7):
        eye = np.eye(d)
        delta = (swap_matrix(d) - np.eye(d * d) / d) / (d**2 - 1)
        rotation, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
        spectra = [np.full(d, 1 / d), eye[0], rng.dirichlet(np.ones(d) / 2)]
        if d > 2:
            spectra.append(np.pad(rng.dirichlet(np.ones(d - 1)), (0, 1)))

        for eigenvalues in spectra:
            survive, erase = spectral_scores(eigenvalues)
            effect_sum = np.zeros((d, d), dtype=complex)
            survive_payoff = 0.0
            erase_payoff = 0.0
            for j in range(d):
                root = (rotation * np.sqrt(np.roll(eigenvalues, j))) @ rotation.conj().T
                effect_sum += root.conj().T @ root
                local = np.kron(root, eye)
                retained = local @ delta @ local.conj().T
                forgotten = trace_first(retained, d)

                scale = d**2 - 1
                np.testing.assert_allclose(trace_norm(retained) * scale, survive, atol=1e-12)
                np.testing.assert_allclose(trace_norm(forgotten) * scale, erase, atol=1e-12)
                np.testing.assert_allclose(np.trace(retained), 0, atol=1e-13)
                survive_payoff += positive_payoff(retained)
                erase_payoff += positive_payoff(forgotten)

            np.testing.assert_allclose(effect_sum, eye, atol=1e-12)
            for survival in (0, 1 / 3, 1):
                dense_bias = (survival * survive_payoff + (1 - survival) * erase_payoff) / 2
                predicted_bias = d * (survival * survive + (1 - survival) * erase) / (4 * scale)
                np.testing.assert_allclose(dense_bias, predicted_bias, atol=1e-13)


def check_grouping():
    rng = np.random.default_rng(314159)
    for d in range(2, 13):
        for _ in range(100):
            eigenvalues = rng.dirichlet(np.full(d, 0.8))
            high = eigenvalues >= 1 / d
            high_count = int(high.sum())
            low_mass = eigenvalues[~high].sum()
            group_average = np.where(high, (1 - low_mass) / high_count, low_mass / (d - high_count))
            survive, erase = spectral_scores(eigenvalues)
            grouped = grouped_scores(d, high_count, low_mass)
            np.testing.assert_allclose(spectral_scores(group_average), grouped, atol=1e-12)
            np.testing.assert_allclose(erase, grouped[1], atol=1e-12)
            assert survive <= grouped[0] + 1e-12


def check_threshold():
    for d in range(2, 65):
        critical = Fraction(2, 3 * d - 1)
        one_high_cap = 1 - Fraction(1, d)
        survive_slope = d - 2 + (4 * (d - 1) - 2 * one_high_cap) / (2 * one_high_cap)
        assert survive_slope == 3 * (d - 1)
        assert critical * survive_slope - 2 * (1 - critical) == 0
        for k in range(1, d):
            cap = 1 - Fraction(k, d)
            intercept = 2 * k - 1 - Fraction(3 * k - 2, d)
            slope = 2 * (d + k) - 3
            cross_weight = 4 * k * (d - k)
            assert intercept > 0 and slope > 0

            # Square the candidate upper bound on the cross-group radical.
            constant = intercept**2 - cap**2
            linear = 2 * intercept * slope + 2 * cap - cross_weight
            quadratic = slope**2 - 1 + cross_weight
            assert constant == Fraction(4 * (d - 1) * (k - 1) * (d * k - 2 * k + 1), d**2)
            assert linear == Fraction(4 * (d - 1) * (k - 1) * (d + 3 * k - 3), d)
            assert quadratic == 4 * (d - 1) * (d + 3 * k - 2)
            assert min(constant, linear, quadratic) >= 0

        pure_score = 2 - 2 / d
        below, _, _ = optimal_grouped_scores(d, float(critical) / 2)
        boundary, _, _ = optimal_grouped_scores(d, float(critical))
        above, _, _ = optimal_grouped_scores(d, float(critical) + (1 - float(critical)) / 40)
        np.testing.assert_allclose([below, boundary], pure_score, atol=1e-12)
        assert above > pure_score + 1e-8


def check_asymptotic_gap():
    print("d     optimum d·bias    endpoint maximum d·bias    high fraction    low mass")
    for d in (16, 64, 256, 1024, 4096):
        survival = 2 / d
        score, k, mass = optimal_grouped_scores(d, survival)
        scaled = d**2 * score / (4 * (d**2 - 1))
        endpoint = max(d / (2 * (d + 1)), d * survival / 4)
        print(f"{d:4d}    {scaled:.8f}            {endpoint:.8f}            {k / d:.6f}       {mass:.6f}")

    np.testing.assert_allclose(scaled, 5 / 8, atol=5e-4, rtol=0)
    np.testing.assert_allclose(endpoint, 1 / 2, atol=1e-13)
    np.testing.assert_allclose([k / d, mass], 1 / 4, atol=1e-3, rtol=0)


def main():
    check_haar_states()
    check_instruments()
    check_grouping()
    check_threshold()
    check_asymptotic_gap()
    print("All verification checks passed.")


if __name__ == "__main__":
    main()
