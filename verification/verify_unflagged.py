"""Check the unflagged memory score, residual bounds, and exact crossing."""

from fractions import Fraction
from itertools import product

import numpy as np

from verify import positive_payoff, swap_matrix, trace_first, trace_norm


def unflagged_score(eigenvalues, retention):
    dimension = len(eigenvalues)
    singleton = (
        (retention + (1 - 2 * retention) / dimension) * eigenvalues
        - (1 - retention) / dimension**2
    )
    left, right = np.triu_indices(dimension, k=1)
    x, y = eigenvalues[left], eigenvalues[right]
    pair_trace = (
        (1 - 2 * retention) * (x + y) / dimension
        - 2 * (1 - retention) / dimension**2
    )
    pair_gap = np.sqrt(((x - y) / dimension) ** 2 + 4 * retention**2 * x * y)
    return np.abs(singleton).sum() + np.maximum(np.abs(pair_trace), pair_gap).sum()


def branch_contrast(contrast, kraus, retention):
    dimension = kraus.shape[0]
    identity = np.eye(dimension)
    effect_action = np.kron(kraus, identity)
    filtered = effect_action @ contrast @ effect_action.conj().T
    replacement = np.kron(identity / dimension, trace_first(filtered, dimension))
    return retention * filtered + (1 - retention) * replacement


def check_cyclic_receivers():
    rng = np.random.default_rng(150125)
    for dimension in (2, 3, 4, 6):
        random_matrix = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(
            size=(dimension, dimension)
        )
        basis, _ = np.linalg.qr(random_matrix)
        contrast = swap_matrix(dimension) - np.eye(dimension**2) / dimension
        for spectrum in (
            np.eye(dimension)[0],
            np.full(dimension, 1 / dimension),
            rng.dirichlet(np.ones(dimension)),
        ):
            effects = [
                (basis * np.roll(spectrum, shift)) @ basis.conj().T
                for shift in range(dimension)
            ]
            np.testing.assert_allclose(sum(effects), np.eye(dimension), atol=1e-13)
            for retention in (0.0, 0.19, 2 / (dimension + 1), 0.81, 1.0):
                total_payoff = 0.0
                expected_score = unflagged_score(spectrum, retention)
                for shift in range(dimension):
                    kraus = (basis * np.sqrt(np.roll(spectrum, shift))) @ basis.conj().T
                    branch = branch_contrast(contrast, kraus, retention)
                    np.testing.assert_allclose(trace_norm(branch), expected_score, atol=1e-13)
                    total_payoff += positive_payoff(branch)
                np.testing.assert_allclose(
                    0.5 + total_payoff / (2 * (dimension**2 - 1)),
                    0.5 + dimension * expected_score / (4 * (dimension**2 - 1)),
                    atol=1e-13,
                )


def check_qubit_crossing():
    contrasts = np.linspace(0.0, 1.0, 201)
    for retention in np.linspace(0.0, 1.0, 31):
        predicted_scores = (
            np.maximum(retention, contrasts)
            + np.sqrt(4 * retention**2 + (1 - 4 * retention**2) * contrasts**2)
        ) / 2
        measured_scores = [
            unflagged_score(np.array([1 + contrast, 1 - contrast]) / 2, retention)
            for contrast in contrasts
        ]
        np.testing.assert_allclose(measured_scores, predicted_scores, atol=1e-13)
        np.testing.assert_allclose(max(measured_scores), max(1, 1.5 * retention), atol=1e-13)


def check_pair_majorant():
    samples = (0.0, 0.001, 0.025, 0.15, 0.2, 0.5, 0.9, 1.0, 1.01, 1.5, 2.0, 9.0, 50.0)
    for dimension in (2, 3, 5, 10, 100):
        b = 2 / (dimension - 1)
        for x, y in product(samples, repeat=2):
            exchange = (2 + b) * np.sqrt(x * y)
            block = np.array([[y - 1 - b * x, exchange], [exchange, x - 1 - b * y]])
            negative, positive = np.linalg.eigvalsh(block)
            upper = x + y + (x - 1) * min(y, 1) / 2 + (y - 1) * min(x, 1) / 2
            assert negative <= 1e-12
            assert max(0, positive) <= upper + 1e-12, (dimension, x, y)
            residual = (1 - 4 * y - y**2) / 2
            if x >= 1 and y < 1 / 3 and residual > 0:
                charge = residual if x + y >= 2 else residual / 2
                assert max(0, positive) + charge <= upper + 1e-12, (dimension, x, y)


def check_half_residual_polynomials():
    for below_threshold in range(24):
        y = Fraction(below_threshold, 100)
        q = (1 + 6 * y + y**2) / 4
        s = 1 + y
        assert 16 * (q**2 + s * q - 3 * y) == 5 - 8 * y + 66 * y**2 + 16 * y**3 + y**4
        assert 4 * (s * q - 2 * y) == 1 - y + 7 * y**2 + y**3
        assert 4 * (q * (1 + y) + s * y / 2 - 3 * y) == 1 - 3 * y + 9 * y**2 + y**3
        assert 4 * (q + s * y / 2 - 2 * y) == 1 + 3 * y**2


def check_endpoint_envelope():
    rng = np.random.default_rng(7903)
    for dimension in (2, 3, 5, 11, 23, 64):
        crossing = 2 / (dimension + 1)
        for retention in (crossing / 2, crossing, (1 + crossing) / 2):
            endpoint = max(1 / (2 * (dimension + 1)), retention / 4)
            spectra = [
                np.pad(np.full(rank, 1 / rank), (0, dimension - rank))
                for rank in (1, 2, dimension)
            ]
            for concentration in (0.01, 0.1, 1.0, 10.0):
                spectra.extend(rng.dirichlet(np.full(dimension, concentration), size=20))
            for spectrum in spectra:
                bias = dimension * unflagged_score(spectrum, retention) / (4 * (dimension**2 - 1))
                assert bias <= endpoint + 1e-12


def main():
    check_cyclic_receivers()
    check_qubit_crossing()
    check_pair_majorant()
    check_half_residual_polynomials()
    check_endpoint_envelope()
    print("Unflagged-memory score, residual bounds, and exact endpoint checks passed.")


if __name__ == "__main__":
    main()
