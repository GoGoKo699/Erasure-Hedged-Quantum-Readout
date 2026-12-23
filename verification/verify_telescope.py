"""Numerical checks of the matched qutrit tests with one flagged qubit."""

import numpy as np


def check(actual, expected, tol=3e-12):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=0)


def tests():
    """Return the two prior-weighted input differences on C^3 tensor C^3."""
    identity = np.eye(9)
    swap = identity.reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    haar = (swap - identity / 3) / 16
    g = np.exp(-9 / 32)
    z = np.eye(3)[0]
    v = np.array([g, (1 - g**2) / np.sqrt(2), 0])
    r = np.array([0, 0, np.sqrt((1 - g**4) / 2)])
    signals = np.column_stack([np.kron(a, a) for a in (z, v + r, v - r)])
    optics = signals @ np.diag([0.5, -0.25, -0.25]) @ signals.T
    return haar, optics, np.column_stack([z, v, r])


def filtered(difference, kraus):
    """Keep the first output on survival and sum its diagonal blocks on loss."""
    lift = np.kron(kraus, np.eye(3))
    keep = lift @ difference @ lift.conj().T
    lost = sum(keep[i:i+3, i:i+3] for i in range(0, len(keep), 3))
    return keep, lost


def decision(matrix):
    values, vectors = np.linalg.eigh(matrix)
    accept = vectors[:, values > 1e-12]
    return accept @ accept.conj().T


def scores(difference, maps, fixed=None):
    check(sum(k.conj().T @ k for k in maps), np.eye(3))
    assert all(1 <= len(k) <= 2 for k in maps)
    result = np.array([0.5, 0.5])
    for j, k in enumerate(maps):
        keep, lost = filtered(difference, k)
        accept = decision(keep) if fixed is None else fixed[j]
        result += [np.trace(accept @ keep).real, np.trace(decision(lost) @ lost).real]
    return result


def witness(last):
    raw = np.array([[18, -8, 0], [6, 10, 0], [0, 0, 16],
                    [4, 11, last], [4, 11, -last]])
    roots, vectors = np.linalg.eigh(raw.T @ raw)
    q = raw @ (vectors / np.sqrt(roots)) @ vectors.T
    return [q[:1], q[1:3], q[3:4], q[4:]]


def endpoint(basis):
    """Factor the four effects from the rounded contact coordinates."""
    g = basis[0, 1]
    _, a, b = np.diag(basis.T @ basis)
    j = 1 + a*a + b*b
    u = 2*g / (j + np.sqrt(j*j - 4*g**4))
    t = np.array([0.603366564450062, 1.2474540780220614, 1.634702477696080])
    w = np.array([0, 1, 0.9379936131248382])
    e = t*t
    f = w * (t*j/g - 1 - a*e) / b
    d = g * (1 + a*e + b*f) / j
    mass = np.linalg.solve(np.vstack([np.ones(3), e, f]), [1, a, b])
    assert np.min(mass) > 0
    inverse = np.linalg.inv(basis)
    maps = [np.sqrt(mass[0]) * np.array([[1, t[0], 0]]) @ inverse,
            np.sqrt(mass[1]) * np.array([[1, t[1], 0], [0, 0, np.sqrt(f[1])]]) @ inverse]
    e, f, d = e[2], f[2], d[2]
    y = np.sqrt(f * (e - d*d) / (1 - 2*u*d + u*u*e))
    for sign in (-1, 1):
        gram = np.array([[1, d, sign*u*y], [d, e, sign*y], [sign*u*y, sign*y, f]])
        values, vectors = np.linalg.eigh(inverse.T @ gram @ inverse * mass[2] / 2)
        check(values[0], 0)
        assert values[1] > 0
        maps.append((vectors[:, 1:] * np.sqrt(values[1:])).T)
    return maps


def main():
    haar, optics, basis = tests()
    # Every effect has the same spectrum in both bases.
    cyclic = [np.delete(np.eye(3), i, axis=0) / np.sqrt(2) for i in range(3)]
    fourier = np.fft.fft(np.eye(3), norm="ortho")
    rotated = [k @ fourier for k in cyclic]
    check(scores(haar, cyclic), [11/16, 9/16])
    check(scores(haar, rotated), scores(haar, cyclic))
    first, second = scores(optics, cyclic), scores(optics, rotated)
    assert np.min(abs(first - second)) > 1e-4
    print("Same effect spectra, telescope scores in two bases", first, second)

    proposal = scores(optics, witness(9))
    check(proposal, [0.874850276231583, 0.855404476060455])
    check(proposal @ [0.9, 0.1], 0.872905696214470)
    check(scores(optics, witness(37/4)) @ [0.9, 0.1], 0.872911697466249)
    split = [row[None, :] for k in witness(9) for row in k]
    check(scores(optics, split), [0.862522355231, 0.862522355231])

    maps = endpoint(basis)
    bench = scores(optics, maps)
    check(bench, [0.875485178349001, 0.843142646022296])
    check(bench[0], 0.5 + np.linalg.eigvalsh(optics)[-1])
    for eta in (0.81, 0.90, 0.95):
        weights = [eta, 1 - eta]
        assert proposal @ weights > max(0.871139174, bench @ weights)
        print(f"Survival {eta:.2f}, proposed {proposal @ weights:.12f}, "
              f"survival-optimal line {bench @ weights:.12f}")

    fixed = [decision(filtered(optics, k)[0]) for k in maps]

    def turn(theta):
        co, si = np.cos(theta), np.sin(theta)
        moved = [k.copy() for k in maps]
        x, y = maps[0][0], maps[1][0]
        moved[0][0], moved[1][0] = co*x + si*y, co*y - si*x
        return scores(optics, moved, fixed)

    step = 1e-5
    slope = (turn(step) - turn(-step)) / (2*step)
    check(slope, [0, 0.106075465], tol=2e-8)
    print("Fixed survivor and optimized fallback derivatives", slope)


if __name__ == "__main__":
    main()
