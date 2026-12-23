"""Direct matrix checks of the sequential comparison and its extracted reset test."""
import numpy as np


def positive(h):
    vals, vecs = np.linalg.eigh(h)
    v = vecs[:, vals > 1e-11]
    return v @ v.conj().T


def norm(h):
    return np.sum(np.abs(np.linalg.eigvalsh(h)))


def state(rng, d):
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    b = a @ a.conj().T
    return b / b.trace()


def compare(d, sigma, omega):
    # Assemble the two sources before applying the filter and the two channel maps.
    s = len(sigma)
    i = np.eye(d)
    w = np.eye(d*d).reshape(d,d,d,d).swapaxes(0,1).reshape(d*d,d*d)
    same = (np.eye(d*d)+w)/(d*(d+1))
    orth = (np.eye(d*d)/d-same)/(d-1)
    x = np.r_[np.full(d//4, 3.), np.full(3*d//4, 1/3)]
    effects = [np.diag(np.roll(x,a)/d) for a in range(d)]
    np.testing.assert_allclose(sum(effects), i)
    h = np.kron(np.sqrt(effects[0]), i)
    p = 2/d
    def output(rho):
        y = h @ rho @ h
        z = np.einsum('ijil->jl', y.reshape(d,d,d,d))
        a = np.kron(y,sigma).reshape(d,d,s,d,d,s).transpose(0,2,1,3,5,4)
        return p*a.reshape(d*s*d,d*s*d), (1-p)*np.kron(omega,z)
    a0,b0 = output(same)
    a1,b1 = output(orth)
    a, b = (d*d-1)*(a0-a1), (d*d-1)*(b0-b1)
    c = np.kron(i/d, sigma)
    error = 1-norm(c-omega)/2
    q = np.kron(positive(c-omega),i)
    eye = np.eye(len(a))
    r = eye-q
    sign_a = 2*positive(a)-eye
    sign_b = 2*positive(b)-eye
    seq = np.trace((a+b) @ (q@sign_a@q + r@sign_b@r)).real
    flagged = norm(a)+norm(b)
    hidden = norm(a+b)
    assert seq <= hidden+1e-9 and hidden <= flagged+1e-9
    cost = 0.
    for matrix, bad in [(a,r),(b,q)]:
        vals, vecs = np.linalg.eigh(matrix)
        cost += 4*np.trace(bad @ ((vecs*np.abs(vals)) @ vecs.conj().T)).real
    assert flagged-seq <= cost+1e-9
    # Compress the positive comparison projector against a low fresh coordinate.
    y = positive(a+b)
    v = y.reshape(d*s,d,d*s,d)
    low = np.flatnonzero(x<1)
    v = sum(v[:,j,:,j] for j in low)/len(low)
    decision = positive(v-np.eye(d*s)/8)
    extracted = 1-np.trace(decision@(c-omega)).real
    assert error-1e-9 <= extracted <= 2+1e-9
    print(f'd={d}, side={s}, error sum={error:.8g}, score gap={flagged-hidden:.8g}')
    return error, flagged-hidden, flagged-seq


def main():
    rng = np.random.default_rng(928)
    for d in (4,8):
        i = np.eye(d)
        v = i.reshape(-1)/np.sqrt(d)
        entangled = np.outer(v,v)
        e, gap, loss = compare(d, i/d, entangled)
        np.testing.assert_allclose(e, 1/d**2, atol=1e-10)
        assert gap > 1e-6
        e, _, _ = compare(d, np.ones((1,1)), i/d)
        np.testing.assert_allclose(e, 1)
        e, _, _ = compare(d, np.ones((1,1)), np.diag(i[0]))
        np.testing.assert_allclose(e, 1/d)
        a, b = np.diag([1.,0.]), np.diag([0.,1.])
        np.testing.assert_allclose(compare(d, a, np.kron(i/d,b)), 0, atol=1e-9)
        for _ in range(3):
            sigma, omega = state(rng,2), state(rng,2*d)
            c = np.kron(i/d,sigma)
            assert norm(1j*(c@omega-omega@c)) > 1e-7
            compare(d,sigma,omega)


if __name__ == '__main__':
    main()
