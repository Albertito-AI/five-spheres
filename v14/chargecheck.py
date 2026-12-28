"""Deterministic algebraic tests for Five Spheres XIV.

These are tests on individual Fourier pairs. The data in this script
are not claimed to define compactly supported continuum preparations.
The proof of the range bound is analytic.
"""
import numpy as np

I = np.eye(4)
Z = np.diag([1., -1.])
X = np.array([[0., 1.], [1., 0.]])
CLIFF = np.array([np.kron(Z, np.eye(2)), np.kron(X, Z), np.kron(X, X)])


def omega(n):
    z = np.zeros((n, n))
    return np.block([[z, np.eye(n)], [-np.eye(n), z]])


def realify(V):
    return np.block([[V.real, -V.imag], [V.imag, V.real]])


def charge_wick(V, keep):
    """Unsymmetrised two-point function contracted twice in real modes."""
    S = np.kron(np.eye(2), omega(8))
    F = omega(16) @ (S*np.tile(keep, 4))
    W = realify(V) + 0.5j*S
    return 0.5*np.trace(F @ W @ F @ W.T)


def check_charge():
    pairs = 0
    isotropic = 0
    marginal_pairs = 0
    worst = 0.
    S = omega(8)
    rng = np.random.default_rng(80683)
    assert np.all([np.array_equal(A@B+B@A, (2 if i==j else 0)*I)
               for i,A in enumerate(CLIFF) for j,B in enumerate(CLIFF)])
    for k in (np.zeros(3), *rng.normal(size=(127,3))):
        r = np.linalg.norm(k)
        q = rng.uniform(0.25, 1.75)
        p = (0.25 + rng.uniform(.01, .75))/q
        D = q*p - .25
        a, c = np.sqrt(D)*np.array([np.cos(r), np.sin(r)])
        T = a*I + 1j*(c/r if r else 0)*np.einsum('i,ijk->jk', k, CLIFF)
        assert np.allclose(T@T.conj().T, D*I, rtol=0, atol=1e-14)
        B = np.block([[0*I,T],[T.conj().T,0*I]])
        # For every attenuation, the two marginals stay unchanged.
        for z in [0., .25, .5, .75, 1.]:
            V = np.block([[q*np.eye(8),z*B],[z*B,p*np.eye(8)]])
            assert np.linalg.eigvalsh(V+0.5j*S).min() > -1e-13
            assert np.linalg.eigvalsh(V-0.5j*S).min() > -1e-13
            formula = -np.trace(S@V@S@V) - 4
            expected = 16*D*(1-z*z)
            total = charge_wick(V, np.ones(8))
            block = charge_wick(V, np.repeat([1.,0.],4))
            worst = max(worst, abs(total-expected), abs(formula-expected), abs(block-8*D))
            if z == 1:
                assert np.max(np.abs(V@S@V-S/4)) < 1e-13
            pairs += 1
        # Independent scalar split with two parities, away from zero.
        if r > 0:
            f = p + r*r*q
            a, c = np.sqrt(f*f-r*r)*np.array([np.cos(r), np.sin(r)])
            new_p, new_q, new_b = (f+a)/2, (f-a)/(2*r*r), c/(2*r)
            assert min(new_q, new_p) > 0
            assert abs(new_q*new_p - new_b**2 - .25) < 5.e-13
            assert abs(new_p + r*r*new_q - f) < 1.e-13
            isotropic += 1
            # Orthogonal mixing of states with opposite mixed entries.
            stat = np.block([[new_q*np.eye(2),new_b*X],[new_b*X,new_p*np.eye(2)]])
            assert np.max(np.abs(stat@omega(2)@stat-omega(2)/4)) < 5.e-13
            marginal_pairs += 1
    assert worst < 2e-12
    print(f"charge | {pairs} tests of 8 fields at 128 vectors, including zero")
    print("charge | independent Wick contractions and trace identities agree to 2e-12")
    print(f"charge | {isotropic} scalar energy splits and {marginal_pairs} field rotations")


if __name__ == '__main__':
    check_charge()
