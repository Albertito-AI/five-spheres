"""Independent finite oscillator checks for the local stress comparison.

The positive window is a finite weighted sum of samples. No continuum
limit or ultraviolet bound is inferred from this finite test.
"""
import numpy as np

def checked(seed):
    rng = np.random.default_rng(seed)
    m = 6
    vec = 1.5 * rng.normal(size=(m, 3))
    vec = np.r_[vec, -vec]
    k = np.linalg.norm(vec, axis=1)
    n = k.size
    inv = (np.arange(n) + m) % n
    N = np.tile(0.1 + 2*rng.random(m), 2)
    M = np.sqrt(N*(1+N))*np.tile(np.exp(2j*np.pi*rng.random(m)), 2)
    if seed % 2:
        M *= np.tile(rng.random(m), 2)
    I = np.eye(n)
    B = np.diag(M) @ I[inv]
    # W_ab = <w_a w_b> in the order (a, a^dagger).
    W = np.block([[B, I+np.diag(N)], [np.diag(N), B.conj()]])
    def var(A):
        # For symmetric A, two connected Wick contractions coincide.
        return 2*np.sum(A*(W@A@W.T))
    t = rng.random(14)
    x = rng.normal(size=(len(t), 3))
    f = rng.dirichlet(np.ones(len(t)))
    phase = np.exp(1j*(x@vec.T - t[:,None]*k))
    phi = np.c_[phase, phase.conj()]/np.sqrt(2*np.tile(k,2))
    def contract(y, z):
        return y.T @ (f[:,None]*z)
    # Direct differentiation and the product rule for the Laplacian.
    pi = phi*(-1j*np.r_[k,-k])
    lap = -phi*np.tile(k*k, 2)
    d = phi[:,:,None]*(1j*np.r_[vec,-vec])
    grad = sum(contract(g, g) for g in d.transpose(2,0,1))
    Q = ((contract(pi,pi)+grad)/2
         - (contract(phi,lap)+contract(lap,phi)+2*grad)/6)
    kl = np.outer(k,k)
    prod = kl + vec @ vec.T
    sep = np.linalg.norm(vec[:,None,:]-vec[None,:,:], axis=-1)**2
    plus = np.linalg.norm(vec[:,None,:]+vec[None,:,:], axis=-1)**2
    u = contract(phase.conj(),phase)/(2*np.sqrt(kl))
    H, R = prod*u, sep*u/3
    S = (-prod+plus/3)*contract(phase,phase)/(2*np.sqrt(kl))
    def number(U):
        zero = np.zeros_like(U)
        return np.block([[zero,U.T],[U,zero]])/2
    def close(a,b):
        np.testing.assert_allclose(a,b,atol=2.e-10,rtol=2.e-12)
    close(Q, number(H+R)+np.block([[S,0*I],[0*I,S.conj()]])/2)
    for U in (H,R,H+R):
        linear = np.sum(np.abs(U)**2 * np.outer(N,1+N))
        anomalous = np.sum(U*U[inv][:,inv]*np.outer(M.conj(),M))
        close(linear+anomalous,var(number(U)))
        assert abs(anomalous) <= linear + 2.e-10
        if U is H:
            assert anomalous.real >= -2.e-10
    lhs = np.sqrt(max(0.,var(Q).real))
    y = [np.sqrt(max(0.,var(number(U)).real)) for U in [H,R]]
    z = [np.sqrt(np.sum(np.abs(S)**2*np.outer(v,v))/2.) for v in [N,1+N]]
    zcoef = np.block([[S,0*I],[0*I,0*I]])/2
    zdcoef = np.block([[0*I,0*I],[0*I,S.conj()]])/2
    close(2*np.sum(zdcoef*(W@zcoef@W.T)),z[0]**2)
    close(2*np.sum(zcoef*(W@zdcoef@W.T)),z[1]**2)
    assert y[0]-y[1]-sum(z)-2.e-10 <= lhs <= sum(y)+sum(z)+2.e-10

def check_noise():
    for seed in range(24):
        checked(seed)
    print("Stress audit passed for 24 finite Gaussian systems, including pure squeezing.")

if __name__ == "__main__":
    check_noise()
