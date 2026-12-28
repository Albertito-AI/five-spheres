"""Finite Gaussian tensor checks for the ray and cancellation formulae.

The samples need not be transverse or on a grid. Finite samples are used only
in this oscillator check. A continuum variance requires a smooth spacetime test.
"""
import numpy as np

def test(seed, reflected):
    rng = np.random.default_rng(seed)
    e = np.eye(3)
    m = 6
    vec = 3*rng.normal(size=(m,3))
    vec = np.r_[vec,-vec]
    k = np.linalg.norm(vec,axis=1)
    s = vec / k[:,None]
    inv = (np.arange(k.size)+m)%k.size
    N = np.tile(.2 + rng.random(m),2)
    M = np.tile(np.exp(2j*np.pi*rng.random(m)),2)*np.sqrt(N*(1+N))
    if seed%2:
        M *= np.tile(rng.random(m),2)
    tau = .73
    t = rng.uniform(.05,tau/2,size=13)
    x = rng.normal(size=(len(t),3))
    F = rng.normal(size=(len(t),3,3))
    F += F.transpose(0,2,1).copy()
    F -= np.einsum('s,ij->sij',np.trace(F,axis1=1,axis2=2)/3,e)
    F /= len(t)
    if reflected:
        t,x,F = np.r_[t,tau-t],np.r_[x,x],np.r_[F,-F]
        M = -np.sqrt(N*(1+N))*np.exp(1j*tau*k)
    identity = np.eye(k.size)
    B = np.diag(M) @ identity[inv]
    cov = np.block([[B,identity+np.diag(N)],[np.diag(N),B.conj()]])
    def close(a,b):
        np.testing.assert_allclose(a,b,atol=2.e-9,rtol=1.e-11)
    def contract(y,z):
        return np.einsum('api,aij,aqj->pq',y,F,z)
    wave = np.exp(1j*(x@vec.T-t[:,None]*k))
    phi = np.c_[wave,wave.conj()]/np.sqrt(2*np.tile(k,2))
    grad = phi[:,:,None]*(1j*np.r_[vec,-vec])
    direct = contract(grad,grad)
    plane = wave[:,:,None]*s
    H = np.sqrt(np.outer(k,k))*contract(plane.conj(),plane)
    S = -np.sqrt(np.outer(k,k))*contract(plane,plane)
    zero = np.zeros_like(H)
    Y = np.block([[zero,H.T],[H,zero]])/2
    close(direct,Y+np.block([[S,zero],[zero,S.conj()]])/2)
    normal = np.sum(abs(H)**2*np.outer(N,1+N))
    L = np.sum(H*H[inv][:,inv]*np.outer(M.conj(),M))
    close(normal+L,2*np.sum(Y*(cov@Y@cov.T)))
    assert abs(L)<=normal+2.e-9
    if reflected:
        expected = -np.sum(abs(H)**2*np.outer(abs(M),abs(M)))
        close(L,expected)
    return L.real<0

def test_tensor():
    for reflected in [False,True]:
        count=sum(test(seed,reflected) for seed in range(32))
        print("Signed tensor checks passed for 32 finite Gaussian systems. "
              f"Reflected={reflected}. Negative interference in {count}/32.")
        if reflected:
            assert count==32

if __name__ == '__main__':
    test_tensor()
