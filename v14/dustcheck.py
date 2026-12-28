"""Independent finite checks for the expanding dust construction.

Run with Python, NumPy and SciPy. These tests use H = A_* = K = m = 1.
They exercise representative profiles and endpoint tests, not the continuum proof.
"""
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta

def integrate(fn, endpoint):
    return quad(fn, 0.0, endpoint, epsabs=2.0e-14, epsrel=1.0e-12, limit=160)[0]

def age(x, s):
    # y = v^2 removes the root at the bang.
    return integrate(lambda v: 2*v**2/math.sqrt(2 + s*v*v + v**6), math.sqrt(x))

def moment(x, s):
    return integrate(lambda v: 2*v**4/(2 + s*v*v + v**6)**1.5, math.sqrt(x))

def scale(t, s):
    return brentq(lambda x: age(x, s) - t, 0.0, 4.0*math.exp(t), xtol=2e-14, rtol=2e-14)

def profile(u, B, alpha):
    """s and r s' on u=r/b, with B=K b^2."""
    if u >= 0.5:
        return 0.0, 0.0
    z = 4*u*u / (1-4*u*u)
    g = (5 - 2*z*(1+z))*math.exp(-z)
    ugprime = (4*z**4-18*z*z-14*z)*math.exp(-z)
    w = alpha*u*u*g
    u_wprime = alpha*u*u*(2*g + ugprime)
    f = (2+w)/(1+w)**2
    df = -(3+w)/(1+w)**3
    return -alpha*g*f/B, -alpha*(ugprime*f+g*df*u_wprime)/B

def main():
    times = (0.004, 0.1, 1.0, 4.0)
    grid = np.linspace(0.0, 1.0, 12001)
    radii = (0.01, 0.12, 0.237, 0.355, 0.414, 0.461, 0.498, 0.8)
    horizon = integrate(lambda v: 2/math.sqrt(2+v**6), np.inf)
    predicted = beta(1/6, 1/3)/(3*2**(1/3))
    assert abs(horizon-predicted) < 2e-12
    for t in times:
        assert abs(scale(t,0) / (2**(1/3)*math.sinh(1.5*t)**(2/3))-1) < 5e-12

    mass_count = radial_count = 0
    max_dr_error = 0.0
    for B in (0.001, 0.1, 1.0, 16.0, 1000.0):
        sigma = 0.5/max(B,1.0)
        for sign in (-1,1):
            alpha = sign * min(B,1.0)/200
            sgrid, dsgrid = np.asarray([profile(u,B,alpha) for u in grid]).T
            assert np.max(np.abs(sgrid)) < sigma and np.max(np.abs(dsgrid)) < 0.5
            scaled_mass = integrate(lambda u: 3*u*u/math.sqrt(1+B*u*u*profile(u,B,alpha)[0]),1.0)
            assert abs(scaled_mass-1) < 2e-12
            mass_count += 1
            for t in times:
                flat = scale(t,0)
                s0 = profile(0,B,alpha)[0]
                # Centre density contrast has the sign of alpha.
                assert sign*((flat/scale(t,s0))**3-1) > 0
                for u in radii:
                    s, rsprime = profile(u,B,alpha)
                    x = scale(t,s)
                    q = 0.5*math.sqrt(2/x+x*x+s)*moment(x,s)/x
                    radial = x*(1+rsprime*q)
                    def areal(y):
                        return y * scale(t, profile(y,B,alpha)[0])
                    h = 1.0e-5
                    diff = (areal(u-2*h)-8*areal(u-h)+8*areal(u+h)-areal(u+2*h))/(12*h)
                    max_dr_error = max(max_dr_error, abs(diff/radial-1))
                    assert 0 < q < 0.5 and 0.5 < radial/x < 1.5
                    lower = flat*math.exp(-sigma)/(2*math.sqrt(1+B*sigma))
                    assert min(x,radial/math.sqrt(1+B*u*u*s)) >= lower
                    radial_count += 1
    assert max_dr_error < 1e-7

    shell_count = 0
    for s in (-2.9,-1,0,0.5,2,8):
        q_inf = moment(np.inf,s)/2
        xs = np.geomspace(1e-4,1e4,101)
        ys = np.array([moment(x,s) for x in xs])
        a = xs/np.sqrt(2/xs+xs**2+s)
        assert np.all(np.diff(ys/(2*a)) > 0) and ys[-1]/(2*a[-1]) < q_inf
        for early in (-0.1,0,0.15):
            for late in (-0.1,0,0.15):
                # early = -rH T', late = 1 + rs' q_inf - rH T'
                slope = (late-1-early)/q_inf
                vals = a + 0.5*slope*ys + early
                assert (np.min(vals)>0) == (early>=0 and late>=0)
                shell_count += 1

    print('Dust model, H=A_*=K=m=1')
    print('Conformal distance by quadrature and beta function: %.9f' % horizon)
    print('%d signed profiles confirmed on %d radial samples each.' % (mass_count,len(grid)))
    print('Rest mass ratios within 2e-12 of 1 for every profile.')
    print('%d shell derivative and speed comparisons, relative derivative errors < 1e-7.' % radial_count)
    print('%d endpoint cases, including both critical equalities, checked on 101 scales.' % shell_count)

if __name__ == '__main__':
    main()
