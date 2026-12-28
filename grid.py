"""Finite grid calculation for the shifted covariance test. No simulated data."""
from math import pi
import numpy as np
# T=D=1, r=.5, L=1.25, z=-.75, e=(1,0,0).
# G_h={.375 e+[0,1/16)^3} intersect h Z^3. Q and its translate fit in B(.5).
def k(x,y,z):
    d=np.sqrt(x*x+y*y+z*z)
    return pi/12*(1+d)*np.maximum(.5-d,0)**2

def grid(n, quotient):
    h=1/(16*n)
    i,j,m=np.ogrid[1-n:n,1-n:n,1-n:n]
    w=(n-abs(i))*(n-abs(j))*(n-abs(m))
    dz=-.75+h
    def F(z):
        return sum(b*k(z+i*h+a*h+orbit,j*h,m*h) for a,b in enumerate([1,-4,6,-4,1],-2) for orbit in ((-1.25,0,1.25) if quotient else (0,)))
    centre=(n-1,n-1,n-1)
    mu=F(dz)[centre]/h**2
    if quotient: assert abs(mu-pi*(1.5-h)/12)<1e-10
    else: assert abs(mu)<1e-10
    var=(w*(F(0)**2+F(dz)*F(-dz))).sum()/n**6/h**4
    assert var >= 0
    return mu,var,var/h

if __name__=='__main__':
    print("n columns mean, variance, variance/h. Left cover, right periodic.")
    for n in [2,4,8,16,32,64]:
        print(n,*[" ".join(f"{x:.8g}" for x in grid(n,b)) for b in (False,True)])
