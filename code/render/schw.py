import numpy as np
from scipy.integrate import quad
BC=np.sqrt(27)/2       # critical impact parameter in units of r_s
def turning(b):
    c=1/b**2; q=c-2/27; th=np.arccos(np.clip(-27*q/2,-1,1))
    r=[1/3+2/3*np.cos(th/3-2*np.pi*k/3) for k in range(3)]
    r=[x for x in r if 0<x<2/3+1e-12]; return min(r) if r else None
def dphi(psi,r0):
    """azimuth swept by a light ray leaving a static observer at radius r0 (units r_s) at angle psi from the direction
    to the hole, until it reaches infinity; None if the ray falls in. Exact Schwarzschild null geodesic."""
    u0=1/r0; b=r0*np.sin(psi)/np.sqrt(1-u0)
    F=lambda u: 1/b**2-u*u*(1-u)
    I0=quad(lambda u: 1/np.sqrt(max(F(u),1e-300)),0,u0,limit=200)[0] if psi!=np.pi else 0.0
    if psi>=np.pi/2: return I0
    if b<=BC: return None
    up=turning(b)
    G=lambda u: up+u-up*up-up*u-u*u
    Ip=quad(lambda t: 2*np.sqrt(up)/np.sqrt(max(G(up*(1-t*t)),1e-300)),0,1,limit=400)[0]
    return 2*Ip-I0
def table(r0,n=6000):
    psic=np.arcsin(BC*np.sqrt(1-1/r0)/r0)
    a=psic+np.geomspace(1e-11,np.pi/2-psic,n)
    bgrid=np.concatenate([a,np.linspace(np.pi/2,np.pi,n//3)[1:]])
    d=np.array([dphi(p,r0) for p in bgrid])
    return psic,bgrid,d
