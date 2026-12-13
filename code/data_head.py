"""Public light curves used by xal_flux.py to set the simulated observation dates, the noise and the source flux level.
They are not distributed with this code; download them yourself:
  OGLE: phot.dat of OGLE-2015-BLG-0142 from the OGLE Early Warning System (2015 events). Columns: HJD, I, sigma_I, ...
        We used the 119 points with 2456900 < HJD < 2457335 (the 2014 and 2015 seasons up to early November 2015).
  Gaia: Gaia DR4 G-band epoch photometry of source 4042386316815947648, saved as CSV with columns
        g_obs_time (days since J2010.0 = JD 2455197.5), g_flux, g_flux_error.
Set the file names below if yours differ."""
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
OGLE_FILE='phot.dat'; GAIA_FILE='gaia_dr4_epoch_photometry_4042386316815947648.csv'
RA,DEC=269.148222,-33.939640
o=np.loadtxt(OGLE_FILE,usecols=(0,1,2))
if o[:,0].max()<1e5: o[:,0]+=2450000 if o[:,0].max()>5000 else 2457000   # accept HJD-2450000 or HJD-2457000
o=o[(o[:,0]>2456900)&(o[:,0]<2457335)]
to=o[:,0]; Io=o[:,1]; eo=o[:,2]; print('OGLE points used:',len(to))
fo=10**(-0.4*(Io-18)); efo=fo*0.4*np.log(10)*np.sqrt(eo**2+0.005**2)
g=np.genfromtxt(GAIA_FILE,delimiter=',',names=True)
m=np.isfinite(g['g_flux'])&(g['g_flux']>0); tg=g['g_obs_time'][m]+2455197.5; fg=g['g_flux'][m]; eg=np.sqrt(g['g_flux_error'][m]**2+(0.01*fg)**2)
# Sun position projected on the sky (N,E, AU), relative to its value and linear motion at t0 (geocentric parallax frame)
ra,de=np.deg2rad(RA),np.deg2rad(DEC)
eN=np.array([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)]); eE=np.array([-np.sin(ra),np.cos(ra),0])
def sunproj(jd):
    t=Time(jd,format='jd',scale='tdb'); e=get_body_barycentric('earth',t); s=get_body_barycentric('sun',t)
    v=(s-e).xyz.to(u.au).value.T
    return np.c_[v@eN,v@eE]
def make_ds(t0):
    tt=np.array([t0-1,t0,t0+1]); S=sunproj(tt); s0=S[1]; ds=(S[2]-S[0])/2
    def f(t): return sunproj(t)-s0-np.outer(t-t0,ds)
    return f
T0P=2457372.6; DSF=make_ds(T0P); Do=DSF(to); Dg=DSF(tg)
def mag(p,t,D):
    t0,tE,u0,pN,pE=p; tau=(t-t0)/tE; dt=pN*D[:,0]+pE*D[:,1]; db=pN*D[:,1]-pE*D[:,0]
    uu=np.hypot(tau+dt,u0+db); return (uu*uu+2)/(uu*np.sqrt(uu*uu+4))
def lin(A,f,e):
    X=np.c_[A,np.ones_like(A)]/e[:,None]; c,*_=np.linalg.lstsq(X,f/e,rcond=None); return c
