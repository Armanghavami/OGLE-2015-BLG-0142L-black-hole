# 2027 lens-source separation and position angle with the geocentric -> heliocentric proper-motion conversion
import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel; from astropy.time import Time; import astropy.units as u
c=SkyCoord(l=356.886*u.deg,b=-4.564*u.deg,frame='galactic').icrs; a,d=c.ra.rad,c.dec.rad
print('RA %.5f Dec %.5f'%(c.ra.deg,c.dec.deg))
t0=Time(2457370.8,format='jd',scale='tdb')
_,vE=get_body_barycentric_posvel('earth',t0); _,vS=get_body_barycentric_posvel('sun',t0)
v=(vE.xyz-vS.xyz).to(u.AU/u.yr).value
eE=np.array([-np.sin(a),np.cos(a),0.]); eN=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
vN,vEa=v@eN,v@eE; print('Earth velocity projected on sky at t0: N %.3f E %.3f AU/yr (|v| %.2f)'%(vN,vEa,np.hypot(vN,vEa)))
FN='OGLE-2015-BLG-0142L_posterior_samples.csv'
S=np.loadtxt(FN,delimiter=',',skiprows=1)
rng=np.random.default_rng(5); n=len(S)
pv=np.c_[rng.normal(-0.05,0.02,n),rng.normal(0.03,0.02,n)]          # (N,E) direction draws from the published components
uhat=pv/np.linalg.norm(pv,axis=1)[:,None]
th,pie,mug=S[:,2],S[:,3],S[:,4]
mu_geo=mug[:,None]*uhat; prel=th*pie
mu_hel=mu_geo+prel[:,None]*np.array([vN,vEa])[None,:]
dt=2027.5-(2015+349/365.25)
for lab,m in (('geocentric',mu_geo),('heliocentric',mu_hel)):
    mm=np.linalg.norm(m,axis=1); pa=np.degrees(np.arctan2(m[:,1],m[:,0]))%360; sep=mm*dt
    print('%-36s mu %.2f (%.2f-%.2f) mas/yr  PA %.0f (%.0f-%.0f) deg  sep(2027.5) %.0f (%.0f-%.0f) mas'%(lab,np.median(mm),*np.percentile(mm,[16,84]),np.median(pa),*np.percentile(pa,[16,84]),np.median(sep),*np.percentile(sep,[16,84])))
cls=S[:,5]
for k,nm in enumerate(('star','white dwarf','neutron star','black hole')):
    m=cls==k
    if m.sum()>50:
        mm=np.linalg.norm(mu_hel[m],axis=1); pa=np.degrees(np.arctan2(mu_hel[m,1],mu_hel[m,0]))%360
        print('  %-12s n %5d  sep %.0f (%.0f-%.0f) mas  PA %.0f (%.0f-%.0f)'%(nm,m.sum(),np.median(mm*dt),*np.percentile(mm*dt,[16,84]),np.median(pa),*np.percentile(pa,[16,84])))
# central-value check
pc=np.array([-0.05,0.03]); uc=pc/np.linalg.norm(pc); muc=2.73/(200/365.25)*uc+2.73*np.linalg.norm(pc)*np.array([vN,vEa])
print('central values: mu_geo %.2f -> mu_hel %.2f mas/yr, PA %.0f'%(2.73/(200/365.25),np.linalg.norm(muc),np.degrees(np.arctan2(muc[1],muc[0]))%360))
np.save('mu_hel.npy',mu_hel)
if S.shape[1]==6:   # append the heliocentric components to the samples file (as released)
    hdr=open(FN).readline().strip()+',mu_hel_N_mas_per_yr,mu_hel_E_mas_per_yr'
    np.savetxt(FN,np.c_[S,mu_hel],delimiter=',',header=hdr,comments='',fmt=['%.4f','%.4f','%.4f','%.5f','%.4f','%d','%.4f','%.4f'])
