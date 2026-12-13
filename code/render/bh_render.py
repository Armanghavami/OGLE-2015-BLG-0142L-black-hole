# Steppenwolf (OGLE-2015-BLG-0142L) seen by a camera hovering at r0 Schwarzschild radii, looking along our own sightline
# to the lens. Background: the real sky in that direction from Gaia DR3 (stars G<13 plus the summed light of all
# fainter stars down to G~21 on 0.11-degree pixels). Light bending: exact Schwarzschild null geodesics.
import numpy as np, pandas as pd, sys, time, pickle
import schw, sky, post
from PIL import Image
RA0,DEC0=269.14822,-33.93964           # the lens position (ICRS)
r0=float(sys.argv[1]) if len(sys.argv)>1 else 30.0
W=int(sys.argv[2]) if len(sys.argv)>2 else 2560; HFOV=float(sys.argv[4]) if len(sys.argv)>4 else 44.0; SS=int(sys.argv[3]) if len(sys.argv)>3 else 3
H=W*9//16
CH=float(sys.argv[5]) if len(sys.argv)>5 else 24.5; CN=int(sys.argv[6]) if len(sys.argv)>6 else 3400   # half-width (deg) and size of the detailed central map
fr=sky.frame(RA0,DEC0); x,y,z=fr
t0=time.time()
C=sky.load_central(); A=pd.read_csv('allsky.csv')
G=sky.load_glow()
cen=sky.Gnomonic(fr,CH,CN); cen.splat(sky.radec2vec(C.ra.values,C.dec.values),sky.star_rgb_flux(C.g.values,C.bp_rp.values)); cen.add_glow(G)
M=pd.read_csv('mid.csv'); R=pd.read_csv('rand.csv')
out=sky.Equirect(fr,4096)
for T in (A,M): out.splat(sky.radec2vec(T.ra.values,T.dec.values),sky.star_rgb_flux(T.g.values,T.bp_rp.values))
out.add_glow_sample(R[R.g>=10.5],weight=1811709771/1500000)
print('env',round(time.time()-t0),'s', len(C),'stars', len(G),'glow px',flush=True)
psic,pg,dp=schw.table(r0,6000); ok=np.array([d is not None for d in dp]); pg=pg[ok]; dp=np.array([d for d in dp if d is not None],float)
print('shadow radius deg',np.degrees(psic),flush=True)
f=(W/2)/np.tan(np.radians(HFOV/2))
img=np.zeros((H,W,3),np.float32)
cosmax=np.cos(np.radians(CH-0.2)); cosb=np.cos(np.radians(CH-3.0))
for j0 in range(0,H,40):
    jj=np.arange(j0,min(j0+40,H)); acc=np.zeros((len(jj),W,3))
    for sy in range(SS):
        for sx in range(SS):
            X=(np.arange(W)[None,:]+(sx+0.5)/SS-W/2)/f; Y=(H/2-(jj[:,None]+(sy+0.5)/SS))/f
            X=np.broadcast_to(X,(len(jj),W)).ravel(); Y=np.broadcast_to(Y,(len(jj),W)).ravel()
            d=X[:,None]*x+Y[:,None]*y+z; d/=np.linalg.norm(d,axis=1,keepdims=True)
            cz=np.clip(d@z,-1,1); psi=np.arccos(cz)
            e=d-cz[:,None]*z; e/=np.maximum(np.linalg.norm(e,axis=1,keepdims=True),1e-15)
            cap=psi<=psic
            thf=np.pi-np.interp(psi,pg,dp)
            n=np.cos(thf)[:,None]*z+np.sin(thf)[:,None]*e
            nz=n@z; inc=nz>cosmax
            rad=out.sample(n)
            wc=np.clip((nz[inc]-cosmax)/(cosb-cosmax),0,1)[:,None]      # blend zone 21.5-24.3 deg
            rad[inc]=wc*cen.sample(n[inc])+(1-wc)*rad[inc]; rad[cap]=0
            acc+=rad.reshape(len(jj),W,3)
    img[jj]=acc/SS**2
print('trace',round(time.time()-t0),'s',flush=True)
np.save(f'bh_lin_r{int(r0)}_f{int(HFOV)}.npy',img)
