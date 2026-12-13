# sensitivity to the Gaia source proper motion (+-1 sigma in each Galactic component), explicit velocities, BH kick 50 km/s
import numpy as np
from scipy.special import i0e
import mc_rate as MC
base=MC.MUS.copy()
for dl,db in ((0,0),(0.4,0),(-0.4,0),(0,0.4),(0,-0.4)):
    MC.MUS=base+np.array([dl,db]); acc={k:np.zeros(4) for k in ('mix',None)}
    for ch in range(12):
        S=MC.sample(2_000_000,MC.dens_orig,'vel')
        MG=np.interp(S['M'],[0.08,0.2,0.4,0.6,0.8,1.0],[15.5,12.0,9.6,7.9,6.0,4.6]); bright=(S['cls']==0)&(MG+5*np.log10(S['D']*100)+1.5<21.0)
        L=S['w']*np.exp(-0.5*((S['tE']-200)/10)**2)*np.exp(-(S['pe']-MC.PIE)**2/(2*0.02**2))*i0e(S['pe']*MC.PIE/0.02**2)*(~bright)
        for k in acc: acc[k]+=np.bincount(S['cls'],L*MC.Lth(S['th'],k),minlength=4)
    print('source PM shift (l %+.1f, b %+.1f): P(BH) fiducial %.3f, no thetaE %.3f'%(dl,db,acc['mix'][3]/acc['mix'].sum(),acc[None][3]/acc[None].sum()),flush=True)
