# black-hole natal kick sensitivity (explicit velocities) + class prior probabilities (rate x tE x blend limit only)
import numpy as np, json, sys
from scipy.special import i0e
import mc_rate as MC
kinds=('core','mix',None); out={}
for dlab,dens in (('axisymmetric bulge',MC.dens_orig),('27 deg bar',MC.dens_bar)):
    for kick in (0.,50.,100.):
        acc={kk:np.zeros(4) for kk in kinds}; pri=np.zeros(4); lpi=np.zeros(4); sq={kk:0. for kk in kinds}
        for ch in range(20):
            S=MC.sample(2_000_000,dens,'vel',bhkick=kick)
            MG=np.interp(S['M'],[0.08,0.2,0.4,0.6,0.8,1.0],[15.5,12.0,9.6,7.9,6.0,4.6]); bright=(S['cls']==0)&(MG+5*np.log10(S['D']*100)+1.5<21.0)
            prior=S['w']*np.exp(-0.5*((S['tE']-MC.TE0)/MC.STE)**2)*(~bright)
            Lp=np.exp(-(S['pe']-MC.PIE)**2/(2*0.02**2))*i0e(S['pe']*MC.PIE/0.02**2)
            pri+=np.bincount(S['cls'],prior,minlength=4); lpi+=np.bincount(S['cls'],prior*Lp,minlength=4)
            for kk in kinds:
                L=prior*Lp*MC.Lth(S['th'],kk); acc[kk]+=np.bincount(S['cls'],L,minlength=4); sq[kk]+=np.sum(L**2)
        res=dict(prior=(pri/pri.sum()).round(4).tolist(),after_piE=(lpi/lpi.sum()).round(4).tolist())
        for kk in kinds: res[str(kk)]=(acc[kk]/acc[kk].sum()).round(4).tolist(); res[str(kk)+'_neff']=round(acc[kk].sum()**2/sq[kk])
        out['%s, BH kick %d km/s'%(dlab,kick)]=res
        print('%-18s BH kick %3d | prior (MS,WD,NS,BH) %s | after piE %s | P(BH): core %.3f mix %.3f none %.3f (neff %d/%d/%d)'%(dlab,kick,np.round(res['prior'],4),np.round(res['after_piE'],3),res['core'][3],res['mix'][3],res['None'][3],res['core_neff'],res['mix_neff'],res['None_neff']),flush=True)
json.dump(out,open('mc_kicks.json','w'),indent=1)
