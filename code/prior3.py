"""Galactic-model posterior: tE marginalised, calibrated heavy-tailed thetaE likelihood.
Differential event rate (per source, per unit tE, ln M and D_L):
  dGamma/(dtE dlnM dD) ∝ n(D) D^2 * phi(M) * 2 thetaE * mu f(mu) * |dmu/dtE|,  mu = thetaE/tE, |dmu/dtE| = thetaE/tE^2
with n(D) the lens number density along the sightline, phi(M) = dN/dlnM, f(mu) the distribution of the
relative proper-motion *vector* (2-D isotropic Gaussian, sd smu per axis) so that the speed density is mu*exp(-mu^2/2smu^2)."""
import numpy as np, json
import prior2 as P2
from scipy.special import i0e
M,lM,DL,Mg,Dg,th,pe=P2.M,P2.lM,P2.DL,P2.Mg,P2.Dg,P2.th,P2.pe
TH_OBS=2.73; SIG_CAT=0.73; CHI=3.0
def Lth(kind):
    if kind is None: return np.ones_like(th)
    if isinstance(kind,tuple):   # (tail fraction, core sd, tail sd)
        fo,sc,so=kind; return (1-fo)*np.exp(-0.5*((th-TH_OBS)/sc)**2)/sc+fo*np.exp(-0.5*((th-TH_OBS)/so)**2)/so
    if kind=='mix':   # calibrated on 107 faint short Gaia DR4 events (intrinsic thetaE spread modelled): core x1.29 after chi2 scaling, 44% outliers 4x wider
        sc=SIG_CAT*np.sqrt(CHI)*1.29; so=sc*4.0; fo=0.44
        return (1-fo)*np.exp(-0.5*((th-TH_OBS)/sc)**2)/sc+fo*np.exp(-0.5*((th-TH_OBS)/so)**2)/so
    s=float(kind); return np.exp(-0.5*((th-TH_OBS)/s)**2)/s
def comps(fwd=0.10,fns=0.01,fbh=0.003,bhmu=7.8,bhsig=0.35,AG=1.5,Glim=21.0):
    pM=np.where(M<0.5,(M/0.5)**-0.3,(M/0.5)**-1.3); pM=np.where(M>1.0,0,pM); tot=np.trapezoid(pM,lM)
    g=lambda m_,s_: np.exp(-0.5*((lM-np.log(m_))/s_)**2)
    wd=g(0.6,0.15); wd*=fwd*tot/np.trapezoid(wd,lM); ns=g(1.35,0.07); ns*=fns*tot/np.trapezoid(ns,lM)
    bh=g(bhmu,bhsig); bh*=fbh*tot/np.trapezoid(bh,lM)
    dark=(P2.MG_star+P2.DM+AG)>=Glim
    return {'star':pM[:,None]*dark,'wd':wd[:,None]+0*Dg,'ns':ns[:,None]+0*Dg,'bh':bh[:,None]+0*Dg}
def run(thk='mix',sp=0.02,tE0=200.,stE=10.,smu=4.5,hR=2.6,bar=4.0,samples=0,**kw):
    L=Lth(thk)*P2.L_pie(sp)
    dens=P2.dens(hR=hR,bar=bar)
    tEs=np.linspace(tE0-3*stE,tE0+3*stE,25)/365.25 if stE>0 else np.array([tE0/365.25])
    wts=np.exp(-0.5*((tEs*365.25-tE0)/max(stE,1e-9))**2)
    rate=0
    for tE,wt in zip(tEs,wts):
        mu=th/tE; rate=rate+wt*dens*Dg**2*th*mu*np.exp(-0.5*(mu/smu)**2)*mu*th/tE**2   # 2 thetaE * mu*f(mu) * thetaE/tE^2 (constants dropped)
    C=comps(**kw)
    post={c:(L*rate*v).sum() for c,v in C.items()}; prior={c:(rate*v).sum() for c,v in C.items()}
    tp=sum(post.values()); out={c:post[c]/tp for c in post}
    out['BF']=(post['bh']/prior['bh'])/((post['star']+post['wd']+post['ns'])/(prior['star']+prior['wd']+prior['ns']))
    Pt=sum(L*rate*v for v in C.values()); Pm=Pt.sum(1); Pm/=Pm.sum(); cm=np.cumsum(Pm)
    out['PM3']=float(Pm[M>3].sum()); out['M']=[float(np.interp(q,cm,M)) for q in (0.16,0.5,0.84)]
    Pd=Pt.sum(0); Pd/=Pd.sum(); cd=np.cumsum(Pd); out['D']=[float(np.interp(q,cd,DL)) for q in (0.16,0.5,0.84)]
    if samples:
        rng=np.random.default_rng(0); pf=(Pt/Pt.sum()).ravel(); idx=rng.choice(pf.size,samples,p=pf)
        i,j=np.unravel_index(idx,Pt.shape)
        cls=np.argmax(np.stack([(C[c]*np.ones_like(Pt))[i,j] for c in ('star','wd','ns','bh')]),0)
        out['samples']=np.c_[M[i],DL[j],th[i,j],pe[i,j],th[i,j]/(tE0/365.25),cls]
    return out
if __name__=='__main__':
    rows=[]
    print('%-34s %6s %6s %6s %6s %6s %18s %7s'%('thetaE likelihood','P(BH)','P(MS)','P(NS)','P(WD)','P(M>3)','M 16/50/84','BF'))
    for thk,lab in ((0.73,'catalogue 0.73'),(1.26,'chi2-scaled 1.26'),(1.48,'chi2-scaled x Pucek 1.48'),('mix','calibrated mixture (fiducial)'),(2.5,'conservative 2.5'),(None,'no thetaE')):
        for stE in (0.,10.):
            r=run(thk=thk,stE=stE); rows.append(dict(lik=lab,stE=stE,**{k:v for k,v in r.items() if k!='samples'}))
            print('%-34s %6.3f %6.3f %6.3f %6.3f %6.3f %18s %7.1f  tE sd %g'%(lab,r['bh'],r['star'],r['ns'],r['wd'],r['PM3'],'%.1f/%.1f/%.1f'%tuple(r['M']),r['BF'],stE))
    json.dump(rows,open('prior3_main.json','w'),indent=1)
