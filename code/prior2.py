"""Galactic-model posterior for the lens of OGLE-2015-BLG-0142 (fully specified, see paper appendix)."""
import numpy as np, json, sys
from scipy.special import i0e
k=8.144                       # mas / Msun
R0=8.2; DS=8.0                # kpc
l,b=np.deg2rad(356.886),np.deg2rad(-4.564)   # from RA 269.14822, Dec -33.93964
PIE_OBS=np.hypot(-0.05,0.03)  # Poleski et al. 2021
TE=210.0/365.25               # yr, Gaia-only fit with published parallax
TH_OBS=2.73                   # mas, Gaia DR4
G_BASE=19.05
lM=np.linspace(np.log(0.08),np.log(60),900); M=np.exp(lM); DL=np.linspace(0.2,7.9,700)
Mg,Dg=np.meshgrid(M,DL,indexing='ij'); pirel=1/Dg-1/DS
th=np.sqrt(k*Mg*pirel); pe=np.sqrt(pirel/(k*Mg)); mu=th/TE
x=R0-Dg*np.cos(b)*np.cos(l); y=Dg*np.cos(b)*np.sin(l); z=Dg*np.sin(b)
DM=5*np.log10(Dg*100)
MG_star=np.interp(Mg,[0.08,0.2,0.4,0.6,0.8,1.0],[15.5,12.0,9.6,7.9,6.0,4.6])
def dens(hR=2.6,hz=0.3,bar=4.0):
    R=np.hypot(x,y); disk=np.exp(-R/hR)*np.exp(-np.abs(z)/hz)
    rb=np.sqrt(x**2+y**2+(z/0.4)**2); return disk+bar*np.exp(-rb/0.7)
def L_pie(sp):   # |piE| likelihood: 2-D Gaussian (sd sp per component) marginalised over direction (Rice)
    r=PIE_OBS; return np.exp(-(pe-r)**2/(2*sp**2))*i0e(pe*r/sp**2)
def run(sth=1.26,sp=0.02,fwd=0.10,fns=0.01,fbh=0.003,bhmu=7.8,bhsig=0.35,AG=1.5,Glim=21.0,hR=2.6,bar=4.0,smu=4.5,flat=False,sp_marg=False,samples=0):
    Lth=np.ones_like(th) if sth is None else np.exp(-0.5*((th-TH_OBS)/sth)**2)
    if sp_marg:
        sps=np.exp(np.linspace(np.log(0.005),np.log(0.05),25)); Lp=np.mean([L_pie(s) for s in sps],axis=0)
    else: Lp=L_pie(sp)
    L=Lth*Lp
    fmu=mu*np.exp(-0.5*(mu/smu)**2)
    rate=dens(hR=hR,bar=bar)*Dg**2*th**2*mu*fmu
    pM=np.where(M<0.5,(M/0.5)**-0.3,(M/0.5)**-1.3); pM=np.where(M>1.0,0,pM); tot=np.trapezoid(pM,lM)
    g=lambda m_,s_: np.exp(-0.5*((lM-np.log(m_))/s_)**2)
    wd=g(0.6,0.15); wd*=fwd*tot/np.trapezoid(wd,lM); ns=g(1.35,0.07); ns*=fns*tot/np.trapezoid(ns,lM)
    bh=g(bhmu,bhsig); bh*=fbh*tot/np.trapezoid(bh,lM)
    dark=(MG_star+DM+AG)>=Glim
    if flat:
        P=L*rate; Pm=P.sum(1); Pm/=Pm.sum(); return dict(PM3=Pm[M>3].sum(),M50=np.interp(0.5,np.cumsum(Pm),M))
    comp={'star':pM[:,None]*dark,'wd':wd[:,None]+0*Dg,'ns':ns[:,None]+0*Dg,'bh':bh[:,None]+0*Dg}
    post={c:(L*rate*v).sum() for c,v in comp.items()}; prior={c:(rate*v).sum() for c,v in comp.items()}
    tp=sum(post.values()); out={c:post[c]/tp for c in post}
    out['BF']=(post['bh']/prior['bh'])/((post['star']+post['wd']+post['ns'])/(prior['star']+prior['wd']+prior['ns']))
    P=sum(L*rate*v for v in comp.values()); Pm=P.sum(1); Pm/=Pm.sum(); cm=np.cumsum(Pm)
    out['PM3']=Pm[M>3].sum(); out['M']=[float(np.interp(q,cm,M)) for q in (0.16,0.5,0.84)]
    Pd=P.sum(0); Pd/=Pd.sum(); cd=np.cumsum(Pd); out['D']=[float(np.interp(q,cd,DL)) for q in (0.16,0.5,0.84)]
    if samples:
        rng=np.random.default_rng(0); pf=(P/P.sum()).ravel(); idx=rng.choice(pf.size,samples,p=pf)
        i,j=np.unravel_index(idx,P.shape); cls=np.argmax(np.stack([(comp[c]*np.ones_like(P))[i,j]*L[i,j]*rate[i,j] for c in ('star','wd','ns','bh')]),0)
        out['samples']=np.c_[M[i],DL[j],th[i,j],pe[i,j],mu[i,j],cls]
    return out
if __name__=='__main__':
    print('== Data-only mass (flat prior in log M, kinematic+density weight kept) and fiducial model vs assumed errors')
    print('%-10s %-26s %7s %7s %7s %7s %18s %16s'%('sig_thE','parallax error','P(BH)','P(star)','P(NS)','P(M>3)','M 16/50/84','BF'))
    rows=[]
    for sth,lab in ((0.73,'0.73 cat.'),(1.26,'1.26 (x1.7)'),(2.5,'2.5 (x3.4)'),(None,'none')):
        for sp,spl,mg in ((0.01,'0.01',False),(0.02,'0.02',False),(0.03,'0.03',False),(0.05,'0.05',False),(None,'log-uniform 0.005-0.05',True)):
            r=run(sth=sth,sp=sp if sp else 0.02,sp_marg=mg)
            rows.append(dict(sth=lab,sp=spl,**{k_:(v if not isinstance(v,np.ndarray) else None) for k_,v in r.items()}))
            print('%-10s %-26s %7.3f %7.3f %7.3f %7.3f %18s %16.1f'%(lab,spl,r['bh'],r['star'],r['ns'],r['PM3'],'%.1f/%.1f/%.1f'%tuple(r['M']),r['BF']))
    json.dump(rows,open('prior2_grid.json','w'),indent=1)

def export_grid(sth=2.5,sp=0.02,fname='post_new.pkl'):
    import pickle
    Lth=np.exp(-0.5*((th-TH_OBS)/sth)**2); L=Lth*L_pie(sp)
    fmu=mu*np.exp(-0.5*(mu/4.5)**2); rate=dens()*Dg**2*th**2*mu*fmu
    pM=np.where(M<0.5,(M/0.5)**-0.3,(M/0.5)**-1.3); pM=np.where(M>1.0,0,pM); tot=np.trapezoid(pM,lM)
    g=lambda m_,s_: np.exp(-0.5*((lM-np.log(m_))/s_)**2)
    wd=g(0.6,0.15); wd*=0.10*tot/np.trapezoid(wd,lM); ns=g(1.35,0.07); ns*=0.01*tot/np.trapezoid(ns,lM); bh=g(7.8,0.35); bh*=0.003*tot/np.trapezoid(bh,lM)
    dark=(MG_star+DM+1.5)>=21.0
    P=L*rate*(pM[:,None]*dark+wd[:,None]+ns[:,None]+bh[:,None])
    pickle.dump(dict(M=M,DL=DL,P=P,L=L,lum_ok=dark|(Mg>1.0)&False),open(fname,'wb'))
