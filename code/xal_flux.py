"""Xallarap test in flux space on real observation dates (idealised binary population).
Epochs: OGLE EWS 2014-2015 points (119, own error bars) + the 2015 OGLE cadence repeated in 2016 (the decline season) + the 57 Gaia
epochs. Lenses of each class are drawn from the Galactic Monte Carlo (weighted by event rate, tE = 200 +- 10 d, Gaia thetaE mixture and
the blend limit, NOT by the parallax). Each lens is simulated twice: single source, and source with a companion (Moe & Di Stefano 2017
solar-type statistics). Light curves A(u) with u0 = 0.11, unblended source, Gaussian noise from the error bars, are fitted with a pure-parallax
point-lens model (t0, tE, u0, piE_N, piE_E + linear source/blend fluxes per data set). Output per draw: fitted piE vector, fitted tE, u0,
chi2 of the fit minus chi2 of the true model (residual signal left by the companion)."""
import numpy as np, sys, pickle
from scipy.optimize import least_squares
from scipy.special import i0e
exec(open('data_head.py').read())   # public OGLE and Gaia light curves (see README): to,fo,efo / tg,fg,eg, DSF(t), mag(), lin()
import mc_rate as MC
from concurrent.futures import ProcessPoolExecutor
# real-data fluxes for the published solution (sets the source flux levels)
p_pub=np.array([2457370.8,200.,0.11,-0.05,0.03])
cO=lin(mag(p_pub,to,Do),fo,efo); cG=lin(mag(p_pub,tg,Dg),fg,eg)
FsO=cO[0]+cO[1]; FsG=cG[0]+cG[1]          # unblended: all baseline flux is source flux
s15=(to>2457040)&(to<2457340); t16=to[s15]+365.25; e16=efo[s15]
T=[np.r_[to,t16],tg]; E=[np.r_[efo,e16]*np.r_[np.ones(len(to)),np.ones(len(t16))],eg]; F0=[FsO,FsG]
# convert OGLE errors to the simulated flux level (relative errors x source flux)
E[0]=np.r_[efo/fo,e16/fo[s15]]*FsO; E[1]=eg/fg*FsG
DD=[DSF(T[0]),DSF(T[1])]
ra,dec=np.deg2rad(RA),np.deg2rad(DEC)
def kepler_xy(P,e,tp,inc,Om,om,tt):
    M=2*np.pi*(tt-tp)/P; Ea=M.copy()
    for _ in range(30): Ea=Ea-(Ea-e*np.sin(Ea)-M)/(1-e*np.cos(Ea))
    X=np.cos(Ea)-e; Y=np.sqrt(1-e*e)*np.sin(Ea)
    A=np.cos(om)*np.cos(Om)-np.sin(om)*np.sin(Om)*np.cos(inc); B=np.cos(om)*np.sin(Om)+np.sin(om)*np.cos(Om)*np.cos(inc)
    Fm=-np.sin(om)*np.cos(Om)-np.cos(om)*np.sin(Om)*np.cos(inc); G=-np.sin(om)*np.sin(Om)+np.cos(om)*np.cos(Om)*np.cos(inc)
    return np.c_[A*X+Fm*Y,B*X+G*Y]
def u_true(p,xs,k):
    t0,tE,u0,pN,pE=p; t=T[k]; D=DD[k]; tau=(t-t0)/tE; dt=pN*D[:,0]+pE*D[:,1]; db=pN*D[:,1]-pE*D[:,0]
    pie=np.hypot(pN,pE); 
    # source orbital offset (N,E in thetaE units) rotated into the (along, perpendicular) frame of the trajectory
    if xs is not None and pie>0:
        mN,mE=pN/pie,pE/pie; xa=xs[k][:,0]*mN+xs[k][:,1]*mE; xp=xs[k][:,0]*(-mE)+xs[k][:,1]*mN
    elif xs is not None:
        xa,xp=xs[k][:,0],xs[k][:,1]
    else: xa=xp=0.
    return np.hypot(tau+dt+xa,u0+db+xp)
def Amp(u): return (u*u+2)/(u*np.sqrt(u*u+4))
def resid(p,F,xs=None):
    out=[]
    for k in (0,1):
        A=Amp(u_true(p,xs,k)); X=np.c_[A,np.ones_like(A)]/E[k][:,None]; c,*_=np.linalg.lstsq(X,F[k]/E[k],rcond=None); out.append((F[k]-np.c_[A,np.ones_like(A)]@c)/E[k])
    return np.concatenate(out)
def one(args):
    th,pe,tE,seed,binary=args; rng=np.random.default_rng(seed)
    phi=rng.uniform(0,2*np.pi); u0=0.11*rng.choice([-1,1]); ptrue=np.array([2457370.8,tE,u0,pe*np.cos(phi),pe*np.sin(phi)])
    xs=None; info={}
    if binary:
        Pd=10**rng.normal(4.8,2.3); q=rng.uniform(0.1,1.0); e=rng.uniform(0,0.8); a=(Pd/365.25)**(2/3)*(1+q)**(1/3); a_s=a*q/(1+q); xi=a_s/(th*8.0)
        info=dict(P=Pd,q=q,e=e,xi=xi)
        if Pd<3e6 and xi>1e-5:
            el=(rng.uniform(0,Pd),np.arccos(rng.uniform(-1,1)),rng.uniform(0,2*np.pi),rng.uniform(0,2*np.pi))
            ref=kepler_xy(Pd,e,el[0],el[1],el[2],el[3],np.array([2457370.8-1,2457370.8,2457370.8+1])); x0=ref[1]; vx=(ref[2]-ref[0])/2
            xs=[xi*(kepler_xy(Pd,e,*el,T[k])-x0-np.outer(T[k]-2457370.8,vx)) for k in (0,1)]
    F=[]
    for k in (0,1):
        A=Amp(u_true(ptrue,xs,k)); F.append(F0[k]*A+rng.normal(0,1,len(A))*E[k])
    chi_true=np.sum(resid(ptrue,F,xs)**2)
    best=None
    for st in (ptrue[[0,1,2,3,4]],np.r_[ptrue[:3],-0.05,0.03],np.r_[ptrue[0],ptrue[1],-ptrue[2],ptrue[3],ptrue[4]],np.r_[ptrue[:2],-ptrue[2],-0.05,0.03],np.r_[ptrue[:3],0.,0.],np.r_[ptrue[:2],-ptrue[2],0.,0.],np.r_[ptrue[:3],0.1,-0.1]):
        try:
            r=least_squares(resid,st,args=(F,),x_scale=[3,10,0.01,0.02,0.02],bounds=([2457300,50,-1,-3,-3],[2457450,2000,1,3,3]),max_nfev=3000)
        except Exception: continue
        if best is None or r.cost<best.cost: best=r
    x=best.x; chi_fit=2*best.cost
    return dict(binary=binary,th=th,pe_true=pe,tE_true=tE,piN=x[3],piE=x[4],pief=np.hypot(x[3],x[4]),tEf=x[1],u0f=x[2],dchi=chi_fit-chi_true,**info)
if __name__=='__main__':
    nper=int(sys.argv[1]) if len(sys.argv)>1 else 300
    rng=np.random.default_rng(21)
    S=MC.sample(3_000_000,MC.dens_orig,'iso')
    MG=np.interp(S['M'],[0.08,0.2,0.4,0.6,0.8,1.0],[15.5,12.0,9.6,7.9,6.0,4.6]); bright=(S['cls']==0)&(MG+5*np.log10(S['D']*100)+1.5<21.0)
    w=S['w']*np.exp(-0.5*((S['tE']-200)/10)**2)*MC.Lth(S['th'],'mix')*(~bright)
    jobs=[]; W={}
    for c,name in enumerate(('star','wd','ns','bh')):
        wc=np.where(S['cls']==c,w,0); W[name]=float(wc.sum()); idx=rng.choice(len(w),nper,p=wc/wc.sum())
        for j,i in enumerate(idx):
            for b in (False,True): jobs.append((name,(S['th'][i],S['pe'][i],S['tE'][i],int(rng.integers(1<<31)),b)))
    with ProcessPoolExecutor(3) as ex: R=list(ex.map(one,[a for _,a in jobs],chunksize=8))
    out=dict(W=W,rows=[dict(cls=n,**r) for (n,_),r in zip(jobs,R)])
    pickle.dump(out,open('xal_flux.pkl','wb')); print('done',len(R))
