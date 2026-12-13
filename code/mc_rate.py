"""Independent Monte-Carlo check of the event-rate posterior: simulate lenses (position, mass, class, velocity), weight by
event rate thetaE*mu (density*D^2 enters through the sampling), then by the likelihoods of the observed tE, |piE| and thetaE."""
import numpy as np, json, sys
from scipy.special import i0e
k=8.144; R0=8.2; DS=8.0; l,b=np.deg2rad(356.886),np.deg2rad(-4.564)
PIE=np.hypot(-0.05,0.03); TE0,STE=200.,10.; TH=2.73
MUS=np.array([-7.80,-1.48])                   # source proper motion (l*, b), Gaia DR4, mas/yr
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
Dgrid=np.linspace(0.2,7.9,4000)
def xyz(D): return R0-D*np.cos(b)*np.cos(l), D*np.cos(b)*np.sin(l), D*np.sin(b)
def dens_orig(D,hR=2.6):
    x,y,z=xyz(D); R=np.hypot(x,y); disk=np.exp(-R/hR)*np.exp(-np.abs(z)/0.3); bul=4*np.exp(-np.sqrt(x**2+y**2+(z/0.4)**2)/0.7); return disk,bul
def dens_bar(D,ang=27.,hR=2.6):
    x,y,z=xyz(D); R=np.hypot(x,y); disk=np.exp(-R/hR)*np.exp(-np.abs(z)/0.3)
    a=np.deg2rad(ang); xp=-x*np.cos(a)+y*np.sin(a); yp=x*np.sin(a)+y*np.cos(a)   # bar major axis 27 deg from Sun-GC line, near end at l>0
    A=13.8/(1.58*0.62*0.43*8*np.pi); bul=A*np.exp(-np.sqrt((xp/1.58)**2+(yp/0.62)**2+(z/0.43)**2)); return disk,bul
def sample(N,dens,kin,fwd=0.10,fns=0.01,fbh=0.003,bhkick=50.):
    disk,bul=dens(Dgrid); w=(disk+bul)*Dgrid**2; cdf=np.cumsum(w); cdf/=cdf[-1]
    D=np.interp(rng.random(N),cdf,Dgrid); dk,bu=dens(D); isdisk=rng.random(N)<dk/(dk+bu)
    # class by number; stellar mass function dN/dlnM ∝ M^-0.3 (M<0.5), M^-1.3 (0.5-1.0)
    lg=np.linspace(np.log(0.08),np.log(1.0),2000); m=np.exp(lg); pm=np.where(m<0.5,(m/0.5)**-0.3,(m/0.5)**-1.3); c=np.cumsum(pm); c/=c[-1]
    u=rng.random(N); cls=np.zeros(N,int); cls[u<fwd+fns+fbh]=3; cls[u<fwd+fns]=2; cls[u<fwd]=1
    M=np.exp(np.interp(rng.random(N),c,lg))
    M[cls==1]=np.exp(rng.normal(np.log(0.6),0.15,(cls==1).sum())); M[cls==2]=np.exp(rng.normal(np.log(1.35),0.07,(cls==2).sum())); M[cls==3]=np.exp(rng.normal(np.log(7.8),0.35,(cls==3).sum()))
    pirel=1/D-1/DS; th=np.sqrt(k*M*pirel); pe=np.sqrt(pirel/(k*M))
    if kin=='iso':        # same assumption as the grid calculation: relative proper-motion vector 2-D Gaussian, sd 4.5 mas/yr per axis
        mu=np.hypot(rng.normal(0,4.5,N),rng.normal(0,4.5,N))
    else:                 # explicit 3-D velocities: disk (flat rotation 235 km/s, dispersions 35/25/20 km/s, NS kicks added) or bulge (no net rotation along this sightline, 110 km/s); Sun (11.1, 12.24+235, 7.25)
        vc=235.; x,y,z=xyz(D); R=np.hypot(x,y)
        vx=np.where(isdisk, vc*(-y/R), 0.)        # flat rotation; at the Sun (R0,0) this is +y, towards l = 90 deg
        vy=np.where(isdisk, vc*(x/R), 0.)
        sd=np.where(isdisk,30.,110.)
        vx=vx+rng.normal(0,1,N)*sd; vy=vy+rng.normal(0,1,N)*np.where(isdisk,25.,110.); vz=rng.normal(0,1,N)*np.where(isdisk,20.,100.)
        kick=np.where(cls==2,200.,np.where(cls==3,bhkick,0.))*np.where(isdisk,1,1)
        if kick.any():
            v=rng.normal(0,1,(N,3)); v/=np.linalg.norm(v,axis=1)[:,None]; sp=kick*np.sqrt(rng.chisquare(3,N)/3)
            vx=vx+v[:,0]*sp; vy=vy+v[:,1]*sp; vz=vz+v[:,2]*sp
        vsun=np.array([-11.1, vc+12.24, 7.25])   # Galactocentric frame: x towards Sun from GC, so U (towards GC) is -x
        rel=np.c_[vx,vy,vz]-vsun
        el=np.array([np.sin(l),np.cos(l),0.])     # unit vector of increasing l; line of sight n = (-cos b cos l, cos b sin l, sin b)
        eb=np.array([np.sin(b)*np.cos(l),-np.sin(b)*np.sin(l),np.cos(b)])
        mul=rel@el/(4.74*D); mub=rel@eb/(4.74*D)
        mu=np.hypot(mul-MUS[0],mub-MUS[1])
    tE=th/np.maximum(mu,1e-6)*365.25
    w=th*mu
    return dict(D=D,M=M,cls=cls,th=th,pe=pe,mu=mu,tE=tE,w=w,isdisk=isdisk)
def Lth(th,kind):
    if kind is None: return np.ones_like(th)
    if kind=='core': sc=0.73*np.sqrt(3)*1.29; return np.exp(-0.5*((th-TH)/sc)**2)/sc
    if kind=='mix':
        sc=0.73*np.sqrt(3)*1.29; so=4*sc; return 0.56*np.exp(-0.5*((th-TH)/sc)**2)/sc+0.44*np.exp(-0.5*((th-TH)/so)**2)/so
    return np.exp(-0.5*((th-TH)/kind)**2)/kind
def post(S,kind,sp=0.02):
    L=S['w']*np.exp(-0.5*((S['tE']-TE0)/STE)**2)*np.exp(-(S['pe']-PIE)**2/(2*sp**2))*i0e(S['pe']*PIE/sp**2)*Lth(S['th'],kind)
    # luminous main-sequence lenses brighter than the blend limit are excluded, as in the grid model
    MG=np.interp(S['M'],[0.08,0.2,0.4,0.6,0.8,1.0],[15.5,12.0,9.6,7.9,6.0,4.6]); bright=(S['cls']==0)&(MG+5*np.log10(S['D']*100)+1.5<21.0)
    L=np.where(bright,0,L); tot=L.sum()
    return {n:float(L[S['cls']==i].sum()/tot) for i,n in enumerate(('star','wd','ns','bh'))}, float(np.sum(L>0)), float((L.sum())**2/np.sum(L**2))
if __name__=='__main__':
    kinds=('mix',1.26,2.5,None); out={}
    for lab,dens,kin in (('same assumptions as grid',dens_orig,'iso'),('isotropic mu, 27 deg bar',dens_bar,'iso'),('explicit velocities + source PM, axisymmetric bulge',dens_orig,'vel'),('explicit velocities + source PM, 27 deg bar',dens_bar,'vel')):
        acc={kk:np.zeros(4) for kk in kinds}; sq={kk:0. for kk in kinds}
        for chunk in range(int(sys.argv[2]) if len(sys.argv)>2 else 30):
            S=sample(2_000_000,dens,kin)
            MG=np.interp(S['M'],[0.08,0.2,0.4,0.6,0.8,1.0],[15.5,12.0,9.6,7.9,6.0,4.6]); bright=(S['cls']==0)&(MG+5*np.log10(S['D']*100)+1.5<21.0)
            base=S['w']*np.exp(-0.5*((S['tE']-TE0)/STE)**2)*np.exp(-(S['pe']-PIE)**2/(2*0.02**2))*i0e(S['pe']*PIE/0.02**2)*(~bright)
            for kk in kinds:
                L=base*Lth(S['th'],kk); acc[kk]+=np.bincount(S['cls'],L,minlength=4); sq[kk]+=np.sum(L**2)
        res={}
        for kk in kinds:
            t=acc[kk].sum(); res[str(kk)]=dict(zip(('star','wd','ns','bh'),(acc[kk]/t).round(4).tolist())); res[str(kk)]['neff']=round(t**2/sq[kk])
        out[lab]=res; print(lab); [print('   thetaE %-5s P(BH) %.3f  P(MS) %.3f  P(NS) %.3f  P(WD) %.3f   eff. samples %d'%(kk,r['bh'],r['star'],r['ns'],r['wd'],r['neff'])) for kk,r in res.items()]
    json.dump(out,open('mc_rate.json','w'),indent=1)
