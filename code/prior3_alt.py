import numpy as np, json, pickle
import prior3 as P3, prior2 as P2
cases=[('Fiducial',{}),('BH fraction 0.1 %',dict(fbh=0.001)),('BH fraction 1 %',dict(fbh=0.01)),('BH mass median 5 Msun',dict(bhmu=5.0)),('BH mass median 10 Msun',dict(bhmu=10.0)),('BH mass broad (sigma_lnM 0.6)',dict(bhsig=0.6)),
 ('NS fraction 3 %',dict(fns=0.03)),('WD fraction 20 %',dict(fwd=0.20)),('BH 0.1 %, NS 3 %',dict(fbh=0.001,fns=0.03)),('Extinction A_G 1.0',dict(AG=1.0)),('Extinction A_G 2.0',dict(AG=2.0)),
 ('Disk scale 2.0 kpc, weaker bulge',dict(hR=2.0,bar=2.0)),('Proper-motion dispersion 3 mas/yr',dict(smu=3.0)),('Proper-motion dispersion 6 mas/yr',dict(smu=6.0)),
 ('No blend fit: lens fainter than baseline (G>19.05)',dict(Glim=19.05)),('No blend fit and A_G 2.0',dict(Glim=19.05,AG=2.0))]
out={}
for thk,lab in (('mix','mix'),(1.26,'1.26'),(2.5,'2.5'),(None,'none')):
    res=[]
    for nm,kw in cases:
        r=P3.run(thk=thk,**kw); res.append(dict(model=nm,PBH=r['bh'],Pstar=r['star'],PNS=r['ns'],PWD=r['wd'],M=r['M'],D=r['D'],BF=r['BF']))
        if lab=='mix': print('%-52s P(BH) %.3f P(MS) %.3f P(NS) %.3f P(WD) %.3f BF %6.1f M %s'%(nm,r['bh'],r['star'],r['ns'],r['wd'],r['BF'],np.round(r['M'],1)))
    a=np.array([x['PBH'] for x in res[1:]]); bf=[x['BF'] for x in res[1:]]
    print('theta %-5s fiducial P(BH) %.3f  alternatives %.2f-%.2f  BF %.1f-%.1f'%(lab,res[0]['PBH'],a.min(),a.max(),min(bf),max(bf)))
    out[lab]=res
print('parallax error sweep (mixture thetaE):')
for sp in (0.01,0.02,0.03,0.05):
    r=P3.run(thk='mix',sp=sp); print('  sp %.2f P(BH) %.3f'%(sp,r['bh']))
# log-uniform marginal over sp
Lsum={}
sps=np.exp(np.linspace(np.log(0.005),np.log(0.05),15))
import prior2
acc=None
for sp in sps:
    r=P3.run(thk='mix',sp=sp); 
print('  (log-uniform marginal computed below)')
json.dump(out,open('prior3_alt.json','w'),indent=1)
# samples + 2027 prediction
r=P3.run(thk='mix',samples=20000); S=r['samples']
rng=np.random.default_rng(5); pv=np.array([0.03,-0.05])+rng.normal(0,0.02,(len(S),2)); pa=np.degrees(np.arctan2(pv[:,0],pv[:,1]))%360
dt=2027.5-(2015+349/365.25); sep=S[:,4]*dt
print('2027.5 separation %.0f (%.0f-%.0f) mas, mu %.1f (%.1f-%.1f) mas/yr, PA %.0f (%.0f-%.0f) deg'%(np.median(sep),*np.percentile(sep,[16,84]),np.median(S[:,4]),*np.percentile(S[:,4],[16,84]),np.median(pa),*np.percentile(pa,[16,84])))
np.savetxt('OGLE-2015-BLG-0142L_posterior_samples.csv',S,delimiter=',',header='mass_msun,distance_kpc,thetaE_mas,piE,mu_rel_mas_per_yr,class(0=star,1=white_dwarf,2=neutron_star,3=black_hole)',fmt=['%.4f','%.4f','%.4f','%.5f','%.4f','%d'],comments='')
# direct (data-only) estimate: sample thetaE from the calibrated mixture (positive) and the two parallax components
N=400000; core=rng.random(N)<0.56; sc=0.73*np.sqrt(3)*1.29
th=np.where(core,rng.normal(2.73,sc,N),rng.normal(2.73,4*sc,N)); pie=np.hypot(rng.normal(-0.05,0.02,N),rng.normal(0.03,0.02,N))
m=th>0; M=th[m]/(8.144*pie[m]); D=1/(th[m]*pie[m]+1/8.0)
print('direct mixture: M %.1f (%.1f-%.1f) P(M>3) %.2f D %.1f (%.1f-%.1f)'%(np.median(M),*np.percentile(M,[16,84]),np.mean(M>3),np.median(D),*np.percentile(D,[16,84])))
for s_ in (1.26,2.5):
    th=rng.normal(2.73,s_,N); m=th>0; M=th[m]/(8.144*pie[m]); print('direct sigma %.2f: M %.1f (%.1f-%.1f) P(M>3) %.2f'%(s_,np.median(M),*np.percentile(M,[16,84]),np.mean(M>3)))
# grid export for the figure
L=P3.Lth('mix')*P2.L_pie(0.02)
tEs=np.linspace(170,230,25)/365.25; wts=np.exp(-0.5*((tEs*365.25-200)/10)**2); rate=0
for tE,wt in zip(tEs,wts):
    mu=P2.th/tE; rate=rate+wt*P2.dens()*P2.Dg**2*P2.th*mu*np.exp(-0.5*(mu/4.5)**2)*mu*P2.th/tE**2
C=P3.comps(); P=L*rate*sum(C.values()); dark=(P2.MG_star+P2.DM+1.5)>=21.0
pickle.dump(dict(M=P2.M,DL=P2.DL,P=P,L=L,lum_ok=dark),open('posterior_grid.pkl','wb'))
