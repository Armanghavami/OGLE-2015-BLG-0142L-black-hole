import numpy as np, json
import prior3 as P3, prior2 as P2
exec(open('cases.py').read())
CORE=0.73*np.sqrt(3)*1.29
print('core width %.3f'%CORE)
# prior class probabilities in the grid model: event rate x tE likelihood x blend limit, no thetaE or piE information
def priors(**kw):
    dens=P2.dens(); tEs=np.linspace(170,230,25)/365.25; wts=np.exp(-0.5*((tEs*365.25-200)/10)**2); rate=0
    for tE,wt in zip(tEs,wts):
        mu=P3.th/tE; rate=rate+wt*dens*P2.Dg**2*P3.th*mu*np.exp(-0.5*(mu/4.5)**2)*mu*P3.th/tE**2
    C=P3.comps(**kw); pr={c:(rate*v).sum() for c,v in C.items()}; t=sum(pr.values()); 
    Lp=P2.L_pie(0.02); ap={c:(rate*v*Lp).sum() for c,v in C.items()}; ta=sum(ap.values())
    return {c:pr[c]/t for c in pr},{c:ap[c]/ta for c in ap}
pr,ap=priors(); print('grid prior (rate x tE x blend limit):',{k:round(v,4) for k,v in pr.items()}); print('after piE only:',{k:round(v,4) for k,v in ap.items()})
out=dict(prior=pr,after_piE=ap,rows=[])
for thk,lab in ((CORE,'core only'),('mix','core + tail (fiducial)'),(None,'no thetaE')):
    res=[]
    for nm,kw in cases:
        r=P3.run(thk=thk,**kw); res.append(dict(model=nm,PBH=r['bh'],Pstar=r['star'],PNS=r['ns'],PWD=r['wd'],M=r['M'],D=r['D'],BF=r['BF'],PM3=r['PM3']))
    a=[x['PBH'] for x in res[1:]]; f=res[0]
    print('%-24s P(BH) %.3f MS %.3f WD %.3f NS %.3f | BF %.1f | M %.1f (%.1f-%.1f) D %.1f | P(M>3) %.2f | alternatives P(BH) %.2f-%.2f'%(lab,f['PBH'],f['Pstar'],f['PWD'],f['PNS'],f['BF'],f['M'][1],f['M'][0],f['M'][2],f['D'][1],f['PM3'],min(a),max(a)))
    out['rows'].append(dict(lik=lab,res=res))
# per-class marginal likelihood ratios (how much each piece of data moves each class)
json.dump(out,open('grid_steps.json','w'),indent=1)
