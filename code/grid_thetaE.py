import numpy as np, json
import prior3 as P3
exec(open('cases.py').read())
c=0.73*np.sqrt(3); LONG=(0.19,c*1.30,c*1.30*3.03); SHORT='mix'; CORE=c*1.29
out={}
for lab,thk in (('core only',CORE),('long-event mixture (tE 40-400 d)',LONG),('short-event mixture (tE<40 d, fiducial)',SHORT),('no thetaE',None)):
    res=[]
    for nm,kw in cases:
        r=P3.run(thk=thk,**kw); res.append(dict(model=nm,PBH=r['bh'],Pstar=r['star'],PNS=r['ns'],PWD=r['wd'],M=r['M'],D=r['D'],BF=r['BF'],PM3=r['PM3']))
    f=res[0]; a=[x['PBH'] for x in res[1:]]; bf=[x['BF'] for x in res[1:]]
    print('%-36s P(BH) %.3f MS %.3f WD %.3f NS %.3f | BF %.1f (alt %.1f-%.1f) | M %.1f (%.1f-%.1f) D %.1f (%.1f-%.1f) P(M>3) %.2f | alt P(BH) %.2f-%.2f'%(lab,f['PBH'],f['Pstar'],f['PWD'],f['PNS'],f['BF'],min(bf),max(bf),f['M'][1],f['M'][0],f['M'][2],f['D'][1],f['D'][0],f['D'][2],f['PM3'],min(a),max(a)))
    out[lab]=res
json.dump(out,open('grid_thetaE.json','w'),indent=1)
r=P3.run(thk=LONG,samples=20000); np.save('samples_longevent.npy',r['samples'])
