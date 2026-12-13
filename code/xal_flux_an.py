import pickle, numpy as np
from scipy.special import i0e
d=pickle.load(open('xal_flux.pkl','rb')); W=d['W']; R=d['rows']
PIE,SP=0.0583,0.02
cls=np.array([r['cls'] for r in R]); b=np.array([r['binary'] for r in R]); pf=np.array([r['pief'] for r in R]); dchi=np.array([r['dchi'] for r in R]); pt=np.array([r['pe_true'] for r in R])
# 2-D kernel on the fitted vector vs published vector (N,E)
pN=np.array([r['piN'] for r in R]); pE=np.array([r['piE'] for r in R])
Kvec=np.exp(-((pN+0.05)**2+(pE-0.03)**2)/(2*SP**2))
Krice=np.exp(-(pf-PIE)**2/(2*SP**2))*i0e(pf*PIE/SP**2)
win=np.abs(pf-PIE)<0.02
print('classes:',{k:int((cls==k).sum()) for k in W}, 'prior weights',{k:round(v/sum(W.values()),3) for k,v in W.items()})
print('single-source fits: median |dchi| %.1f, 95%% %.1f'%(np.median(dchi[~b]),np.percentile(dchi[~b],95)))
for thr in (10,25,50):
    clean=dchi<thr
    print('\n-- residual threshold dchi2 < %d (fit minus truth) --'%thr)
    print('%-6s %8s | single: P(|piE| in 0.038-0.078) | binary: visible residual, P(window & clean), P(window & clean & true piE>0.10)'%('class','N'))
    for k in ('star','wd','ns','bh'):
        s=(cls==k)&~b; bb=(cls==k)&b
        print('%-6s %8d | %.3f | %.3f  %.3f  %.4f'%(k,s.sum(),np.mean(win[s]&clean[s]),np.mean(~clean[bb]),np.mean(win[bb]&clean[bb]),np.mean(win[bb]&clean[bb]&(pt[bb]>0.10))))
    for fb in (0.0,0.5,1.0):
        Lc={k:W[k]*((1-fb)*np.mean((Krice*clean)[(cls==k)&~b])+fb*np.mean((Krice*clean)[(cls==k)&b])) for k in W}
        Lv={k:W[k]*((1-fb)*np.mean((Kvec*clean)[(cls==k)&~b])+fb*np.mean((Kvec*clean)[(cls==k)&b])) for k in W}
        t=sum(Lc.values()); tv=sum(Lv.values())
        print('binary fraction %.1f: P(BH) %.3f (MS %.3f WD %.3f NS %.3f) | using the full parallax vector: P(BH) %.3f'%(fb,Lc['bh']/t,Lc['star']/t,Lc['wd']/t,Lc['ns']/t,Lv['bh']/tv))
