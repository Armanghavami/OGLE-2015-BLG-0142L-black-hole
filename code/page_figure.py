# Exact point-lens picture of OGLE-2015-BLG-0142 for the project page (docs/hero.png).
# Run from the code folder:  python3 page_figure.py
# Optional: the Gaia DR4 epoch photometry CSV described in data_head.py, to overlay the data points.
# Everything is computed from the paper's numbers:
#   t0 = HJD 2457371.2, tE = 196 d, u0 = 0.113 (Gaia fit, noise model iii)
#   piE = (N -0.05, E +0.03) (Poleski et al. 2021), thetaE = 2.73 mas (Gaia DR4)
#   2027 panel: 20,000 posterior samples of the heliocentric relative proper motion.
import numpy as np, json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import to_rgb
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u

import os
for f in fm.findSystemFonts():
    if 'Inter' in os.path.basename(f): fm.fontManager.addfont(f)
mpl.rcParams.update({'font.family':['Inter','DejaVu Sans'],'font.size':11})
GAIA_FILE='gaia_dr4_epoch_photometry_4042386316815947648.csv'
SAMPLES='../data/OGLE-2015-BLG-0142L_posterior_samples.csv'
OUT='../docs/'

BG='#191919'; TXT='#efefef'; MUT='#9c9c9c'; GRID='#2e2e2e'
C=['#338ced','#e76624','#00a888']          # epoch colours (dark-mode slots 1-3)

RA,DEC=269.148222,-33.939640
T0=2457371.2; TE=196.0; U0=0.113; PN,PE=-0.05,0.03; THE=2.73
ra,de=np.deg2rad(RA),np.deg2rad(DEC)
eN=np.array([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)]); eE=np.array([-np.sin(ra),np.cos(ra),0])
def sunproj(jd):
    t=Time(jd,format='jd',scale='tdb'); e=get_body_barycentric('earth',t); s=get_body_barycentric('sun',t)
    v=(s-e).xyz.to(u.au).value.T
    return np.c_[v@eN,v@eE]
_S=sunproj(np.array([T0-1,T0,T0+1])); S0=_S[1]; DS=(_S[2]-_S[0])/2
def dsun(t): t=np.atleast_1d(t); return sunproj(t)-S0-np.outer(t-T0,DS)
pi=np.hypot(PN,PE); emu=np.array([PN,PE])/pi; eperp=np.array([-emu[1],emu[0]])   # (N,E)
def uvec(t,par=True):
    """lens position relative to source, units of thetaE, components (N,E)"""
    t=np.atleast_1d(t); tau=(t-T0)/TE
    v=np.outer(tau,emu)+U0*eperp
    if par: v=v+pi*dsun(t)
    return v
def A(uu): return (uu*uu+2)/(uu*np.sqrt(uu*uu+4))

# ---- epochs
ep=[Time('2015-08-15').jd, T0, Time('2016-04-15').jd]
eplab=['2015 Aug 15','peak, 2015 Dec 14.7','2016 Apr 15']
# source relative to lens (N,E) in thetaE
bs=[-uvec(t)[0] for t in ep]

# ---- ray tracing on the image plane (point lens, exact lens equation beta = theta - theta/|theta|^2)
RHO=0.04          # drawn source radius in thetaE (~100x the estimated true size)
L=2.05; NPIX=2200
g=np.linspace(-L,L,NPIX); X,Y=np.meshgrid(g,g)     # X = east (plotted to the left), Y = north
r2=X*X+Y*Y; r2[r2==0]=1e-12
BE=X-X/r2; BN=Y-Y/r2
def ld(r): # linear limb darkening, u=0.6
    m=r<1; out=np.zeros_like(r); out[m]=1-0.6*(1-np.sqrt(1-r[m]**2)); return out
layers=[]; check=[]
pix=(g[1]-g[0])**2
for b in bs:
    rr=np.hypot(BE-b[1],BN-b[0])/RHO
    I=ld(rr); layers.append(I)
    # magnification check: lensed flux / unlensed flux on the same pixel grid
    rs=np.hypot(X-b[1],Y-b[0])/RHO; I0=ld(rs)
    check.append((I.sum()/I0.sum(), float(A(np.hypot(*b)))))

# ---- Gaia photometry as magnification (same conversion as paper Fig. 1)
HAVE_GAIA=os.path.exists(GAIA_FILE); fs=fb=None
if HAVE_GAIA:
    Lc=np.genfromtxt(GAIA_FILE,delimiter=',',names=True)
    m=np.isfinite(Lc['g_flux'])&(Lc['g_flux']>0)
    tg=Lc['g_obs_time'][m]+2455197.5; fg=Lc['g_flux'][m]; eg=np.sqrt(Lc['g_flux_error'][m]**2+(0.01*fg)**2)
    Ag=A(np.hypot(*uvec(tg).T)); Xd=np.c_[Ag,np.ones_like(Ag)]/eg[:,None]
    fs,fb=np.linalg.lstsq(Xd,fg/eg,rcond=None)[0]     # source and blend flux, model fixed
    Aobs=(fg-fb)/fs; eA=eg/fs

# ---- posterior samples, 2027.5
P=np.loadtxt(SAMPLES,delimiter=',',skiprows=1)
muN=P[:,6]; muE=P[:,7]
dt=Time('2027-07-02').jyear-Time(T0,format='jd').jyear
dN=muN*dt; dE=muE*dt; sep=np.hypot(dN,dE); pa=np.degrees(np.arctan2(dE,dN))%360
q=lambda x:np.percentile(x,[16,50,84])

# =================== figure
fig=plt.figure(figsize=(15,8.2),facecolor=BG)
ax=fig.add_axes([0.035,0.13,0.47,0.77]); ax.set_facecolor(BG)
ext=[-L*THE,L*THE,-L*THE,L*THE]    # array columns run east-increasing; axis inverted below
rgb=np.zeros((NPIX,NPIX,3)); alpha=np.zeros((NPIX,NPIX))
for I,c in zip(layers,C):
    a=np.clip(I,0,1); col=np.array(to_rgb(c))
    rgb=rgb*(1-a[...,None])+col*a[...,None]*(0.55+0.45*a[...,None]); alpha=np.maximum(alpha,a)
ax.imshow(np.dstack([rgb,alpha]),extent=ext,origin='lower',interpolation='bilinear',zorder=4)
# Einstein ring
th=np.linspace(0,2*np.pi,400)
ax.plot(THE*np.cos(th),THE*np.sin(th),ls=(0,(4,4)),color=MUT,lw=1.0,zorder=2)
ax.text(-THE*0.70,THE*0.76,'Einstein ring\n$\\theta_E$ = 2.73 mas',color=MUT,fontsize=10,ha='left',va='bottom')
# source track (relative to lens) and image tracks
tt=np.linspace(T0-330,T0+330,1500)
U=uvec(tt); Bsrc=-U                               # (N,E)
ax.plot(Bsrc[:,1]*THE,Bsrc[:,0]*THE,color=TXT,lw=1.2,zorder=3,alpha=0.9)
Ul=uvec(tt,par=False)
ax.plot(-Ul[:,1]*THE,-Ul[:,0]*THE,color=MUT,lw=0.8,ls=(0,(1.5,2.5)),zorder=3)
bm=np.hypot(Bsrc[:,0],Bsrc[:,1]); bh=Bsrc/bm[:,None]
for sgn in (1,-1):
    r=(bm+sgn*np.sqrt(bm*bm+4))/2
    ax.plot(bh[:,1]*r*THE,bh[:,0]*r*THE,color=TXT,lw=0.6,alpha=0.18,zorder=3)
# arrow for direction of source motion
k=1100; ax.annotate('',xy=(Bsrc[k+25,1]*THE,Bsrc[k+25,0]*THE),xytext=(Bsrc[k,1]*THE,Bsrc[k,0]*THE),
    arrowprops=dict(arrowstyle='-|>',color=TXT,lw=1.2),zorder=5)
# true (unlensed) source positions
for b,c,lab in zip(bs,C,eplab):
    ax.add_patch(plt.Circle((b[1]*THE,b[0]*THE),RHO*THE,fill=False,ec=c,lw=1.0,ls=(0,(2,2)),zorder=5))
# lens
ax.plot(0,0,'o',ms=7,mfc='#000000',mec=TXT,mew=1.2,zorder=6)
ax.text(0.18,-0.38,'lens',color=TXT,fontsize=10,ha='left')
# labels for epochs (direct)
side=['L','L','R']   # display side of each label
for b,c,lab,(Aa,Ap),sd in zip(bs,C,eplab,check,side):
    x,y=b[1]*THE,b[0]*THE
    if sd=='L': ax.text(x-0.35,y,f'{lab}\nA = {Ap:.2f}',color=c,fontsize=10,ha='left',va='center')
    else: ax.text(x+0.35,y,f'{lab}\nA = {Ap:.2f}',color=c,fontsize=10,ha='right',va='center')
ax.set_xlim(L*THE,-L*THE); ax.set_ylim(-L*THE,L*THE); ax.set_aspect('equal')
for s in ax.spines.values(): s.set_color(GRID)
ax.tick_params(colors=MUT,labelsize=9)
ax.set_xlabel('east  (mas, relative to the lens)',color=MUT,fontsize=10); ax.set_ylabel('north  (mas)',color=MUT,fontsize=10)
ax.set_title('What the lens did to the source star, to scale',color=TXT,fontsize=14,loc='left',pad=10)
ax.text(0.0,-0.075,'Coloured arcs: the two images of the source, from the exact point-lens equation. White line: source path with the published parallax\n(seen from Earth); dotted: without parallax; faint grey: paths of the two images. Dashed circles: true source position. The source disc is drawn\nabout 100 times larger than its estimated size (about 1 microarcsecond); all other distances are to scale. North up, east left.',
        transform=ax.transAxes,color=MUT,fontsize=8.6,va='top')

# ---- light curve
a2=fig.add_axes([0.585,0.585,0.395,0.315]); a2.set_facecolor(BG)
tl=np.linspace(T0-500,T0+500,2000)
jy=lambda t:Time(t,format='jd').jyear
if HAVE_GAIA: a2.errorbar(jy(tg),Aobs,eA,fmt='o',ms=3.2,color=MUT,ecolor=MUT,elinewidth=0.7,alpha=0.85,zorder=2,label='Gaia DR4 photometry')
a2.plot(jy(tl),A(np.hypot(*uvec(tl).T)),color=TXT,lw=1.6,zorder=3,label='model with published parallax')
a2.plot(jy(tl),A(np.hypot(*uvec(tl,par=False).T)),color=MUT,lw=1.0,ls=(0,(4,3)),zorder=3,label='no parallax')
for t,c in zip(ep,C):
    a2.plot(jy(t),A(np.hypot(*uvec(t)[0])),'o',ms=8,mfc=c,mec=BG,mew=1.5,zorder=5)
a2.set_yscale('log'); a2.set_yticks([1,2,5,10]); a2.set_yticklabels(['1','2','5','10'])
a2.set_xlim(jy(T0-500),jy(T0+500))
for s in a2.spines.values(): s.set_color(GRID)
a2.tick_params(colors=MUT,labelsize=9); a2.grid(color=GRID,lw=0.6)
a2.set_ylabel('magnification',color=MUT,fontsize=10)
a2.set_title('Brightening seen by Gaia (timescale 196 days)',color=TXT,fontsize=12,loc='left',pad=8)
lg=a2.legend(frameon=False,fontsize=8.5,loc='upper right',labelcolor=MUT)

# ---- 2027 panel
a3=fig.add_axes([0.585,0.13,0.395,0.33]); a3.set_facecolor(BG)
H,xe,ye=np.histogram2d(dE,dN,bins=140,range=[[-120,120],[-120,60]])
cm=mpl.colors.LinearSegmentedColormap.from_list('b',[BG,'#123a66','#2470c6','#7fb6f2','#e8f2ff'])
a3.imshow(np.sqrt(H.T),extent=[xe[0],xe[-1],ye[0],ye[-1]],origin='lower',cmap=cm,aspect='equal',interpolation='bilinear')
a3.set_xlim(120,-120); a3.set_ylim(-120,60)
for R,lab in ((55.3,'VLT 8 m'),(11.6,'ELT 39 m')):
    a3.add_patch(plt.Circle((0,0),R,fill=False,ec=MUT,lw=0.9,ls=(0,(3,3))))
a3.text(-40,42,'8 m',color=MUT,fontsize=8.5,ha='left')
a3.text(-9,9,'ELT',color=MUT,fontsize=8.5,ha='left')
s16,s50,s84=q(sep); p16,p50,p84=q(pa)
mE=s50*np.sin(np.radians(p50)); mN=s50*np.cos(np.radians(p50))
a3.annotate('',xy=(mE,mN),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color=C[1],lw=1.6))
a3.plot(0,0,'*',ms=11,color='#ffd36b',mec=BG,zorder=5)
a3.text(14,3,'source',color=TXT,fontsize=9,ha='right',va='bottom')
a3.annotate(f'lens, mid-2027\n{s50:.0f} mas at {p50:.0f}°\n(68 %: {s16:.0f}–{s84:.0f} mas, {p16:.0f}–{p84:.0f}°)',xy=(mE,mN),xytext=(-62,-62),color=C[1],fontsize=9.5,ha='left',va='center',arrowprops=dict(arrowstyle='-',color=C[1],lw=0.8))
for s in a3.spines.values(): s.set_color(GRID)
a3.tick_params(colors=MUT,labelsize=9)
a3.set_xlabel('east (mas)',color=MUT,fontsize=10); a3.set_ylabel('north (mas)',color=MUT,fontsize=10)
a3.set_title('Where to look: lens position in mid-2027',color=TXT,fontsize=12,loc='left',pad=8)
a3.text(0.0,-0.19,'Blue cloud: 20,000 posterior samples of the heliocentric relative\nproper motion, projected to 2027 July 2. Dashed circles: diffraction\nlimit at 2.2 µm for an 8 m telescope and for the 39 m ELT.',transform=a3.transAxes,color=MUT,fontsize=8.6,ha='left',va='top')

fig.text(0.035,0.955,'OGLE-2015-BLG-0142L  ·  candidate isolated black hole  ·  P(black hole) ≈ 0.88, mass ≈ 8 (5–11) M$_\\odot$',color=TXT,fontsize=15.5,fontweight='semibold')
os.makedirs(OUT,exist_ok=True)
for out,dpi in (('hero.png',150),('hero_2x.png',220)):
    fig.savefig(OUT+out,dpi=dpi,facecolor=BG)
info=dict(check_raytraced_vs_pointsource_magnification=check,fs=fs,fb=fb,sep=list(map(float,q(sep))),pa=list(map(float,q(pa))),dt=dt,
          umin=float(np.min(np.hypot(*uvec(np.linspace(T0-30,T0+30,6001)).T))))
json.dump(info,open('page_figure_check.json','w'),indent=1); print(json.dumps(info,indent=1))
