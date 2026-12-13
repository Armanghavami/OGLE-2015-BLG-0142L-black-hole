# Download the Gaia DR3 sky used as the background of the black-hole pictures (public Gaia archive, anonymous TAP).
#   allsky.csv : every star with G < 8.5            mid.csv : 8.5 <= G < 10.5, whole sky
#   rand.csv   : a 1.5 M random sample of G >= 13 stars (summed, smoothed light of the faint sky far from the sightline)
#   tiles/b_<tile>.csv : every star with G < 13 within ~24 degrees of the lens
#   tiles/g_<tile>.csv : summed flux and colour of all G >= 13 stars per HEALPix level-9 cell (0.11 deg) near the lens
# Gaia source_id encodes the HEALPix level-12 nested index: level-n index = source_id // (2**35 * 4**(12-n)).
import numpy as np, healpy as hp, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import tap, sky
RA0,DEC0=269.14822,-33.93964
Q={'allsky.csv':"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE phot_g_mean_mag < 8.5",
   'mid.csv':"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE phot_g_mean_mag >= 8.5 AND phot_g_mean_mag < 10.5",
   'rand.csv':"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE random_index < 1500000 AND phot_g_mean_mag >= 13"}
def whole_sky():
    for out,q in Q.items():
        if not os.path.exists(out): tap.asyncq(q,out)
def tiles(radius_deg=24.0):
    os.makedirs('tiles',exist_ok=True)
    T=hp.query_disc(16,sky.radec2vec(RA0,DEC0),np.radians(radius_deg),inclusive=True,nest=True); S=2**35*4**8
    def one(c):
        a,b=int(c)*S,(int(c)+1)*S-1
        for kind,q in (('b',f"SELECT ra, dec, phot_g_mean_mag AS g, bp_rp FROM gaiadr3.gaia_source WHERE source_id BETWEEN {a} AND {b} AND phot_g_mean_mag<13"),
                       ('g',f"SELECT source_id/{2**35*4**3} AS hp9, COUNT(*) AS n, SUM(POWER(10.0,-0.4*phot_g_mean_mag)) AS f, SUM(POWER(10.0,-0.4*phot_g_mean_mag)*bp_rp) AS fc FROM gaiadr3.gaia_source WHERE source_id BETWEEN {a} AND {b} AND phot_g_mean_mag>=13 GROUP BY hp9")):
            out=f'tiles/{kind}_{c}.csv'
            for k in range(3):
                if os.path.exists(out): break
                try: open(out,'w').write(tap.sync(q))
                except Exception: time.sleep(5)
    with ThreadPoolExecutor(4) as ex: list(ex.map(one,T))
if __name__=='__main__':
    whole_sky()
    if 'nolens' not in sys.argv: tiles()
