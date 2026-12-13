# Pictures of the black hole: exact light bending in front of the real sky

These scripts make the two pictures on the [project page](https://armanghavami.github.io/OGLE-2015-BLG-0142L-black-hole/):
what an 8 solar-mass black hole in the direction of OGLE-2015-BLG-0142 would look like to a camera at rest
30 and 300 Schwarzschild radii away, looking along our line of sight.

* `fetch_sky.py` downloads the background from the public Gaia DR3 archive (about 180 MB of CSV; the near-lens tiles take roughly an hour).
* `schw.py` traces exact Schwarzschild light rays: for a ray leaving the camera at angle psi from the hole,
  b = r0 sin(psi) / sqrt(1 - rs/r0), (du/dphi)^2 = 1/b^2 - u^2 (1 - rs u); rays with b < (3 sqrt 3 / 2) rs fall in.
* `sky.py` and `colour.py` turn Gaia G magnitudes and BP-RP colours into a sky radiance map (blackbody colours, CIE 1931).
  Lensing keeps surface brightness, so each pixel takes the radiance of the direction its ray comes from.
* `bh_render.py` renders, `bh_compose.py` applies the camera blur and the brightness curve.

```
python3 fetch_sky.py
python3 bh_render.py 30 2560 3            # close view: 44 degrees wide, 3x3 rays per pixel
python3 bh_render.py 300 2560 3 20 14 4400  # Einstein-ring view: 20 degrees wide, finer central map
python3 -c "import bh_compose as b; b.comp('bh_lin_r30_f44.npy','close.png',black=15,soft=110,white=1.8e4,sat=1.2,core=0.6,halo=0.03,halo_scale=10)"
python3 -c "import bh_compose as b; b.comp('bh_lin_r300_f20.npy','ring.png',black=15,soft=110,white=1.8e4,sat=1.2,core=0.6,halo=0.03,halo_scale=10)"
```
Python 3 with numpy, scipy, pandas, healpy, requests and Pillow. A run takes a few minutes on a laptop once the sky is downloaded.

Assumptions: the hole has no spin and no accretion disc (it is isolated); the camera is at rest; the background is the sky
as Gaia sees it from the Solar System, so nearby foreground stars are not moved to where they would appear from the hole's
own position. This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia DPAC.
