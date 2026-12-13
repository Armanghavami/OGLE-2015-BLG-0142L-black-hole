# OGLE-2015-BLG-0142L: a candidate isolated black hole

Paper, posterior samples and model scripts. Author: Arman Ghavami. Nickname of the lens: Steppenwolf.

- Paper: [PDF](paper/Ghavami_2026_OGLE-2015-BLG-0142L_candidate_black_hole.pdf) · [Markdown](paper/OGLE-2015-BLG-0142L_paper.md)
- Archived release with DOI: https://doi.org/10.5281/zenodo.25138229
- Project page: https://armanghavami.github.io/OGLE-2015-BLG-0142L-black-hole/

![Steppenwolf up close: the black shadow of the hole in front of the Milky Way bulge, whose stars are bent into rings and arcs](docs/img/steppenwolf_close_1280.jpg)

What the hole would look like to a camera at rest 709 km (30 Schwarzschild radii) away, looking along our line of sight: exact general-relativistic light bending around 8 solar masses, in front of the real Gaia DR3 sky in this direction (936,000 stars brighter than G = 13 plus the summed light of all fainter ones). No spin and no accretion disc are assumed. Full size and a second view showing the Einstein ring are on the [project page](https://armanghavami.github.io/OGLE-2015-BLG-0142L-black-hole/#pictures); the scripts are in [code/render](code/render).

![The lens plane to scale with the two lensed images of the source at three dates, the Gaia light curve, and the predicted lens position in mid-2027](docs/hero.png)

The picture is computed from the paper's numbers with the exact point-lens equation (only the source disc is enlarged, about 100 times, so its images can be seen); the script is [code/page_figure.py](code/page_figure.py).

![Estimated mass compared with other black holes](paper/figures/bh_fig4_compare_v5.png)

## What the paper shows

1. The long microlensing event OGLE-2015-BLG-0142 (timescale about 200 days) has a small published microlens parallax, πE ≈ 0.058 (Poleski et al. 2021), and Gaia DR4 lists an astrometric Einstein radius of 2.73 ± 0.73 mas for its source.
2. The Gaia DR4 light curve on its own is consistent with the published parallax, prefers it over no parallax under several noise models, and limits blended light to about 10 to 16 % (one-sided 95 %).
3. With a fully specified Galactic model, checked by an independent Monte Carlo simulation, the lens is a black hole with probability 0.88 (0.59 to 0.96 over fifteen alternative population models), with a mass of 8.0 (5.0 to 11.3) solar masses at about 4.5 kpc. Ignoring the Einstein radius altogether still gives 0.80.
4. An idealised simulation on the real observation dates suggests that a binary source rarely reproduces the small parallax without visible residuals. A joint fit of the OGLE and Gaia data is the direct test.
5. The result is a candidate. It can be tested by imaging when lens and source are far enough apart.

## Where to look

| | |
|---|---|
| Source | Gaia DR4 4042386316815947648, G = 19.05 |
| Position (ICRS) | RA 269.14822°, Dec −33.93964° (l = 356.89°, b = −4.56°) |
| Peak of the event | 2015 December 15 (HJD 2457370.8) |
| Lens–source separation, mid-2027 | about 51 mas (29 to 72, 68 %) |
| Position angle (heliocentric) | about 157° (135 to 178) |

A luminous lens at that position would be seen with adaptive-optics imaging; a non-detection would exclude the luminous alternatives above the imaging sensitivity.

## Folders

| Folder | Content |
|---|---|
| paper | Manuscript (PDF and Markdown) and figures |
| data | 20,000 posterior samples of the fiducial model: mass, distance, Einstein radius, parallax, relative proper motion (geocentric and heliocentric), lens class |
| code | Galactic model, Monte Carlo check, natal kicks, binary-source simulation, 2027 prediction, project-page figure (Python 3, numpy, scipy, astropy, matplotlib); see code/README.txt |
| code/render | Pictures of the black hole: exact Schwarzschild ray tracing in front of the Gaia DR3 sky; see code/render/README.md |
| docs | Project page (GitHub Pages) |

## Reproduce

```
cd code
python3 grid_steps.py        # class probabilities step by step (Table 5)
python3 grid_thetaE.py       # posterior for each Einstein-radius likelihood (Table 6)
python3 prior3_alt.py        # fifteen alternative population models (Table 7), posterior samples
python3 mc_rate.py 1 30      # Monte Carlo check (Table 10)
python3 mc_kicks.py          # natal kicks (Table 11)
python3 helio.py             # mid-2027 separation and position angle
python3 page_figure.py       # the picture above and on the project page
python3 xal_flux.py 300      # binary-source simulation (needs the public light curves, see code/data_head.py)
```

The OGLE photometry is not redistributed here; the binary-source simulation reads the public OGLE Early Warning System file, which you download yourself.

## Citation

Ghavami, A. (2026). OGLE-2015-BLG-0142L: a candidate isolated black hole from a long microlensing event with a small published parallax and a Gaia DR4 Einstein radius. Zenodo. https://doi.org/10.5281/zenodo.25138229

## Licence

Paper, data and code: Creative Commons Attribution 4.0 International (CC BY 4.0). See LICENSE.
