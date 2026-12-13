OGLE-2015-BLG-0142L: scripts for the Galactic-model and simulation results
Ghavami (2026), "OGLE-2015-BLG-0142L: a candidate isolated black hole ...", version 4.
Python 3 with numpy, scipy and astropy. Each script runs from this folder and writes a .json/.pkl file next to it.

Galactic model on a grid (Section 5, Appendix A)
  prior2.py        grid in lens mass and distance, density model, mass functions, parallax likelihood
  prior3.py        event-rate posterior with tE marginalised and the Einstein-radius likelihoods (core, mixtures, none)
  prior3_alt.py    fiducial model plus the fifteen alternative population models (Table 7); writes the posterior samples
  cases.py         list of the alternative models
  grid_steps.py    class probabilities step by step (Table 5) for three Einstein-radius likelihoods
  grid_thetaE.py   posterior for each Einstein-radius likelihood (Table 6)

Monte Carlo check (Appendix B)
  mc_rate.py       direct simulation of lenses, four kinematic set-ups (Table 10)
  mc_kicks.py      black-hole natal kicks of 0, 50 and 100 km/s (Table 11)
  mc_pm.py         source proper motion shifted by its uncertainty (Table 11)
  Run "python3 mc_rate.py 1 30" (random seed, number of chunks of 2 million lenses).

Source orbital motion (Section 6)
  xal_flux.py      simulated light curves on the real observation dates, single and binary sources, fitted with a parallax model
  xal_flux_an.py   summary numbers (Table 9 and the probabilities in Section 6)
  data_head.py     reads the public light curves. They are NOT included here: download the OGLE Early Warning System
                   phot.dat file of OGLE-2015-BLG-0142 and the Gaia DR4 epoch photometry of source 4042386316815947648
                   (see the top of data_head.py for the format). The OGLE photometry is used only to set dates, noise and
                   the source flux level of the simulation.
  Run "python3 xal_flux.py 300" (number of lenses per class); it takes several CPU hours.

2027 prediction (Section 7)
  helio.py         heliocentric relative proper motion, separation and position angle in mid-2027; adds the two
                   heliocentric columns to the samples file.

Project-page figure
  page_figure.py   exact point-lens images of the source at three dates (lens equation traced pixel by pixel), the
                   magnification curve with the published parallax, and the mid-2027 lens position from the posterior
                   samples; writes ../docs/hero.png and a check of the traced magnifications against the analytic ones.
                   The Gaia data points are drawn only if the Gaia CSV described in data_head.py is present.

Posterior samples file (OGLE-2015-BLG-0142L_posterior_samples.csv, deposited with the paper), one row per sample:
  mass_msun, distance_kpc, thetaE_mas, piE, mu_rel_mas_per_yr (geocentric), class (0 star, 1 white dwarf,
  2 neutron star, 3 black hole), mu_hel_N_mas_per_yr, mu_hel_E_mas_per_yr (heliocentric, Section 7).

Other analysis code (Gaia light-curve fits, Einstein-radius calibration) is available from the author on request.
Licence: CC BY 4.0.
