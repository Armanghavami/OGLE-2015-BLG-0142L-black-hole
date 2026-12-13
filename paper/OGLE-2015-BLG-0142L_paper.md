# OGLE-2015-BLG-0142L: a candidate isolated black hole from a long microlensing event with a small published parallax and a Gaia DR4 Einstein radius

**Arman Ghavami**, independent researcher, Vienna, Austria  
Version 4, 13 December 2026

## Abstract

Black holes without a luminous companion emit almost no light, and at present gravitational microlensing is the only demonstrated way to find them and weigh them. Two isolated black holes have mass measurements so far: OGLE-2011-BLG-0462L and the Gaia DR4 lens Izanamisia (Kaczmarek et al. 2026). We present a further candidate, the lens of OGLE-2015-BLG-0142. The OGLE collaboration has published a small microlens parallax for this long event from the full OGLE light curve, πₑ ≈ 0.058 with tₑ ≈ 196 d (Poleski et al. 2021), which places it in the region of timescale–parallax space where black-hole lenses dominate. Its source (Gaia DR4 4042386316815947648, G₀ = 19.05) lies just below the G₀ < 19 cut of the Gaia DR4 dark-lens search, and Gaia DR4 lists an astrometric Einstein radius θₑ = 2.73 ± 0.73 mas from a fit with χ²/dof = 3.0. The Gaia light curve alone is consistent with the published parallax and prefers it over no parallax by Δ(−2 ln L) = 4.3–8.8 under several noise models, with no extra free parameter, and limits blended light to ≲ 10–16 % (one-sided 95 %). We calibrate the θₑ uncertainty with other Gaia DR4 events and with an injection test on this event's own Gaia scans. The injection test and the χ²/dof give a core uncertainty of about 1.6 mas; broad tails appear in 19 % of faint events with tₑ > 40 d and in 44 % of shorter ones. With a fully specified Galactic model, checked by an independent Monte Carlo simulation of the same model, the black-hole probability is 0.90 with the core uncertainty alone, 0.89 with tails as in longer events and 0.88 with the heavier tails of short events (our fiducial choice), with a Galactic-model mass of 8.0 (5.0–11.3) M☉. Ignoring θₑ altogether gives 0.80 in the fiducial population model (0.45–0.93 over fifteen alternatives). These probabilities are conditional on the published parallax, for which no uncertainty is available, and on the population model. An idealised population simulation using a solar-type binary prescription, real observation dates and flux-level noise suggests that ordinary stellar companions of the source rarely reproduce the observed small parallax without detectable residuals; a direct test requires a joint fit to the OGLE and Gaia observations. We therefore present OGLE-2015-BLG-0142L as a candidate. That joint fit, and imaging when lens and source are about 50 mas apart (mid-2027), can test it. We nickname the lens Steppenwolf.

## 1 Introduction

Stellar evolution predicts about 10⁸ stellar-mass black holes in the Milky Way, but nearly all known ones are in binaries (for example Gaia BH1–3). Isolated black holes carry information that binaries cannot: the mass function free of binary selection, natal kicks, and whether the mass gap between neutron stars and black holes is real.

A black hole that neither accretes nor has a luminous companion emits almost no light, and at present gravitational microlensing is the only demonstrated way to detect such objects and measure their masses (Paczyński 1986). The timescale tₑ mixes mass, distance and velocity; breaking the mix needs the angular Einstein radius θₑ and the microlens parallax πₑ (Gould 2000), giving M = θₑ/(κπₑ) with κ = 8.144 mas M☉⁻¹ and π_rel = θₑπₑ. When θₑ is weak or missing, a long tₑ with a small πₑ still points to a massive lens, because a slow, light lens would need an unusually low relative proper motion; simulations show that events with log₁₀ πₑ < 0.8 log₁₀ tₑ − 2.57 are at least half black holes for OGLE-IV (Lam et al. 2020; Golovich et al. 2022). θₑ has been measured astrometrically with HST for OGLE-2011-BLG-0462 (Sahu et al. 2022; Lam et al. 2022; Mróz et al. 2022) and now with Gaia DR4 for many bulge events (Wyrzykowski et al. 2026), whose dark-lens search was limited to G₀ < 19 and led to Izanamisia (Kaczmarek et al. 2026).

Here we examine an event just below that cut whose parallax is already published. We use only public Gaia DR4 data and published OGLE values; we fit no OGLE photometry. (Section 6 uses the observation dates and error bars of the public OGLE early-warning light curve only to set the cadence and noise of simulated light curves.)

## 2 Data

**Gaia DR4.** Source 4042386316815947648 (RA 269.14822°, Dec −33.93964°; l = 356.886°, b = −4.564°), baseline G₀ = 19.05. The Gaia microlensing solution gives tₑ = 240 ± 12 d without parallax, a parallax solution with πₑ,N = −0.154 ± 0.047 and πₑ,E = 0.052 ± 0.029, a G-band source fraction of 1.00 ± 0.06, and from the astrometric deflection θₑ = 2.73 ± 0.73 mas with χ² = 84 for 28 degrees of freedom. The source parallax, 0.10 ± 0.26 mas, and proper motion, (−2.57 ± 0.40, −7.53 ± 0.32) mas yr⁻¹ in RA and Dec (μ_l = −7.8, μ_b = −1.5 mas yr⁻¹, each about ± 0.4), fit a bulge source. We use the 57 epoch G-band fluxes from 2014.8 to 2019.8 with their catalogue uncertainties. No per-transit astrometry is public for this source.

**Published OGLE parameters.** Poleski et al. (2021) fitted the full OGLE-IV light curve of OGLE-2015-BLG-0142 as part of a 20-year survey analysis and show it as an example of a detected annual parallax. Their selection accepted parallax models only when χ² improved by at least 150. They report πₑ,N ≈ −0.05, πₑ,E ≈ 0.03 (|πₑ| ≈ 0.058), tₑ ≈ 196 d and u₀ ≈ 0.11, to two decimals and without uncertainties, and no lens mass.

**Timescales.** Three values of tₑ appear in this paper, and they measure different things: 196 d from the published OGLE fit with parallax (Poleski et al. 2021); 193–210 d from our Gaia-only fits with the published parallax fixed (Table 1); and 240 ± 12 d from Gaia's own catalogue fit without parallax (237 ± 7 d in Gaia's fit with a free parallax). Ignoring parallax lengthens tₑ, so the catalogue values are not comparable with the first two. In the Galactic model we use tₑ = 200 ± 10 d, which covers the first two, and marginalise over it.

**Field.** Gaia DR4 lists one source within 5″ (at 1.5″, G = 18.8) and none at the lens position. Gaia DR3 GSP-Phot extinctions of 303 field stars at 2.8–3.8 kpc give A_G = 1.53 (1.25–1.97).

## 3 The Gaia light curve

We fit a point-source point-lens model with geocentric annual parallax (Gould 2004), fixing the parallax vector at the published values (no free parallax parameter), and compare it with the best model without parallax and with a free-parallax fit. Because the scatter exceeds the catalogue errors, we test three noise models with maximum likelihood: (i) all errors scaled by one factor; (ii) a constant error floor added in quadrature; (iii) the floor plus a correlated term shared by all measurements in one visit. Gaia observes a source in visits: the two fields of view pass about 106 minutes apart and the spin repeats every 6 hours, so measurements close in time may share calibration and attitude errors. Model (iii) uses the covariance C_ij = (σ_i² + s_f²) δ_ij + s_v² for measurements i and j in the same visit (zero otherwise), where σ_i are the catalogue errors, s_f is a floor and s_v a per-visit term, fitted by maximum likelihood together with the lensing parameters. Model (iii) is preferred by Δ(−2 ln L) ≈ 10 over (ii) and 18 over (i).

**Table 1.** Gaia-only fits. Δ = (−2 ln L) of the no-parallax model minus that of the published-parallax model; both have the same number of free parameters. Ranges are 68 % profile-likelihood intervals, conditional on the published parallax (for t₀, ± gives the half-width).

| Noise model | Δ, free blend | Δ, blend fixed at 0 | t₀ (HJD−2457000) | tₑ (d) | u₀ | Source fraction | Free-parallax fit, Δ vs published (2 extra parameters) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| (i) scaled errors | 5.0 | 4.3 | 370.8 ± 0.9 | 210 (197–223) | 0.090 (0.058–0.122) | 1.13 | 0.9 |
| (ii) error floor | 8.8 | 6.9 | 371.0 ± 0.6 | 193 (181–204) | 0.118 (0.086–0.150) | 1.31 | 2.9 |
| (iii) floor + visit term | 6.5 | 5.1 | 371.2 ± 0.7 | 196 (179–214) | 0.113 (0.073–0.153) | 1.28 | 2.5 |

In every noise model the published parallax is preferred over no parallax, by 4.3–8.8 in −2 ln L without any extra parameter, and a free Gaia-only parallax fit improves on it by only 0.9–2.9 for two extra parameters, so the Gaia light curve agrees with the OGLE parallax. With noise model (iii), the Gaia data alone return tₑ = 196 d and u₀ = 0.113, matching the published OGLE values (196 d, 0.11). Gaia's own catalogue parallax solution (πₑ,N = −0.15 ± 0.05) and our free fits (|πₑ| = 0.10–0.18) lie within about 2σ of the published value; the free-parallax likelihood is shallow, and its curvature-based errors are not reliable. If a Gaia-only parallax of ≈ 0.15 were adopted instead, the direct mass would be ≈ 2 M☉, still too heavy for a lens this faint but in the neutron-star or mass-gap range. We use the published value, which comes from far denser data. Figure 1 shows the fit.

**What counts as a visit.** Grouping measurements closer than 1.5 d is a choice, so we repeated model (iii) with visits defined by gaps of 2 h, 6 h and 1 d, and with a correlation that decays exponentially with the time between measurements, its amplitude and timescale fitted (Table 2). All correlated models beat the uncorrelated floor by 6–8.5 in the Akaike criterion, and the 1-d grouping (identical to 1.5 d for these data) is best. The fitted exponential timescale is 0.7 ± 0.6 d, in line with visit-scale correlations. The preference for the published parallax over no parallax (6.4–6.8) and the small gain from a free parallax (1.5–2.5) are the same for every definition.

**Table 2.** Visit definitions for noise model (iii). s_f and s_v are in per cent of the mean flux (curvature errors). AIC and BIC refer to the published-parallax model; differences between rows matter. Pairs counts measurements sharing a visit.

| Correlation model | Visits | Pairs | s_f (%) | s_v (%) | AIC | BIC | Δ none − published | Δ published − free |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| none (floor only) | 57 | 0 | 2.33 ± 0.21 | – | 373.6 | 381.8 | 8.8 | 2.9 |
| visit, gap 2 h | 39 | 18 | 0.4 ± 0.7 | 2.39 ± 0.37 | 367.5 | 377.7 | 6.4 | 1.5 |
| visit, gap 6 h | 30 | 45 | 1.21 ± 0.35 | 2.07 ± 0.41 | 366.6 | 376.8 | 6.8 | 2.3 |
| visit, gap 1 d or 1.5 d | 27 | 51 | 1.15 ± 0.33 | 2.18 ± 0.43 | 365.1 | 375.3 | 6.5 | 2.5 |
| exponential, τ = 0.7 ± 0.6 d | – | – | 0.0 ± 2.8 | 2.44 ± 0.36 | 366.5 | 378.8 | 6.4 | 2.2 |

![Gaia DR4 light curve with the published OGLE parallax](figures/bh_fig1_lightcurve_gaia.png)

**Figure 1.** (a) Gaia DR4 G photometry converted to magnification, with the model using the published OGLE parallax (black) and the best model without parallax (grey dashed); lower panel, residuals. (b) The peak, which fell in a gap in Gaia coverage.

**Blended light.** The unconstrained fits prefer a source fraction slightly above 1 (negative blend flux), which is not physical and is common in crowded fields where the baseline flux is affected by background estimation; Gaia's own fit gives 1.00 ± 0.06. We therefore impose a non-negative blend and profile the likelihood over the blend fraction f_b = 1 − f_s ≥ 0, refitting t₀, tₑ and u₀ at each value. The best fit is at f_b = 0 in all three noise models. One-sided 95 % upper limits are f_b < 11.8 %, 7.0 % and 10.4 % from Δ(−2 ln L) = 2.71, and f_b < 16.2 %, 11.8 % and 15.8 % for a flat prior on f_b (Table 3). We adopt f_b < 16 %, i.e. a lens fainter than G = 21.0. Because the blend constraint depends on an unbiased Gaia baseline, we also repeat the analysis requiring only that the lens be fainter than the whole baseline (G > 19.05); the conclusions barely change (Section 5).

**Table 3.** One-sided 95 % upper limits on the blend fraction (non-negative blend imposed).

| Noise model | Profile likelihood (Δ = 2.71) | Flat prior on f_b |
| --- | --- | --- |
| (i) scaled errors | 11.8 % | 16.2 % |
| (ii) error floor | 7.0 % | 11.8 % |
| (iii) floor + visit term | 10.4 % | 15.8 % |

## 4 How reliable is the Gaia Einstein radius?

The Gaia astrometric fit for θₑ has χ²/dof = 3.0 (84 for 28 degrees of freedom). No per-transit astrometry is public for this source, so we calibrate the catalogue uncertainty in four ways (Table 4).

*Bright events with public epoch astrometry.* 94 Gaia events have per-transit astrometry in the DR4 golden sample, all with G₀ < 16.2. Of these, 77 have θₑ > 0, and 55 of those have a Gaia fit with χ²/dof < 5; the other 22 have χ²/dof between 5.6 and 543 and are not used. We refitted θₑ for the 55 with a standard model (five astrometric parameters plus the lens deflection, timing from Gaia's photometric solution) and estimated its uncertainty by bootstrap. The ratio of bootstrap to catalogue uncertainty is 1.0, 1.5 and 1.7 for Gaia χ²/dof below 1.5, 1.5–2.5 and 2.5–5, close to √(χ²/dof) = 1.1, 1.3 and 1.8 in those bins. Scaling the catalogue error by √(χ²/dof) gives 1.26 mas for our event. Only six bright events have a χ²/dof similar to ours, so this check is weak on its own.

*Injection on this event's own scans.* The 57 Gaia photometric epochs of the source are transits, and for every one of them a golden-sample source 1–2° away was observed on the same scan within 8 minutes, which gives the scan angle. We injected the dark-lens centroid shift θₑ u/(u² + 2) along the published trajectory (θₑ = 2.73 mas) into simulated along-scan positions at these times and angles, with parallax factors from the Earth ephemeris and a per-transit noise of 0.58 mas, chosen so that the formal θₑ error equals the catalogue 0.73 mas. We then refitted the five astrometric parameters and θₑ, 20,000 times per case. With the true trajectory and Gaussian noise the formal error is exact (1σ coverage 68 %). Correlated noise within visits (half of the variance) needs an inflation of 1.18. When the trajectory used in the fit is perturbed by realistic photometric uncertainties (t₀, tₑ, u₀ and both parallax components), θₑ is biased by +0.14 mas and its scatter is 1.27–1.44 times the formal error, with 1σ coverage of 57–68 % and fewer than 2 % of fits beyond 3σ; noise with heavier tails (Student t, three degrees of freedom) gives the same. For this event's geometry, then, the expected error is about 0.73 × (1.3–1.4) ≈ 1.0 mas before allowing for the χ²/dof of 3.0, and about 1.6–1.8 mas after it. This test does not reproduce crowding or other real-data problems, so it cannot tell how often the error has broad tails.

*Faint events.* At G₀ = 18.5–19.5, Gaia lists 107 events with tₑ < 40 d (median catalogue error 1.30 mas, median χ²/dof 3.1; 31 have θₑ < 0) and 236 with tₑ = 40–400 d (median error 0.85 mas, median χ²/dof 1.6). Their true θₑ is not zero but μ_rel tₑ, which varies from event to event. We therefore model each catalogue value as a true θₑ = μ_rel tₑ, with μ_rel drawn from a two-dimensional Gaussian proper-motion distribution, plus a measurement error equal to the catalogue error times √(χ²/dof) times a factor. A single Gaussian describes the short events poorly, because their distribution has a core and broad tails. A two-component model fits much better (Δ ln L = 16 for two extra parameters). For the short events its core needs a factor of 1.29 beyond √(χ²/dof) (bootstrap 68 % range 0.91–1.97), and 44 % of the events (68 %: 18–56 %; 95 %: 5–67 %) fall in a component 4.0 (3.5–5.3) times wider. For the longer events, which are closer to ours, the core factor is the same, 1.30 (1.15–1.40), but only 19 % (13–30 %) of events fall in the tails, which are 3.0 (2.6–3.6) times wider. These values change little for proper-motion widths of 2.5–5 mas yr⁻¹ (tails 18–23 %). Events longer than 80 d (60 events) suggest still fewer outliers (about 5 %), but this subsample is too small for a stable fit. Short faint events are more often blended or poorly constrained in their photometric parameters, which plausibly explains their heavier tails.

*Simulations.* Pucek et al. (2026) ran injection–recovery simulations of Gaia DR4 astrometric microlensing down to G = 19.5. They found that 60.6 % of unblended and 26.5 % of blended events recover θₑ within the formal 1σ, which for Gaussian errors corresponds to inflation factors of about 1.2 and 3.0. Our source is close to unblended (Section 3), so the unblended value applies; it agrees with our core factor and with the injection test above.

**Table 4.** Calibration of Gaia DR4 θₑ uncertainties. Ranges are bootstrap 68 % intervals.

| Sample | N | Median χ²/dof | Result |
| --- | --- | --- | --- |
| G₀ < 16.2, refit, χ²/dof < 1.5 | 26 | 1.3 | bootstrap / catalogue = 1.0 |
| G₀ < 16.2, refit, χ²/dof 1.5–2.5 | 23 | 1.8 | 1.5 (√χ²: 1.3) |
| G₀ < 16.2, refit, χ²/dof 2.5–5 | 6 | 3.4 | 1.7 (√χ²: 1.8) |
| This event, injection on its own scans, trajectory uncertain | 20,000 | – | ×1.27–1.44 beyond formal; < 2 % beyond 3σ |
| G₀ 18.5–19.5, tₑ < 40 d, core plus tails | 107 | 3.1 | core ×1.29 (0.91–1.97) beyond √χ²; 44 % (18–56 %) in tails ×4.0 |
| G₀ 18.5–19.5, tₑ 40–400 d, core plus tails | 236 | 1.6 | core ×1.30 (1.15–1.40) beyond √χ²; 19 % (13–30 %) in tails ×3.0 |
| Simulations, unblended / blended (Pucek et al. 2026) | – | – | ≈ ×1.2 / ≈ ×3.0 |

*Adopted likelihoods.* We report three main results. (1) **Core only**: a Gaussian of width 0.73 × √3.0 × 1.29 = 1.63 mas, which the injection test and the simulations support for this event. (2) **Core plus tails as in longer events**: 0.81 N(2.73, 1.64) + 0.19 N(2.73, 4.97). (3) **Core plus tails as in short events**: 0.56 N(2.73, 1.63) + 0.44 N(2.73, 6.5). We adopt (3), the most conservative, as fiducial, because no public data can tell whether this event belongs to the tail population. We also report 0.73 mas (catalogue), 1.26 mas (√χ² scaling), 2.5 mas (a conservative single Gaussian) and no θₑ at all. The last is the key check, because the conclusion should not rest on θₑ alone.

## 5 Mass, distance and the nature of the lens

**Direct estimate (data only).** Sampling θₑ from the fiducial likelihood (positive values) and both parallax components (σ = 0.02 each) gives M = 6.7 (2.8–15.0) M☉, P(M > 3 M☉) = 0.82 and D_L = 3.2 (1.9–5.0) kpc. With a single Gaussian of 1.26 mas it gives M = 5.5 (2.9–9.2) M☉ (P(M > 3 M☉) = 0.83), and with 2.5 mas 6.3 (2.4–12.2) M☉ (0.79). This estimate uses no Galactic model and no prior on lens classes.

**No bright lens.** A main-sequence star of 2 M☉ at 3.5 kpc with A_G = 1.5 would have G ≈ 15.8, and one of 5 M☉ G ≈ 13. Even without any blend fit, the lens cannot be brighter than the whole baseline (G = 19.05), which excludes main-sequence lenses above about 1.1 M☉ for any A_G ≤ 2.0. The blend limit (G ≥ 21.0) lowers this to about 0.7 M☉.

**Galactic model.** We combine the likelihood with a fully specified Galactic model (Appendix A): an exponential disk and a bulge, the differential event rate with tₑ marginalised over 200 ± 10 d, a broken power-law stellar mass function to 1 M☉, and white dwarfs (10 %), neutron stars (1 %) and black holes (0.3 %, log-normal around 7.8 M☉), with luminous lenses removed by the blend limit. The parallax enters through a two-dimensional Gaussian likelihood marginalised over direction. The mass from this calculation, 8.0 (5.0–11.3) M☉ in the fiducial case, includes the population prior and therefore differs from the direct estimate above; both are given in Figure 2.

**How each piece of data moves the odds.** Table 5 shows the class probabilities step by step. The event rate for a 200-day event, with luminous lenses removed, already gives black holes 36 % (they are rare but produce long events efficiently). The small parallax raises this to 80 %, and θₑ to 88–90 %. Posterior odds are the prior odds multiplied by the Bayes factor (BF, Table 6).

**Table 5.** Class probabilities in the fiducial population model, step by step (grid calculation).

| Information used | P(main-sequence) | P(white dwarf) | P(neutron star) | P(black hole) |
| --- | --- | --- | --- | --- |
| event rate, tₑ = 200 ± 10 d, blend limit | 0.374 | 0.185 | 0.076 | 0.365 |
| + parallax | 0.097 | 0.045 | 0.060 | 0.799 |
| + θₑ, core only | 0.046 | 0.021 | 0.038 | 0.895 |
| + θₑ, tails as in longer events | 0.050 | 0.024 | 0.040 | 0.887 |
| + θₑ, tails as in short events (fiducial) | 0.055 | 0.026 | 0.042 | 0.877 |

**Table 6.** Posterior class probabilities for each θₑ likelihood. BF is the Bayes factor for a black hole against any other lens, each averaged over its own prior. Mass and distance include the Galactic model; ranges are 68 %.

| θₑ likelihood | P(black hole) | P(main-sequence) | P(neutron star) | P(white dwarf) | BF | M (M☉) | D_L (kpc) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.73 mas (catalogue) | 0.995 | 0.001 | 0.004 | 0.001 | 316 | 8.3 (6.2–11.4) | 4.3 (3.4–5.3) |
| 1.26 mas (√χ² scaling) | 0.94 | 0.026 | 0.026 | 0.012 | 25 | 8.2 (5.7–11.4) | 4.4 (3.3–5.7) |
| **1.63 mas, core only** | **0.90** | **0.046** | **0.038** | **0.021** | **14.9** | **8.1 (5.3–11.3)** | **4.4 (3.2–6.0)** |
| **core + tails as in longer events** | **0.89** | **0.050** | **0.040** | **0.024** | **13.6** | **8.1 (5.1–11.3)** | **4.4 (3.2–6.0)** |
| **core + tails as in short events (fiducial)** | **0.88** | **0.055** | **0.042** | **0.026** | **12.4** | **8.0 (5.0–11.3)** | **4.5 (3.2–6.1)** |
| 2.5 mas (conservative) | 0.85 | 0.071 | 0.050 | 0.033 | 9.5 | 7.9 (3.9–11.3) | 4.5 (3.2–6.2) |
| **no θₑ** | **0.80** | **0.097** | **0.060** | **0.045** | **6.9** | **7.8 (1.3–11.3)** | **4.6 (3.1–6.4)** |

The last row matters most for the robustness of the claim: even with no θₑ at all, the long timescale and the small parallax make a black hole the most likely lens in this model, because a light lens would need an unusually slow relative motion. Marginalising over tₑ instead of fixing it changes every probability by less than 0.003.

**Parallax uncertainty.** The published parallax has no uncertainty, so all results are conditional on an assumed one. With the fiducial θₑ likelihood, P(black hole) is 0.84, 0.88, 0.89 and 0.86 for 0.01, 0.02, 0.03 and 0.05 per component. (Poleski et al.'s acceptance threshold, Δχ² ≥ 150, suggests a parallax measured at high significance, so 0.02 is probably conservative, but we do not rely on this.)

**Population model.** Table 7 repeats the fiducial calculation for fifteen alternatives. P(black hole) ranges from 0.59 to 0.96. The lowest values come from combining a low black-hole fraction (0.1 %) with a high neutron-star fraction (3 %), or from a low relative proper-motion dispersion. The Bayes factor, which does not depend on the assumed class fractions, stays between 9 and 14. For the other θₑ likelihoods the ranges are 0.62–0.97 (core only), 0.61–0.96 (tails as in longer events), 0.73–0.98 (1.26 mas), 0.53–0.95 (2.5 mas) and 0.45–0.93 (no θₑ). Natal kicks of 0, 50 and 100 km s⁻¹ for black holes, and the source proper motion within its errors, change P(black hole) by at most 0.02 (fiducial) and 0.03 (no θₑ) (Appendix B, Table 11).

**Table 7.** Alternative population models with the fiducial θₑ likelihood and a parallax uncertainty of 0.02.

| Model | P(BH) | P(MS star) | P(NS) | P(WD) | BF |
| --- | --- | --- | --- | --- | --- |
| Fiducial | 0.88 | 0.055 | 0.042 | 0.026 | 12.4 |
| BH fraction 0.1 % | 0.70 | 0.13 | 0.10 | 0.062 | 12.4 |
| BH fraction 1 % | 0.96 | 0.018 | 0.014 | 0.009 | 12.4 |
| BH mass median 5 M☉ | 0.81 | 0.084 | 0.064 | 0.039 | 13.7 |
| BH mass median 10 M☉ | 0.89 | 0.049 | 0.037 | 0.023 | 10.5 |
| BH mass spread σ_lnM = 0.6 | 0.87 | 0.059 | 0.045 | 0.028 | 9.9 |
| NS fraction 3 % | 0.81 | 0.051 | 0.12 | 0.024 | 9.1 |
| WD fraction 20 % | 0.85 | 0.054 | 0.041 | 0.051 | 13.2 |
| BH 0.1 % and NS 3 % | 0.59 | 0.11 | 0.25 | 0.052 | 9.1 |
| A_G = 1.0 | 0.89 | 0.045 | 0.042 | 0.026 | 12.7 |
| A_G = 2.0 | 0.87 | 0.067 | 0.041 | 0.026 | 12.1 |
| Disk scale 2.0 kpc, weaker bulge | 0.87 | 0.056 | 0.043 | 0.026 | 11.2 |
| μ dispersion 3 mas yr⁻¹ | 0.77 | 0.11 | 0.076 | 0.049 | 10.2 |
| μ dispersion 6 mas yr⁻¹ | 0.91 | 0.040 | 0.031 | 0.019 | 12.7 |
| Lens fainter than baseline only (no blend fit) | 0.86 | 0.077 | 0.041 | 0.025 | 13.0 |
| Same, with A_G = 2.0 | 0.86 | 0.077 | 0.041 | 0.025 | 13.4 |

![Lens mass and distance](figures/bh_fig3_mass_v4.png)

**Figure 2.** (a) Lens mass and distance from the data alone (blue) and with the Galactic model (grey), for the fiducial θₑ likelihood. Above the red line a main-sequence lens would be brighter than the blend limit. (b) Mass distributions; the small peaks near 0.7 and 1.35 M☉ are the faint-star and neutron-star branches.

## 6 Xallarap

Orbital motion of the source around a companion can mimic parallax in long events (Poindexter et al. 2005), and without fitting the OGLE photometry we cannot test it directly. We can, however, ask what companion it would need. A source orbit of period P that reproduces a parallax-like amplitude ξₑ ≈ 0.058 has semi-major axis a_s = ξₑ D_S θₑ (in AU, with D_S in kpc and θₑ in mas); Kepler's law, M_c³/(M_s + M_c)² = a_s³/P², then gives the companion mass for a 1 M☉ source (Table 8).

**Table 8.** Companion mass (M☉) needed for xallarap, D_S = 8 kpc, M_s = 1 M☉.

| θₑ (mas) | P = 0.5 yr | 1 yr | 1.5 yr | 2 yr | 3 yr |
| --- | --- | --- | --- | --- | --- |
| 1.0 | 1.28 | 0.65 | 0.46 | 0.36 | 0.26 |
| 2.0 | 4.76 | 1.90 | 1.21 | 0.90 | 0.62 |
| 2.73 | 10.0 | 3.44 | 2.04 | 1.46 | 0.96 |
| 3.5 | 19.3 | 5.94 | 3.29 | 2.26 | 1.41 |

Near P ≈ 1 yr, where xallarap most closely mimics parallax, the companion would have to be ≳ 2–3 M☉. In an old bulge population that means a black hole, and Gaia DR3 implies that fewer than about 2 × 10⁻⁷ of all stars are Sun-like stars with a black-hole companion at P = 100–1500 d (Lam, El-Badry & Simon 2024). For P ≳ 2–3 yr, or for θₑ in the lower part of its range, an ordinary ≲ 1–1.5 M☉ companion would suffice. Such binaries are common, so the question is how often they make an ordinary lens look like this event.

**Population simulation.** We simulated light curves, not just trajectories. Lenses of every class were drawn from the Monte Carlo of Appendix B, weighted by event rate, tₑ = 200 ± 10 d, the fiducial θₑ likelihood and the blend limit, but not by the parallax (2,500 per class). Each lens was simulated twice: with a single source, and with a source that has a companion drawn from solar-type binary statistics (Moe & Di Stefano 2017: log P[d] ~ N(4.8, 2.3), mass ratio uniform in 0.1–1, eccentricity uniform in 0–0.8, random orientation and phase). Observation dates and relative error bars were the real ones: the 119 points of the public OGLE early-warning light curve (2014–2015 seasons), the 2015 nightly pattern repeated for the 2016 decline season, and the 57 Gaia epochs. Magnifications A(u) = (u² + 2)/(u√(u² + 4)) with u₀ = 0.11 and an unblended source were converted to flux, Gaussian noise was added, and each light curve was fitted with a pure-parallax point-lens model (t₀, tₑ, u₀, πₑ,N, πₑ,E and free source and blend fluxes per data set). We call a fit clean if its χ² exceeds that of the true model by less than 25, i.e. if a companion leaves no clearly detectable residual. We then ask how often the fitted |πₑ| lands within 0.02 of 0.058 with a clean fit (Table 9).

**Table 9.** Probability that a simulated event of each lens class returns a fitted |πₑ| of 0.038–0.078 with a clean fit, for single and binary sources, and the probability that a binary source does so although the lens's true parallax is above 0.10 (an ordinary lens mimicking a small parallax).

| Lens class | Single source | Binary source | Binary source, true πₑ > 0.10 | Binary sources with visible residuals |
| --- | --- | --- | --- | --- |
| main-sequence star | 0.043 | 0.035 | 0.0024 | 17 % |
| white dwarf | 0.039 | 0.027 | 0.0016 | 14 % |
| neutron star | 0.169 | 0.135 | 0.0048 | 14 % |
| black hole | 0.385 | 0.390 | 0.0004 | 7 % |

A binary source makes an ordinary lens with a true parallax above 0.10 look like this event in only 0.2–0.5 % of cases. More often the companion leaves visible residuals or moves the fitted parallax elsewhere, so binaries slightly lower the matching probability of the light lens classes. Weighting by the parallax likelihood, the black-hole probability in this simulation is 0.88 with no binary sources, 0.89 if half of the sources are binaries and 0.90 if all are, for residual thresholds of 10–50. The simulation is idealised: it uses solar-neighbourhood binary statistics for a bulge source, ignores the companion's light and any non-Gaussian noise, and repeats the 2015 cadence for 2016 instead of using the real 2016 dates. It is not a substitute for fitting xallarap to the full OGLE and Gaia data.

## 7 Discussion

**Place among known black holes.** If confirmed, OGLE-2015-BLG-0142L (Steppenwolf) would be among the first few isolated stellar-mass black holes with a mass estimate, after OGLE-2011-BLG-0462L and Izanamisia (5.44 +0.82/−0.70 M☉), and the first found below the Gaia DR4 selection cut. Its estimated mass is similar to theirs (Figure 3).

**Why it was missed.** Of the 438 Gaia DR4 events with θₑ at signal-to-noise above 2.5, 35 have G₀ ≥ 19 and fell outside the dark-lens search. Our calibration shows that this cut is sensible for θₑ alone. Here the case rests mainly on a published ground-based parallax combined with a long timescale. Faint-source events with long timescales and published survey parallaxes are therefore worth revisiting with Gaia DR4.

**Where to look in 2027.** The microlens parallax vector gives the direction of the lens–source relative proper motion in the geocentric frame at t₀. Imaging measures the heliocentric relative proper motion, μ_hel = μ_geo + v_⊕,⊥ π_rel/AU (Gould 2004), where v_⊕,⊥ is the Earth's velocity at t₀ projected on the sky. At t₀ (2015 December 15) this is (−0.11, −6.34) AU yr⁻¹ in the (north, east) directions, and with π_rel = θₑπₑ ≈ 0.16 mas it changes the central relative proper motion from 4.99 to 4.57 mas yr⁻¹ and its position angle from 149° to 160°. Over the fiducial posterior, the heliocentric relative proper motion is 4.5 (2.5–6.2) mas yr⁻¹ at position angle 157° (135–178°), and the separation in mid-2027 is 51 (29–72) mas. For the black-hole branch alone it is 55 (38–74) mas at 156° (135–177°). (Version 3 gave 55 mas at 149° from the geocentric direction, which is not the right frame for imaging.)

**How to confirm it.**

1. A joint fit of the full OGLE light curve with the Gaia data, giving the parallax with its covariance and testing xallarap directly. Even the covariance of the published fit would remove the main assumption of Section 5.
2. High-resolution imaging (VLT or Keck adaptive optics, JWST, later the ELT) at the separation and position angle above. A luminous lens would appear as a separate source; a non-detection would constrain or exclude luminous-lens alternatives above the imaging sensitivity.
3. Source spectroscopy to search for an orbital companion.
4. The Gaia per-transit astrometry of the source, if released, to refit θₑ directly.

![Mass compared with other black holes](figures/bh_fig4_compare_v5.png)

**Figure 3.** Estimated mass of OGLE-2015-BLG-0142L (blue; data only and with the Galactic model, fiducial θₑ likelihood) compared with OGLE-2011-BLG-0462L, Izanamisia, Gaia BH1–3 and Cygnus X-1. Bars show 68 % ranges.

## 8 Conclusions

The lens of OGLE-2015-BLG-0142 is a candidate isolated stellar-mass black hole. The evidence is a long event with a small published parallax, which the Gaia light curve independently supports under every noise model we tried, a lens too faint to be a massive star, and a Gaia DR4 Einstein radius that agrees but is uncertain at this magnitude. With three calibrations of that uncertainty the black-hole probability is 0.88–0.90, and the mass about 8 (5–11) M☉ with the Galactic model (6.7 M☉ from the data alone, with a wide range). Without θₑ the probability is 0.80 in the fiducial population model and 0.45–0.93 over alternatives. The result is conditional on the published parallax and on the population model. An idealised simulation suggests that xallarap by an ordinary stellar companion is unlikely to explain the small parallax, but only a joint fit of the OGLE and Gaia data can exclude it. We nickname the lens Steppenwolf.

## Appendix A: Galactic model

All quantities are evaluated on a grid of 900 masses (0.08–60 M☉, uniform in ln M) and 700 lens distances (0.2–7.9 kpc). The source distance is D_S = 8.0 kpc, the Sun is at R₀ = 8.2 kpc, and the sightline is l = 356.89°, b = −4.56°.

- Coordinates: Galactocentric x = R₀ − D cos b cos l (towards the Sun), y = D cos b sin l, z = D sin b; R = √(x² + y²).
- Geometry: θₑ = √(κ M π_rel), πₑ = √(π_rel/(κM)), π_rel = 1/D_L − 1/D_S (mas, kpc), κ = 8.144 mas M☉⁻¹. θₑ is positive by construction; the θₑ likelihood is evaluated only at these physical values.
- Lens number density (arbitrary units): n = exp(−R/2.6 kpc) exp(−|z|/0.3 kpc) + 4.0 exp(−r_b/0.7 kpc), with r_b = √(x² + y² + (z/0.4)²). The bulge term is an oblate spheroid with no bar angle; a bar tilted by 27° is tested in Appendix B.
- Event rate: the rate of events per source with lens mass in d ln M, distance in dD_L and timescale in dtₑ is dΓ = n(D_L) D_L² φ(M) × 2θₑ × μ f(μ) |dμ/dtₑ| dtₑ d ln M dD_L, where φ(M) = dN/d ln M per unit number density, 2θₑ is the angular cross-section, μ f(μ) dμ is the flux of lenses with relative proper motion μ, and μ = θₑ/tₑ gives |dμ/dtₑ| = θₑ/tₑ². The proper-motion vector is a two-dimensional isotropic Gaussian with 4.5 mas yr⁻¹ per axis, so f(μ) ∝ μ exp(−μ²/(2 × 4.5²)) is the speed distribution. Together dΓ ∝ n D_L² φ(M) θₑ² μ f(μ)/tₑ², which we average over tₑ = 200 ± 10 d (Gaussian).
- Stars: φ(M) ∝ $(M/0.5)^{-0.3}$ for M < 0.5 and $(M/0.5)^{-1.3}$ for 0.5–1.0 M☉, zero above. Absolute G magnitude is interpolated from (0.08, 15.5), (0.2, 12.0), (0.4, 9.6), (0.6, 7.9), (0.8, 6.0), (1.0, 4.6). Stars are allowed only if M_G + 5 log₁₀(100 D_L) + A_G ≥ G_lim (A_G = 1.5, G_lim = 21.0).
- Remnants, as fractions of the stellar number: white dwarfs 10 % (log-normal, median 0.6 M☉, σ_lnM = 0.15), neutron stars 1 % (1.35, 0.07), black holes 0.3 % (7.8, 0.35).
- Parallax likelihood: L_π = exp(−(πₑ² + r²)/(2σ_π²)) I₀(πₑ r/σ_π²), with r = 0.0583 and σ_π = 0.02 per component. This is a two-dimensional Gaussian around the published vector, marginalised over its direction.
- θₑ likelihoods: core only N(θₑ; 2.73, 1.63); longer-event mixture 0.81 N(2.73, 1.64) + 0.19 N(2.73, 4.97); fiducial 0.56 N(θₑ; 2.73, 1.63) + 0.44 N(θₑ; 2.73, 6.5) (Section 4).
- Prior class probabilities (Table 5, first row) are sums of dΓ over each class; posterior probabilities are sums of L × dΓ. The Bayes factor is (posterior/prior) for black holes divided by (posterior/prior) for all other classes combined.

Alternative models change one or two of these settings, as listed in Table 7. Posterior samples (mass, distance, θₑ, πₑ, geocentric μ, class, and the heliocentric relative proper motion of Section 7 as north and east components) for the fiducial model are provided with this paper.

## Appendix B: Monte Carlo check of the event rate

To check the grid calculation, we simulate lenses directly. We draw 6 × 10⁷ lenses per model. Each lens gets a distance from n(D) D², a class and mass from the same number fractions and mass functions, and a relative proper motion. Each draw is weighted by its event rate θₑ μ (the D² and density factors enter through the sampling), then by the likelihoods of the observed tₑ (200 ± 10 d), |πₑ| and θₑ, and luminous main-sequence lenses are removed. No Jacobian is needed, because the timescale of each simulated event is compared directly with the observed one. We use four kinematic and density set-ups: (1) the grid assumptions (isotropic proper-motion vectors, 4.5 mas yr⁻¹ per axis); (2) the same with a bar tilted by 27° from the Sun–centre line (exponential, scale lengths 1.58, 0.62 and 0.43 kpc, Dwek et al. 1995, with the same total bulge number); (3) explicit three-dimensional velocities with the measured source proper motion; and (4) the same with the tilted bar. Explicit velocities mean flat disk rotation at 235 km s⁻¹ with dispersions (30, 25, 20) km s⁻¹, a non-rotating bulge with dispersions of 110 km s⁻¹ (100 km s⁻¹ vertically), natal kicks of 200 km s⁻¹ (neutron stars) and 50 km s⁻¹ (black holes), and a solar motion of (11.1, 12.24, 7.25) km s⁻¹.

Set-up 1 checks the numerical implementation of the grid: it uses the same physical assumptions, so its agreement (Table 10) validates the arithmetic, not the Galactic model itself. Set-ups 2–4 and Table 11 test some of the model's kinematic simplifications; the population settings are tested in Table 7.

**Table 10.** P(black hole) from the Monte Carlo (about 2000–3800 effective samples each, so the statistical error is about 0.01) compared with the grid.

| θₑ likelihood | Grid | MC (1) same assumptions | MC (2) tilted bar | MC (3) explicit velocities | MC (4) velocities + bar |
| --- | --- | --- | --- | --- | --- |
| fiducial (core + tails) | 0.877 | 0.880 | 0.887 | 0.890 | 0.893 |
| 1.26 mas | 0.936 | 0.937 | 0.941 | 0.944 | 0.946 |
| 2.5 mas | 0.845 | 0.850 | 0.857 | 0.863 | 0.866 |
| no θₑ | 0.799 | 0.807 | 0.814 | 0.824 | 0.827 |

**Table 11.** Monte Carlo with explicit velocities: black-hole natal kick and source proper motion (about 1300–1900 effective samples each). The first column gives the class probabilities (MS, WD, NS, BH) from the event rate, tₑ and the blend limit alone.

| Set-up | Rate-only prior (MS, WD, NS, BH) | P(BH), core only | P(BH), fiducial | P(BH), no θₑ |
| --- | --- | --- | --- | --- |
| axisymmetric bulge, BH kick 0 km s⁻¹ | 0.19, 0.12, 0.03, 0.66 | 0.921 | 0.906 | 0.845 |
| axisymmetric bulge, BH kick 50 km s⁻¹ | 0.19, 0.12, 0.03, 0.65 | 0.910 | 0.894 | 0.834 |
| axisymmetric bulge, BH kick 100 km s⁻¹ | 0.22, 0.13, 0.04, 0.61 | 0.892 | 0.873 | 0.802 |
| tilted bar, BH kick 0 km s⁻¹ | 0.21, 0.12, 0.03, 0.64 | 0.919 | 0.904 | 0.843 |
| tilted bar, BH kick 50 km s⁻¹ | 0.22, 0.12, 0.04, 0.62 | 0.910 | 0.894 | 0.830 |
| tilted bar, BH kick 100 km s⁻¹ | 0.24, 0.13, 0.04, 0.60 | 0.894 | 0.875 | 0.803 |
| source proper motion ± 1σ in μ_l or μ_b (kick 50) | – | – | 0.884–0.895 | 0.821–0.833 |

With explicit velocities the rate-only prior favours black holes more than the grid does (0.60–0.66 against 0.37), because the velocity distribution differs from the isotropic one; after the data the two agree within 0.02–0.03.

## Data availability

All data are public: Gaia DR4 (ESA Gaia Archive: source catalogue, VariMicrolensing table, epoch photometry, golden-sample epoch astrometry of the comparison events and of the sources used for scan angles), Gaia DR3 astrophysical parameters, the parameters published by Poleski et al. (2021), and the observation dates of the public OGLE early-warning light curve. The fiducial posterior samples are deposited with this paper on Zenodo (doi:10.5281/zenodo.25138229). The scripts for the Galactic-model calculation and the Monte Carlo simulations (Sections 5 and 6, Appendices A and B) are deposited with the samples and are also available at https://github.com/Armanghavami/OGLE-2015-BLG-0142L-black-hole; other analysis code is available from the author on request.

## Acknowledgements

This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium, and of results published by the OGLE collaboration. AI tools were used to help with data analysis and drafting; the author takes full responsibility for the content.

## References

- Dominik M., Sahu K. C. 2000, ApJ 534, 213.
- Dwek E. et al. 1995, ApJ 445, 716.
- El-Badry K. et al. 2023a, MNRAS 518, 1057.
- El-Badry K. et al. 2023b, MNRAS 521, 4323.
- Gaia Collaboration, Brown A. G. A. et al. 2026, arXiv:2612.06191.
- Gaia Collaboration, Panuzzo P. et al. 2024, A&A 686, L2.
- Golovich N. et al. 2022, ApJS 260, 2.
- Gould A. 2000, ApJ 542, 785.
- Gould A. 2004, ApJ 606, 319.
- Hernández J. et al. 2026, arXiv:2612.03167.
- Kaczmarek et al. 2026, arXiv:2612.06217.
- Lam C. Y. et al. 2020, ApJ 889, 31.
- Lam C. Y. et al. 2022, ApJL 933, L23.
- Lam C. Y., El-Badry K., Simon J. D. 2024, arXiv:2411.00654.
- Miller-Jones J. C. A. et al. 2021, Science 371, 1046.
- Moe M., Di Stefano R. 2017, ApJS 230, 15.
- Mróz P., Udalski A., Gould A. 2022, ApJL 937, L24.
- Paczyński B. 1986, ApJ 304, 1.
- Poindexter S. et al. 2005, ApJ 633, 914.
- Poleski R. et al. 2021, Acta Astron. 71, 1.
- Pucek A. J., Kaczmarek Z., Wyrzykowski Ł. et al. 2026, arXiv:2611.40017.
- Sahu K. C. et al. 2022, ApJ 933, 83.
- Smith M. C., Mao S., Paczyński B. 2003, MNRAS 339, 925.
- Wyrzykowski Ł. et al. 2026, arXiv:2612.04044.
