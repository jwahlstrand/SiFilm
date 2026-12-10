# Dec 9 coarse power rasters (notes by Claude)

There are twelve 14 × 14 rasters, taken by `full-scan.py`. All are parallel, at 309.5°. Waveplate D
sets the power, at −34, −30, −25, −20, −15 and −5° (polarizations "par" to "par6").

| series | time | delay (`_power.h5` delay_line_1_ps) | meter power at start (µW) | camera power (µW) |
|---|---|---|---|---|
| `SiThinFilm_coarse_power1__*` | 12:43–13:54 | 0.00 ps | 21.6, 49.6, 106.7, 174.3, 245.6, 366.2 | 15.6, 55.0, 112.3, 177.8, 249.0, 357.4 |
| `SiThinFilm_coarse_power2__*` | 13:56–15:07 | 1.00 ps | 16.2, 53.7, 104.0, 175.7, 245.1, 364.8 | 21.8, 55.1, 112.1, 180.3, 249.5, 359.8 |

- **The two series differ in delay.** `full-scan.py` as saved here (PREFIX power2) moves delay line 0
  to 1.0 ps.
  - For power1, pp.log logs "absolute move to 0.000000 ps" (12:43:03).
  - For power2, it logs "1.000000 ps" (13:55:20, 13:56:37).
  - The `_power.h5` files agree.
  - The stage positions logged right after each move are reads taken before the move finished. The
    −2.698 mm reported at 13:55:20 is the 0 fs position that power1 used.
- **There are 17–18 saves per raster.** Each has a `_spot.h5` file of 276 frames and a reading in
  `_power.h5` at save 0. The 50-save power interval was never reached.
- **Powers are from the camera:** the mean of the on − off pump image sums over all spot files,
  ÷343.9 counts/µW (`../Dec_08/power_dependence.jl`).
  - The camera scatter is 2–3% within each raster.
  - The meter's single reading at save 0 is erratic at low power. For "par" at the same waveplate
    setting it reads 21.6 and 16.2 µW, while the camera gives 15.6 and 21.8 µW.

## Binning (`coarse_process.jl`)

The rebinned spectra are `..._rot3095_raster-<i>_binned.h5`, while the spot and power files are named
`..._rot309.5_raster-...`. TA takes one prefix for both.
- `coarse_raster/` holds symlinks to all of them under the `rot309.5` name (438 links). The data
  files are unchanged.
- `TA.process_sweep` writes the `_7_huge.h5`, `_info.h5` and `_bindict.jld2` files into
  `coarse_raster/`.

Settings are those of the fine rasters (`process.jl`), with center_pos (7, 7).

## Finding skipped shots

`TA.find_sweep_skips` was run on all 12 rasters, with threshold 2 mrad and halfwidth 50. No file was
ambiguous. Each reported slip was checked against the per-interval phase. All slips are in
`coarse_process.jl`:

| raster | save ⇒ slip (interval, fpo) |
|---|---|
| power1 par2 | 0 ⇒ (100, 4) |
| power1 par3 | 17 ⇒ (44, 4) |
| power1 par5 | 7 ⇒ (71, 4), 14 ⇒ (53, 4) |
| power1 par6 | 2 ⇒ (36, 4), 3 ⇒ (77, 4), 8 ⇒ (51, 4), 12 ⇒ (133, 4), 15 ⇒ (128, 4) |
| power2 par3 | 3 ⇒ (89, 4), 10 ⇒ [(56, 4), (83, 3)], 12 ⇒ (46, 4) |
| power2 par4 | 0 ⇒ (29, 4), 1 ⇒ (8, 4), 13 ⇒ (98, 4) |
| power2 par5 | 3 ⇒ (11, 4) |
| power2 par6 | 3 ⇒ (87, 4), 9 ⇒ (121, 4), 17 ⇒ (18, 4) |

The other four rasters have no slips. For power2 par3 save 10, the search returned only (88, 3). The
phase shows a slip 1 → 4 around intervals 52–60 and then 4 → 3 at 83, so it was set by hand to
[(56, 4), (83, 3)].

All bins have at least 9 shots.

## Maps vs. power (`coarse_raster_maps.jl`)

Outputs are `coarse_raster_maps.png`, `coarse_raster_maps.csv` and `coarse_overlap.csv`.

- Band-mean (900–950 nm) maps.
- Sums within 40 µm of the peak, minus the mean of the bins beyond 40 µm.
- A 2D Gaussian fit to the phase map.
- The summed spectrum, projected onto the series' 55 µW spectrum.

### +1 ps (power2)

| P (µW) | Σφ (rad µm²) | Σφ/P | peak (mrad) | σx, σy (µm) |
|---|---|---|---|---|
| 21.8 | −1.58 ± 0.04 | −0.0723 | −2.0 | 10.85, 10.71 |
| 55.1 | −4.59 ± 0.05 | −0.0833 | −5.7 | 11.31, 10.87 |
| 112.1 | −11.82 ± 0.07 | −0.1054 | −15.1 | 11.06, 10.89 |
| 180.3 | −23.96 ± 0.10 | −0.1329 | −31.1 | 10.98, 10.73 |
| 249.5 | −41.69 ± 0.11 | −0.1671 | −56.1 | 10.61, 10.54 |
| 359.8 | −83.76 ± 0.25 | −0.2328 | −115.7 | 10.25, 10.37 |

- **Fit of S/P = a + bP + cP²:**
  - Summed phase: a = −0.0680, b = −2.65 × 10⁻⁴, c = −5.3 × 10⁻⁷ (χ² 1.8).
  - Peak phase: χ² 1.6.
  - Carrier shares (one-, two-, three-photon) at 60.3 µW: 0.79, 0.19, 0.02 in the sum and 0.79,
    0.18, 0.03 at the peak.
  - Dec 8 (304°, power9) gave 0.83, 0.12, 0.04 at 56 µW, which scales to 0.825, 0.128, 0.046 at
    60.3 µW. So here the two-photon share is higher and the three-photon share lower.
- **Consistency with the fine raster and Dec 8:** Σφ/P at 55 µW is −0.0833 per µW. The fine raster3
  gives −0.0824 at 60.3 µW, and Dec 8 gave −0.0834.
- **The overlap narrows only from 11.1 to 10.3 µm over a 16× power range.**
  - Fitting the twelve widths to a pump^n ⊗ probe model gives a linear overlap σ1 = (11.4, 11.0) µm.
    The pump fraction f = σp²/σ1² is (0.37 ± 0.10, 0.21 ± 0.11), with χ² 2.0.
  - That makes the pump σp ≈ (6.9, 5.0) µm and the probe weight σq ≈ (9.1, 9.8) µm.
  - The camera pump spot (time-scan spot files, used in `raster_beta.jl`) is σ (10.4, 9.4) µm. With
    that pump, the order-n maps would narrow much more than observed.
  - The probe argues against the width fit. In the pump-off frames of the time-scan spot file
    (`SiThinFilm_timescan1_0_spot.h5`) the probe is σ (2.4, 2.7) µm, not about 9.5 µm. With that
    probe, σ1 ≈ 11 µm needs a pump of about 10.7 µm, as the camera shows.
  - So the higher-order part of the +1 ps signal is about as broad as the linear part, rather than
    pump^n ⊗ probe. Carrier diffusion cannot do this: √(2Dt) ≈ 0.06 µm at 1 ps for D = 18 cm²/s.
  - The summed and peak shares say the same thing independently: they are equal (0.79, 0.19, 0.02
    and 0.79, 0.18, 0.03), while the camera spot sizes predict a much smaller superlinear share in
    the sum.
  - The superlinear correction in `raster_beta.jl` (÷1.086) depends directly on this.
- **The amplitude part grows faster than the phase.** Im k/Re k of the summed spectrum goes from
  −0.06 at 22 µW to −0.23 at 360 µW. Σa reaches −14.6 rad µm² at 360 µW.

### 0 fs (power1)

| P (µW) | Σφ (rad µm²) | Σa (rad µm²) | k/P (per µW, vs. 55 µW) | shape residual |
|---|---|---|---|---|
| 15.6 | +0.56 ± 0.05 | −0.09 ± 0.11 | 0.0179 | 0.16 |
| 55.0 | +1.51 ± 0.06 | −0.10 ± 0.10 | 0.0182 | — |
| 112.3 | +2.35 ± 0.05 | −0.51 ± 0.09 | 0.0177 | 0.10 |
| 177.8 | +1.97 ± 0.06 | −0.84 ± 0.09 | 0.0168 | 0.23 |
| 249.0 | +0.41 ± 0.05 | −0.70 ± 0.08 | 0.0169 | 0.37 |
| 357.4 | −7.13 ± 0.10 | +0.23 ± 0.10 | 0.0182 | 0.60 |

- **The 0 fs signal is the positive Kerr phase plus the negative carrier phase, which grows
  superlinearly.**
  - Σφ/P falls steadily and changes sign above 250 µW.
  - In the spectra, the per-µW Kerr shape at 925–945 nm (phase and amplitude) is nearly unchanged.
  - The phase at 900–920 nm turns more negative with power.
  - Projected onto the 55 µW spectrum, the scale k/P stays at 0.017–0.018 per µW at all powers. The
    residual grows to 60% of the signal at 357 µW.
- **The Gaussian fits fail above 112 µW.** The 249 µW map (σx 4.9 µm, center +9.8 µm) and the 357 µW
  map are differences of a broad positive and a narrower negative part, so their center and widths
  mean nothing.
- **The 55 µW Σφ is 0.0275 per µW.** The fine raster2 gives 0.0247 per µW (60.3 µW, −5 fs relative to
  the time scan). The coarse series was not delay-matched to the time scan, and the waveplate rotation
  may shift t0 as the ND wheel did on Dec 8.

## Open points

- Fitting the 0 fs series with the slab model at each power, with Kerr ∝ P and carriers from the
  +1 ps fit, would test the 0 fs carrier term over a wide power range. Right now that term disagrees
  with the +1 ps spectrum (`claude_fine_raster_notes.md`).
- Why the superlinear +1 ps signal does not narrow the map: see the last section.

## Pump two- and three-photon coefficients from +1 ps (`pump_coefficients.jl`)

This uses the method of `../Dec_08/fit_internal.jl`. The population is built from the slab model's
internal pump irradiance as ∫[α I + β I²/2 + η I³/3] dt, with α(1024 nm) = 34.7 cm⁻¹. The +1 ps
band-mean phase fit S/P = a + bP + cP² then gives β = α (b/a)(g1 q1)/(g2 q2) and
η = α (c/a)(g1 q1)/(g3 q3).
- g_m is the model's +1 ps phase per µWᵐ.
- q_m are the spot factors: ⟨Fᵐ⟩/⟨F⟩ᵐ at the peak, or the area factors for the sums.

The results are in `pump_coefficients.csv`. Errors are from (a, b, c) only, not from α or the
irradiance.

| spot sizes | irradiance (GW/cm² per µW) | signal | β (cm/GW) | η (cm³/GW²) |
|---|---|---|---|---|
| camera (pump 10.4 × 9.4, probe 3.0 × 5.7 µm) | 0.290 | peak | 1.42 ± 0.18 | 0.025 ± 0.003 |
| | | sum | 2.48 ± 0.20 | 0.040 ± 0.002 |
| width fit (pump 6.9 × 5.0, probe 9.1 × 9.8 µm) | 0.310 | peak | 0.65 ± 0.08 | 0.0044 ± 0.0004 |
| | | sum | 0.77 ± 0.06 | 0.0039 ± 0.0002 |

- **Camera, peak** is the analysis that matches Dec 8, which gave β 0.94–0.96 ± 0.22 and
  η 0.032–0.034 cm³/GW² at 304°. The β here is larger because the two-photon share is larger (0.19
  against 0.13 at 60 µW).
- **With camera sizes the peak and the sum disagree by 1.7× in β**, because the superlinear signal
  does not narrow the map. The width-fit sizes make the two agree, but they contradict the probe
  image.
- **α must be taken at the pump wavelength** (1024 nm in the model). α at 925 nm (about 220 cm⁻¹,
  from `nSi_smooth`) would scale β and η up by 6.3×. The `nSi_smooth` fit gives 30.9 cm⁻¹ at
  1024 nm, against the 34.7 cm⁻¹ interpolated from Schinke. β and η are proportional to α.

## Why is the superlinear +1 ps signal as broad as the linear one?

**The excess map is broad (`coarse_raster_maps.jl`).** The excess is the +1 ps phase map per µW minus
the mean of the 22 and 55 µW maps per µW. It contains only the superlinear part and needs no
mixture model:

| P (µW) | excess at peak (mrad/µW) | σx, σy (µm) |
|---|---|---|
| 112.1 | −0.037 | 10.8 ± 0.4, 10.8 ± 0.4 |
| 180.3 | −0.075 | 10.8 ± 0.2, 10.6 ± 0.2 |
| 249.5 | −0.127 | 10.2 ± 0.2, 10.3 ± 0.2 |
| 359.8 | −0.225 | 9.8 ± 0.2, 10.1 ± 0.2 |

- The low-power (linear) map is σ (11.1, 10.8) µm.
- Carriers from two-photon absorption would give √(σp²/2 + σq²) ≈ (7.8, 7.2) µm, using the camera
  pump and the probe image. Three-photon carriers would give about 6.5 µm.

**The camera pump is the same Gaussian at all powers (`pump_spot_vs_power.jl`):**
- σ goes from 10.5 × 9.7 µm at 16–22 µW to 9.3–9.5 × 8.7–8.9 µm at 360 µW. That slightly
  narrower spot at high power predicts more narrowing, not less.
- Nothing beyond the Gaussian within ±28 µm: the wing fraction is ≤ 0.016.
- No saturation: at most 86 counts per frame.

**No heating is visible (`heating_check.jl`).**
- For the pump-off spectra of all 213 saves, I fitted the shift δλ of the transmission envelope in
  895–955 nm.
- δλ drifts steadily with time, from 0 to −0.08 nm over the 2.4 h.
- It does not follow the power. From power1 par6 (357 µW) to power2 par (22 µW) it keeps drifting
  in the same direction.
- A fit of δλ = time drift + κP gives κP = +0.007 ± 0.005 nm at 360 µW, or with a quadratic drift
  +0.006 ± 0.003. At 0.05 nm/K that is ΔT ≲ 0.3 K.
- The mean over all frames includes the pump-on frames, so the bound covers heating during the
  measurement.
- To make the excess signal, heating would have to roughly triple α(1024 nm), which takes tens of
  kelvin. Steady heating is excluded.
- The local heating from one pulse is about 2 K at the spot center (≈ 3 J/cm³ deposited at
  360 µW). It diffuses out of the spot in about 1 µs, long before the next pulse.
- The residual of the shift fit and the phase residual grow with time as well, not with power: the
  probe spectrum drifts.

**Pump depletion is too small to matter.** At the center at 360 µW (about 95 GW/cm² inside), the
pump loses:
- about 0.6% to linear absorption (already in the slab model);
- ≲ 1.6% to two-photon absorption;
- ≲ 4.5% to three-photon absorption, with the Dec 8 η;
- about 0.2% to free carriers.

Photons lost to two- and three-photon absorption make carriers. Clipping the center by 5% widens
the map by about 0.3 µm, against a 2.5–3 µm discrepancy.

**What is left.** The signal is superlinear in power but has the spatial profile of the linear
response. Still untested:
- The power axis: the camera and the meter agree within 5% from 16 to 365 µW, which cannot account
  for a 3× rise in S/P.
- A response to some property of the pump other than local fluence that changes with the
  waveplate setting.
- A data-processing effect that scales the map.

**The 1 MHz leak through the pulse picker carries about 10% of the average pump power** (pump only).
- Each leaked pulse is about 3 × 10⁻⁴ of a picked pulse: 0.07 nJ against 240 nJ at 360 µW.
- Its absorbed average power is about 0.2 µW, so the steady temperature rise is under 1 mK.
- Each leaked pulse makes about 10¹⁵ cm⁻³ of carriers at the center, linear in P.
- It plays no part in the broad superlinear signal.

## Processing checks, and a partly local superlinear signal

**Pump positions (TA centroids).** For 18 images from each of saves 0, 5 and 10 of every raster, I
compared the TA centroid of the whole on − off image with a Gaussian fit to the spot:
- The TA/fit slope is 0.97–1.00, lowest at 16–22 µW.
- The residual is ≤ 0.3 µm rms.

So the centroids neither compress nor blur the low-power maps enough to matter. (Check script not
kept; it can be rebuilt from `pump_spot_vs_power.jl` and `TA.pump_spot_centroids`.)

**Baseline ring.**
- The outer-ring mean of the raw band-mean phase is +0.06 mrad at 22 µW and −0.17 mrad at 360 µW. Its
  bin-to-bin spread grows from 0.06 to 0.56 mrad.
- Without ring subtraction, the excess maps (with a fitted offset) have the same widths as before.
  So the subtraction does not hide narrowing.

**Narrow plus broad excess.** The excess per µW was fitted with a narrow Gaussian fixed at the
two-photon width (7.7 × 7.2 µm) plus a broad Gaussian of free width, with a common center:

| P (µW) | narrow (mrad/µW) | broad (mrad/µW) | broad σ (µm) | rss vs. one Gaussian |
|---|---|---|---|---|
| 112.1 | −0.013 ± 0.007 | −0.026 ± 0.005 | 12.0 ± 1.0 | 1.34 vs. 1.35 × 10⁻⁹ |
| 180.3 | −0.026 ± 0.008 | −0.053 ± 0.007 | 12.0 ± 0.6 | 1.96 vs. 2.02 × 10⁻⁹ |
| 249.5 | −0.067 ± 0.010 | −0.068 ± 0.008 | 12.6 ± 0.6 | 3.88 vs. 4.25 × 10⁻⁹ |
| 359.8 | −0.153 ± 0.012 | −0.093 ± 0.009 | 13.7 ± 0.6 | 8.82 vs. 11.1 × 10⁻⁹ |

- The broad part per µW grows about ∝ P, so the broad signal goes as P², and it is broader than the
  linear overlap.
- The narrow part grows faster, as P³ or more.
- Only at 250 and 360 µW do the data prefer two components over one.

**Per-interval test (`local_fluence.jl`).** Every interval of the +1 ps rasters gives one point:
- the signal S;
- x = P_k exp(−d²/2σ1²), with P_k the interval's camera power, d the pump-probe distance, and
  σ1 = (11.08, 10.79) µm the low-power map width. A linear response is S = κx.

Results:
- **Frame assignment is clean.** No more than 13 intervals per raster (of about 2,500) lie beyond 5σ
  of the per-raster line, 36 in all.
  - All are at large x, and 32 of them are weaker than the line.
  - None is below 30% of it, while misassigned frames would give zero or a sign-flipped signal.
  - Near the peak, any error in the interval's pump position or power lowers the signal, which fits
    these few weak points.
  - They are too few to affect the maps.
- **The slope κ of each raster** goes −0.095, −0.105, −0.133, −0.172, −0.219, −0.321 mrad/µW from 22
  to 360 µW. The offsets are ≤ 0.4 mrad.
- **One local curve S(x) for all rasters fits worse** than one line per raster: rms 2.73 against
  2.39 mrad.
- **Within the 360 µW raster, S does curve upward with x.** The fit S = ax + bx² gives bx/a = 0.44 ±
  0.02 at its maximum x. The local curve that would produce the growth between rasters needs 0.90.

So about half of the superlinear growth follows the local fluence, as two- and three-photon carriers
should. The other half follows the total power and is spatially broad: about P², σ ≈ 12–14 µm. The
two-component map fit says the same at 360 µW: 62% narrow, 38% broad.

The source of the broad P² part is not known. It is not heating, pump depletion, the 1 MHz leak, the
camera pump shape, the centroids, the frame assignment or the ring subtraction. With part of the
superlinear signal not local, the pump coefficients above (`pump_coefficients.jl`) overstate β and η,
and the superlinear correction of the irradiance is wrong in both size and form.

## Existing-data checks on the superlinear +1 ps signal

**Nothing before the pump arrives (`background_minus1ps.jl`).** The Dec 8 power scans power8
(20–180 µW) and power9 (30–390 µW) were taken parked at the overlap, at 304° parallel, with steps at
−1, 0 and +1 ps.
- The −1 ps band-mean phase is +0.1 mrad at every power. Its power-dependent part (S0 + aP + bP²) is
  −0.03 mrad at 377 µW, with an error of about 0.4 mrad. The +1 ps signal there is −138 mrad.
- The amplitude at −1 ps reaches −0.47 ± 0.15 × 10⁻³ at 377 µW, against −37.8 × 10⁻³ at +1 ps.
- The +1 ps signal per µW grows the same way as on Dec 9: −0.096 at 23 µW and −0.367 mrad/µW at
  377 µW.
- So the superlinear signal, broad part included, is made by the current pulse. It is at most 1% of
  something left over from earlier pulses that gives its own on − off signal.
- Not excluded: a steady state that is the same in pump-on and pump-off frames (slow compared with the
  chopper) and changes the response to the current pulse, such as charging or trapped carriers. Such
  a state is ∝ P and broad, and it would make the response ∝ P² and broad. A change of repetition
  rate tests it.

**Spectra of the narrow and broad parts (`excess_spectra.jl`).** The +1 ps excess per µW was fitted at
each wavelength with fixed narrow (7.7 × 7.2 µm) and broad (13 µm) templates, as summed spectra in
rad µm²/µW:

| | band-mean phase | amplitude/phase | correlation with linear spectrum |
|---|---|---|---|
| linear (22, 55 µW) | −0.075 | +0.04 | 1 |
| 250 µW, narrow | −0.025 | +0.25 ± 0.02 | 0.94 |
| 250 µW, broad | −0.068 | +0.18 ± 0.01 | 0.96 |
| 360 µW, narrow | −0.049 | +0.33 ± 0.02 | 0.87 |
| 360 µW, broad | −0.109 | +0.29 ± 0.01 | 0.88 |

- **Both parts of the excess carry 5–8× more amplitude per unit phase than the linear carriers.**
  So the superlinear signal is spectrally different from more of the same carriers.
- **The narrow and broad parts have similar spectra.** They look like one phenomenon spread over a
  width between the two templates, not two different ones. The templates are strongly correlated on
  the 6.2 µm grid, so the split itself is weak; the spectral difference from the linear part is not.
- Dec 8 power9 shows the same at the overlap peak: the +1 ps amplitude/phase goes from 0.03 at
  23 µW to 0.27 at 377 µW.

A larger absorptive part is what hotter carriers would give. Two-photon carriers start with about
1.3 eV of excess energy and three-photon ones with 2.5 eV, against 0.1 eV for one-photon carriers,
and 1 ps may not be enough for them to cool. That is untested, and it does not by itself explain the
width.

Testing for cooling needs data at later delays, but the usable delay range is limited. A pump-induced
phase can be measured only while the pump arrives before the reference, which trails the probe.

**Probe-reference delay (`fringe_delay.jl`).** The mean interferogram of a coarse raster file,
resampled onto a uniform frequency grid, has its fringe peak at τ = 3.41 ps. Two files (power1 par2
and power2 par2) agree to 0.1 fs.
- The fringe period at 925 nm is 0.84 nm, or 11 pixels, so the spectrometer resolves it easily.
- The phase-extraction window (cuts 80–240 on the 1600-point grid, 23.5 fs per bin) spans 1.9–5.6 ps,
  and τ falls at bin 145.
- With the probe chirp (GDD 4400 fs²), the 864–984 nm band spans about 1.2 ps in arrival time. If the
  reference carries the same chirp, the reference at the earliest wavelength comes about 0.6 ps
  sooner than τ.
- So pump delays up to about +2.5 ps keep the whole band clean. Past that, the band edge goes first,
  and past about 3.4 ps, carriers seen by both probe and reference cancel. A cooling test can use
  +1, +1.5, +2 and +2.5 ps.

**Room to lengthen τ.** The raw fringe visibility near the spectrum peak is 0.72 at 925 nm and 0.79
at 950 nm (61-pixel windows, mean of a power1 par2 save). That folds together the
probe/reference intensity imbalance and the spectrometer's resolution, so the resolution transfer at
11 pixels per fringe is at least 0.72. For a Gaussian line shape, that bounds the resolution at
≤ 0.25 nm FWHM (3.3 pixels). The transfer falls as exp(−aτ²), so in the worst case it is
0.72^((τ/3.41 ps)²):

| τ (ps) | fringe period at 925 nm | worst-case visibility factor | factor if 0.9 at 3.4 ps | usable pump delay |
|---|---|---|---|---|
| 3.4 | 0.84 nm, 11 px | 0.72 | 0.90 | ≈ 2.5 ps |
| 5 | 0.57 nm, 7.6 px | 0.49 | 0.80 | ≈ 4 ps |
| 6 | 0.48 nm, 6.3 px | 0.36 | 0.72 | ≈ 5 ps |
| 8 | 0.36 nm, 4.7 px | 0.16 | 0.56 | ≈ 7 ps |

The usable pump delay is τ − 0.6 ps (chirp) − about 0.3 ps (pump duration and rise). Phase noise grows
roughly as 1/visibility, and the extraction cuts must move with τ: the fringe peak sits at bin
τ / 23.5 fs, for example bin 255 at 6 ps.

**Hot-carrier cooling in Si: measured values (from the LLMwiki pages).**
- Sjodin, Petek & Dai, PRL 81, 5664 (1998), transient reflection grating: τc = 240 ± 30 fs for
  electrons 1.4 ± 0.6 eV above the band edge, constant up to ≈2×10²⁰ cm⁻³. It lengthens only above
  ≈5×10²⁰ cm⁻³, where screening sets in.
- Sabbah & Riffe, PRB 66, 165217 (2002), 28 fs reflectivity at 800 nm: τel-ph = 260 ± 30 fs at
  5.5×10¹⁸ cm⁻³, with 0.30 eV excess energy per carrier. The lattice-heating term was negligible
  before recombination (ΔT 0.3 K).
- Gunnella et al. (2016) and Di Cicco et al. (2020) are model fits near the damage threshold
  (≳10²¹ cm⁻³). Gunnella gives carrier → optical phonons 0.15–0.3 ps and carrier → acoustic 1.2–4 ps;
  Di Cicco gives a lumped τ1 ≈ 1 ps.

Our peak densities (roughly 10¹⁸–10¹⁹ cm⁻³) are below the screening regime. Sjodin's excess energy is
close to that of our 2PA carriers (1.3 eV) and covers most of the 3PA carriers (2.5 eV shared between
electron and hole). With τc ≈ 250 fs, +1 ps is about 4 τc, so only ≈2% of the excess energy remains.
The measured cooling times make hot carriers an unlikely explanation for the 5–8× larger absorptive
share at +1 ps. Ichibayashi & Tanimura (PRL 102, 087403, 2009) find a 240 fs electron cooling time
and lattice temperature by ≈2 ps. Tanimura et al. (2019) find that electrons 2–3 eV above the band
edge lose energy in 25–40 fs.

Lattice heat from the excess energy is too small to matter. Roughly 10¹⁹ cm⁻³ carriers with ≈1 eV
excess deposit ≈1.6 J/cm³, which heats the lattice by ≈1 K. At 925 nm that gives Δn ≈ +2×10⁻⁴,
against roughly −5×10⁻³ from the carriers, and an absorption change of order 1 cm⁻¹. That is about
two orders of magnitude below the absorptive excess. The band-gap energy stays in the carriers until
recombination (ns).

Band-gap renormalization could explain it but is untested. Sabbah & Riffe take its onset at a
critical density of 6×10¹⁸ cm⁻³, which is inside our 10¹⁸–10¹⁹ cm⁻³ range. A gap shrink ΔEg raises
the indirect absorption at 925 nm (ħω − Eg ≈ 0.22 eV) by about 2αΔEg/(ħω − Eg): ≈40 cm⁻¹ for 20 meV.
That is absorptive, switches on above a density threshold (so it is superlinear in P), and comes with
a positive Δn that partly cancels the Drude phase. Its absorption change scales with (ħω − Eg)
across the probe band, so the excess spectra can test it.

**Spectral-shape test for an edge shift (`excess_nk.jl`).** Each +1 ps summed spectrum is converted
to an area-integrated Δn and Δα by dividing by J = d ln t/dn̂, the response of the membrane's
normal-incidence transmission (D = 1.6762 µm, nSi_smooth) to a depth-uniform index change. The
membrane's transmission peak is at 927 nm (|T|² 0.90), where |J| = 21. At 900 and 955 nm, |T|² is
0.26–0.28 and |J| is 6.5. Band 900–955 nm.

| part | Δα/(k0 Δn), band means | Δα(950–955)/Δα(900–905) | edge-shift share at 925 nm |
|---|---|---|---|
| linear (22, 55 µW) | −0.14 | noisy (Δα crosses zero) | −1.6 ± 1.0 |
| excess 112 µW | −0.40 | 0.60 | −1.1 ± 0.7 |
| excess 180 µW | −0.43 | 0.76 | 0.2 ± 0.5 |
| excess 250 µW | −0.40 | 0.61 | 1.1 ± 0.7 |
| excess 360 µW | −0.63 | 1.63 | 2.5 ± 0.7 |

- The linear part converts cleanly: Δn is flat across the band, as a Drude term should be over 55 nm.
  It is the check that J is right.
- After the Fabry–Perot factor is removed, the superlinear part is 3–4.5× more absorptive per unit
  Δn than the linear part. The raw amplitude/phase ratio said 5–8×.
- The λ² + dα/dE fit does not separate the two shapes. Over 900–955 nm, λ² rises by 12% and dα/dE
  falls by 30%, and the fitted shares fall outside 0–1. The test is inconclusive for band-gap
  renormalization.
- The excess has structure that neither shape has: Δα peaks near 920–928 nm, and Δn steps near
  920 nm. Its |Δn| is larger on the blue side, and both features grow with power. In the raw
  spectra, the excess response is centered 5–8 nm bluer than the linear one:
  - at 360 µW, the phase extremum is at about 920 nm against 925–930 nm;
  - the amplitude zero crossing is at about 917 nm against 925 nm.
- A depth-uniform index change always gives a response centered on the membrane's own transmission
  peak. So the superlinear part does not act like a depth-uniform Δn̂. One possibility is a change
  that is not uniform in depth, which the Fabry–Perot field weights differently. That is untested.

**Depth-profile check (`excess_depth.jl`).** The membrane is cut into 100 slices. J for each slice
comes from characteristic matrices, and the uniform sum matches the Airy J to 1e-5. Profiles tried:
uniform, thin layers at the surfaces, and a thin layer at the middle. Each carries a complex index
change ∝ λ², and every combination is fitted by linear least squares. The rms residual is compared
with that of a fifth-order polynomial fit to the same spectrum, which stands in for the noise.
- The membrane is symmetric, and the weight of a slice in transmission is the product of the forward
  and reverse solutions. So a layer at the entrance face and one at the exit face give identical J.
  Transmission cannot tell the faces apart, only the distance from the middle. A surface layer has
  0.77× the uniform response at 925 nm, and a center layer 0.10×.
- The linear part fits as uniform (0.63× the smooth rms).
- Uniform alone fails more as power rises: 0.97×, 1.37×, 2.01× and 3.86× the smooth rms at 112, 180,
  250 and 360 µW. Surfaces alone and center alone are no better.
- Uniform + surfaces fits up to 250 µW (0.74–0.91×) and leaves 1.57× at 360 µW. But it does so with
  opposite-sign absorption: bleaching through the bulk (Δκ < 0) and stronger absorption at the
  surfaces, of similar size, with Δn almost all in the bulk. The two terms are subtracted to build a
  shifted resonance, so this is a curve-fitting solution, not a physical result.
- The depth profile does not give a clean explanation.

**Reading the converted spectra as a material feature.** The excess Δα peaks near 920–925 nm, and
the excess Δn is more negative on the blue side than the red side of that wavelength. An extra
absorption band centered near 920 nm (1.35 eV, about 30 meV wide) would give exactly this
Kramers–Kronig pair. The data cannot test that against an analysis artifact, because the feature sits
on the membrane's transmission peak (927 nm), at the center of the 55 nm band where the probe is
strong. A broadband probe spanning several Fabry–Perot orders (free spectral range about 70 nm) would
separate the two: a material feature stays at a fixed wavelength, while anything tied to the
membrane repeats with each order. It would also give the lever arm needed to separate λ² from dα/dE.
