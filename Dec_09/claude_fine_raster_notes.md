# Dec 9 fine rasters (notes by Claude)

`SiThinFilm_fine_raster2` (0 fs, 11:49–12:13) and `SiThinFilm_fine_raster3` (+1 ps, 12:14–12:39):
309.5°, parallel, 20 × 20 bins over ±42 µm (the Dec 8 grid). 37 and 39 saves.

Scripts:
- `process.jl`: parameters, skips;
- `fine_raster_maps.jl`: analysis. It writes `fine_raster_maps.png`, `fine_raster_spectra.png` and
  `fine_raster_maps.csv`.

The binned outputs are `SiThinFilm_fine_raster{2,3}-_20_huge.h5`, `-_20_info.h5` and
`-_bindict.jld2`, from `TA.process_sweep`.

## Inputs

- **Power.** The rasters have no `_power.h5` files, and no meter reading was logged between 11:27 and
  12:42. The pump camera's on−off image sum gives 60.3 µW for both rasters, with 2.1% and 2.5%
  scatter over the saves. That uses the 343.9 counts/µW calibration of
  `../Dec_08/power_dependence.jl`. The Dec 9 time scan gives 59.5 µW on the same scale, against
  60 µW in NOTES.md. The Dec 8 time scan gives 59.8 µW.
- **Probe center.** The Dec 7–8 value, (262, 186) px. The pump centroid in the time scan just before
  is (263.2, 187.2) px.
- **Stage position.** pp.log has a relative move of −0.149855 mm (+1000 fs) at 12:14:02, just before
  raster3. It reports the stage "now" at −2.698005 mm, which is the 0 fs position.
  - This is a stale read taken before the move finished. The same log line reported −2.922780 mm for a
    move to 0 ps at 11:45:42, which is the end position of the time scan.
  - The data confirm the delays. raster2 matches the time scan at −5 fs (below). raster3 has the
    negative-phase carrier spectrum of the plateau after +650 fs, with none of the 0 fs Kerr
    feature.

## Finding skipped shots

The procedure is the one in `../Dec_07/claude_raster_delay_notes.md`:
`TA.find_sweep_skips(pardict[p]; dir=".")` with the default threshold of 2 mrad and halfwidth of 50.

- **raster2:** one slip, in save 28. `find_sweep_skips` returns `(5, 4)`. No file is ambiguous.
  - The signal per interval (700 ± 50 px) moves from first_pump_on 1 (about +3 mrad) to 4 (about
    −3 mrad in pair (2,4)).
  - Interval 4 carries both: 1.35 mrad with 1 and 1.94 mrad with 4. It lies just below the threshold,
    so the slip happens inside it.
  - `process.jl` uses `(4, 4)`, which keeps the larger part of that interval.
- **raster3:** no slips. At +1 ps only the saves that pass near the overlap rise above 2 mrad, so a
  slip in a far save could be neither seen nor matter.
- No file is left out and no bin is empty. Counts per bin are 9–64, with a median of 11.

## Results

| | raster2 (0 fs) | raster3 (+1 ps) |
|---|---|---|
| time-scan match (900–950 nm) | −5 fs (misfit 0.09) | plateau, ≥ +650 fs (best +750, misfit 0.08) |
| raster/time-scan scale | 1.055 | 1.105 |
| peak phase (mrad) | +11.6 | −11.5 |
| overlap center x, y (µm) | −0.6, −0.6 | −1.0, −0.4 |
| σx, σy (µm) | 11.12, 11.22 (± 0.07) | 10.73, 10.97 (± 0.08) |
| Σ phase, 900–950 nm (rad µm²) | +1.491 ± 0.034 | −4.971 ± 0.036 |
| Σ phase per µW | +0.0247 | −0.0824 |
| Σ amplitude, 900–950 nm (µm²) | −0.18 ± 0.07 | −0.25 ± 0.07 |
| baseline (mrad) | +0.12 | +0.09 |
| rms Im G / max Re G | 0.038 | 0.041 |
| γ, full fit (µm) | +0.49, −1.19 (± 0.05) | +1.20, −1.33 (± 0.03) |
| delay gradient (fs/µm, 22.8 fs/nm) | +1.75, −0.90 (± 0.04) | 0.00, −0.32 (± 0.05) |
| σ2/σ1 | 0.43 | 0.37 |

- **The timing matches the time scan.** The 0 fs raster agrees with the time scan at −5 fs. That is
  within the resolution of linear interpolation between 50 fs steps; at ±50 fs the misfit is 0.40.
  The ND-wheel timing shift seen on Dec 8 has no counterpart here. Nothing changed between the two
  scans, which were 5 minutes apart.
- **The raster peak is 5–10% above the time scan.** The time scan's pump sits at the probe center,
  and the raster peak is the best overlap. With the overlap center within 1 µm of the grid center
  and σ ≈ 11 µm, centering alone accounts for under 1%. The rest is either power or pointing
  difference between scans, or the difference between the peak bin and a parked pump.
- **The +1 ps sum agrees with Dec 8.** Dec 8 raster2 (304°, parallel, 56 µW) gave −4.672 rad µm²,
  which is −0.0834 per µW. Today's −0.0824 per µW, at 309.5° and 60 µW, is 1% lower. Within the 2–4%
  power uncertainty, this means no change in the carrier signal between the days or between 304° and
  309.5°.
- **The overlap is well centered.** It sits within 1 µm of the grid center; on Dec 7 it was 5.7 µm
  off and on Dec 8 3 µm. The widths are 0.3–0.4 µm larger at 0 fs than at +1 ps. On Dec 7 the
  difference had the same sign (σ 9.9/10.9 at 0 fs vs 9.4/10.6 at +1 ps).
- **The 0 fs delay gradient is similar to Dec 7.** Today: (+1.75, −0.90) fs/µm. Dec 7 at 0° gave
  (+1.57, −0.72). It vanishes along x at +1 ps, as expected where the response is flat in delay.
  - The y value at +1 ps (−0.32) is small but nonzero. On Dec 7 it was −0.21.
  - The conversion uses the Dec 7 chirp of 22.8 fs/nm. The Dec 8 time scan gave 23.3.
- **Im G is mostly even, not a dipole.** Both maps show a negative core about 5 µm to +x of the peak,
  with positive flanks on either side in x. The γ·∇Re G term (a tilted dipole) does not reproduce
  this. So γ describes only the odd part of a 4% residual, and the dipole-fit residuals are 0.44–0.63
  of the dipole coefficient.
  - An even Im G means the in-quadrature part of the response has a different spatial profile from
    the main part. For example, it is narrower in x than the main part, and slightly offset. It is the
    same at 0 fs and +1 ps, so it does not come from the Kerr response or the delay gradient.
  - Whether the Dec 7–8 maps share it has not been checked. Their notes describe only the odd part.

## Absolute n2 and β from the rasters (`raster_beta.jl`)

The 0 fs and +1 ps spectra are fitted with the Nov 19 slab model:
- τ0 = 37.3 fs and t0 = −9.8 fs from `fit_timescan.jl`;
- the 0 fs model delay is −14.8 fs, from the −5 fs match.

The free parameters are n2, β, the complex carrier coupling Y and φ0. β comes from the 0 fs spectrum
alone, since the Kerr basis vanishes at +1 ps. The +1 ps spectrum sets Y, which the 0 fs spectrum
also partly constrains.

Three data sets are put on the model's irradiance scale:
- **A, raster peak spectra.** This is the Dec 8 method. The irradiance at the peak comes from the
  +1 ps map: r = S(peak)/ΣS = 1.278 × 10⁻³ µm⁻², ÷1.086 for its superlinear part. It uses the
  parked pump spot of the time scan (σ 10.4, 9.4 µm) and the Dec 8 carrier shares scaled to
  60.3 µW. The result is 17.8 GW/cm², or 0.295 GW/cm² per µW; Dec 8 had 0.300.
- **B, raster sums.** ΣS ΔA/E is the response per unit fluence. It needs no peak ratio, but it
  averages the 0 fs response over the delay gradient across the spot.
- **T, the time scan's 0 fs and +1000 fs steps**, at A's irradiance for its 59.5 µW.
  - Its spot files put the pump within 1.5 µm of the raster overlap peak.
  - There the 0 fs map is 0.99 and the +1 ps map 0.97 of its peak. So alignment changes T by at most
    3%, and it scales n2 and β together.

Each set gets four fits:
- joint;
- 0 fs alone;
- +1 ps alone (Y, φ0);
- 0 fs with Y fixed from +1 ps.

Each fit uses two carrier bases: "linear" (∫I dt) and "mixed" (Σ sₙ∫Iⁿ dt, with the +1 ps shares at
the peak, and weighted by overlap area for the sums). The full table is in `raster_beta.csv`.

| set | n2, all fits (10⁻¹⁴ cm²/W) | β joint | β 0 fs alone | β, Y from +1 ps | Im Y/Re Y at +1 ps |
|---|---|---|---|---|---|
| A peak | 4.00–4.09 | 0.68 ± 0.04 | 0.87–0.88 | 0.60–0.61 | −0.122 |
| B sum | 3.57–3.63 | 0.83 ± 0.03 | 0.98–0.99 | 0.77 | −0.095 |
| T time scan | 3.92–3.96 | 0.24 ± 0.03 | 0.45–0.47 | 0.19–0.20 | −0.214 |

β is in cm/GW. Where a range is given, it spans the linear and mixed carrier bases.

- **The carrier model makes no difference.** Mixed carriers change n2 and β by less than 0.02. At
  the pulse peak, ∫Iⁿ dt has reached half its final value for every n. So near 0 fs all orders
  are equally far along, and the share of two-photon carriers cannot change the 0 fs carrier term.
- **The 0 fs and +1 ps spectra disagree on the carrier absorption, in every set.** The 0 fs spectrum
  alone wants a smaller absorption-like part of Y (Im Y) than the +1 ps spectrum gives: close to zero
  for the rasters, half the +1 ps value for the time scan. Imposing the +1 ps Y lowers β by
  0.2–0.3 cm/GW; n2 barely moves. Possible causes, none tested:
  - a carrier response whose amplitude part builds up more slowly than ∫I dt, for example
    thermalization;
  - an error in the model's 0 fs amplitude shape.
- **The raster and the time scan differ in the amplitude channel at both delays.**
  - At 0 fs, β differs by about 0.4 cm/GW in each kind of fit.
  - At +1 ps, Im Y/Re Y is −0.10 to −0.12 for the rasters and −0.21 for the time scan.
  - Re Y agrees to 6%, and n2 agrees to 14% (A against T: 4%).

  So the phase agrees and the amplitude does not. That points to an amplitude systematic between the
  raster maps and the time-scan steps, not to alignment or the carrier model.
  - The amplitude definitions are the same (TA `SI_from_trace`: (|on| − |off|)/|off|).
  - The rasters average each bin over intervals in which the pump moves between saves.
- **A and B differ by 10–12% in n2.** For the 0 fs map, ΣS/u is 772 µm²; the corrected +1 ps
  ratio is 1/r_lin = 850 µm². A linear 0 fs map should be at least as broad as the linear overlap,
  so the superlinear correction looks too large. Its inputs are the Dec 8 carrier shares and the
  camera pump size.
- **Comparison with Dec 8 (304°):** β = 0.94–0.96 and n2 = 4.24. On that day the time scan and the
  0 fs power-scan spectra agreed on β.

**The powers here include the 1 MHz pulse-picker leak**, which is about 10% of the average pump
power. All irradiances in `raster_beta.jl` and `pump_coefficients.jl` are therefore about 10% high,
and the absolute n2 and β about 10% low. The correction is applied when final numbers are produced.

**Current answer:** n2 ≈ 3.6–4.1 × 10⁻¹⁴ cm²/W at 309.5°. β lies between 0.2 and 1.0 cm/GW depending
on the data set and on how the carrier term is treated. It is not determined until the amplitude
difference between the raster and the time scan is understood.
