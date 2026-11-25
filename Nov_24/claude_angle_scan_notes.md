# Nov 24 angle scans: spectral fit (notes by Claude)

Script: `fit_angle_spectra.jl` (adapted from `Nov_23/fit_angle_spectra.jl`). It bins the SPE files into
`*_binned.h5` if needed (skip 50, 50 intervals), subtracts the −1 ps step, and fits the 0 ps and +1 ps
spectra at each angle for n2, β and the carrier coupling Y. GDD, Ie and τe come from the Nov 19 model. The
pump timing (t0, τ0) comes from this directory's time scan, and the thickness at each angle from this
directory's reflectivity (`thickness_vs_angle.csv`). Pump powers: 45 µW parallel, 48 µW perpendicular.

## Timing

- `SiThinFilm_timeScan_1` (11:56, before the raster scan) was fit with the Nov 19 model: mean D = 1.6732 µm,
  GDD 8666 fs², delays ≤ 2.5 ps, `neighbor_sigma` errors over 900–950 nm. Result: t0 = +507.6 ± 0.5 fs,
  τ0 = 37.1 ± 0.8 fs, reduced χ² 186. The same fit gives n2 = 5.24 × 10⁻¹⁴ cm²/W, β = 2.24 cm/GW,
  Y = −1.11 × 10⁻⁷ − 0.34 × 10⁻⁸ i, n2/(β λq/4π) = 3.2.
- In `pp.log` the time-scan 0 fs step is at −1.289417 mm, the same place as on Nov 23. The angle-scan 0 ps
  step is at −1.214490 mm, so t = 0 was moved 499.9 fs earlier between the two scans. That puts the angle-scan
  0 ps step at the pump peak: −499.9 + 507.6 = +7.7 fs.
- The χ² delay scan gives δt = −40.3 fs from that value, so the 0 ps step is about 33 fs before the pump
  peak. The Nov 23 offset (+88 fs) is gone. The 0 ps spectra now sit at the steep part of the Kerr
  response, so Σχ² rises fast with δt (397 at the minimum, 1213 at δt = 0).
- The time scan has a second feature at nominal +2.9 to +3.4 ps: a negative phase dip of about −9 mrad
  on top of the carrier, after which the carrier phase drops to about 0 while the amplitude stays at about
  −0.0035. It lies outside the angle-scan delays and outside the fit range. Its cause is not known; a pump
  reflection or a stage problem are possibilities.

## Results (δt = −40.3 fs)

| | per-angle D (Nov 24 reflectivity) | mean D |
|---|---|---|
| n2[100] | 4.70 × 10⁻¹⁴ cm²/W | 4.69 × 10⁻¹⁴ cm²/W |
| σ (n2) | −0.339 ± 0.009 | −0.337 ± 0.014 |
| δ (n2) | 0.149 ± 0.004 | 0.151 ± 0.007 |
| β[100] | 2.42 cm/GW | 2.34 cm/GW |
| σ (β) | −0.376 ± 0.036 | −0.389 ± 0.059 |
| δ (β) | 0.106 ± 0.019 | 0.111 ± 0.030 |
| θ0 | 310.4° ± 0.3° | 310.5° ± 0.5° |
| anisotropy reduced χ² | 3.6 | 9.6 |

- n2[110]/n2[100] = 1.17 and β[110]/β[100] = 1.19.
- The per-angle spectral fits have median reduced χ² 5.4 (parallel) and 5.2 (perpendicular), range 3–8,
  with no outliers. The main systematic misfit is the +1 ps amplitude above 935 nm, where the model is
  less negative than the data at every angle.
- Here the per-angle thickness matters, unlike on Nov 23. It cuts the anisotropy χ² from 9.6 to 3.6. The
  360° harmonic of β falls from 12.4% to 3.7% (parallel) and from 15.9% to 6.5% (perpendicular). The
  reflection spectra were taken at the same spot as the angle scans, so the once-per-revolution thickness
  change (±0.9 nm) shows up in β through the Fabry–Perot phase, and the reflectivity corrects most of it. The
  n2 harmonic is below 1% either way.
- θ0 = 310.4° matches Nov 23 (311.3°), even though the sample was removed and replaced.
- **Carrier coupling:** Y(perp)/Y(par) = 0.97 after power scaling, as on Nov 23 (0.96). Im Y/Re Y is
  +0.15 (parallel) and +0.12 (perpendicular); Re Y ≈ −1.2 × 10⁻⁷.

## Comparison with Nov 19 and Nov 23

| | Nov 19 angle scans | Nov 23 angle scans | Nov 24 angle scans | Nov 24 time scan |
|---|---|---|---|---|
| n2 (parallel mean) | 6.8 × 10⁻¹⁴ | 3.2 × 10⁻¹⁴ | 5.1 × 10⁻¹⁴ | 5.2 × 10⁻¹⁴ |
| β (parallel mean) | 2.1 | 2.6 | 2.7 | 2.2 |
| n2 / (β λq/4π) | 4.4 | 1.6 | 2.6 | 3.2 |
| Im Y / Re Y | −0.04 | +0.32 | +0.15 | +0.03 |
| Re Y | −1.54 × 10⁻⁷ | −0.73 × 10⁻⁷ | −1.19 × 10⁻⁷ | −1.11 × 10⁻⁷ |
| σ (n2) / δ (n2) | −0.27 / 0.37 | −0.39 / 0.23 | −0.34 / 0.15 | |
| σ (β) / δ (β) | −0.33 / 0.44 | −0.39 / 0.21 | −0.38 / 0.11 | |

- The Nov 23 halving and rotation are mostly gone: n2 and Re Y are back to about 75% of Nov 19, and the
  time scan has Im Y/Re Y ≈ 0, as on Nov 19. The angle scans still show a smaller rotation (Im Y/Re Y
  ≈ +0.14, n2/(βλq/4π) 2.6 against 3.2 in the time scan). The angle-scan 0 ps step sits on the rising edge
  of the pump, so n2 and β there depend strongly on δt and on τ0; a few fs of timing error rotates X.
- σ is stable across the three days at about −0.34 to −0.39 for both n2 and β. δ is not: it fell from 0.37
  (Nov 19) to 0.23 (Nov 23) to 0.15 (Nov 24) for n2. δ is set by the ratio of the perpendicular to the
  parallel response, so it also depends on the two pump powers and on pump–probe overlap for each pump
  polarization. Those are worth checking before δ is quoted.

## Processing details

- Binning: `TA.bin4_and_output(prefix, 3, 0:35; skip=50, intervals=50)`. Phase and amplitude come from
  `TA.SIfuncs(80, 240; phase_unwrap=false)` with `first_pump_on = 2`. The signs match earlier days: the
  0 ps Kerr phase is positive and the +1 ps carrier phase is negative.
- The `_pp.h5` files list delays of −1000, 0 and +1000 fs for every angle in both scans. All 108 SPE files
  are present for each scan.
- Thickness: 30°, 40°, 210° and 330° have no reflection spectrum and use linear interpolation between their
  neighbors.
- `main(fit_delay=false, δt=-40.3)` skips the delay scan. `main(per_angle_D=false)` uses the mean thickness
  and writes the `_Dfixed` figures.
- The time-scan fit was done interactively with `si_maps`, `neighbor_sigma`, `bases` and `linfit` from
  `Nov_19/fit-si-membrane-reflL.jl`, with D = 1.6732 µm and delays ≤ 2500 fs, starting from t0 = 505 fs
  (a coarse scan over 300–650 fs put the minimum there) and τ0 = 35 fs.

## Open questions

1. Sample angle and pump polarization of `SiThinFilm_timeScan_1`, which are needed to compare its n2 and β
   directly with the angle scans.
2. The +3 ps feature in the time scan.
3. Why δ keeps changing from day to day while σ and θ0 are stable.
4. The absolute irradiance: n2 and β still use the assumed Ie of the Nov 19 model. The raster scan
   `SiThinFilm_Raster1` (44 µW) can give it.
