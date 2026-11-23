# Angle scan analysis (SiThinFilm_angleScan_2 and _3)

Notes written by Claude on processing the crystal-angle scans. Scripts:
`process_angle_scans.jl` (binning and reduction to `Nov_19.jld2`) and
`fit_angdep_both.jl` (anisotropy fit, plot saved to `angdep_fit.png`).

`SiThinFilm_angleScan_1` is incomplete (4 SPE files) and is not used.

## Data structure

- 36 sample angles, 0°–350° in 10° steps (index `k` in `SiThinFilm_angleScan_N_k_pp.h5`).
- 3 delay steps per angle: step 0 = −1 ps, step 1 = 0 ps, step 2 = +1 ps.
- Binned with `skip=50, intervals=50`; processed with `process_SI(b, wls, 80, 240)`.

## Processing choices

- `first_pump_on = 2`, as in Oct_06. With `first_pump_on = 1` the bin pairing
  nearly cancels the pump-induced signal. With 2, the +1 ps free-carrier phase is
  negative and the 0 ps Kerr phase is positive.
- The −1 ps step has a flat phase offset of about +1.1 mrad at all wavelengths
  and angles. It is subtracted from the 0 ps and +1 ps steps, interval by interval.
- The probe spectrum peaks near 930 nm. At 0 ps the Kerr peak lies at pixels
  ~620–640 of the linear-ω grid (≈ 933 nm) for both pump polarizations, so the
  phase is averaged over 620:640 for both delays.
- Signals are normalized by pump power: 48 μW (parallel), 51 μW (perpendicular).
- Uncertainty: average over the pixel window first, then the variance of the
  50 interval values divided by 50 (squared standard error of the mean).

## Fit results, 0 ps (Kerr), probe 933.2 nm

Model as in `Oct_06/fit_angdep_both.jl`, with θ = φ − θ0 the angle between
the probe polarization and [100]. At sample angle φ ≈ 355° (set by eye, good to
a few degrees; NOTES.md) the membrane edges, which lie along <110>, are
horizontal and vertical, so θ ≈ 45° there. θ0 starts at 310° and is fit.
Uncertainties are scaled by sqrt(reduced χ²); reduced χ² = 6.8.

| parameter | value |
|---|---|
| n2 (rad/μW) | (2.401 ± 0.015) × 10⁻⁴ |
| σ | −0.312 ± 0.018 |
| δ | 0.540 ± 0.008 |
| θ0 | 310.1° ± 0.8° |

The model has 90° period in θ, and a 45° shift in θ0 gives the same curve with
σ → −σ/(1 − σ/2), n2 → n2(1 − σ/2). A start near θ0 = 0 converges to
θ0 = −4.9° with σ = +0.270. The orientation selects the branch with σ < 0: n2
is larger with the probe along <110> than along <100>.

Raw signal levels (×10⁻⁵ rad/μW): parallel varies between about 23 and 30,
perpendicular between about 3.6 and 7.4, both with clear 90° periodicity.

## Observations

1. **Slow variation in the parallel data.** In addition to the 90° pattern, the
   parallel signal varies slowly with angle (high near 0°/350°, low near
   120–130° and 310°). The perpendicular data does not show this as clearly. Most
   of the excess χ² comes from it. Possible causes are a residual change in spot
   position or thickness as the sample rotates.
2. **Free-carrier signal at +1 ps depends on pump polarization.** It is nearly
   independent of angle, but its magnitude is about 1.8 × 10⁻⁴ rad/μW for
   parallel and 1.25 × 10⁻⁴ rad/μW for perpendicular (ratio ≈ 0.69). Free
   carriers alone should not care about the relative pump/probe polarization, so
   this needs an explanation (e.g. pump spot or overlap differences between the
   two scans) before δ is trusted. Set `keys = [3]` in `fit_angdep_both.jl` to
   fit this delay.
3. **The 0 ps signal is not pure Kerr.** Free carriers generated during the
   pump pulse contribute negative phase at 0 ps, as in the Oct_06 analysis.
