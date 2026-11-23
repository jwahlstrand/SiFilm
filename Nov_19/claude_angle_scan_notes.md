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

## Spectral fit: separate n2 and β anisotropy

`fit_angle_spectra.jl` fits the full background-subtracted spectra (amplitude
and phase, 900–950 nm, 0 ps and +1 ps steps) at each angle with the
chirped-probe slab model of `fit-si-membrane-reflL.jl` (D, GDD, t0, τ0 and the
assumed irradiance from the time-scan fit), giving n2, β and the carrier
coupling Y per angle. n2(φ) and β(φ) are then fit to the anisotropy model with
separate (X100, σ, δ) and a shared θ0. Absolute values inherit the assumed
irradiance; σ and δ do not.

Delays: the t = 0 stage position was reset between the time scan and the angle
scans, which puts the angle-scan steps 100.2 fs later on the time-scan delay
axis (stage positions in pp.log). A scan of the summed χ² over a common delay
shift puts the minimum at −6.8 fs from that value, so the stage-log delays are
confirmed to within about 7 fs. At 260° the 0 ps and +1 ps spectra match the
time scan at nominal +100 and +1100 fs in size and sign.

Results (δt = −6.8 fs):

| | X100 | σ | δ | X[110]/X[100] |
|---|---|---|---|---|
| n2 | (6.34 ± 0.03) × 10⁻¹⁴ cm²/W | −0.269 ± 0.010 | 0.370 ± 0.005 | 1.13 |
| β | 1.88 ± 0.06 cm/GW | −0.35 ± 0.07 | 0.43 ± 0.03 | 1.18 |

θ0 = 309.2° ± 0.5°; reduced χ² of the anisotropy fit = 27; per-angle spectral
fits have reduced χ² 2.6–8.7 (parallel) and 0.8–5.3 (perpendicular).

Observations:

1. **n2 follows the anisotropy model closely.** Its 360°-period variation is
   1.8% of the mean.
2. **The slow variation in the parallel data is in β.** β (parallel) has a
   360°-period variation of 21% of its mean, which dominates the anisotropy χ².
   After removing the 90°-periodic part, it correlates with the angle-dependent
   reflectivity zero in SiFilm_Refl.h5 (r = 0.93; 0.67 for β perpendicular).
   The zero moves by ~1.2 nm with angle, i.e. the thickness (or tilt) at the
   probed spot changes, and the amplitude channel is sensitive to it. σβ and δβ
   are therefore not yet reliable; fitting with a per-angle D from the
   reflectivity zero is the next test.
3. **The carrier coupling Y is flat in angle but differs between scans:**
   Y(perp)/Y(par) = 0.72 after power normalization, as in the +1 ps phase.
   If this reflects a lower effective irradiance in the perpendicular scan, δ
   for both n2 and β is biased.

### Per-angle thickness from the reflectivity zero

The model is far more sensitive to thickness in β than in n2. Synthetic spectra
at D shifted by +1.2 nm of notch wavelength (δD = +2.2 nm), fit with the
mean-D bases, return n2 +4.0% and β +37% at χ² ≈ 1. Most of the β shift comes
from a ~4° rotation of the slab response, which moves part of the dominant
Kerr term into the 2PA term.

`fit_angle_spectra.jl` now uses each angle's reflectivity zero
(926.83–928.05 nm, D = 1.6749–1.6774 µm) to set its thickness
(`main(per_angle_D=false)` keeps the mean D). Delay shift unchanged
(δt = −6.8 fs).

| | X100 | σ | δ | X[110]/X[100] |
|---|---|---|---|---|
| n2 | (6.36 ± 0.02) × 10⁻¹⁴ cm²/W | −0.268 ± 0.008 | 0.371 ± 0.004 | 1.13 |
| β | 1.94 ± 0.04 cm/GW | −0.33 ± 0.05 | 0.44 ± 0.02 | 1.17 |

θ0 = 309.2° ± 0.4°; anisotropy reduced χ² 16 (27 with the mean D). The
360°-period part of β drops from 21% to 6.7% (parallel) and from 18% to 4.9%
(perpendicular); its correlation with the reflectivity zero drops from 0.81 to
0.31 (parallel). Per-angle spectral χ² improves only slightly (Σ 182 → 175
parallel, 85 → 79 perpendicular), so the pump-probe spectra alone do not
constrain D. The largest remaining β outliers are at 0° and 10° (parallel).

### Carrier coupling Y versus angle and the source of the carriers

The carrier basis is a population built up as the pump intensity is integrated
over time (`drive = cumsum(I)`), so Y is the coupling of that population to the
probe. The per-carrier response does not depend on crystal direction, so the
relative variation of Y tracks the carrier density.

Per-angle thickness fit:

| | Re Y | scatter | sin²2(φ−θ0) term | 360° harmonic | Im Y / Re Y |
|---|---|---|---|---|---|
| parallel | −1.54 × 10⁻⁷ | 2.3% | +2.9 ± 1.0% | 0.6% | −0.044 |
| perpendicular | −1.11 × 10⁻⁷ | 2.5% | +3.7 ± 1.1% | 0.6% | −0.036 |

- Re Y < 0 is the index decrease expected from free carriers; the small
  positive Im Y is a slight increase in absorption.
- The angle-to-angle scatter is ~6× the per-angle statistical error (0.4%),
  which points to drift in pump power or overlap during the scan.
- With the mean thickness the 360° harmonic of Y is ~2%.
- Y(perp)/Y(par) = 0.721 ± 0.021, independent of angle.
- A Drude estimate (optical mass 0.16 m₀, rough internal field) gives
  N ≈ 3–4 × 10¹⁷ cm⁻³ after the pump, good to about a factor of 2, ignoring
  band filling and gap renormalization. It does not depend on the assumed
  irradiance, because the fitted Y scales as 1/Ie.

**Pump two-photon absorption.** The Oct_06 power dependence at +1 ps
(`Oct_06/claude_powdep_notes.md`) has equal linear and quadratic terms near
50–60 µW. At 48 µW, two-photon absorption therefore makes about half of the
carrier signal (roughly 45–60%, uncertain by ~±50%). This assumes the same pump
spot size as on Oct 6.
- If the degenerate 2PA at 1024 nm had the anisotropy measured for the probe β
  ([110]/[100] = 1.17), Y would vary by ~8% with sin²2θ. The measured value is
  3 ± 1%. Either the degenerate anisotropy is weaker (~1.06) or the 2PA
  fraction was lower on Nov 19.
- A 50% fraction implies an internal irradiance near α/β ≈ 15–20 GW/cm²
  (α ≈ 25 cm⁻¹, β ≈ 1.5 cm/GW). That is about twice what the 11.1 GW/cm²
  placeholder gives inside the film, so absolute n2 and β may be ~2× high. The
  linear absorption at 1024 nm is itself uncertain by ~2×.

**Pump-plus-probe carriers.** These cannot cause the perpendicular/parallel
difference.
- The 0.72 ratio appears directly in the +1 ps phase. At that step (model delay
  ≈ 1057 fs, chirped probe 1/e field half-width ≈ 490 fs), the probe intensity
  at the pump time is ~8 × 10⁻⁵ of its peak.
- The +1 ps signal is therefore from pump-only carriers. Pumps at θ and θ + 90°
  see the same sin²2θ, so parallel and perpendicular should agree at equal
  effective irradiance.
- If pump-plus-probe carriers were in Y, they would need to be ~44% of the
  parallel Y to give 0.72 (using the perpendicular/parallel β ratio along
  [100], 0.36). Y(perp) would then fall by ~10% with sin²2θ; it rises by
  3.7 ± 1.1%.
- In the 0 ps step, carriers made by pump plus probe early in the chirped probe
  act on the later probe frequencies, which the model omits. Relative to
  pump-only 2PA carriers this scales as ~2(β_nd/β_dd)(I_q/I_e) times an overlap
  factor, and matters only if the internal probe irradiance is ≳10% of the
  pump's.
- Probe irradiance: the chirp lowers the peak by ~14×. Being on the film
  resonance raises the mean internal intensity to ~1.9× incident, versus ~0.5×
  at anti-resonance; the finesse is low (single-surface R ≈ 0.32). The ~70 nm
  fringe spacing keeps all of 900–950 nm near resonance. The pump sits at order
  2nD/λ ≈ 11.7, partway between. The slab model already includes these
  internal-field factors for the n2, β and Y terms. Unless the probe pulse
  energy approaches the pump's 16 nJ, the pump-plus-probe term is at the
  percent level.

**Implication.** The 0.72 ratio most likely reflects a lower effective pump
irradiance (spot size, overlap or power reading) in the perpendicular scan.
With about half the carriers from 2PA, Y scales between I and I², so 0.72
corresponds to an irradiance ratio of ~0.78–0.85. The perpendicular n2 and β
would then be low by that factor, giving δ ≈ 0.2–0.25 rather than 0.37. A
perpendicular-pump power dependence at +1 ps, at the same spot as a parallel
one, would settle it.
