# Dec 8 power dependence: n2 and β from the 0 fs spectra (notes by Claude)

Script: `fit_power_spectra.jl` (run `julia -t auto Dec_08/fit_power_spectra.jl`, about 2 min). Outputs are
`fit_power_spectra.csv` (n2, β and Y per set, power and carrier model) and `fit_power_spectra.png`.

## Method

- The model is the chirped-probe slab model of `../Nov_19/fit-si-membrane-reflL.jl`, applied as in
  `../Nov_24/fit_angle_spectra.jl`. At each power, the 0 fs and +1 ps spectra (with the −1 ps step
  subtracted) are fitted together for (n2, β, Re Y, Im Y). The +1 ps step pins the carrier coupling Y.
  The 0 fs step then separates n2 (mostly phase) from β (amplitude).
- The basis spectra are scaled by P/48 µW, with P the camera power of `power_dependence.jl`. Absolute
  n2 and β inherit the assumed irradiance of the Nov 19 model, and today's spot differs. A constant n2
  or β with power means the signal is linear in P. Ratios between sets are meaningful.
- **Data.** 900–950 nm, every 10th point (66 wavelengths). The Fourier window correlates about 10
  neighboring samples.
- **Timing.** There is no Dec 8 time scan. The delay offset t0 is fitted per set by the summed χ² of
  all powers. It comes out at −14 (power4), −44 (power5), −40 (power6) and −35 fs (power8). The model
  GDD of 8666 fs² fits better than the 10400 fs² implied by the Dec 7 shift of the Kerr feature
  (22.8 fs/nm).
- **Carrier basis.** In the "linear" model the population is built up as ∫I dt, as in the angle scans.
  In the "mixed" model the ∫I² dt part is weighted by the one-/two-photon split of the +1 ps fit. The
  mixed basis fits slightly worse (Σχ² up 10%) and changes n2 and β by under 2% at low power. The
  numbers below use the linear basis.

## Results

| set | | n2 (≤ 90 µW) | n2 change per 100 µW | β (≤ 90 µW) | β change per 100 µW |
|---|---|---|---|---|---|
| power4 | 349.9° par | 6.40 ± 0.02 | +1% | 2.23 ± 0.03 | +9% |
| power5 | 349.9° perp | 1.36 ± 0.02 | +17% | 0.59 ± 0.03 | +21% |
| power6 | 304° perp | 2.45 ± 0.01 | +14% | 0.52 ± 0.02 | +80% |
| power8 | 304° par | 5.35 ± 0.01 | +1% | 1.14 ± 0.02 | +23% |

(n2 in 10⁻¹⁴ cm²/W, β in cm/GW, both with the model's assumed irradiance; statistical errors scaled by
√χ².)

- **The parallel n2 is linear in pump power.** The fitted coefficient is flat to 1% per 100 µW at both
  angles, from 12 to 185 µW. There is no sign of a higher-order phase term.
- **The perpendicular n2 rises 14–17% per 100 µW.** The perpendicular Kerr signal is 2–5× smaller than
  the parallel one, while the carrier signal is the same for both polarizations, so a fixed carrier
  misfit is a larger fraction of it. The perpendicular n2 also depends on t0, by about 6% per 10 fs.
  This rise is more likely leakage than a real nonlinearity.
- **β rises with power in every set** (9–80% per 100 µW). It comes from the 0 fs amplitude, which also
  holds the carrier absorption (Im Y) built up during the pulse. As carriers become a larger share at
  higher power, β absorbs more of the model's carrier error.
  - Pump-probe three-photon absorption (two pump photons and one probe photon) would also do this.
    It is instantaneous like β, scales as P² and follows I²(t), so a fit with only a P-scaled β term
    puts it into an apparent β that grows with power. `claude_power9_notes.md` establishes
    three-photon carrier generation by the pump. The pump-probe coefficient is a different one, but
    its presence is likely.
  - These data cannot separate it from carrier-model leakage. That needs a fit with an I²-driven term
    (η, with its refractive partner n4) and a carrier basis that includes ∫I³ dt buildup. If the rise
    is three-photon absorption, β at about 50 µW is biased high by roughly 5–10% for parallel.
  - The parallel n2 is flat with power, so there is no sign of a P² phase (n4) term.
- **The fit quality falls with power.** Reduced χ² goes from about 1 at 20 µW to 50–110 at 180 µW,
  roughly as P², which is a constant fractional misfit of a few percent. The largest misfit is the
  shape of the +1 ps amplitude, the same one noted on Nov 24. It is a pure carrier spectrum, so the
  carrier spectral model is the weak point. Only the ≤ 90 µW values (reduced χ² ≲ 6) are used below.

## Anisotropy from four sets

θ0 = 310.4° is taken from the Nov 24 angle scans. It was stable from Nov 19 to Nov 24 and through a
remount. Then 304° is θ = −6.4° (near [100]) and 349.9° is θ = 39.5° (near [110]). The four low-power
values fix X100, σ and δ of the Nov 24 model, with one degree of freedom left over:

| | X100 | σ | δ | χ² (1 dof) |
|---|---|---|---|---|
| n2 | 5.28 ± 0.02 | −0.444 ± 0.009 | 0.274 ± 0.005 | 2.4 |
| β | — | — | — | 615 |

- **n2 is consistent with the model.**
  - The parallel ratio n2(349.9°)/n2(304°) is 1.20. That is what σ = −0.44 predicts, independently of
    δ, assuming equal irradiance at the two angles.
  - The errors are statistical only. The timing systematic of the perpendicular n2 is about ±0.03 on δ.
  - Compared with earlier days, σ is larger in magnitude (Nov 24: −0.34; Nov 19–24 range −0.34 to
    −0.39). δ (0.27) lies between Nov 24 (0.15) and Nov 19 (0.37).
  - Both depend on the assumed θ0 and on the two angles seeing the same irradiance at the same
    thickness. The camera power and the unchanged overlap support the irradiance, but nothing today
    measured θ0.
- **β is not consistent with the model.** β(349.9°)/β(304°) for parallel is 1.96, against 1.19 for
  β[110]/β[100] on Nov 24. The perp/par ratios are 0.26 and 0.45. Given the power trends above, today's
  β is not reliable enough for anisotropy. A better carrier spectral model, or at least a check of the
  +1 ps amplitude misfit, would come first. If an unmodeled P² term is in β, its anisotropy (η's,
  not β's) is mixed in as well, which could account for part of the inconsistency.

## Next

- Fit all powers of a set jointly, with n2 and β scaling as P and an I²-driven term (η, n4) scaling
  as P². The carrier basis should be weighted by the one-, two- and three-photon split of the +1 ps
  power fit (`power9.jl`).
- The high-power scan (power9, to 390 µW) makes the carrier misfit dominate. Fitting it needs the
  carrier amplitude spectrum fixed, for example by letting the +1 ps step determine an empirical
  carrier spectrum instead of the model shape.
- A short time scan for each polarization would pin t0 instead of fitting it from the steps. That
  removes the main systematic on δ.
- The thickness at 304° and 349.9° from the Dec 8 reflectivity scan is in `claude_thickness_notes.md`:
  1.6752 and 1.6758 µm. Both are within 1 nm of the Nov 19 mean used here.
