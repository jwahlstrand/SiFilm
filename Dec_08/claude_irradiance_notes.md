# Dec 8: pump irradiance from raster2, and absolute n2, β and η (notes by Claude)

Script: `irradiance.jl`, which writes `irradiance.csv`. The coefficients come from the fits of
`fit_eta.jl`, rescaled to this irradiance.

## Irradiance at the probe

Method:
- **Raster sum.** For a response linear in pump fluence, the raster map summed over pump positions
  is κE (E the pulse energy). Its value at the pump's position is κ⟨F⟩, the probe-weighted fluence.
  So ⟨F⟩ = E · S(X)/ΣS, independent of spot size and shape.
- **Map.** raster2 (+1 ps, 304°, parallel, 56 µW), taken between power8 and power9.
- **Pulse energy:** E = P / (3 kHz × 0.5). The chopper (750 Hz, 50% duty) runs while the power is
  read, so a reading of P corresponds to a pulse energy of P/1500 Hz.
- **Peak irradiance:** I = ⟨F⟩/(√(π/2) τe), for the model's 250 fs FWHM pulse.
- **Camera scale:** 0.56 µm/px, confirmed by the user.

| | power8 | power9 |
|---|---|---|
| pump spot σx, σy (camera) | 10.4, 9.4 µm | 10.0, 9.2 µm |
| raster overlap σx, σy | 10.7, 10.9 µm | (same map) |
| probe weight σx, σy (difference in quadrature) | 2.5, 5.5 µm | 3.7, 5.8 µm |
| pump offset from the overlap peak | 1.8 µm | 2.2 µm |
| S(X)/ΣS, measured | 1.294 × 10⁻³ µm⁻² | 1.286 × 10⁻³ µm⁻² |
| correction for the superlinear part of the map | ÷1.080 | ÷1.076 |
| **peak irradiance per µW** | **0.300 GW/cm²** | **0.300 GW/cm²** |
| ⟨F²⟩/⟨F⟩² (for η) | 1.037 | 1.060 |

- **Superlinear correction.** The +1 ps map is 83% one-photon, 12% two-photon and 4% three-photon
  carriers. The higher orders are narrower, so the raw ratio S(X)/ΣS overstates the linear one by
  about 8%. The correction uses Gaussian pump and probe profiles.
- **Relative to the model.** At 48 µW the irradiance is 14.4 GW/cm², 1.30× the 11.1 GW/cm² the slab
  model assumes. So n2 and β are 1/1.30 of the model-unit values, and η is 1/(1.30² × ⟨F²⟩/⟨F⟩²).
- **Uncertainties** (estimates, not measured):
  - power reading: 2–4%;
  - chopper duty: a few percent;
  - superlinear correction: ±3%;
  - pulse duration: 250 fs assumed, not measured here. The time-domain model uses the same value,
    which partly compensates.

  About ±10% overall on n2 and β, and ±20% on η, not counting the fit systematics below.

## 0 fs coefficients (pump–probe, nondegenerate, model conventions)

n2 and β are defined by X = Re(ne)Re(nq)(n2 + iβλq/4π), as in the Nov 19 model; η is the I² analog.

| fit (`fit_eta.jl`) | n2 (10⁻¹⁴ cm²/W) | β (cm/GW) | η (cm³/GW²) |
|---|---|---|---|
| n2, β; both sets | 4.24 ± 0.01 | 0.958 ± 0.012 | — |
| n2, β, η; power8 | 4.14 ± 0.01 | 0.857 ± 0.034 | +0.017 ± 0.005 |
| n2, β, η; power9 | 4.32 ± 0.01 | 0.970 ± 0.033 | −0.001 ± 0.003 |
| n2, β, η; both | 4.24 ± 0.01 | 0.938 ± 0.021 | +0.003 ± 0.002 |
| n2, β, η; power9 ≤ 100 µW, f = 0 | | 0.922 ± 0.046 | +0.004 ± 0.009 |
| n2, β, η; power8 ≤ 100 µW, f = 0 | | 0.814 ± 0.039 | +0.028 ± 0.008 |

- **n2 ≈ 4.2 × 10⁻¹⁴ cm²/W.** The two sets differ by 4%. The fit errors are statistical only.
- **β ≈ 0.94–0.96 cm/GW** with all powers. It drops to 0.81–0.92 when η is fitted on the low powers.
- **η, pump–pump–probe:**
  - power9 gives zero.
  - power8 gives 0.017–0.028, 3–4σ.
  - The combined value is 0.003 ± 0.002.
  - The sets disagree, and η depends on the carrier treatment (`claude_eta_notes.md`). A fair
    statement is η ≲ 0.02 cm³/GW².
  - At that bound, the I² term at the raster power (17 GW/cm²) would be ≲ 35% of β in peak
    irradiance terms. The direct fit puts it at a few percent.

## Pump-only coefficients from the +1 ps carrier shares

Carriers from the pump alone:

N = ∫ [αI/ħω + β_d I²/2ħω + γ_d I³/3ħω] dt

For a Gaussian pulse:
- N2/N1 = (β_d I0/2α)/√2;
- N3/N1 = (γ_d I0²/3α)/√3.

The cubic +1 ps fit (`power9.jl`) gives N2/N1 = (b/a)P and N3/N1 = (c/a)P². With α(1024 nm) =
34.7 cm⁻¹ (Schinke, interpolated) and the ⟨Fⁿ⟩ factors (1.05, 1.10):

| inside/incident irradiance | β_d (cm/GW) | γ_d, three-photon (cm³/GW²) |
|---|---|---|
| 1.00 | 0.83 ± 0.19 | 0.029 ± 0.004 |
| 0.69 (one-surface Fresnel) | 1.20 ± 0.28 | 0.061 ± 0.009 |

- **Inside vs. incident irradiance.** The true ratio depends on the pump standing wave in the slab,
  which the slab model contains but this estimate does not. It enters β_d once and γ_d twice.
- **β_d agrees** with the degenerate two-photon absorption of Si near 1.2 eV (about 1–2 cm/GW).
- **γ_d is 15–300× smaller than Aagaard et al. (2025).** Their value is of order 1–10 cm³/GW² for a
  4 µm film by z-scan; the wiki flags it for having no free-carrier absorption term and no etalon
  correction.
- **Assumption: every carrier gives the same +1 ps signal.** The +1 ps spectrum changes shape with
  power (`claude_eta_notes.md`), so three-photon carriers may not give the same signal per carrier;
  that would bias c and γ_d.
- **Errors** are from b and c only, not from the irradiance (which enters squared for γ_d) or α.

## Carriers from the slab model's internal irradiance (`fit_internal.jl`)

`fit_internal.jl` builds the carrier bases from the internal pump irradiance of the slab model,
Re(ne) Ie |E(z, t)|², with the incident irradiance above. The population builds up as
α∫I_int + β_d∫I_int²/2 + γ_d∫I_int³/3 in time, at each depth. The I² and I³ terms carry the
Gaussian-spot factors ⟨F²⟩/⟨F⟩² = 1.04, 1.06 and ⟨F³⟩/⟨F⟩³ = 1.11, 1.16 (power8, power9).
This replaces the guessed inside/incident factor of the table above.

**Pump-only coefficients** (from the +1 ps cubic fit; errors from b and c only):

| | β_d (cm/GW) | γ_d (cm³/GW²) |
|---|---|---|
| power8 bases | 0.96 ± 0.23 | 0.034 ± 0.005 |
| power9 bases | 0.94 ± 0.22 | 0.032 ± 0.005 |

- **Effective internal irradiance.** These values correspond to an inside/incident factor of about
  0.9: the standing wave in the 1.68 µm slab largely makes up for the Fresnel loss at the entrance.
- **Comparison with Aagaard et al. (2025).** γ_d ≈ 0.033 cm³/GW² is about 30–300× below their order
  of 1–10 cm³/GW².

**0 fs fits** with this carrier buildup, fitted per set with its own t0 and irradiance:

| data | model | χ²/dof | n2 (10⁻¹⁴ cm²/W) | β (cm/GW) | η (cm³/GW²) |
|---|---|---|---|---|---|
| power8, f = 0.088 | n2, β | 1.01 | 4.13 ± 0.01 | 0.969 ± 0.013 | |
| power9, f = 0.152 | n2, β | 1.02 | 4.33 ± 0.02 | 0.960 ± 0.020 | |
| power8 | n2, β, η | 1.00 | 4.13 ± 0.01 | 0.865 ± 0.026 | +0.016 ± 0.003 |
| power9 | n2, β, η | 1.02 | 4.33 ± 0.02 | 0.970 ± 0.033 | −0.001 ± 0.003 |
| power8 ≤ 100 µW, f = 0 | n2, β, η | 2.96 | 4.12 ± 0.01 | 0.814 ± 0.039 | +0.028 ± 0.008 |
| power9 ≤ 100 µW, f = 0 | n2, β, η | 3.38 | 4.24 ± 0.01 | 0.922 ± 0.046 | +0.004 ± 0.009 |

- **n2, β and η are unchanged** from the rescaled values above. With the carrier coupling free at each
  power, the carrier generation model hardly affects them.
- **The disagreement between the sets on η remains,** so the bound η ≲ 0.02 cm³/GW² stands.
