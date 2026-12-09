# Dec 8: joint fit with an I² term (η, n4) on power8 and power9 (notes by Claude)

Script: `fit_eta.jl`. Output: `fit_eta.png`, `fit_eta.csv`.

## Model

The model is S = aX (n2 + iβλq/4π) G_I + aX (n4 + iηλq/4π) G_I² + Y_p G_car(P):
- **Instantaneous terms:** n2, β, η and n4 are shared by all powers. G_I² is the slab response for
  the drive (Ie I)², scaled as P².
- **Carrier term:** the pump population builds up as aP ∫I + bP² ∫I² + cP³ ∫I³, with the shares from
  the cubic +1 ps fit of `power9.jl`. The coupling Y_p is free at each power.
- **Timing:** τ0 = 38.8 fs and GDD = 8666 fs² from the time scan.
  - power9 uses t0 = −82 fs from the time scan (same ND wheel setting).
  - power8's t0 is fitted: −35 fs, or 47 fs after power9, consistent with the spectral matching in
    `claude_timescan_notes.md`.
  - Fitted from its power steps alone, power9's t0 is −90 fs, 8 fs from the time scan.
- **Weights:** interval scatter plus a model error f × rms of each spectrum. f is chosen so the full
  model gives reduced χ² = 1, and comes out at 0.13–0.15.

Units are those of the model irradiance (Ie = 11.1 GW/cm² at 48 µW): n2 in 10⁻¹⁴ cm²/W, β in cm/GW,
η in cm³/GW².

## Results

| data | n2 | β | η | Δχ² for η |
|---|---|---|---|---|
| power8 (20–185 µW) | 5.37 ± 0.02 | 1.11 ± 0.04 | +0.029 ± 0.008 | small |
| power9 (23–372 µW) | 5.60 ± 0.02 | 1.26 ± 0.04 | −0.002 ± 0.005 | none |
| both | 5.49 ± 0.01 | 1.22 ± 0.03 | +0.004 ± 0.004 | |

- **η is not established.**
  - The two sets disagree by 3σ.
  - η depends on the power range used and on how the carriers are modeled. Without the extra model
    error f, and with the carrier part of each 0 fs step taken from that power's own +1 ps spectrum,
    it ranges from −0.12 to +0.04.
  - A pump–pump–probe three-photon term must have η > 0. The negative values therefore point to
    model error, not a real effect.
  - Below 100 µW, where the model fits (reduced χ² 2–3 without f), η = +0.008 ± 0.016. That
    corresponds to an I² term of 0.15 ± 0.3 of β at 100 µW: consistent with zero, but not a useful
    limit.
- **No sign of n4.** n4 shifts the fitted n2 by about 3% and is not significant.
- **β per power, with the time-scan timing and the three-photon carrier buildup:**
  - power9: β rises only +3% per 100 µW, flat within errors to 240 µW.
  - power8: β rises +19% per 100 µW.
  - The rise that `claude_power_spectra_notes.md` reports (9–80% per 100 µW) came largely from the
    timing and the carrier buildup, not from an I² term.
- **n2 differs between the sets by 4%** (5.37 vs 5.60). The pump spot moved by about 2.7 µm between
  them (`claude_timescan_notes.md`), which would change the irradiance at the overlap by about that
  much. The combined fit does not allow a scale factor per set.

## What limits the fit: the carrier spectrum changes shape with power

Reduced χ² without f grows steeply with power, in the +1 ps step as much as in the 0 fs step. For
power9 it is 1–4 per point below 60 µW and thousands at 390 µW.
- **The +1 ps spectrum, a pure carrier signal, is not a fixed shape times the population.**
  Normalized to its band mean it differs from the 55 µW spectrum by 5% rms at 100 µW, 8% at 180 µW
  and 33% at 390 µW. The amplitude-to-phase ratio grows from 0.04 to 0.27.
  - Possible causes: the carriers' optical response is not linear in their density at 925 nm
    (state filling and band-gap renormalization just above the indirect gap), and carriers made by
    three-photon absorption have 2.5 eV of excess energy.
- **Second order in the phase is not the cause.** With the log amplitude, log(|on|/|off|), the χ²
  hardly changes.
- **At 0 fs the misfit is also beyond the carrier model.** Taking the carrier part directly from
  each power's +1 ps spectrum fits the 0 fs step no better. Hot carriers present during the pulse
  would behave like this: they differ from the cooled population seen at +1 ps.

So β and η cannot be separated by power dependence above about 100–150 µW without a model of the
carrier response that depends on density and time. Below that, the I² term is too small to measure
with these data.

## Implications

- **For n2 and β at the raster power (56–59 µW):** the I² term and the carrier nonlinearity are both
  small there. The per-power β below 100 µW scatters by about ±12% (statistical), and n2 by about ±3%.
- **A high-power time scan** would show the time dependence of the carrier misfit. That is the
  information needed to model it. It would separate η from β only once the carrier response is
  modeled.
- **For polarization and angle dependence,** keeping the pump power at or below about 60 µW avoids
  both problems.
