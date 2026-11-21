# Pump-power dependence of the Si membrane signal (Oct 6, 2026)

Analysis script: `~/jl/TransferMatrix/scripts/powdep_peak.jl` (writes `powdep_peak.png` next to it).

## Data sets

| prefix | delay | pump powers (µW), by step number 0–6 |
|---|---|---|
| `Si_powdep` | near zero | 25, 52, 76, 100, 150, 198, 252 |
| `Si_powdep3` | +1 ps | 21, 49, 72, 99, 145, 195, 250 |

- Each step is one pump power, recorded as a one-shot spectrum (spectral interferometry), `fpo = 1`.
- `Si_powdep3` was acquired from step 6 down to step 0, so the powers measured in acquisition order
  (250, 195, 145, 99, 72, 49, 21 µW) are reversed relative to the step numbers. The signal grows with
  step number, which confirms the mapping in the table.
- The log (`pp.log`) does not record the power at each step; the values come from the lab notebook.
- Pump and probe polarizations were parallel. `SiFilm_timeScan_2` was taken with the pump perpendicular
  to the probe, so its Kerr and two-photon signals are about 3 times smaller than a parallel-polarized
  scan at the same irradiance, while the carrier signal is not.

## Processing

Same as the `SiFilm_timeScan_2_phase.jld2` and `_amp.jld2` files: `TA.load_rebinned`, then
`TA.SIfuncs(80, 240; phase_unwrap=false, thresh=-1)`, with no sign flip (raw convention, pump-on minus
pump-off). Reprocessing `SiFilm_timeScan_2` this way reproduces the saved phase file exactly.

The "peak" is the signal at a single wavelength per data set and quantity, chosen as the wavelength of
largest magnitude in 900–950 nm at the highest-power step, and held fixed for all steps.

## Results

Peak signals at fixed wavelength:

| data set | quantity | wavelength | signal at highest power | log-log slope vs. power |
|---|---|---|---|---|
| `Si_powdep` | phase | 929.4 nm | −0.041 rad | 1.01 |
| `Si_powdep` | amplitude | 923.6 nm | +0.050 | 1.11 |
| `Si_powdep3` | phase | 927.2 nm | +0.118 rad | 1.56 |
| `Si_powdep3` | amplitude | 936.6 nm | +0.071 | 1.70 |

- Near zero delay the response is linear in power. The spectra resemble `SiFilm_timeScan_2` at about
  0 to +100 fs (phase minimum near 928 nm, amplitude maximum near 923 nm).
- At +1 ps the phase has the opposite sign and a broad maximum near 927 nm. It grows faster than
  linearly. The local slope rises from about 1.45 (21 to 49 µW) to about 1.96 (195 to 250 µW), so the
  carrier signal has both a linear and a quadratic source in the pump power (two-photon excitation).

Fit of the +1 ps peak signal to `a P + b P²` (P in µW), seven points:

| quantity | a | b | b·50/a (ratio at 50 µW) | ratio with constant offset |
|---|---|---|---|---|
| phase | 7.9e-5 rad/µW | 1.56e-6 rad/µW² | 0.99 | 1.57 |
| amplitude | 4.1e-5 /µW | 9.6e-7 /µW² | 1.18 | 1.45 |

The quadratic and linear terms are equal near 50–60 µW.

## Caveats

- Seven points per set; the residual rms of the phase fit is 1.3 mrad, so the ratio is uncertain by
  about 50%, and it depends on whether a constant offset is allowed. A zero-pump point and more points
  below 60 µW would constrain it.
- The ratio compares signal sizes, not carrier populations. It assumes the linear and quadratic terms
  have the same wavelength dependence, which holds only if the excitation depth profile is the same.
- Signals at the highest power are large (0.12 rad), so check that the spectral-interferometry
  extraction is not distorted before trusting the highest points.
