# Thickness vs. sample angle from "Si_angleRefl_3"

Reflection spectra at sample angles 0°–350° in 10° steps (angle = 10 × file index), 10000 frames each.
`Si_angleRefl_0` and `Si_angleRefl_2` are aborted scans and are not used. Indices 3, 4, 21, 33 (30°, 40°,
210°, 330°) have no SPE file: `pp.log` shows "Spectrum requested while waiting for PI to respond!" for
each, so 32 angles remain.

- `process_angle_refl.jl` averages the SPE files into `Si_angleRefl.h5`.
- `thickness_vs_angle.jl` finds the reflectivity zero λR (quadratic fit around the minimum in 900–950 nm;
  the falling probe edge near 964 nm gives a spurious minimum otherwise) and converts it to thickness with
  D = m λR / (2 n(λR)), m = 13, `nSi_smooth`. Output: `thickness_vs_angle.csv`, `thickness_vs_angle.png`.

## Results

- λR = 925.16–926.43 nm; D = 1.6716–1.6741 µm, mean 1.6732 µm (std 0.8 nm, peak-to-peak 2.6 nm).
- The variation is mostly once per revolution: D ≈ 1.6731 µm + 0.91 nm · cos(θ − 139°), rms residual
  0.37 nm. That is the signature of the probe spot being slightly off the rotation axis on a membrane
  with a thickness gradient.
- Nov 19 spectra (`../Nov_19/SiFilm_Refl.h5`, same method): λR = 926.83–928.05 nm, mean D = 1.6762 µm,
  range 2.4 nm. The ~3 nm lower mean on Nov 24 is consistent with a different spot on the membrane.
- The absolute value depends on the assumed order: m = 12 or 14 gives 1.545 or 1.802 µm.
