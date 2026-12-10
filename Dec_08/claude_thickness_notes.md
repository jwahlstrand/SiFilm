# Thickness vs. sample angle from "SiThinFilm_reflectivity1"

Reflection spectra at sample angles 0°–350° in 10° steps. Each angle has a pp file whose
`waveplate_angle` attribute is the sample angle and a binned file with 5000 frames. All 36 angles are
present. The four chopper bins agree to ~0.1%, so the pump does not contribute and each spectrum is the
mean over bins and intervals.

`thickness_vs_angle.jl` uses the same method as `../Nov_24/thickness_vs_angle.jl`:
- It finds the reflectivity zero λR with a quadratic fit to nine points around the minimum in
  900–950 nm.
- It converts λR to thickness with D = m λR / (2 n(λR)), using m = 13 and `nSi_smooth`.
- Widening the fit to ±20 pixels (±1.6 nm) moves λR by 0.02 nm rms.

Output: `thickness_vs_angle.csv`, `thickness_vs_angle.png`.

## Results

- λR ranges over 926.91–928.59 nm. D ranges over 1.6751–1.6785 µm, with mean 1.6768 µm (std 1.1 nm,
  peak-to-peak 3.4 nm).
- The variation is once per revolution: D ≈ 1.6768 µm + 1.59 nm · cos(θ − 121°), rms residual 0.13 nm.
  That is the off-axis-spot signature seen on Nov 24, with about 1.7× the amplitude.
- At the measurement angles of the raster and power scans:
  - D(304°) = 1.6752 µm
  - D(349.9°) = 1.6758 µm
- Comparison with the thickness used in the fits: `fit_timescan.jl` and `fit_internal.jl` use the
  Nov 19 mean, 1.6762 µm, through `../Nov_19/fit-si-membrane-reflL.jl`. That differs from today's
  values by 1.0 nm at 304° and 0.4 nm at 349.9°, under 0.1%.
- The thickness at the two angles differs by only 0.6 nm. A thickness difference therefore does not
  explain the n2 or β ratios between 304° and 349.9° in `claude_power_spectra_notes.md`.
- Comparison with other days (same method):
  - Nov 19 mean: 1.6762 µm
  - Nov 24 mean: 1.6732 µm
  - Dec 8 mean: 1.6768 µm

  The spread suggests the probe lands on a slightly different part of the membrane each day.
- The absolute value depends on the assumed order: m = 12 or 14 gives 1.548 or 1.806 µm.
