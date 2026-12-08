# Dec 7 time-raster scans: amplitude/phase mixing vs. pump-probe delay (notes by Claude)

Seven raster scans, `SiThinFilm_timeraster__par_rot0_t{-1000,-100,-50,0,50,100,1000}fs_raster-*`, with
sample angle 0°, parallel polarization and nominal power fixed. They were taken in that order,
14:25–17:19, so delay and time of day are confounded. Mean pump power per set (from `*_raster_power.h5`):
61, 57, 59, 56, 59, 59, 52 µW, with ±15% scatter within each set's five readings.

## Processing (`process.jl`)

- Same parameters as `../Dec_04/process.jl`; the bin grid (20 × 20, 0.56 µm/px, 4.21 µm bins) is identical.
  `Pavg` is the set's mean power.
- Run: `include("process.jl"); for t in delays; TA.process_sweep(pardict[t]; dir="."); end`
  (about 100 s for all seven). Writes `*_raster-_20_huge.h5`, `_info.h5` and `_bindict.jld2`.

### Finding skipped shots

1. Build `pardict` with empty `skips`, then run `TA.find_sweep_skips(pardict[t]; dir=".")` for each delay
   (default `threshold=2e-3`, `halfwidth=50`).
2. Copy each returned `skips` entry into `process.jl`. All single slips here go from first_pump_on 1 → 4.
3. Files in `ambiguous` slip more than once; `skips` gives all their slips as a vector. Check each by
   printing the four first_pump_on candidate signals per interval. In a real slip only one of the pairs
   (1,3) or (2,4) carries signal at each interval, and it changes at the slip. Judge the sign against the
   nominal signal of neighboring saves, as `find_sweep_skips` does with the whole scan, not against the
   file alone.
4. A slip is only visible in intervals with signal above the threshold. At −100 and +1000 fs only the files
   that pass near the overlap qualify (the others are below 2 mrad everywhere), and none of them slip. At
   −1000 fs there is no signal, so slips there can be neither found nor matter.

Result: −50 fs saves 4, 25; 0 fs saves 6, 11, 25; +50 fs saves 10, 11, 37; +100 fs save 12, each 1 → 4. In
+100 fs save 32 first_pump_on goes 1 → 4 at interval 64 and 4 → 3 at interval 72, two slips in the same
direction as the others; its neighbors (saves 31, 33) have positive signal with the nominal value, as save 32
has before interval 64. No file is left out and no bin is empty.

## Analysis (`raster_delay_leak.jl`)

The method is the one in `../Dec_04/raster_odd_leak.jl` (rank-one S ≈ u(λ)G(X), then the four-term dipole
fit), with one band (890–950 nm). Outputs are `raster_delay_leak.png` (Re G, Im G, γ·∇Re G),
`raster_delay_summary.png` (u(λ) and fitted quantities vs. delay) and `raster_delay_leak.csv`.

- The response has two parts: a dispersive Kerr-like feature that moves through the probe spectrum with
  delay, and a broad negative-phase free-carrier response. Only the carrier part is left at +1000 fs.
  Nothing is above noise at −1000 fs.
- **Probe chirp measured in place:** the feature shifts by −4.26, −2.22, 0, +2.22 and +4.50 nm at −100 to
  +100 fs. That is linear, at **22.8 fs/nm**. The GDD of 8666 fs² used in the Dec 4 notes gives 19 fs/nm,
  so the Dec 4 fs/µm values are about 20% low.
- σ2/σ1 ≈ 0.5 at every delay, but σ2 equals the largest singular value of the noise-only −1000 fs map. The
  maps are rank one plus noise, and on this day σ2/σ1 measures signal-to-noise rather than a second
  component.

| delay (fs) | −100 | −50 | 0 | +50 | +100 | +1000 |
|---|---|---|---|---|---|---|
| peak signal (mrad) | 16.6 | 17.8 | 18.0 | 18.4 | 18.6 | 13.7 |
| overlap center x, y (µm) | −6.1, +0.1 | −5.7, −0.1 | −5.7, −0.3 | −5.3, −0.4 | −5.3, −0.3 | −5.3, −0.1 |
| σx, σy (µm) | 9.9, 11.2 | 9.9, 11.0 | 9.9, 10.9 | 10.0, 11.1 | 9.6, 10.9 | 9.4, 10.6 |
| rms Im G / max Re G | 0.058 | 0.054 | 0.050 | 0.051 | 0.046 | 0.050 |
| γ, γ·∇ alone (µm) | −2.00, −2.00 | −1.74, −2.00 | −1.39, −1.93 | −1.12, −2.06 | −0.81, −2.08 | −1.00, −2.04 |
| γ, full model (µm), ±0.02–0.05 | −2.12, −1.80 | −2.03, −1.82 | −1.66, −1.73 | −1.38, −1.84 | −1.18, −1.81 | −0.94, −1.96 |
| delay gradient x, y (fs/µm) | +1.0, −0.8 | +1.7, −0.6 | +1.6, −0.7 | +1.3, −0.6 | +1.7, −0.8 | −0.1, −0.2 |

### Findings

- **Delay gradient.** Near t0 the response shifts in wavelength across the spot by +1.0 to +1.7 fs/µm in x
  and −0.6 to −0.8 fs/µm in y (mean about +1.5 and −0.7). It vanishes at +1000 fs (−0.1, −0.2 fs/µm), where
  the response no longer changes with delay. That is what a pump-position-dependent delay predicts and
  what a probe spatial chirp or a detection effect would not. The signs match Dec 4 (+0.11 and −0.05 nm/µm
  there, +0.06 and −0.03 here). The x gradient is about half the Dec 4 value (2.5 fs/µm with the measured
  chirp); y is similar.
- **The mixing does not depend on delay the way the delay gradient does.** The Im G pattern (a positive
  lobe up and to the right of the Re G peak, a negative crescent to the left and below) has the same shape
  and the same size (rms 5% of the peak) at every delay, **including +1000 fs**. At +1000 fs the delay
  gradient is zero, so this structure is not caused by it. It is a genuine amplitude/phase mixing, with
  γ ≈ (−1.0, −2.0) µm there.
- γy is constant at −1.8 ± 0.1 µm across all delays. γx goes monotonically from −2.1 to −0.9 µm. Because
  delay order is also time order, this cannot be told apart from a drift during the 3 h run. The overlap
  center also drifts monotonically, by 0.8 µm in x. Alternatively, near t0 the delay gradient leaks into γx
  through the imperfect du/dλ model (see the Dec 4 notes), by an amount that depends on the shape of u(λ).
  A raster repeated at −100 fs at the end of a run would distinguish the two.
- The Im G pattern is not just a dipole: it also has an even part (a positive core narrower than Re G with
  a negative surround), so γ·∇Re G fits it only partly (residual 0.4–0.8). Part of the mixing therefore acts
  like a phase that varies with distance from the overlap center, not only along a direction.
- **The mixing differs from Dec 4.** There γ was about (+0.35, −0.5) µm (full model), with the signal peak
  2.8 µm to −x of the probe centroid. Here γ is (−1 to −2, −1.8) µm, with the peak 7 µm to −x and 1.4 µm to +y
  of the probe centroid. The mixing evidently depends on the day's alignment. Whether it follows the
  pump-camera offset between the overlap and the probe cannot be decided from two days.

### Positions on the pump camera

- Probe centroid (264.0, 184.6) px, constant to 0.2 px over all sets.
- Signal peak minus probe: (−7.4, +1.7) µm at −100 fs → (−6.8, +1.4) µm at +1000 fs.
- Pump at the start of each set minus signal peak: +2 to +5 µm in x, about 0 in y.

### Implications

- With the overlap at a fixed position, the delay-gradient error in an angle or time scan is about
  1.5 fs/µm × the pump-probe offset. The ±2–5 µm parking scatter gives a few fs.
- The γ mixing is present for the long-lived carrier response too. A correction calibrated at one delay
  should transfer to the others to within the γx trend above, but it must be measured on the same day as
  the data.
