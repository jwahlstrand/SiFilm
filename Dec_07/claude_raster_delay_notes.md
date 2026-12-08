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

## Measuring σ and δ: angle scans and rasters

### What each kind of scan can give

- **σ and θ0 from fixed-position angle scans.** σ is set by the shape of the angle dependence within one
  scan. Effects that scale or rotate every angle of a scan alike cancel from it. The rasters show that the
  position-dependent effects are of that kind: on Dec 4 the odd structure and the overlap position did not
  change between 10° and 30° (the signal peak stayed within 0.5 µm), and on Dec 7 the mixing is the same at
  every delay and set by the day's alignment. σ has been stable (−0.34 to −0.39 for n2 and β, Nov 19–24).
  The rasters cover only 10°–30°; a short spot file at each angle of an angle scan would check the
  overlap over 0°–350°.
- **δ needs more than angle scans.** In the model of `../Nov_19/fit_angdep_both.jl`,
  par ∝ 1 − (σ/2) sin²2θ and perp ∝ (1 − δ − σ/2 + σ sin²2θ)/2, so the angle-averaged ratio is
  R = perp/par = (1 − δ)/(2(1 − σ/4)), and δ = 1 − 2R(1 − σ/4). With σ ≈ −0.35, a fractional error ε in R
  moves δ by about −0.85ε. The fall of δ(n2) from 0.37 (Nov 19) to 0.15 (Nov 24) is a 35% change in R.
- Things that differ between separate par and perp scans, and their size:
  - power: single readings scatter by about ±15%, so a mean of 5 is uncertain by about ±6% per scan and
    the ratio by about ±9%;
  - pump position: the pump is parked 2–7 µm from the signal peak with about ±1.5 µm scatter. With an
    overlap width near 10 µm, 5 µm off the peak loses about 12% of the signal, and the loss changes by
    about 5% per µm there. On Dec 4 the overlap width in x was also different for par (10.8 µm) and perp
    (9–10 µm);
  - timing: the angle-scan 0 ps step sits on the rising edge, where a few fs rotates X; the delay
    changes by about 1.5 fs per µm of pump position;
  - mixing: about 1.5× larger for perp than for par on Dec 4, a few percent, mostly in β.

  Together these could account for the change in δ; the existing data cannot show it, since there is no
  pump-position record for the Nov angle scans.
- **The summed raster signal does not depend on the pump spot.** For a response linear in pump intensity
  (Kerr and the pump-probe 2PA term), summing S over pump positions gives χ × pulse energy, whatever the
  pump spot's size, shape or position, as long as the raster covers the whole overlap (it does: 84 µm
  against a 10 µm width). The derivative-shaped mixing sums to zero and the delay gradient enters only at
  second order. The ratio of power-normalized raster sums for perp and par therefore gives δ, and the
  sums give absolute n2 and β. This does not hold for the carrier response, which is superlinear in
  pump intensity.
- **Parking the pump at the signal peak** rather than at the probe centroid (where `spot-sweeper` leaves
  it, 3–7 µm from the peak) makes a fixed-position scan insensitive to small position errors to first
  order, and removes the mixing leak and the position-dependent delay to first order.

### Plan for the 9-angle interleaved raster scan (40° steps, par and perp at each angle, about 8 h)

1. Repeat the first angle, both polarizations, at the end. That measures how well the perp/par ratio, and
   so δ, reproduces over the run, and separates drift from delay in the γx trend above.
2. Check that the power reading means the same for both polarizations: if any optic after the
   power-meter pickoff passes par and perp differently, the power ratio at the sample is wrong, and
   interleaving does not cancel it. Measure once at the sample position at both waveplate settings. Take
   more power readings per raster.
3. Take a short time scan for each polarization at the start, with the pump at the signal peak, to choose
   the raster delay and pin t0 for each polarization. A waveplate-dependent pump delay would put the
   fixed-delay rasters at different points of the rising edge.
4. Measure reflectivity vs. angle again after the alignment, for the per-angle thickness at the new spot.
5. Choose the delay for timing sensitivity: the raster sum removes spot and position effects but not
   timing, so a delay where the response changes slowly with delay is safer than the rising edge. With the
   chirped probe this depends on wavelength; the time scans of item 3 decide it.

### Power dependence (par and perp, two angles)

6. ND filters of different glass thickness change the pump delay by about 1.5 ps per mm, as does
   switching between an open position and a filter. At +1000 fs the carrier response is flat enough that
   this probably does not matter; near 0 fs it would.
7. Save a spot file at each power. A tilted or wedged filter can move the pump by a few µm, which 5 µm
   off the peak changes the signal by about 5% per µm and would look like a nonlinearity. Park the pump at
   the signal peak first.
8. Take the powers out of order (or up then down) so that drift does not look like a P² term.
9. Separating the one- and two-photon carrier contributions needs the irradiance at the overlap, not only
   the power. A +1000 fs raster for each polarization at one power gives the irradiance map at the same
   spot, and tests the carrier ratio Y(perp)/Y(par) = 0.72 seen on Nov 19.

Items 1–3 matter most for δ; item 6 is the easiest way to spoil the power dependence.
