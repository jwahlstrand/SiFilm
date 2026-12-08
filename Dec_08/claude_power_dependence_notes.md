# Dec 8 power dependence: one- and two-photon carriers vs. pump polarization (notes by Claude)

Four successful sets (`NOTES.md`). Each has ten target powers (20–180 µW), taken in random order by
`nls-expt/python/power_dependence.py`. Every power is its own three-step time scan at −1000, 0 and
+1000 fs: `SiThinFilm_power<set>_<P>uW_pp.h5` with `_step_<k>_avg_0_binned.h5` (10,000 frames, 138
intervals). Three pump-camera files `_<k>_spot.h5` (27 frames, alternating pump on/off) go with each
scan.

| set | sample angle | pump polarization |
|---|---|---|
| `power4` | 349.9° | parallel |
| `power5` | 349.9° | perpendicular |
| `power6` | 304° | perpendicular |
| `power8` | 304° | parallel |

## Processing (`power_dependence.jl`)

- **Signal.** Phase over 900–950 nm, averaged over intervals, minus the −1000 fs step of the same scan.
  The −1000 fs step is a constant +0.1–0.2 mrad (the rasters' baseline was +0.09 mrad). The noise is
  about 1.2 mrad per interval, or 0.1 mrad per step.
- **Frame-cycle slips.** These are less likely here, with 10× fewer frames per file than a raster save.
  Comparing the (1,3) and (2,4) frame pairs interval by interval finds two:
  - power5 40 µW, +1 ps step, slips 1 → 4 at interval 39;
  - power6 55 µW, +1 ps step, slips 1 → 4 at interval 67.

  In each, the signal moves to the other pair for good at the same size (−3.1 and −5.5 mrad). The
  hits in power6 30 µW are isolated noise.
- **Power.** The meter reading in `_pp.h5` is taken before each scan. For power4 and power5 the five
  readings of one measurement often disagree by 15–110%, and several are clearly wrong: power4 "30 µW"
  read 38.9 µW, but the camera gives 30 µW. The pump camera's on−off image sum is stable to 2–3%
  between the three steps of a scan. It is calibrated against the 24 meter readings whose spread is
  under 10%, which gives 343.9 counts/µW (rms deviation 3–4%). The calibrations for the separate sets
  agree to 3%: 346.6 for power8 (par) and 335.7 for power6 (perp). Camera power is used throughout.
- **Fit.** S = aP + bP² at +1 ps (as S/P = a + bP), weighted by the interval scatter. χ²/dof is
  2.6–5, which fits the 2–3% power scatter, and the errors are scaled by √χ².

## What the +1 ps signal measures

At +1 ps the pump has passed. The chirped probe's intensity at the pump time is ~10⁻⁴ of its peak
(Nov 19 notes), so the probe sees no Kerr (n2) or pump-probe 2PA (β) signal. What remains is
refraction by the carriers the pump left behind, which is proportional to their density N. Here
a, b and c describe how N is generated:

- a: one-photon absorption of the pump;
- b: degenerate two-photon absorption of the pump alone (β at the pump wavelength, not the
  nondegenerate β measured with the probe);
- c: three-photon absorption.

None of this analysis separates n2 from the nondegenerate β. Those appear only in the 0 fs step,
which has not been analyzed beyond its band mean.

## Results at +1 ps

| set | angle | pol | a (mrad/µW) | b (mrad/µW²) | P0 = a/b |
|---|---|---|---|---|---|
| power4 | 349.9° | par | −0.0812 ± 0.0030 | −6.83 ± 0.22 × 10⁻⁴ | 119 µW |
| power5 | 349.9° | perp | −0.0685 ± 0.0041 | −7.56 ± 0.28 × 10⁻⁴ | 91 µW |
| power6 | 304° | perp | −0.0772 ± 0.0035 | −5.93 ± 0.28 × 10⁻⁴ | 130 µW |
| power8 | 304° | par | −0.0758 ± 0.0035 | −5.52 ± 0.24 × 10⁻⁴ | 137 µW |

perp/par:

| angle | a | b | fit S at 56 µW | fit S at 100 µW |
|---|---|---|---|---|
| 304° | 1.02 ± 0.07 | 1.08 ± 0.07 | 1.04 | 1.04 |
| 349.9° | 0.84 ± 0.06 | 1.11 ± 0.05 | 0.93 | 0.96 |

### Findings

- **S/P is a straight line in P at every angle and polarization.** The carriers come from one-photon
  absorption (a) and two-photon absorption (b). The two terms are equal at P0 = 90–140 µW. At the
  raster power (56–59 µW), two-photon carriers are about 30% of the signal. On Oct 6, P0 was about
  50–60 µW; the pump spot or pulse was evidently different.
- **The total carrier signal differs between pump polarizations by at most 7% at both angles.** That agrees
  with the rasters (perp/par 1.005 per µW at 304°) and rules out the Nov 19 ratio of 0.72 as a property
  of the sample. At 304°, the fit predicts a raster ratio of 1.10 at the raster powers. The raster
  sums give 1.06 (1.058 raw, with a camera power ratio of 1.045). The difference is within the errors
  of a and b.
- **The one-/two-photon split at 349.9° differs between polarizations:** perp has a smaller a and a
  larger b. Errors in a and b are strongly anticorrelated, and the totals agree to 4–7%. So this is at
  most a 2–3σ effect. The one-photon carriers should not depend on pump polarization, so a real
  difference in a would point to a power or spot difference between power4 and power5. Their meter
  readings were the erratic ones.
- **The two-photon term depends on sample angle:** b(349.9°)/b(304°) is 1.24 for par and 1.27 for
  perp. The one-photon term changes much less (a: 1.07 par, 0.89 perp). Part of the b change is
  therefore 2PA anisotropy. To separate it from a spot or thickness change between angles, look at
  b/a: 1.16 (par) and 1.44 (perp). This is the degenerate pump 2PA, which can be compared with the
  sin²2θ anisotropy of the probe β.
- **0 fs step (lower right of the figure):** the band-mean phase is positive and saturating for par,
  and negative and growing faster than linearly for perp. Over 900–950 nm, the band mean mixes the
  dispersive Kerr feature with 2PA and carriers, so it is not a clean measure of either. It needs the
  spectral fit used for the angle scans.

### Caveats

- The power scale rests on the pump camera, calibrated against the meter. If the camera sees par and
  perp differently, every perp/par ratio here shifts by that factor. The set calibrations (0.97 perp/par
  at 304°) and the raster comparison (camera 1.045 vs. meter 1.054) bound this to about 1–3%.
- The band-mean phase assumes that one- and two-photon carriers have the same spectral signature. The
  per-µW raster spectra for par and perp coincide, which supports this at 56–59 µW.

## Three-photon absorption

The power9 scan to 390 µW (`claude_power9_notes.md`) requires a cubic term, which this section
could not establish from data below 185 µW. The a, b and P0 values above do not include it.

A carrier source cubic in the pump power would make S/P curve upward in P. `power_dependence.jl`
compares the models of S at +1 ps:

| set | aP+bP² | aP+cP³ | bP²+cP³ | aP+bP²+cP³ | P³ share at 56 / 180 µW (3-term fit) |
|---|---|---|---|---|---|
| power4 349.9° par | 2.6 | 18.2 | 41.1 | 2.5 | −0.01 / −0.08 (c ≈ 1σ, wrong sign) |
| power5 349.9° perp | 5.1 | 3.5 | 60.5 | 0.7 | 0.05 / 0.26 (c at 6σ) |
| power6 304° perp | 3.5 | 12.1 | 40.8 | 3.9 | −0.01 / −0.05 (c < 1σ, wrong sign) |
| power8 304° par | 4.0 | 3.5 | 65.5 | 1.9 | 0.03 / 0.22 (c at 3σ) |

(χ²/dof, unscaled)

- **A linear term is required in every set.** Without it (bP² + cP³), χ²/dof is 40–65. At the
  lowest powers the signal is mostly one-photon carriers, whatever the higher-order source.
- **Three-photon carriers do not dominate below 185 µW.** In the 3-term fits the P³ share is at most
  0.26 at 180 µW and 0.05 at 56 µW (the raster power).
- **Whether the superlinear part is P² or P³ is not settled.**
  - power4 and power6 reject a pure P³ superlinear term (χ²/dof 18 and 12 against 2.6 and 3.5) and
    want no cubic term.
  - power5 and power8 fit aP + cP³ slightly better than aP + bP², and their 3-term fits put P²
    and P³ at similar size at 180 µW, with b halved.

  The four sets disagree beyond their errors. The P range spans only a factor of 15, and the low end
  is dominated by the linear term, so curvature beyond P² rests on the top few points. A
  power-dependent error at the top of the camera scale would mimic it; the camera stays linear
  against the meter to 3–4% rms, which is of the same order.
- **b, P0 and the b anisotropy numbers above are model dependent.** If a cubic term is present, b falls
  by up to a factor of 2 in power5 and power8.
- **The polarization conclusion does not depend on this.** The fitted totals agree between par and
  perp within 4–7% in every model, since all models fit the same points.

### Measurements that would decide it

1. Extend the power range upward, to 400 µW or more, at one angle. Relative to P², a P³ term grows
   in proportion to P. Repeat the low powers at the end to check for drift and sample damage.
2. Take rasters at low and high power. The carrier map is the probe spot convolved with Iⁿ of the
   pump, and its width falls with the order n. This test does not depend on the power calibration.
   The fitted overlap widths have ±0.07 µm errors.
3. Check the camera linearity against the meter with the mirror up, at one waveplate setting per
   power, over the full range.
