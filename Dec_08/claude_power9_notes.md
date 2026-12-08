# Dec 8 power9: carrier generation up to 390 µW (notes by Claude)

`SiThinFilm_power9`: 304°, parallel, 12 powers (30–390 µW nominal) in random order, 15:46–15:57. It
is the same angle and polarization as `power8` (20–180 µW). Script: `power9.jl`, which writes
`power9.csv` and `power9.png`.

## Data checks

- **No frame-cycle slips**, by the pair comparison of `power_dependence.jl`.
- **The camera stays linear in counts.** The largest pixel is 86 counts at 390 µW, far from
  saturation.
- **Camera vs. meter.** Above 200 µW the camera reads 3–4% below the meter (ratio 0.966, 0.962 and
  0.961 at 240, 300 and 390 µW). The meter readings there are steady (spread 3–7%). Below 180 µW the
  two agree. The fits use two power axes:
  - "camera": linear calibration from the readings below 200 µW;
  - "meter": the camera mapped onto the meter through a fitted camera/meter slope of −0.67% per
    100 µW.

  The conclusions below hold on both axes.
- **Power error.** The camera power of one step scatters by 1.7% (power9) and 2.0% (power8) between
  the three steps of a scan. Each point's error in the fits combines the interval scatter of S with
  a 2% power error, propagated through the model's slope. At high power this dominates: 2% of P is
  about 6 mrad of S at 390 µW, against 0.2 mrad of signal noise.
- **power8 and power9 agree.** Where they overlap, S/P matches to within that error (for example
  0.1334 vs. 0.1317 mrad/µW at 100 µW). The sample did not change between the runs or after
  390 µW.

## +1 ps fits, power8 + power9 (22 points)

| model | χ²/dof camera | χ²/dof meter | shares at 56 µW (P, P², P³) | shares at ~380 µW |
|---|---|---|---|---|
| aP + bP² | 4.12 | 3.68 | 0.65, 0.35, — | 0.22, 0.78, — |
| aP + bP² + cP³ | 0.58 | 0.60 | 0.83, 0.12, 0.04 | 0.24, 0.25, 0.51 |
| aP + cP³ | 1.34 | 1.50 | 0.93, —, 0.07 | 0.25, —, 0.75 |
| S0 + aP + bP² | 1.80 | 1.63 | — | — |
| S0 + aP + bP² + cP³ | 0.61 | 0.63 | 0.82, 0.14, 0.04 | 0.23, 0.26, 0.51 |

In the three-term fit (camera axis): a = −0.0922 ± 0.0034 mrad/µW, b = (−2.45 ± 0.57) × 10⁻⁴
mrad/µW², c = (−1.46 ± 0.21) × 10⁻⁶ mrad/µW³. On the meter axis c = (−1.29 ± 0.19) × 10⁻⁶.

- **A cubic term is required.** One- plus two-photon generation is rejected (χ² = 82 for 20 dof on the
  camera axis). Its residuals have a systematic pattern: low at low power, high around 100–180 µW,
  low again at 230–390 µW. The cubic term is 7σ on both power axes. A constant offset S0 does not
  replace it: alone it gives χ²/dof 1.6–1.8 with S0 ≈ −1 mrad, and next to the cubic term it goes to
  zero (−0.06 ± 0.27 mrad).
- **The cubic term is not a power-scale artifact.** It takes up about half the signal at 380 µW. The
  camera and meter scales differ by 4% there, and c changes by only 12% between them.
- **Three-photon carriers dominate at high power.** In the three-term fit the P³ term passes the P²
  term at b/c ≈ 170 µW and the P term at √(a/c) ≈ 250 µW. The P² term is never the largest. At
  380 µW the shares are about 24% one-photon, 25% two-photon and 51% three-photon.
- **The two-photon term is the least certain.** One- plus three-photon generation alone (aP + cP³)
  fits only slightly worse (χ²/dof 1.34, p ≈ 0.14). b is 4σ from zero with a 2% power error, and less
  significant if the power error is larger. The data establish the one- and three-photon terms more
  firmly than the two-photon term.
- **Below 180 µW the order cannot be told.** power9 ≤ 180 µW alone fits all models (χ²/dof 0.2–0.8).
  The decision comes from the points above 200 µW.
- **Physical reading.** Three 1.21 eV pump photons (3.63 eV) reach silicon's direct transitions near
  3.4 eV. Two photons (2.42 eV) give only indirect, phonon-assisted absorption. A strong three-photon
  term next to a weak two-photon term is therefore plausible. Other ways to get superlinear growth do
  not fit:
  - Drude refraction is linear in N;
  - band filling and heating would make the signal sublinear;
  - Auger recombination is negligible within 1 ps at these densities.

## What changes in the earlier power-dependence notes

- **The two-photon share at the raster power (56–59 µW).** `claude_power_dependence_notes.md` gives
  about 30%. With the cubic term it is 12–15%, plus 3–4% three-photon and about 83% one-photon.
  - The raster perp/par comparison (1.005 per P, 0.953 per P²) brackets the true value either way,
    and now lies close to the per-P number.
- **The b values, P0 = a/b and the b anisotropy in that file** come from fits without a cubic term
  and without the power error in the weights. They are biased; b is roughly 2× too large.
- **The earlier verdict on a cubic term.** On the ≤ 180 µW data, power4 and power6 seemed to reject
  one. That used signal-only weights; with the 2% power error those fits would need redoing.
- **The 0 fs spectral fits** (`fit_power_spectra.jl`) assume carriers built up as ∫I dt (or ∫I² dt).
  Three-photon carriers build up as ∫I³ dt, later and more sharply in the pulse. At 390 µW that matters
  for the carrier part of the 0 fs fit, and so for β.
