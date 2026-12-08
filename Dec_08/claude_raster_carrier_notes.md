# Dec 8 rasters at +1 ps: free-carrier signal vs. pump polarization (notes by Claude)

Sample angle 304°. The pump-probe stage stayed at −2.848 (step 2 of the preceding `power8` scans,
+1000 fs) for all three rasters.

| set | pump polarization | power | time | saves |
|---|---|---|---|---|
| `SiThinFilm_raster1` | questionable | — | 12:40–13:12 | 0–48 |
| `SiThinFilm_raster2` | parallel | 56 µW | 13:17–13:44 | 0–41 |
| `SiThinFilm_raster3` | perpendicular | 59 µW | 13:45–14:10 | 0–37 |

- raster1 is not used. The pump polarizer moved at some point, and the power was about 400 µW at the
  end. Its peak phase is −40 mrad, about 7× that of rasters 2 and 3.
- Powers are from `NOTES.md`. There are no `_power.h5` files, and `pp.log` has no power readings
  during the rasters.

## Processing (`process.jl`)

- Parameters are the same as in `../Dec_07/process.jl`, and so is the bin grid (20 × 20, 4.21 µm bins).
- Run: `include("process.jl"); for p in prefixes; TA.process_sweep(pardict[p]; dir="."); end` (about 70 s).
- No bin is empty. The fewest frames in a bin is 9.

### Pump blocked in raster2 saves 40–41

At 13:43:42 `pp.log` records the power-meter mirror going up. That is during raster2 save 40, which
started at 13:43:22. Save 40 is normal up to interval 70. From interval 71 on, the phase is noise of
order radians. Save 41 is noise throughout. Both saves are in `bad_files`. Raster3 save 37 ended at
14:10:38, before the mirror went up again at 14:10:53.

### Finding skipped shots

These are the steps from the Dec 7 notes: `TA.find_sweep_skips` with defaults on scans that have empty
`skips`.

- raster1: none.
- raster2: saves 40 and 41 were flagged as ambiguous, with dozens of changes; that is the blocked pump
  above. Save 34 was also flagged ambiguous, with changes at intervals 52, 103, 132 and 133. Printing
  the four candidate signals per interval showed that it does not slip:
  - the signal is small, about −2 mrad;
  - the nominal cycle carries it steadily from interval 100 to 138;
  - intervals 52 and 132 are isolated one-interval blips at the 2 mrad threshold.
  
  No entry.
- raster3: save 0 slips 1 → 4 at interval 30, the same direction as all earlier slips.

## Analysis (`raster_carriers.jl`)

The raster maps are summed over pump positions. The sum is the response integrated over the pump
spot, so it does not depend on where the pump is parked or on the overlap width. The baseline is the
mean of the bins more than 40 µm from the peak. That baseline is about +0.09 mrad. Unsubtracted, it
would add about 8% at R = 50 µm.

| | par (56 µW) | perp (59 µW) |
|---|---|---|
| Σ phase, 900–950 nm (rad µm²) | −4.672 ± 0.037 | −4.945 ± 0.035 |
| Σ amplitude, 900–950 nm (µm²) | −0.22 ± 0.08 | −0.18 ± 0.08 |
| peak phase, Gaussian fit (mrad) | −6.13 | −6.57 |
| overlap center (µm) | 143.5, 104.7 | 143.8, 105.1 |
| σx, σy (µm) | 10.80, 10.96 | 10.79, 10.86 |
| pump-camera image sum (arb.) | 19700 | 20590 |

The errors are the scatter of the baseline bins, propagated through the sum and the baseline. They do
not include the power reading.

### perp/par

- Raw summed phase: **1.058 ± 0.011**. The power ratio is 59/56 = 1.054.
- Normalized by P (one-photon carriers): **1.005 ± 0.011**.
- Normalized by P² (two-photon carriers): **0.953 ± 0.010**.
- If the two sources are equal near 55 µW, as in `../Oct_06/claude_powdep_notes.md`, the factor is
  1.054 × (1 + 59/55)/(1 + 56/55) = 1.083, which gives **0.98**.
- The ratio is flat across 905–950 nm. The par and perp spectra per µW lie on top of each other, so the
  carrier response has the same shape for both polarizations.

### Findings

- **The free-carrier density at +1 ps is the same for both pump polarizations, to within about 5%.**
  The P-normalized ratio is 0.95–1.01, depending on the one-/two-photon split. This contradicts the
  Nov 19 value Y(perp)/Y(par) = 0.72, which came from separate fixed-position angle scans. The Nov 19
  notes suspected a lower effective irradiance in the perpendicular scan, and this result supports
  that. The difference was not intrinsic.
- **Rotating the pump polarization does not change the pump spot or the overlap.** The fitted widths
  agree to 1%, and the overlap center moves by 0.4 µm. The peak ratio (1.07) is consistent with the
  summed ratio (1.06).
- **The pump camera tracks the power.** Its image sum goes up by 4.5% from par to perp; the meter
  readings go up by 5.4%. So the power ratio at the sample is right to within about 1%, at least for
  what the camera sees.
- In the two-photon part, a 5% perp/par difference would be within the residual. Deciding whether
  perp/par is 1.00 or 0.95 needs the split between one- and two-photon carriers. The Dec 8 power
  dependence scans (`power3`–`power8`, step 2 = +1000 fs) at this angle should give it.
