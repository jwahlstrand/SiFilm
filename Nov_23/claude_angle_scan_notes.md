# Nov 23 angle scans: spectral fit (notes by Claude)

Script: `fit_angle_spectra.jl` (adapted from `Nov_19/fit_angle_spectra.jl`). It bins the SPE files into
`*_binned.h5` if needed (skip 50, 50 intervals), subtracts the −1 ps step, and fits the 0 ps and +1 ps
spectra at each angle for n2, β and the carrier coupling Y. The fixed model parameters (GDD, t0, τ0, Ie,
mean D) come from the Nov 19 time scan. Pump powers: 51 µW parallel, 45 µW perpendicular.

## Delays

- The stage positions in `pp.log` match Nov 19: the 0 ps step is at −1.289319 mm, against −1.289456 mm on
  Nov 19. From the stage log alone, the angle-scan delays are 99.2 fs later than on the Nov 19 time-scan
  axis.
- The χ² delay scan puts the minimum at δt = +88.1 fs from that value. The pump path changed when the
  overlap was realigned.
- Two independent checks agree:
  - The angle-averaged 0 ps phase spectrum is shifted by +5 nm from Nov 19. The chirp, about −9600 fs² in
    delay versus frequency, predicts about 4 nm.
  - `test10` is a time scan taken at 16:06, just before the angle scans, with the same t = 0 setting. Fit
    with the Nov 19 model (mean D, GDD 8666 fs²), it gives t0 = +155.0 ± 0.4 fs and τ0 = 32.1 ± 0.7 fs. The
    angle-scan chain gives 99.2 − 36.8 + 88.1 = 150.5 fs.
- The "0 ps" step therefore sits about 150 fs after the pump peak, not at overlap.

## Results (δt = 88.1 fs)

| | per-angle D (Nov 19 reflectivity) | mean D |
|---|---|---|
| n2[100] | 2.96 × 10⁻¹⁴ cm²/W | 2.96 × 10⁻¹⁴ cm²/W |
| σ (n2) | −0.389 ± 0.024 | −0.380 ± 0.024 |
| δ (n2) | 0.227 ± 0.012 | 0.229 ± 0.012 |
| β[100] | 2.44 cm/GW | 2.44 cm/GW |
| σ (β) | −0.386 ± 0.078 | −0.381 ± 0.078 |
| δ (β) | 0.213 ± 0.039 | 0.220 ± 0.040 |
| θ0 | 311.3° ± 0.8° | 311.2° ± 0.8° |
| anisotropy reduced χ² | 27.2 | 27.8 |

- The per-angle spectral fits are good: the median reduced χ² is 2.3 (parallel) and 1.4 (perpendicular).
  The outlier is parallel at 240°, with χ² = 22.
- The per-angle thickness from the Nov 19 reflectivity changes the anisotropy parameters by less than their
  errors. The 360° harmonic of β is 5.0% (parallel) and 6.9% (perpendicular) with the mean D, and 3.5% and
  4.5% with the per-angle D. On Nov 19, with the mean D, it was 21% and 18%. The 360° harmonic of n2 is 4.2%
  (parallel), against 1.8% on Nov 19. The probed spot or its centering on the rotation axis has probably
  changed.
- **Carrier coupling:** Y(perp)/Y(par) = 0.96 ± 0.05 after power scaling (0.72 on Nov 19). With the overlap
  realigned, the two pump polarizations now agree.

## Discrepancy with Nov 19: the whole response is rotated and smaller

| | Nov 19 angle scans | Nov 23 angle scans | Nov 23 time scan `test10` |
|---|---|---|---|
| n2 (parallel mean) | 6.8 × 10⁻¹⁴ | 3.2 × 10⁻¹⁴ | 3.7 × 10⁻¹⁴ |
| β (parallel mean) | 2.1 | 2.6 | 3.3 |
| n2 / (β λq/4π) | 4.4 | 1.6 | 1.5 |
| Im Y / Re Y | −0.04 | +0.32 | +0.41 |
| Re Y | −1.54 × 10⁻⁷ | −0.73 × 10⁻⁷ | −0.73 × 10⁻⁷ |

- The Kerr coefficient X = n2 + iβλq/4π and the carrier Y are both rotated by about 18–20° relative to Nov
  19, and both are about half as large. The time scan shows the same thing, so it is not specific to the
  angle-scan processing.
- The halving of n2 and Y together would follow from a lower effective pump irradiance, such as a larger
  spot or partial overlap. The rotation would not.
- A common rotation of the Kerr and carrier terms points to the slab response at the probed spot: thickness
  or tilt. A global thickness scan of the angle-scan spectra has its χ² minimum near δD = +4 nm (Σχ² 122,
  against 166 at the mean D). That reduces the rotation only partly; there β is 1.9 and Im Y/Re Y is +0.23.
  The thickness that removes the rotation in Y, about +16 nm, fits much worse (Σχ² 698).
- The σ values (n2 −0.39, β −0.39) and the δ values (about 0.22) differ from Nov 19 (n2 −0.27/0.37, β
  −0.33/0.44). With the response rotated, β mixes with n2, so σβ and δβ here are not independent of σn and
  δn.
- Reflection spectra at the Nov 23 spot, and the sample angle and polarization of `test10`, are needed
  before these numbers can be trusted.

## Processing details

- Binning matches Nov 19: `TA.bin4_and_output(prefix, 3, 0:35; skip=50, intervals=50)`. Phase and
  amplitude come from `TA.SIfuncs(80, 240; phase_unwrap=false)` with `first_pump_on = 2`. The signs match
  Nov 19: the 0 ps Kerr phase is positive.
- The `_pp.h5` files list delays of −1000, 0 and +1000 fs for every angle in both scans.
- `main(fit_delay=false, δt=88.1)` skips the delay scan. `main(per_angle_D=false)` uses the mean thickness
  and writes the `_Dfixed` figures.
- `test10` was fit in an interactive session with `fit_scan` from `Nov_19/fit-si-membrane-reflL.jl`. Its
  data came from `si_maps("test10"; dir=...)`, with `neighbor_sigma` errors over 900–950 nm, starting from
  t0 = 150 fs and τ0 = 35.5 fs. The phase at 930 nm peaks near nominal −150 to −200 fs, and the fit gives
  t0 = 155 fs. The fit's reduced χ² is 71 (89 for the Nov 19 time scan).

## Open questions

1. Sample angle and pump polarization of `test10`. They are needed to compare its n2 and β with the angle
   scans.
2. Reflection spectra at the Nov 23 spot. They would give the thickness there and test whether the 18–20°
   rotation of the response comes from the slab.
3. Pump spot size after realignment. If the spot is about twice the area, both Re Y and n2 halve.
4. The pump–probe zero delay. The 0 ps step sits about 150 fs after the pump peak, so for the repeat t = 0
   should be reset from a time scan taken first.
