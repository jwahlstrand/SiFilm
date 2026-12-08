# Dec 8 time scan (notes by Claude)

`SiThinFilm_timescan1`: 304°, parallel, the conditions of power9. It runs from −1000 to +1500 fs in
50 fs steps (51 steps), 16:25–16:33. The pump camera gives 59.6 µW (meter 59.0 µW), with 1.6% scatter
over the steps. Script: `fit_timescan.jl`. Figures:
- `SiThinFilm_timescan1_fit.png`: GDD fixed;
- `SiThinFilm_timescan1_fit_gdd.png`: GDD fitted.

## Data

- **One frame-cycle slip:** step 47 (+1350 fs), from interval 40 on (first_pump_on 1 → 4). It was
  found by the pair comparison of `power_dependence.jl`. No other step has a slip.
- **Shape of the scan:**
  - The band-mean phase is flat before −500 fs.
  - It peaks at +2.4 mrad near 0 fs.
  - It levels off at −6.7 mrad from +700 fs on. That is the +1 ps level of power8 and power9 at this
    power.

## Fit with the Nov 19 chirped-probe slab model

The fit uses 66 wavelengths (900–950 nm, every 10th point) and all 51 delays. n2, β, Y and the phase
offset are linear; t0 and τ0 (and in the second fit the GDD) are fitted nonlinearly. n2 and β are
scaled to 59.6 µW from the model's 48 µW irradiance.

| | t0 (fs) | τ0 (fs) | GDD (fs²) | χ²/dof | n2 (10⁻¹⁴ cm²/W) | β (cm/GW) |
|---|---|---|---|---|---|---|
| GDD fixed | −82.0 ± 0.2 | 38.8 ± 0.3 | 8666 | 4.97 | 5.58 | 1.28 |
| GDD fitted | −81.9 ± 0.2 | 38.5 ± 0.3 | 8784 ± 9 | 4.83 | 5.57 | 1.32 |

- **The Nov 19 chirp holds.** The fitted GDD is 1.4% above the model value. Freeing it changes β by
  3% and n2 by less than 0.2%.
- **The dip slope does not measure GDD.** The two-photon dip moves across the probe at 23.3 fs/nm,
  close to the 22.8 fs/nm of Dec 7. A linear chirp would need about 10600 fs² for that, but the
  fit does not support such a value. The dip position also depends on the pump duration and the slab
  response.
- **The fit follows the data at all delays** from −400 to +500 fs, in amplitude and phase. χ²/dof
  of about 5 comes from shape errors of a few percent.
- **n2 is 4% above the power-scan value.** The power-scan fit of power8 gave 5.35 at ≤ 90 µW.
- τ0 (38.5–38.8 fs) is close to the 37.1 fs of Nov 19.

## The power-scan timing moved during the day

The stage position of t = 0 (−2.698 mm, approached from the same side) is the same for the time scan
and the power scans. The 0 fs spectra still show that the pump–probe timing there differs:
- **power9 (15:46):** its 0 fs spectra at 40–70 µW match the time scan at +0 to +4 fs.
- **power8 (12:25):** its 0 fs spectra match the time scan at +46 to +56 fs. The difference after
  power scaling is 0.2–0.4 mrad rms, against several mrad for neighboring delays.
- **Agreement with the fitted t0.** The power-step fit of power8 gave t0 = −34.6 fs, which is 47 fs
  after the time scan's −82 fs. The power-step t0 values of power5 and power6 (−44 and −40 fs) put
  their 0 fs steps 38–42 fs after it as well.
  - These two sets are at other angles or polarizations, so they cannot be checked against the time
    scan directly.
  - The power4 value (−14 fs, i.e. +68 fs) is the least certain.

So the timing at the 0 fs stage position moved by about 50 fs between about 12:35 and 15:46. A 50 fs
shift is 7.5 µm of delay-line position (15 µm of optical path).

- **The timing was steady within each scan.** Matched below 60 µW, the steps of power8 give +48 to
  +52 fs over 12:27–12:36, and those of power9 give −2 to +2 fs over 15:47–15:57. The matched delay
  rises with power in both sets, which is the bias of the P² and carrier terms, not drift.
- **Nothing in the gap measures the timing.** Rasters 1–3 (12:40–14:11) are at +1 ps, where the
  signal is flat in delay; nothing is logged from 14:11 to 15:45.
- **Likely cause: the continuous ND wheel in the pump beam.** It was rotated between power8 and
  power9, to reach 400 µW for parallel polarization. In the afternoon the pump arrives about 50 fs
  later relative to the probe. That takes about 30 µm more glass (group index near 1.5) at the beam
  spot. Rotating the wheel moves the beam around a circle on the substrate, so a wedge of a few
  arcminutes would supply it. The wire-grid polarizer is too thin to account for it.
- **The pump spot moved as well.** On the pump camera its centroid is at (259.4, 185.9) px in power8
  and at (256.6, 182.6) px in power9 and the time scan: a shift of 4.8 px, about 2.7 µm at
  0.56 µm/px. Within each scan it scatters by about 1 px. A wedge would deflect the beam, but the
  pump was also steered for rasters 1–3 in between, so this shift does not single out the wheel.
- **Consequence:** the timing depends on the wheel angle. Power changes made with the waveplate keep
  it; any rotation of the wheel can change it by tens of fs.

What follows:
- **power9 can use t0 = −82 fs from the time scan**, taken 40 minutes later at the same settings.
- **power4–8 need their own t0.** Fitting it per set, as `fit_power_spectra.jl` does, is right. The
  time scan supports the power8 value directly.
- **Anything that compares 0 fs steps between morning and afternoon** must allow for the shift. This
  includes the Dec 7 rasters, whose timing this scan does not pin.
