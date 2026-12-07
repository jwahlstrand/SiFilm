# Dec 4 rotation4 raster scans: odd amplitude/phase leak vs. sample angle (notes by Claude)

Script: `raster_odd_leak.jl`. It reads the six `SiThinFilm_rotation4__{par,perp}_rot{10,20,30}_raster-_20_huge.h5`
files written by `TA.process_sweep` with the parameters in `process.jl`, and writes `raster_odd_leak.png` and
`raster_odd_leak.csv`, and compares beam and signal positions on the pump camera
(`raster_positions.csv`).

Question: is the derivative-shaped mixing between amplitude and phase (S ≈ T + iγ·∇T, see
`~/jl/NlsOptics/scripts/tilt_correction.jl`) the same at every sample angle? If it changes with angle, or the
pump drifts relative to the probe as the sample rotates, the mixing in fixed-position angle scans would vary
with θ and bias the n2 and β anisotropy.

## Processed files

- All six maps are 20 × 20 bins of 7.53 camera px = 4.21 µm, with at least 9 shots per bin and no NaNs.
  The response is concentrated at 900–940 nm.
- A few isolated bins near the spot have a low Re G (for example perp 10° and perp 20° at x ≈ −15 µm). Their
  cause is not known. They do not change the fits noticeably.

## Method

- Si has both amplitude and phase response, so no phase-only calibration is possible within this dataset.
  At a fixed delay every wavelength sees the same pump × probe overlap, so the map is close to rank one,
  S(λ, X) ≈ u(λ) G(X). The leading singular pair (895–945 nm, background from the two outer bin rings) gives
  G, with the global phase chosen so that ΣG is real. The odd part of Im G is then the out-of-quadrature leak.
- σ2/σ1 is 0.18–0.19 for par and 0.30–0.31 for perp, so the maps are rank one only approximately.
- Odd structure can also come from a response that shifts in wavelength across the spot. Each wavelength is
  therefore projected onto G, ∂xG and ∂yG, and the dipole coefficient is fitted as
  D(λ) = a u + γ iu + c du/dλ + e (λ − λ̄) u with real a, γ, c and e. The last term is a probe spatial
  chirp: the probe centroid moving with wavelength gives an overlap that shifts with λ.

## Results

Overlap center (pump-camera coordinates, relative to the bin-grid center) and width:

| | par 10° | par 20° | par 30° | perp 10° | perp 20° | perp 30° |
|---|---|---|---|---|---|---|
| center x (µm) | −2.2 | −2.1 | −2.2 | −1.9 | −1.9 | −1.3 |
| center y (µm) | −1.4 | −1.7 | −1.1 | −1.0 | −1.9 | −1.1 |
| σx, σy (µm) | 10.8, 11.1 | 10.8, 10.9 | 10.7, 11.1 | 9.2, 11.6 | 10.0, 11.0 | 8.9, 11.5 |
| γ, γ·∇ alone (µm) | +0.98, −0.85 | +1.06, −0.83 | +1.03, −0.72 | +0.79, −1.13 | +0.95, −0.93 | +1.01, −1.00 |
| γ, full model (µm) | +0.34, −0.52 | +0.35, −0.49 | +0.37, −0.40 | +0.41, −0.95 | +0.52, −0.73 | +0.58, −0.76 |
| spectral shift (nm/µm) | 0.109, −0.053 | 0.116, −0.056 | 0.112, −0.051 | 0.119, −0.033 | 0.101, −0.036 | 0.117, −0.038 |

(γ and the spectral shift are for the 895–945 nm band, from the four-term fit; the CSV also has the 900–915, 915–928 and 928–942 nm
bands.)

- The out-of-quadrature dipole in Im G has the same shape, sign and size in all six scans (see the PNG).
- The overlap center does not move by more than about 1 µm between 10° and 30°.
- γ·∇Re G alone fits Im G poorly (rms misfit about 0.8 of the leaked signal), because the Im G dipole is
  narrower than ∇Re G.
- Most of the odd signal is a spectral shift of the response across the spot: 0.10–0.12 nm/µm in x and
  0.03–0.06 nm/µm in y, the same in all six scans. With the probe chirp (GDD 8666 fs², about 19 fs/nm at
  930 nm) that is a pump-probe delay that changes by about 2 fs/µm in x and 0.7–1 fs/µm in y. Including this
  term brings the misfit to 0.3 (par) and 0.5 (perp).
- The remaining γ term corresponds to a peak leak of 2–4% of the peak signal, or 0.3–0.7% per µm of pump
  offset from the overlap center. Within each polarization it is constant with angle to within about ±20%;
  it is about 1.5× larger for perp than for par.
- γ varies strongly between bands (γx ≈ −0.1 to +0.5 µm at 900–915 nm, 1.8–2.9 µm at 928–942 nm), while the fitted
  spectral shift is small at 928–942 nm. A detection tilt would give nearly the same γ at every wavelength,
  so du/dλ is an imperfect model of the delay gradient and the two terms are not cleanly separated. In any
  one band, γ and the shift are consistent across angles.

## Probe spatial chirp

- Over 895–945 nm the fitted spatial chirp is at most 0.02 µm/nm (0.1–1 µm of probe-centroid motion across
  the band). Adding it barely changes the misfit, and the delay-like term stays at 0.10–0.12 nm/µm in x.
- In the narrow bands it reaches 0.1–0.2 µm/nm, but its sign alternates from band to band, and in the
  perp scans the delay gradient and γ move along with it in the two lower bands. A real spatial chirp would
  be the same in every band, so in short bands this term absorbs model error and is not a measurement.
- So probe spatial chirp, which an OPA can produce, is not what makes the odd signal here.

## Origin of the delay gradient: pump steering and pulse-front tilt

The pump is rastered by a picomotor mirror about 35 cm before the f = 5 cm lens that focuses pump and
probe on the sample. The actuators are about 4 cm from the ball pivot. The pump hits the mirror at about 45°
in the horizontal plane, centered vertically and about 4 mm off center horizontally, on the side away from
the pivot. Pump-camera x is horizontal on the sample.

- Tilting a collimated beam by θ before the lens moves the focus by Δx = fθ. The path to the focus changes
  only at second order, by about θ²(L − f)/2 with L = 35 cm: about 0.02 fs for a 10 µm move. The distance
  from the mirror to the lens does not enter at first order.
- The mirror rotates about the line through the pivot and the other actuator, not about the point where the
  beam hits it. With the beam a distance r from that line, the surface at the beam moves along its normal by
  rα for a tilt α, changing the path by 2rα cos θᵢ. The deflection is 2α for a tilt in the plane of
  incidence and 2α cos θᵢ out of it, and the spot moves by f × deflection, so
  - horizontal: Δt/Δx = r_x cos θᵢ/(f c),
  - vertical: Δt/Δy = r_y/(f c).
- With the mirror center 2 cm from each rotation line (midway to the actuators), r_x ≈ 2.4 cm and
  r_y ≈ 2.0 cm. Steering then gives about 0.34 µm of path per µm (1.1 fs/µm) horizontally and 0.40 µm/µm
  (1.3 fs/µm) vertically: nearly equal, with a horizontal/vertical ratio of about 0.85.
- The rasters give a different ratio:

  | | x (horizontal) | y (vertical) | x/y |
  |---|---|---|---|
  | steering estimate | 1.1 fs/µm | 1.3 fs/µm | 0.85 |
  | par rasters | 2.1 fs/µm | 1.0 fs/µm | 2.1 |
  | perp rasters | 2.1 fs/µm | 0.7 fs/µm | 3.2 |

  The ratio does not depend on `um_per_px` (0.56 in `process.jl`, not yet checked) or on the GDD
  (8666 fs²) used to convert wavelength to delay; both scale x and y together. Steering accounts for
  roughly half of the horizontal gradient and for about the size of the vertical one, which also differs
  between par and perp, so part of it depends on the response rather than on the beam geometry alone.
- The signs of the two components are set by which side of each rotation line the beam is on and are not
  predicted here.
- About 1 fs/µm horizontally is left over. A tilted pump pulse front at the focus adds directly to the delay
  gradient, because moving the pump changes which part of the pump spot overlaps the probe; a tilted probe
  pulse front adds in the same way. The Carbide's grating compressor disperses horizontally, so residual
  angular dispersion in the pump would add along x only, which fits. The angular dispersion this requires has
  not been estimated.
- Tests:
  - The steering part scales with the beam position on the steering mirror (about 0.05 fs/µm per mm along
    x); pulse-front tilt does not. Scan-to-scan scatter of the x gradient is about ±0.2 fs/µm, so moving the
    beam 1–1.5 cm toward the pivot is needed to see the change clearly.
  - A short time scan with the pump at the center, repeated after a picomotor step of about 10 µm, should
    move t0 by about 10–20 fs. It measures the sum of steering and pulse-front tilt, not either alone.
  - A direct pulse-front-tilt measurement of the pump would check the remainder.

## Pump and probe positions on the pump camera

The pump is moved only by `spot-sweeper`, through the picomotor mirror. The pump camera images both beams.
`spot-sweeper` puts the bin-grid origin at the probe spot's center (`spot-monitor.c` in nls-expt) and, at
the end of each set, returns the pump to that origin, closed-loop on the camera. The sets were taken in the
order par 10°, perp 10°, par 20°, perp 20°, par 30°, perp 30°.

| | probe centroid (px) | signal peak (px) | peak − probe (µm) | pump at start of set − peak (µm) |
|---|---|---|---|---|
| par 10° | 262.8, 186.2 | 257.6, 184.9 | −2.9, −0.7 | +1.8, +1.8 |
| perp 10° | 262.7, 186.4 | 258.2, 185.7 | −2.6, −0.4 | +2.3, +1.1 |
| par 20° | 262.7, 186.3 | 257.7, 184.5 | −2.8, −1.0 | −0.6, +0.9 |
| perp 20° | 262.7, 186.3 | 258.1, 184.2 | −2.6, −1.2 | −0.1, +1.3 |
| par 30° | 262.8, 186.3 | 257.7, 185.6 | −2.9, −0.4 | −0.3, +0.9 |
| perp 30° | 262.7, 186.2 | 259.2, 185.5 | −2.0, −0.4 | −0.2, +2.5 |

- The probe centroid is the same in the first and last probe image of every scan, and in all six scans, to
  about 0.1 px (0.06 µm).
- The signal peaks about 2.7 µm to −x and 0.7 µm to −y of the probe centroid on the camera, the same at all
  three angles to within about ±0.5 µm. The cause of this offset is not known; the camera may image a plane
  slightly away from the sample while the beams cross at an angle, or the camera centroid of the pump may not
  match the effective overlap.
- The pump positions at the start of each set (first 12 pump-on images of raster file 0) scatter by about
  ±1.5 µm. They follow the stopping tolerance of the closed-loop return to the origin, not the sample angle.
  Single pump-on centroids scatter by about 1 px.
- Rotating the sample from 10° to 30° moves neither the probe on the camera nor the signal peak relative
  to it by more than about 0.5 µm.

## Implications for angle scans

- The odd structure (mixing plus delay gradient) does not change with sample angle over 10°–30°.
- The pump is not moved during an angle scan, so the pump-probe offset can change only if rotating the
  sample moves the beams or the overlap. Over 10°–30° the signal peak stays within about 0.5 µm of a fixed
  offset from the probe. That bounds the change in mixing at about 0.3% of the signal and the change in
  delay at about 1 fs across those angles. The angle scans cover 0°–350°, which these rasters do not test.
- The offset itself is set by where `spot-sweeper` last left the pump. After a raster it parks at the
  camera origin, about 2–3 µm from the signal peak (on this day) with about ±1.5 µm of scatter between
  parkings. That gives a roughly constant 1–2% phase → amplitude leak and a few fs of delay offset, which is
  absorbed by the fitted timing and does not vary with angle within one angle scan.
- If the pump sits δ µm from the overlap center, it sees a phase → amplitude leak of roughly 0.3–0.7% × δ.
- The steering part of the delay gradient belongs to the raster scan, not to the sample: the pump is not
  steered during an angle scan, so a pump displacement caused by rotating the sample does not carry it. A
  pulse-front tilt does: if the pump moves relative to the probe by δ, the delay changes by about 1 fs/µm × δ
  horizontally from that part alone. A timing change matters for the anisotropy fits: in the Nov 24
  angle-scan fits, a few fs of timing error rotates X = n2 + iβλq/4π.
- For the absolute n2 from the raster scans, the delay changes by roughly ±20 fs across the ±11 µm overlap.
  At a delay on the steep part of the Kerr response, an analysis that assumes one delay for the whole map is
  biased.
- No pump record exists for the Nov 24 angle scans. `spot-monitor_N.dat` (written by
  `calc/pump-spot-analysis.c` in nls-expt) holds one 32-byte record per raw camera frame: timestamp (ns,
  camera clock), frame sum, maximum pixel value and its location, with pump-on and pump-off frames
  alternating and no background subtraction. On Nov 24, `spot-monitor_4.dat` runs 12:07:56–16:16:50 and
  `spot-monitor_5.dat` 16:17:24–16:21:03 (camera clock aligned to `spot-sweeper.log` through the first
  raster spot file), and the angle scans ran 16:22:26–16:59:29. A short spot file saved at each angle of an
  angle scan would give the pump-on centroid at each angle with sub-pixel precision.
