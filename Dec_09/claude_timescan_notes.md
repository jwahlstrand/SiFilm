# Dec 9 time scan (notes by Claude)

`SiThinFilm_timescan1`: 309.5°, parallel, −1000 to +1500 fs in 50 fs steps (51 steps), 11:36–11:44.
- t = 0 is the stage position −2.698 mm, the same as on Dec 8.
- The pump camera gives 59.5 µW, with 1.7% scatter over the steps. It uses the 343.9 counts/µW of
  `../Dec_08/power_dependence.jl`. NOTES.md says 60 µW.

Script: `fit_timescan.jl`, the Dec 8 script with this scan's power and slips. Figures:
- `SiThinFilm_timescan1_fit.png`: GDD fixed;
- `SiThinFilm_timescan1_fit_gdd.png`: GDD fitted.

## Data

- **No frame-cycle slips.** In every step the signal is in the (1,3) frame pair, and the (2,4) pair
  stays below 0.2 mrad.
- **Shape of the scan:**
  - The band-mean phase (900–950 nm) rises from 0.1–0.2 mrad before −600 fs.
  - It peaks at +2.4 mrad at −100 fs.
  - It crosses zero near +175 fs.
  - It levels off at −5.8 mrad from +700 fs on. The Dec 8 scan, at 304° and 59.6 µW, leveled off at
    −6.7 mrad.

## Fit with the Nov 19 chirped-probe slab model

The fit uses 66 wavelengths and all 51 delays. D = 1.6762 µm is fixed; the Dec 8 reflectivity scan
gives 1.6751 µm at 309.5°. n2 and β are scaled to 59.5 µW from the model's 48 µW irradiance.

| | t0 (fs) | τ0 (fs) | GDD (fs²) | χ²/dof | n2 (10⁻¹⁴ cm²/W) | β (cm/GW) |
|---|---|---|---|---|---|---|
| GDD fixed | −9.8 ± 0.2 | 37.3 ± 0.3 | 8666 | 4.40 | 5.13 | 0.48 |
| GDD fitted | −9.7 ± 0.2 | 36.9 ± 0.3 | 8790 ± 9 | 4.28 | 5.13 | 0.52 |

- Both starting points (t0, τ0) = (0, 37.1) and (−40, 60) converge to the same fit.
- **The fit follows the data in amplitude and phase from −400 to +500 fs.**
- **The fitted GDD matches Dec 8.** It is 8790 fs² here and 8784 fs² on Dec 8. Freeing it changes β by
  8% and n2 not at all.
- **τ0 agrees with the other days:** 37 fs, against 38.5–38.8 fs on Dec 8 and 37.1 fs on Nov 19.
- **The timing moved by 72 fs since Dec 8.** At the same stage position, t0 is −9.8 fs today and was
  −82 fs in the Dec 8 afternoon. The continuous ND wheel shifted the timing by 50 fs within Dec 8
  (`../Dec_08/claude_timescan_notes.md`). So 0 fs data on different days need their own time scan.
- **Comparison with Dec 8 at 304°:** n2 is 8% lower and β 2.7 times lower.
  - [100] is expected near 309.5°, from the notes for this scan.
  - The n2 change is within the range of the anisotropy fits.
  - The β change is much larger than the anisotropy of Nov 24 suggests (β[110]/β[100] = 1.19). It
    should not be taken at face value before the Dec 8 fit's carrier misfit is understood.
    `../Dec_08/claude_power_spectra_notes.md` already found β less reliable than n2.
  - One possible cause is that the 2PA term and the carrier term both build up negative phase after
    the pulse, so they trade off in the fit. This has not been tested.
