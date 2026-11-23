using TA, HDF5

# Averages the reflection spectra "NNN_SiFilm_Refl_<angle>.spe" (one file per
# sample angle, 10° steps) over all frames and writes them to SiFilm_Refl.h5:
#   "wavelengths"  (npixels,)          nm, from the SPE calibration
#   "angles"       (nangles,)          sample angle, degrees
#   "spectra"      (npixels, nangles)  frame-averaged counts
#   "nframes"      (nangles,)          number of frames averaged per angle

const OUTFILE = "SiFilm_Refl.h5"

files = filter(f -> occursin(r"^\d{3}_SiFilm_Refl_\d+\.spe$", f), readdir())
angle_of(f) = parse(Int, match(r"_(\d+)\.spe$", f).captures[1])
sort!(files; by=angle_of)
angles = angle_of.(files)

wls = TA.load_calibrations(first(files))
spectra = zeros(length(wls), length(files))
nframes = zeros(Int, length(files))

for (i, f) in enumerate(files)
    TA.load_calibrations(f) == wls || error("$f has a different wavelength calibration")
    avg = TA.load_avg_frame(f)
    size(avg, 2) == 1 || error("$f has $(size(avg, 2)) rows; expected a single-row spectrum")
    spectra[:, i] .= vec(avg)
    nframes[i] = TA.n_frames(f)
    println("$f: angle $(angles[i])°, $(nframes[i]) frames")
end

h5open(OUTFILE, "w") do h
    h["wavelengths"] = wls
    h["angles"] = angles
    h["spectra"] = spectra
    h["nframes"] = nframes
    attributes(h)["source"] = "frame averages of *_SiFilm_Refl_*.spe"
end
println("wrote $OUTFILE")
