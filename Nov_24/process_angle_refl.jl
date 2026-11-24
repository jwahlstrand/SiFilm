using TA, HDF5

# Averages the reflection spectra "Si_angleRefl_3_step_0_avg_0_<index>.spe" over all frames and writes
# them to Si_angleRefl.h5:
#   "wavelengths"  (npixels,)          nm, from the SPE calibration
#   "angles"       (nangles,)          sample angle, degrees
#   "spectra"      (npixels, nangles)  frame-averaged counts
#   "nframes"      (nangles,)          number of frames averaged per angle
# The rotation stage steps 10° per index starting at 0°, so the sample angle is 10 × index. Indices with
# no SPE file (the camera was still busy when the spectrum was requested) are absent.

const OUTFILE = joinpath(@__DIR__, "Si_angleRefl.h5")

files = filter(f -> occursin(r"^Si_angleRefl_3_step_0_avg_0_\d+\.spe$", f), readdir(@__DIR__))
angle_of(f) = 10*parse(Int, match(r"_(\d+)\.spe$", f).captures[1])
sort!(files; by=angle_of)
angles = angle_of.(files)
paths = joinpath.(@__DIR__, files)

wls = TA.load_calibrations(first(paths))
spectra = zeros(length(wls), length(files))
nframes = zeros(Int, length(files))

for (i, f) in enumerate(paths)
    TA.load_calibrations(f) == wls || error("$f has a different wavelength calibration")
    avg = TA.load_avg_frame(f)
    size(avg, 2) == 1 || error("$f has $(size(avg, 2)) rows; expected a single-row spectrum")
    spectra[:, i] .= vec(avg)
    nframes[i] = TA.n_frames(f)
    println("$(files[i]): angle $(angles[i])°, $(nframes[i]) frames")
end

h5open(OUTFILE, "w") do h
    h["wavelengths"] = wls
    h["angles"] = angles
    h["spectra"] = spectra
    h["nframes"] = nframes
    attributes(h)["source"] = "frame averages of Si_angleRefl_3_step_0_avg_0_*.spe"
end
println("wrote $OUTFILE")
