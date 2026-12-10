# Membrane thickness vs. sample angle from the zero in the linear reflectivity spectrum of
# "SiThinFilm_reflectivity1". Each angle index i has a binned file
# SiThinFilm_reflectivity1_step_0_avg_0_<i>_binned.h5 and a pp file SiThinFilm_reflectivity1_<i>_pp.h5
# whose "waveplate_angle" attribute is the sample angle. The pump does not contribute (the four chopper
# bins agree to ~0.1%), so the spectrum is the mean over all bins and intervals.
#
# At the zero λR the round-trip phase is 2π m, so D = m λR/(2n(λR)) with the order m = 13 used for the
# Nov 19 and Nov 24 spectra. Also fits D(θ) = D0 + A cos(θ - θ0), the once-per-revolution variation
# expected when the probe spot is off the rotation axis on a membrane with a thickness gradient.
# Writes thickness_vs_angle.png and thickness_vs_angle.csv.

using NlsOptics, HDF5, Statistics, Printf, CairoMakie

include(joinpath(@__DIR__, "..", "Oct_06", "si-smooth-index.jl"))

const mR = 13
const PREFIX = "SiThinFilm_reflectivity1"

"""
    reflectivity_zero(wl, s; window=(900.0, 950.0))

Wavelength (nm) of the reflectivity zero in spectrum `s`, from a quadratic fit to the nine points around
the minimum inside `window` (nm). The window excludes the long-wavelength edge of the probe spectrum,
where the falling counts give a spurious minimum.
"""
function reflectivity_zero(wl, s; window=(900.0, 950.0))
    b = findall(window[1] .<= wl .<= window[2])
    i = b[argmin(s[b])]
    x = wl[i-4:i+4] .- wl[i]
    q = hcat(x.^2, x, ones(9)) \ s[i-4:i+4]
    wl[i] - q[2]/(2q[1])
end

notch_thickness(λR_nm) = mR*1e-3λR_nm/(2real(nSi_smooth(1e-3λR_nm)))

function load_spectrum(i)
    h5open(joinpath(@__DIR__, "$(PREFIX)_step_0_avg_0_$(i)_binned.h5")) do h
        read(h["wls"]), vec(mean(sum(read(h["b$j"]) for j in 1:4)/4; dims=2))
    end
end
sample_angle(i) = h5open(h -> read_attribute(h, "waveplate_angle")[1],
                         joinpath(@__DIR__, "$(PREFIX)_$(i)_pp.h5"))

idx = sort([parse(Int, m[1]) for m in
            filter(!isnothing, match.(r"^SiThinFilm_reflectivity1_(\d+)_pp\.h5$", readdir(@__DIR__)))])
angles = sample_angle.(idx)
wl = first(load_spectrum(first(idx)))
spectra = reduce(hcat, map(idx) do i
    w, s = load_spectrum(i)
    w == wl || error("index $i has a different wavelength calibration")
    s
end)

λR = [reflectivity_zero(wl, s) for s in eachcol(spectra)]
D = notch_thickness.(λR)

θ = deg2rad.(angles)
c = hcat(ones(length(θ)), cos.(θ), sin.(θ)) \ D
A, θ0 = hypot(c[2], c[3]), mod(rad2deg(atan(c[3], c[2])), 360)
Dfit(a) = c[1] + c[2]cosd(a) + c[3]sind(a)

open(joinpath(@__DIR__, "thickness_vs_angle.csv"), "w") do io
    println(io, "angle_deg,lambdaR_nm,D_um")
    for (a, l, d) in zip(angles, λR, D)
        @printf(io, "%g,%.3f,%.5f\n", a, l, d)
    end
end
for (a, l, d) in zip(angles, λR, D)
    @printf("%4g°  λR = %.2f nm  D = %.4f µm\n", a, l, d)
end
@printf("mean D = %.4f µm, std %.1f nm, range %.1f nm (λR %.2f–%.2f nm)\n",
        mean(D), 1e3std(D), 1e3(maximum(D) - minimum(D)), extrema(λR)...)
@printf("D ≈ %.4f µm + %.2f nm · cos(θ − %.0f°), rms residual %.2f nm\n",
        c[1], 1e3A, θ0, 1e3sqrt(mean((D .- Dfit.(angles)).^2)))
# Sample angles of the Dec 8 raster and power scans (NOTES.md).
for a in (304.0, 349.9)
    j = searchsortedlast(angles, a)
    Dj = j == length(angles) ? D[j] + (D[1] - D[j])*(a - angles[j])/(360 - angles[j]) :
                               D[j] + (D[j+1] - D[j])*(a - angles[j])/(angles[j+1] - angles[j])
    @printf("D(%.1f°) = %.4f µm (interpolated), %.4f µm (cosine fit)\n", a, Dj, Dfit(a))
end
@printf("orders m = 12, 14 give mean D = %.4f, %.4f µm\n", (12, 14) ./ mR .* mean(D)...)

fig = Figure(size=(1100, 450))
ax1 = Axis(fig[1:2, 1]; xlabel="Wavelength (nm)", ylabel="Sample angle (°)",
           title="Reflection spectrum vs. angle", yticks=0:60:360)
hm = heatmap!(ax1, wl, angles, spectra; colormap=:viridis)
scatter!(ax1, λR, angles; color=:red, markersize=6)
Colorbar(fig[1:2, 2], hm; label="Counts")
axλ = Axis(fig[1, 3]; ylabel="λR (nm)", xticks=0:60:360, title="Reflectivity zero (m = $mR)")
scatterlines!(axλ, angles, λR)
hidexdecorations!(axλ; grid=false)
axD = Axis(fig[2, 3]; xlabel="Sample angle (°)", ylabel="Thickness D (µm)", xticks=0:60:360)
scatterlines!(axD, angles, D; label="data")
lines!(axD, 0:360, Dfit.(0:360); color=:gray, linestyle=:dash, label="D0 + A cos(θ − θ0)")
axislegend(axD; position=:rt, framevisible=false)
linkxaxes!(axλ, axD)
save(joinpath(@__DIR__, "thickness_vs_angle.png"), fig; px_per_unit=2)
