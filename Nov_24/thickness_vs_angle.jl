# Membrane thickness vs. sample angle from the zero in the linear reflectivity spectrum (Si_angleRefl.h5,
# written by process_angle_refl.jl). At the zero λR the round-trip phase is 2π m, so D = m λR/(2n(λR))
# with the same order m = 13 used for the Nov 19 spectra. Thickness changes as the sample rotates mean
# the probe spot is not on the rotation axis and samples different parts of the membrane.
# Writes thickness_vs_angle.png and thickness_vs_angle.csv.

using NlsOptics, HDF5, Statistics, Printf, CairoMakie

include(joinpath(@__DIR__, "..", "Oct_06", "si-smooth-index.jl"))

const mR = 13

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

wl, angles, spectra = h5open(h -> (read(h, "wavelengths"), read(h, "angles"), read(h, "spectra")),
                             joinpath(@__DIR__, "Si_angleRefl.h5"))
λR = [reflectivity_zero(wl, s) for s in eachcol(spectra)]
D = notch_thickness.(λR)

open(joinpath(@__DIR__, "thickness_vs_angle.csv"), "w") do io
    println(io, "angle_deg,lambdaR_nm,D_um")
    for (a, l, d) in zip(angles, λR, D)
        @printf(io, "%d,%.3f,%.5f\n", a, l, d)
    end
end
for (a, l, d) in zip(angles, λR, D)
    @printf("%4d°  λR = %.2f nm  D = %.4f µm\n", a, l, d)
end
@printf("mean D = %.4f µm, std %.1f nm, range %.1f nm (λR %.2f–%.2f nm)\n",
        mean(D), 1e3std(D), 1e3(maximum(D) - minimum(D)), extrema(λR)...)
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
scatterlines!(axD, angles, D)
linkxaxes!(axλ, axD)
save(joinpath(@__DIR__, "thickness_vs_angle.png"), fig; px_per_unit=2)
