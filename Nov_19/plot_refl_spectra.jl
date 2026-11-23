using HDF5, CairoMakie

# Plots the frame-averaged reflection spectra in SiFilm_Refl.h5 (written by
# process_refl_spectra.jl) versus sample angle: a wavelength–angle map and
# overlaid spectra.

wls, angles, spectra = h5open("SiFilm_Refl.h5", "r") do h
    read(h, "wavelengths"), read(h, "angles"), read(h, "spectra")
end

fig = Figure(size=(1000, 450))

ax1 = Axis(fig[1, 1]; xlabel="Wavelength (nm)", ylabel="Sample angle (°)",
           title="Reflection spectrum vs. angle", yticks=0:60:360)
hm = heatmap!(ax1, wls, angles, spectra; colormap=:viridis)
Colorbar(fig[1, 2], hm; label="Counts")

ax2 = Axis(fig[1, 3]; xlabel="Wavelength (nm)", ylabel="Counts", title="Spectra")
for (i, θ) in enumerate(angles)
    lines!(ax2, wls, spectra[:, i]; color=θ, colorrange=extrema(angles),
           colormap=:twilight, linewidth=1)
end
Colorbar(fig[1, 4]; colormap=:twilight, limits=extrema(angles), label="Sample angle (°)")

save("refl_vs_angle.png", fig; px_per_unit=2)
fig
