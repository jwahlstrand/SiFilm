# Is the membrane heated by the average pump power? Steady heating shifts the slab's transmission
# envelope (the reflectivity zero near 925 nm) through dn/dT ≈ 2 × 10⁻⁴ K⁻¹:
# dλR/dT = λR (dn/dT)/n ≈ 0.05 nm/K.
#
# For every save of the twelve coarse rasters, the mean spectrum over all frames is phase-extracted
# as in raster processing. The pump changes the spectrum only near the overlap (mrad), so the mean
# over the raster is the pump-off spectrum to well below the effects looked for here. Against a
# reference (the first save of the first raster, power1 par, 15.6 µW), each save's log amplitude
# log|q| over 895–955 nm is fitted as
#
#     log|q| − log|q_ref| = c0 + c1 (λ − 925 nm) − δλ d log|q_ref|/dλ,
#
# so δλ is the shift of the envelope, and the rms of the residual measures what a shift does not
# explain. The phase difference arg q − arg q_ref minus its linear part is also recorded; the
# reference pulse crosses the same spot of the membrane, so a steady index change should largely
# cancel in it.
#
# The rasters were taken in the order power1 par…par6, then power2 par…par6 (full-scan.py loops over
# POLARIZATIONS in order). Power1 par6 (357 µW) is followed directly by power2 par (22 µW), so a
# shift that follows the power, rather than the time, is the signature of heating.
#
# Writes heating_check.csv and heating_check.png.

using TA, SpectralInterferometry, HDF5, Statistics, LinearAlgebra, Printf, CairoMakie

include(joinpath(@__DIR__, "coarse_process.jl"))

const fitband = (895.0, 955.0)

function save_spectrum(prefix, i)
    wls, b = TA.load_raw_binned1("$(prefix)-$(i)", coarse_dir)
    wls, vec(mean(b, dims=(2, 3)))
end

function main_heating(; io=stdout)
    order = [coarse_prefix(s, pol) for s in 1:2 for pol in coarse_pols]
    wls, _ = save_spectrum(order[1], 0)
    itp = SpectralInterferometry.Interpolator(wls, zero(wls))
    ext = SpectralInterferometry.PhaseExtractor(length(wls), 80, 240, 1600;
                                                 use_supergauss=true, use_window=true, downsample=false)
    wlo = TA.wavelength_range(TA.linear_omega_range(wls, 1600))
    kp = findall(w -> fitband[1] <= w <= fitband[2], wlo)
    q(s) = TA.phase_extract(ext, TA.lambda2omega(s, itp))[kp]
    qref = q(save_spectrum(order[1], 0)[2])
    lref = log.(abs.(qref))
    λ = wlo[kp]
    dl = similar(lref)
    dl[2:end-1] .= (lref[3:end] .- lref[1:end-2]) ./ (λ[3:end] .- λ[1:end-2])
    dl[1], dl[end] = dl[2], dl[end-1]
    A = hcat(ones(length(λ)), λ .- 925, -dl)
    Aφ = hcat(ones(length(λ)), λ .- 925)

    rows = []
    k = 0
    for p in order
        Pw = 1e6camera_power(p)
        for i in 0:TA.num_sweep_files(p * "-", coarse_dir)-1
            qi = q(save_spectrum(p, i)[2])
            y = log.(abs.(qi)) .- lref
            c = A\y
            φ = TA.W.(angle.(qi) .- angle.(qref))
            φr = φ .- Aφ*(Aφ\φ)
            k += 1
            push!(rows, (k=k, prefix=p, save=i, P=Pw, shift_nm=c[3], level=c[1], tilt=c[2],
                         resid=sqrt(mean(abs2, y .- A*c)), phase_rms=sqrt(mean(abs2, φr))))
        end
        r = filter(x -> x.prefix == p, rows)
        @printf(io, "%-48s %6.1f µW  δλ %+.3f nm (saves %+.3f … %+.3f)  level %+.4f  resid %.4f  phase rms %.4f rad\n",
                p, Pw, mean(x.shift_nm for x in r), r[1].shift_nm, r[end].shift_nm, mean(x.level for x in r),
                mean(x.resid for x in r), mean(x.phase_rms for x in r))
    end
    open(joinpath(@__DIR__, "heating_check.csv"), "w") do f
        println(f, "index,prefix,save,P_uW,shift_nm,log_level,log_tilt_per_nm,resid_rms,phase_resid_rms_rad")
        for r in rows
            @printf(f, "%d,%s,%d,%.2f,%.4f,%.5f,%.6f,%.5f,%.5f\n", r.k, r.prefix, r.save, r.P, r.shift_nm, r.level, r.tilt,
                    r.resid, r.phase_rms)
        end
    end
    fig = Figure(size=(1200, 450))
    ax1 = Axis(fig[1, 1], xlabel="save (acquisition order)", ylabel="envelope shift δλ (nm)",
               title="Shift of the transmission envelope vs. time")
    for s in 1:2
        r = filter(x -> startswith(x.prefix, "SiThinFilm_coarse_power$s"), rows)
        scatter!(ax1, [x.k for x in r], [x.shift_nm for x in r], color=[x.P for x in r], colormap=:viridis,
                 colorrange=(0, 370), marker=s == 1 ? :circle : :utriangle)
    end
    Colorbar(fig[1, 2], colormap=:viridis, limits=(0, 370), label="pump power, camera (µW)")
    ax2 = Axis(fig[1, 3], xlabel="pump power, camera (µW)", ylabel="mean δλ per raster (nm)",
               title="circles power1, triangles power2")
    for s in 1:2
        ps = [coarse_prefix(s, pol) for pol in coarse_pols]
        scatter!(ax2, [first(x.P for x in rows if x.prefix == p) for p in ps],
                 [mean(x.shift_nm for x in rows if x.prefix == p) for p in ps], marker=s == 1 ? :circle : :utriangle)
    end
    save(joinpath(@__DIR__, "heating_check.png"), fig)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_heating()
end
