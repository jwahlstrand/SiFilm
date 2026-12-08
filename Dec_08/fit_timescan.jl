# Fit the Dec 8 time scan SiThinFilm_timescan1 (304°, parallel, 59.6 µW camera power; −1000 to
# +1500 fs in 50 fs steps) with the chirped-probe slab model of ../Nov_19/fit-si-membrane-reflL.jl:
# n2, β, carrier coupling Y and a phase offset by linear least squares, and the pump timing t0 and τ0
# nonlinearly, as there.
#
# The scan's t = 0 is the stage position of the 0 fs step of the power scans (−2.698 mm). The
# pump–probe timing at that position is not the same for all of them: the 0 fs spectra of power9
# match this scan near t = 0, those of power8 near t = +50 fs (see claude_timescan_notes.md).
#
# Data: phase and amplitude per step, 900–950 nm, every `thin`th point (the Fourier window correlates
# about that many samples), minus the mean of the steps at t ≤ −750 fs. The error at each wavelength
# is the median over steps of the interval scatter divided by √(number of intervals).
#
# The model's irradiance is the assumed value for 48 µW in the Nov 19 time scan. n2 and β are also
# given scaled to this scan's power, as in fit_power_spectra.jl.
#
# `fit_gdd` also frees the probe GDD, which the Nov 19 model fixes at 8666 fs². The delay shift of the
# two-photon dip across the probe spectrum (23.3 fs/nm) is not a measure of it: the dip position also
# depends on the pump duration and the slab response.
#
# Writes SiThinFilm_timescan1_fit.png (fixed GDD) and SiThinFilm_timescan1_fit_gdd.png (fitted GDD),
# and prints the fits.
#
# Run with threads, e.g. `julia -t auto Dec_08/fit_timescan.jl`.

module TimeScan
include(joinpath(@__DIR__, "..", "Nov_19", "fit-si-membrane-reflL.jl"))
end

using TA, SpectralInterferometry, HDF5, Statistics, Printf, LinearAlgebra
using .TimeScan: fit_scan, report, plot_fit, to_cm2_per_W, to_cm_per_GW
using LsqFit
using LsqFit: coef
using Interpolations: cubic_spline_interpolation
using .TimeScan: slab_signal_omega, nSi_smooth, linfit, D, λe, λq, τe, Ie, c

const dir = @__DIR__
const prefix = "SiThinFilm_timescan1"
const cuts = (80, 240)
const pad = 1600
const thin = 10
const λrange = (0.900, 0.950)
const first_pump_on = 1
const P = 59.6               # µW, pump camera (calibration of power9.jl); the meter read 59.0 µW
const timescan_power = 48.0  # µW of the model's irradiance
const tbg = -750.0           # steps at or before this delay are the background

# Steps whose frame cycle slips: step => (first interval after the slip, first_pump_on from there on).
# Found as in power_dependence.jl.
const slips = Dict(47 => (40, 4))

const t = h5open(f -> read(f["time"]), joinpath(dir, prefix * "_pp.h5"))
const wls, _ = TA.load_raw_binned1(prefix * "_step_0_avg_0", dir)
const interp = SpectralInterferometry.Interpolator(wls, zero(wls))
const extractor = SpectralInterferometry.PhaseExtractor(length(wls), cuts[1], cuts[2], pad;
                                                         use_supergauss=true, use_window=true, downsample=false)
const wlo = 1e-3 .* TA.wavelength_range(TA.linear_omega_range(wls, pad))
const keep = findall(w -> λrange[1] <= w <= λrange[2], wlo)[1:thin:end]

function step_spectra(k)
    _, b = TA.load_raw_binned1(prefix * "_step_$(k)_avg_0", dir)
    fpo = haskey(slips, k) ? TA.slip_fpo_list(size(b, 3), first_pump_on, slips[k]) : first_pump_on
    fon, foff = TA.calc_on_off(b, fpo)
    qon = TA.phase_extract(extractor, TA.lambda2omega(fon, interp))
    qoff = TA.phase_extract(extractor, TA.lambda2omega(foff, interp))
    ph = TA.W.(angle.(qon[keep, :]) .- angle.(qoff[keep, :]))
    am = ((abs.(qon) .- abs.(qoff)) ./ abs.(qoff))[keep, :]
    n = size(ph, 2)
    (ph=vec(mean(ph, dims=2)), am=vec(mean(am, dims=2)),
     σph=vec(std(ph, dims=2))/sqrt(n), σam=vec(std(am, dims=2))/sqrt(n))
end

function load_data()
    s = [step_spectra(k) for k in 0:(length(t) - 1)]
    ph = permutedims(hcat((x.ph for x in s)...))
    am = permutedims(hcat((x.am for x in s)...))
    bg = t .<= tbg
    ph .-= mean(ph[bg, :], dims=1)
    am .-= mean(am[bg, :], dims=1)
    σph = vec(median(hcat((x.σph for x in s)...), dims=2))
    σam = vec(median(hcat((x.σam for x in s)...), dims=2))
    (t=t, λ=wlo[keep], ph=ph, am=am, σph=σph, σam=σam)
end

function main(; q0s=([0.0, 37.1], [-40.0, 60.0]), io=stdout)
    data = load_data()
    println(io, length(data.λ), " wavelengths × ", length(data.t), " delays")
    best = nothing
    for q0 in q0s
        println(io, "start: t0 = $(q0[1]), τ0 = $(q0[2])")
        fit = fit_scan(data, q0; io)
        l = report(io, data, fit)
        if best === nothing || l.χ2 < best[2].χ2
            best = (fit, l)
        end
    end
    l = best[2]
    sc = timescan_power/P
    @printf(io, "scaled to %.1f µW: n2 = %.3f × 10⁻¹⁴ cm²/W, β = %.3f cm/GW\n", P,
            1e14to_cm2_per_W(l.p[1]*sc), to_cm_per_GW(l.p[2]*sc))
    println(io, "figure: ", plot_fit(data, l, joinpath(dir, prefix * "_fit.png")))
    flush(io)
    (data=data, fit=best[1], l=l)
end

"Kerr and carrier basis spectra (delay × wavelength) at model delays `tds` for probe GDD `GDD`."
function bases_gdd(λ, tds, τ0, GDD)
    ν = 2pi*c./λ .- 2pi*c/λq
    Gk = zeros(ComplexF64, length(tds), length(λ))
    Gc = similar(Gk)
    Threads.@threads for i in eachindex(tds)
        for (G, drive) in ((Gk, (I, ts) -> I), (Gc, TimeScan.carrier_drive))
            res = slab_signal_omega(nSi_smooth, D, λe, λq, 1.0 + 0im; τe, td=tds[i], τ0, GDD, Ie, drive)
            νgrid = range(first(res.ν), last(res.ν), length=length(res.ν))
            itp = cubic_spline_interpolation(νgrid, res.S; extrapolation_bc=zero(ComplexF64))
            G[i, :] = itp.(ν)
        end
    end
    Gk, Gc
end

model_gdd(data, q) = linfit(data, bases_gdd(data.λ, data.t .+ q[1], q[2], q[3])...)

"Levenberg–Marquardt fit of (t0, τ0, GDD), with n2, β, Y and the phase offset linear."
function fit_gdd(data, q0; io=stdout, maxIter=20)
    n = 2length(data.am)
    function resid(_, q)
        l = model_gdd(data, q)
        @printf(io, "  t0 = %7.2f  τ0 = %6.2f  GDD = %7.0f  χ² = %.4f  n2 = %.3g  β = %.3g\n",
                q..., l.χ2, to_cm2_per_W(l.p[1]), to_cm_per_GW(l.p[2]))
        flush(io)
        l.r
    end
    fit = curve_fit(resid, zeros(n), zeros(n), q0; lower=[-600.0, 10.0, 5000.0], upper=[600.0, 200.0, 15000.0],
                    autodiff=LsqFit.AutoFiniteDiff(fdjtype=Val(:central)), maxIter)
    q = coef(fit)
    l = model_gdd(data, q)
    δq = try sqrt.(diag(estimate_covar(fit))) catch; fill(NaN, 3) end
    sc = timescan_power/P
    @printf(io, "fitted GDD: t0 = %.1f ± %.1f fs, τ0 = %.1f ± %.1f fs, GDD = %.0f ± %.0f fs², χ² = %.3f\n",
            q[1], δq[1], q[2], δq[2], q[3], δq[3], l.χ2)
    @printf(io, "  scaled to %.1f µW: n2 = %.3f × 10⁻¹⁴ cm²/W, β = %.3f cm/GW, Y = %.3g %+.3gi\n", P,
            1e14to_cm2_per_W(l.p[1]*sc), to_cm_per_GW(l.p[2]*sc), l.p[3], l.p[4])
    println(io, "figure: ", plot_fit(data, l, joinpath(dir, prefix * "_fit_gdd.png")))
    flush(io)
    (fit=fit, l=l, q=q)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
    fit_gdd(load_data(), [-82.0, 38.8, 8666.0])
end
