# Absolute n2 and β at 309.5° (parallel) from the Dec 9 fine rasters: SiThinFilm_fine_raster2 (0 fs)
# and SiThinFilm_fine_raster3 (+1 ps), 60.3 µW (camera), compared with the time scan
# SiThinFilm_timescan1 fitted the same way.
#
# Model: the chirped-probe slab model of ../Nov_19/fit-si-membrane-reflL.jl,
#
#     S = X G_kerr + Y G_car,   X = Re(ne) Re(nq) (n2 + i β λq/4π),
#
# with the timing and pump duration of this morning's time scan (fit_timescan.jl, GDD fixed): τ0 =
# 37.3 fs, and model delay = time-scan delay + t0, t0 = −9.8 fs. The 0 fs raster matches the time
# scan at −5 fs (fine_raster_maps.jl), so its model delay is −14.8 fs; the +1 ps raster is on the
# carrier plateau and gets 1000 + t0. (n2, β, Re Y, Im Y, φ0) are found by weighted linear least
# squares. β comes from the 0 fs spectrum only (the Kerr basis vanishes at +1 ps); the +1 ps spectrum
# sets the carrier coupling Y, which the 0 fs spectrum also partly constrains. Four fits per data
# set test whether the two spectra agree:
#   joint          both spectra, all five parameters;
#   0 fs alone     the 0 fs spectrum, all five;
#   +1 ps alone    the +1 ps spectrum, Y and φ0;
#   Y from +1 ps   the 0 fs spectrum minus Y G_car with Y from "+1 ps alone"; n2, β, φ0.
#
# Carrier basis G_car, with the population built up during the pump pulse as
#   linear    ∫ I dt (one-photon carriers only, as in the Nov 19 model);
#   mixed     Σₙ sₙ ∫ Iⁿ dt, each term normalized to the same final population, with sₙ the shares of
#             one-, two- and three-photon carriers at +1 ps. Higher orders are made later in the
#             pulse, so at 0 fs the mixed population is a smaller fraction of its final value.
# The shares are those of the +1 ps cubic fit of ../Dec_08/power9.jl (0.83, 0.12, 0.04 at 56 µW,
# 304°), scaled to this power as Pⁿ⁻¹. They hold for the response at the pump position, so they
# apply to the peak spectra (A) and the time scan. In the summed maps (B) each order n is weighted
# further by its overlap area, which falls with n (see `area_factors`).
#
# The model's basis spectra are computed at its irradiance Ie, so the data are first put on that
# scale:
# A. Peak spectra (the Dec 8 method, ../Dec_08/irradiance.jl). The spectrum u of each map at its
#    peak, S projected onto the normalized Re G of fine_raster_maps.jl, is the response at the
#    probe-weighted fluence ⟨F⟩ = E r there, with r = S(peak)/ΣS ΔA of the +1 ps band-mean phase map.
#    The +1 ps map is partly two- and three-photon carriers, which are narrower than the linear
#    overlap, so r is divided by the superlinear correction of irradiance.jl. That uses the pump spot
#    on the camera, parked, from the time-scan spot files. The same r is used for both maps.
# B. Summed spectra. For a response linear in fluence, the map summed over pump positions is the
#    response per unit fluence times E, ΣS ΔA = κ E, whatever the overlap. B needs neither r nor the
#    superlinear correction. It averages the 0 fs response over the delay gradient across the spot,
#    which A, at the peak only, does not.
# T. Time scan: its 0 fs and +1000 fs steps, minus the mean of the steps at t ≤ −750 fs, at the
#    irradiance of A for its 59.5 µW. The pump sat within 1.5 µm of the raster overlap peak (0.97–0.99
#    of the peak signal, from its spot files), which is neglected.
#
# E = P/1500 Hz: 3 kHz pulses, chopper at 50% duty while the power is read (../Dec_08/irradiance.jl).
# The pulse is the model's, exp(−2t²/τe²) in intensity (250 fs FWHM), so F = I √(π/2) τe.
#
# Errors: each wavelength's noise from the scatter of the outer-ring bins, propagated through the
# projection (A) or the sum (B), and from the interval scatter for the time scan; points every
# `thin`th wavelength; fit errors scaled by √χ².
#
# Writes raster_beta.png (joint fits) and raster_beta.csv (all fits).
#
# Run with threads, e.g. `julia -t auto Dec_09/raster_beta.jl`.

module TimeScan
include(joinpath(@__DIR__, "..", "Nov_19", "fit-si-membrane-reflL.jl"))
end

using TA, SpectralInterferometry, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie
using Interpolations: cubic_spline_interpolation
using .TimeScan: aX, λq, λe, τe, Ie, D, GDD, c, nSi_smooth, slab_signal_omega, to_cm2_per_W, to_cm_per_GW

include(joinpath(@__DIR__, "process.jl"))

const maps = ("SiThinFilm_fine_raster2", "SiThinFilm_fine_raster3")
const tscan = "SiThinFilm_timescan1"
const P = 60.3                    # µW, camera (process.jl)
const Pts = 59.5                  # µW, camera, time scan (fit_timescan.jl)
const τ0 = 37.3                   # fs, fit_timescan.jl, GDD fixed
const t0 = -9.8                   # fs, idem
const tmatch = -5.0               # fs, time-scan delay matching the 0 fs raster (fine_raster_maps.jl)
const td = (tmatch + t0, 1000.0 + t0)
const band = (900.0, 950.0)       # nm
const svdband = (890.0, 950.0)    # nm, singular map, as in fine_raster_maps.jl
const thin = 10
const rbg = 40.0                  # µm, as in fine_raster_maps.jl
const rsum = 40.0
const um_per_px = 0.56
const tbg = -750.0                # fs, time-scan background steps
const Fmodel = Ie*sqrt(pi/2)*τe*1e-15   # J/µm², fluence of the model's pulse
const shares56 = (0.83, 0.12, 0.04)
scaled_shares(Pw) = (s = [shares56[n]*(Pw/56)^(n - 1) for n in 1:3]; Tuple(s ./ sum(s)))
pulse_energy(Pw) = 1e-6Pw/1500    # J

gauss2(X, p) = p[1] .* exp.(-(X[:, 1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:, 2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]

function gaussfit(A, xs, ys)
    XY = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    i = argmax(abs.(A))
    p = curve_fit(gauss2, XY, vec(A), [A[i], xs[i[1]], ys[i[2]], 10.0, 10.0, 0.0]).param
    p[4:5] .= abs.(p[4:5])
    p
end

# Complex map S = Δa + iΔφ (wavelength × x × y) minus its outer-ring mean, with the per-wavelength
# scatter of the ring bins, positions in µm from the grid center, wavelengths in nm.
function load_map(prefix)
    pars = pardict[prefix]
    h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        wl = read(h["wavelengths"])
        S = read(h["amp"]) .+ im .* read(h["phase"])
        xs = (read(h["xrange"]) .- mean(read(h["xrange"]))) .* pars.um_per_px
        ys = (read(h["yrange"]) .- mean(read(h["yrange"]))) .* pars.um_per_px
        nx, ny = size(S, 2), size(S, 3)
        ring = falses(nx, ny)
        ring[[1,2,nx-1,nx],:] .= true
        ring[:,[1,2,ny-1,ny]] .= true
        σ = map(axes(S, 1)) do k
            v = view(S, k, :, :)[ring]
            S[k, :, :] .-= mean(v)
            complex(std(real.(v)), std(imag.(v)))
        end
        (; wl, S, σ, xs, ys, dA=(xs[2] - xs[1])*(ys[2] - ys[1]))
    end
end

# Peak spectrum u (S projected onto the normalized real part of the leading singular map) with its
# noise, and the summed spectrum within rsum of the peak with its noise. The singular map is taken
# over `svdband` only: outside the probe spectrum the phase is noise, which would dominate it.
function spectra(m)
    ib = findall(w -> svdband[1] < w < svdband[2], m.wl)
    F = svd(reshape(m.S[ib, :, :], length(ib), :))
    G = reshape(F.Vt[1, :] .* F.S[1], size(m.S, 2), size(m.S, 3))
    G .*= cis(-angle(sum(G)))
    Gr = real.(G) ./ real.(G)[argmax(abs.(real.(G)))]
    g2 = sum(abs2, Gr)
    u = vec(reshape(m.S, size(m.S, 1), :)*vec(Gr)) ./ g2
    σu = m.σ ./ sqrt(g2)
    i0 = argmax(Gr)
    r = [hypot(x - m.xs[i0[1]], y - m.ys[i0[2]]) for x in m.xs, y in m.ys]
    sm = r .<= rsum
    nb, ns = count(r .> rbg), count(sm)
    Σ = [sum(view(m.S, k, :, :)[sm])*m.dA for k in axes(m.S, 1)]
    σΣ = m.σ .* sqrt(ns + ns^2/nb) .* m.dA
    (; u, σu, Σ, σΣ, Gr)
end

"Gaussian (px) fit to the mean pump-on minus pump-off camera image of a spot file."
function pump_spot(file; half=60)
    r = TA.read_raw_spot(joinpath(@__DIR__, file))
    a = dropdims(mean(Float64.(view(r, :, :, 1:2:size(r, 3))), dims=3) .-
                 mean(Float64.(view(r, :, :, 2:2:size(r, 3))), dims=3), dims=3)
    sum(a) < 0 && (a = -a)
    i = argmax(a)
    xs = max(1, i[1] - half):min(size(a, 1), i[1] + half)
    ys = max(1, i[2] - half):min(size(a, 2), i[2] + half)
    X = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    p = curve_fit(gauss2, Float64.(X), vec(a[xs, ys]), [a[i], i[1], i[2], 15.0, 15.0, 0.0]).param
    (σx=abs(p[4]), σy=abs(p[5]))
end

# Overlap area of the order-n response relative to the linear one, for a Gaussian pump (σpx, σpy)
# and probe weight (σqx, σqy) with the pump at the overlap peak: ΣSₙ/Sₙ(peak) ∝ √((σp²/n + σq²)) per
# axis.
area_factors(σpx, σpy, σqx, σqy) =
    ntuple(n -> sqrt((σpx^2/n + σqx^2)*(σpy^2/n + σqy^2)/((σpx^2 + σqx^2)*(σpy^2 + σqy^2))), 3)

# Peak-to-sum ratio r (µm⁻²) of the +1 ps band-mean phase map from its Gaussian fit, and the
# superlinear correction for the shares `sh` at the overlap peak.
function peak_ratio(m, σpx, σpy, sh)
    ib = findall(w -> band[1] < w < band[2], m.wl)
    ph = dropdims(mean(imag.(m.S[ib, :, :]), dims=1), dims=1)
    p = gaussfit(ph, m.xs, m.ys)
    i0 = argmax(abs.(ph))
    r = [hypot(x - m.xs[i0[1]], y - m.ys[i0[2]]) for x in m.xs, y in m.ys]
    ph = ph .- mean(ph[r .> rbg])
    Φ = sum(ph[r .<= rsum])*m.dA
    σqx = sqrt(max(p[4]^2 - σpx^2, 1.0))
    σqy = sqrt(max(p[5]^2 - σpy^2, 1.0))
    af = area_factors(σpx, σpy, σqx, σqy)
    (; r=p[1]/Φ, corr=sum(sh)/sum(sh .* af), af, σx=p[4], σy=p[5], σqx, σqy)
end

# Carrier drives: the population for unit pump, built up as Σₙ sₙ ∫ Iⁿ dt with each term scaled to
# the same final value.
function carrier_drive(sh)
    (I, ts) -> begin
        out = zero(I)
        for (n, s) in enumerate(sh)
            s == 0 && continue
            q = cumsum(I.^n, dims=1)
            out .+= s .* q .* (sum(I)/sum(I.^n))
        end
        out .* step(ts)
    end
end

"Kerr and carrier basis spectra on λ (µm), one row per model delay in `tds`, for carrier drive `drive`."
function bases(λ, tds, drive)
    ν = 2pi*c./λ .- 2pi*c/λq
    Gk = zeros(ComplexF64, length(tds), length(λ))
    Gc = similar(Gk)
    Threads.@threads for i in eachindex(tds)
        for (G, dr) in ((Gk, (I, ts) -> I), (Gc, drive))
            res = slab_signal_omega(nSi_smooth, D, λe, λq, 1.0 + 0im; τe, td=tds[i], τ0, GDD, Ie, drive=dr)
            νgrid = range(first(res.ν), last(res.ν), length=length(res.ν))
            itp = cubic_spline_interpolation(νgrid, res.S; extrapolation_bc=zero(ComplexF64))
            G[i, :] = itp.(ν)
        end
    end
    Gk, Gc
end

# Weighted linear fit over blocks (each with complex s, σ and its bases Gk, Gc on its wavelengths),
# sharing (n2, β, Re Y, Im Y, φ0); `cols` selects the parameters fitted (the others are zero).
# Returns all five (NaN where not fitted), their errors scaled by √χ², χ² and each block's model.
function fitblocks(blocks; cols=1:5)
    rows = map(blocks) do bl
        wr, wi = 1 ./ real.(bl.σ), 1 ./ imag.(bl.σ)
        all = (aX*bl.Gk, aX*im*λq/(4pi)*bl.Gk, bl.Gc, im*bl.Gc, fill(im + 0.0, length(bl.s)))
        A = hcat([vcat(real.(c) .* wr, imag.(c) .* wi) for c in all[cols]]...)
        A, vcat(real.(bl.s) .* wr, imag.(bl.s) .* wi), all
    end
    A = vcat((r[1] for r in rows)...)
    b = vcat((r[2] for r in rows)...)
    p = A\b
    χ2 = sum(abs2, b - A*p)/(length(b) - length(p))
    q = fill(NaN, 5)
    e = fill(NaN, 5)
    q[cols] = p
    e[cols] = sqrt.(diag(inv(A'A))*χ2)
    models = [sum(p[j] .* r[3][k] for (j, k) in enumerate(cols)) for r in rows]
    (; q, e, χ2, models)
end

# The four fits of one data set: blocks b0 (0 fs) and b1 (+1 ps).
function four_fits(b0, b1)
    f1 = fitblocks([b1]; cols=3:5)
    b0r = (; b0..., s=b0.s .- complex(f1.q[3], f1.q[4]) .* b0.Gc)
    [("joint", fitblocks([b0, b1])), ("0 fs alone", fitblocks([b0])), ("+1 ps alone", f1),
     ("Y from +1 ps", fitblocks([b0r]; cols=[1, 2, 5]))]
end

# Time-scan step spectra on the extraction's wavelength grid (thinned to `band`), minus the mean of
# the steps at t ≤ tbg, with the standard error over intervals.
function timescan_steps()
    t = h5open(f -> read(f["time"]), joinpath(@__DIR__, tscan * "_pp.h5"))
    wls, _ = TA.load_raw_binned1(tscan * "_step_0_avg_0", @__DIR__)
    itp = SpectralInterferometry.Interpolator(wls, zero(wls))
    ext = SpectralInterferometry.PhaseExtractor(length(wls), 80, 240, 1600;
                                                 use_supergauss=true, use_window=true, downsample=false)
    wlo = TA.wavelength_range(TA.linear_omega_range(wls, 1600))
    kp = findall(w -> band[1] <= w <= band[2], wlo)[1:thin:end]
    st = map(eachindex(t)) do k
        _, b = TA.load_raw_binned1(tscan * "_step_$(k-1)_avg_0", @__DIR__)
        fon, foff = TA.calc_on_off(b, 1)
        qon = TA.phase_extract(ext, TA.lambda2omega(fon, itp))
        qoff = TA.phase_extract(ext, TA.lambda2omega(foff, itp))
        S = ((abs.(qon) .- abs.(qoff)) ./ abs.(qoff) .+ im .* TA.W.(angle.(qon) .- angle.(qoff)))[kp, :]
        vec(mean(S, dims=2)), vec(complex.(std(real.(S), dims=2), std(imag.(S), dims=2)))/sqrt(size(S, 2))
    end
    bg = mean(first(st[k]) for k in findall(t .<= tbg))
    (; t, λ=1e-3 .* wlo[kp], s=[first(x) .- bg for x in st], σ=[last(x) for x in st])
end

function main(; io=stdout)
    M = map(load_map, maps)
    sp = map(spectra, M)
    keep = findall(w -> band[1] <= w <= band[2], M[1].wl)[1:thin:end]
    λ = 1e-3 .* M[1].wl[keep]

    sh = scaled_shares(P)
    spots = [pump_spot("SiThinFilm_timescan1_$(k)_spot.h5") for k in 0:5:50]
    σpx = mean(s.σx for s in spots)*um_per_px
    σpy = mean(s.σy for s in spots)*um_per_px
    pr = peak_ratio(M[2], σpx, σpy, sh)
    rlin = pr.r/pr.corr
    E = pulse_energy(P)
    Ipk = E*rlin/(sqrt(pi/2)*τe*1e-15)*1e8/1e9    # GW/cm²
    shB = (s = sh .* pr.af; s ./ sum(s))
    @printf(io, "pump spot (time scan, parked): σx %.2f, σy %.2f µm; +1 ps map σ (%.2f, %.2f) µm, probe weight σq (%.1f, %.1f) µm\n",
            σpx, σpy, pr.σx, pr.σy, pr.σqx, pr.σqy)
    @printf(io, "carrier shares at %.1f µW: %.3f, %.3f, %.3f at the peak; %.3f, %.3f, %.3f in the sum\n", P, sh..., shB...)
    @printf(io, "r = %.4e µm⁻², superlinear correction ÷%.3f; peak irradiance %.2f GW/cm² (%.3f per µW); model Ie = %.1f GW/cm²\n",
            pr.r, pr.corr, Ipk, Ipk/P, 1e-1Ie)
    @printf(io, "0 fs map: ΣS/u = %.1f µm², 1/r_lin = %.1f µm²\n",
            mean(abs.(sp[1].Σ[keep]))/mean(abs.(sp[1].u[keep])), 1/rlin)

    ts = timescan_steps()
    k0, k1 = findfirst(==(0.0), ts.t), findfirst(==(1000.0), ts.t)
    sA, sB, sT = Fmodel/(E*rlin), Fmodel/E, Fmodel/(pulse_energy(Pts)*rlin)
    shT = scaled_shares(Pts)
    sets = [("A peak", λ, [(sA .* sp[i].u[keep], sA .* sp[i].σu[keep]) for i in 1:2], (td[1], td[2]), sh),
            ("B sum", λ, [(sB .* sp[i].Σ[keep], sB .* sp[i].σΣ[keep]) for i in 1:2], (td[1], td[2]), shB),
            ("T time scan", ts.λ, [(sT .* ts.s[k], sT .* ts.σ[k]) for k in (k0, k1)], (0.0 + t0, 1000.0 + t0), shT)]

    rows = []
    joint = Dict()
    for (name, λs, d, tds, shs) in sets, (model, shm) in (("linear", (1.0, 0.0, 0.0)), ("mixed", shs))
        Gk, Gc = bases(λs, collect(tds), carrier_drive(shm))
        b = [(s=d[i][1], σ=d[i][2], Gk=Gk[i, :], Gc=Gc[i, :]) for i in 1:2]
        println(io, "$name, $model carriers:")
        for (fit, f) in four_fits(b...)
            @printf(io, "  %-14s n2 %6.3f ± %.3f  β %6.3f ± %.3f cm/GW  Y %+.3e %+.3ei  φ0 %+.1e  χ² %.1f\n",
                    fit, 1e14to_cm2_per_W(f.q[1]), 1e14to_cm2_per_W(f.e[1]), to_cm_per_GW(f.q[2]),
                    to_cm_per_GW(f.e[2]), f.q[3], f.q[4], f.q[5], f.χ2)
            push!(rows, (set=name, carriers=model, fit=fit, n2=1e14to_cm2_per_W(f.q[1]), n2_se=1e14to_cm2_per_W(f.e[1]),
                         beta=to_cm_per_GW(f.q[2]), beta_se=to_cm_per_GW(f.e[2]), ReY=f.q[3], ImY=f.q[4], chi2=f.χ2))
            fit == "joint" && (joint[(name, model)] = (b=b, f=f))
        end
    end

    open(joinpath(@__DIR__, "raster_beta.csv"), "w") do f
        println(f, "set,carriers,fit,n2_1e-14cm2_per_W,err,beta_cm_per_GW,err,ReY,ImY,chi2")
        for r in rows
            @printf(f, "%s,%s,%s,%.4f,%.4f,%.4f,%.4f,%.4g,%.4g,%.3f\n", r.set, r.carriers, r.fit, r.n2, r.n2_se,
                    r.beta, r.beta_se, r.ReY, r.ImY, r.chi2)
        end
    end

    fig = Figure(size=(1500, 750))
    for (j, (name, λs, _, _, _)) in enumerate(sets), (i, lab) in enumerate(("0 fs", "+1 ps"))
        ax = Axis(fig[i, j], title="$name, $lab (model units)", xlabel=i == 2 ? "wavelength (nm)" : "", ylabel="mrad")
        w = 1e3 .* λs
        bl = joint[(name, "linear")].b[i]
        scatter!(ax, w, 1e3 .* imag.(bl.s), color=:black, markersize=5, label="phase")
        scatter!(ax, w, 1e3 .* real.(bl.s), color=:gray, markersize=5, label="amplitude")
        for (model, col) in (("linear", :red), ("mixed", :blue))
            m = joint[(name, model)].f.models[i]
            lines!(ax, w, 1e3 .* imag.(m), color=col, label="joint, $model")
            lines!(ax, w, 1e3 .* real.(m), color=col, linestyle=:dash)
        end
        i == 1 && j == 1 && axislegend(ax, position=:lb, framevisible=false)
    end
    save(joinpath(@__DIR__, "raster_beta.png"), fig)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
