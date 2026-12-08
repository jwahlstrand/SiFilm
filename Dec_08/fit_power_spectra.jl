# Fit the probe spectra of the Dec 8 power-dependence scans (power4, 5, 6, 8) for n2 and β at each
# pump power, with the chirped-probe slab model of ../Nov_19/fit-si-membrane-reflL.jl as used for the
# angle scans in ../Nov_24/fit_angle_spectra.jl.
#
# Each power has three steps, −1000, 0 and +1000 fs. The −1000 fs step is subtracted interval by
# interval. The 0 and +1000 fs amplitude and phase spectra (900–950 nm) are fitted to
#
#     S = X G_kerr + Y G_car,   X = Re(ne) Re(nq) (n2 + i β λq/4π),
#
# a weighted linear least-squares fit for (n2, β, Re Y, Im Y) at each power. The +1000 fs step fixes the
# carrier coupling Y. The 0 fs step then separates n2 (phase) from β (amplitude).
#
# The model's basis spectra are computed for the Nov 19 time scan's 48 µW and assumed irradiance; they
# are scaled by P/48 µW, with P the camera power of power_dependence.jl. The absolute n2 and β inherit
# that assumed irradiance and today's spot is not the same, so only their relative changes with power,
# polarization and angle are meaningful here.
#
# Carrier basis. "linear": population ∝ ∫I dt, as in the angle scans. "mixed": at each power
# the population is built up by a P ∫I dt + b P² ∫I² dt. The ratio a:b comes from the +1 ps fit in
# power_dependence.jl, and ∫I² dt is scaled to the same final value as ∫I dt. Two-photon carriers
# appear later in the pulse, which changes the carrier contribution to the 0 fs step.
#
# Timing. There is no time scan on Dec 8. The model delay of the steps is nominal + t0, with t0
# chosen per set by the summed χ² of all powers (coarse grid, then a parabola).
#
# Data are sampled every `thin` points: the Fourier window (cuts 80–240 of 1600) correlates
# neighboring points over about that many samples, so the thinned points are close to independent.
#
# Writes fit_power_spectra.csv and fit_power_spectra.png.
#
# Run with threads, e.g. `julia -t auto Dec_08/fit_power_spectra.jl`.

module TimeScan
include(joinpath(@__DIR__, "..", "Nov_19", "fit-si-membrane-reflL.jl"))
end

using TA, SpectralInterferometry, HDF5, LinearAlgebra, Statistics, Printf, CairoMakie
using Interpolations: cubic_spline_interpolation
using .TimeScan: aX, λq, λe, τe, Ie, D, nSi_smooth, slab_signal_omega, to_cm2_per_W, to_cm_per_GW, c

const dir = @__DIR__
const sets = [4 => (349.9, "par"), 5 => (349.9, "perp"), 6 => (304.0, "perp"), 8 => (304.0, "par")]
const powers = [20, 30, 40, 55, 70, 85, 100, 125, 150, 180]
const nominal_delays = (-1000.0, 0.0, 1000.0)
const timescan_power = 48.0     # µW; the irradiance Ie in the model is for this power
const τ0 = 37.1                 # model τ0, fitted with the timing on the Nov 24 time scan (../Nov_24/fit_angle_spectra.jl)
const λrange = (0.900, 0.950)
const cuts = (80, 240)
const pad = 1600
const thin = 10
const first_pump_on = 1
const slips = Dict((5, 40, 2) => (39, 4), (6, 55, 2) => (67, 4))   # from power_dependence.jl

# Camera power (µW) at the +1 ps step and the +1 ps fit S/P = a + bP (mrad/µW, mrad/µW²), from
# power_dependence.jl via its csv and the coefficients printed there.
const ab = Dict(4 => (-0.0812, -0.000683), 5 => (-0.0685, -0.000756),
                6 => (-0.0772, -0.000593), 8 => (-0.0758, -0.000552))

prefix(s, p) = "SiThinFilm_power$(s)_$(p)uW"

function camera_powers()
    rows = readlines(joinpath(dir, "power_dependence.csv"))[2:end]
    Dict((parse(Int, f[1][6:end]), parse(Int, f[4])) => parse(Float64, f[7])
         for f in (split(r, ",") for r in rows))
end
const Pcam = camera_powers()

const wls, _ = TA.load_raw_binned1(prefix(8, 100) * "_step_0_avg_0", dir)
const interp = SpectralInterferometry.Interpolator(wls, zero(wls))
const extractor = SpectralInterferometry.PhaseExtractor(length(wls), cuts[1], cuts[2], pad;
                                                         use_supergauss=true, use_window=true, downsample=false)
const wlo = 1e-3 .* TA.wavelength_range(TA.linear_omega_range(wls, pad))   # µm
const keep = findall(w -> λrange[1] <= w <= λrange[2], wlo)[1:thin:end]
const λ = wlo[keep]

function step_si(s, p, k)
    _, b = TA.load_raw_binned1(prefix(s, p) * "_step_$(k)_avg_0", dir)
    fpo = haskey(slips, (s, p, k)) ?
        TA.slip_fpo_list(size(b, 3), first_pump_on, slips[(s, p, k)]) : first_pump_on
    fon, foff = TA.calc_on_off(b, fpo)
    qon = TA.phase_extract(extractor, TA.lambda2omega(fon, interp))
    qoff = TA.phase_extract(extractor, TA.lambda2omega(foff, interp))
    TA.W.(angle.(qon[keep, :]) .- angle.(qoff[keep, :])), ((abs.(qon) .- abs.(qoff)) ./ abs.(qoff))[keep, :]
end

"Background-subtracted spectra (step × wavelength) for the 0 and +1 ps steps, with standard errors."
function power_spectra(s, p)
    si = [step_si(s, p, k) for k in 0:2]
    n = size(si[1][1], 2)
    ph, am, σph, σam = (zeros(2, length(λ)) for _ in 1:4)
    for (j, k) in enumerate(2:3)
        dP = si[k][1] .- si[1][1]
        dA = si[k][2] .- si[1][2]
        ph[j, :] = mean(dP, dims=2); σph[j, :] = std(dP, dims=2)/sqrt(n)
        am[j, :] = mean(dA, dims=2); σam[j, :] = std(dA, dims=2)/sqrt(n)
    end
    (ph=ph, am=am, σph=σph, σam=σam)
end

# Carrier drives normalized to the same final population for unit pump.
drive1(I, ts) = cumsum(I, dims=1)*step(ts)
function drive2(I, ts)
    q = cumsum(I.^2, dims=1)
    q .* (sum(I)/sum(I.^2))*step(ts)
end

"""
    bases(t0; GDD=TimeScan.GDD)

Background-subtracted (0 ps, +1 ps) basis spectra for the Kerr response and for carriers from one- and
two-photon pump absorption, at model delays nominal + `t0`.
"""
function bases(t0; GDD=TimeScan.GDD)
    tds = [d + t0 for d in nominal_delays]
    ν = 2pi*c./λ .- 2pi*c/λq
    G = [zeros(ComplexF64, 3, length(λ)) for _ in 1:3]
    drives = ((I, ts) -> I, drive1, drive2)
    Threads.@threads for (i, m) in collect(Iterators.product(1:3, 1:3))
        res = slab_signal_omega(nSi_smooth, D, λe, λq, 1.0 + 0im; τe, td=tds[i], τ0, GDD, Ie, drive=drives[m])
        νgrid = range(first(res.ν), last(res.ν), length=length(res.ν))
        itp = cubic_spline_interpolation(νgrid, res.S; extrapolation_bc=zero(ComplexF64))
        G[m][i, :] = itp.(ν)
    end
    map(g -> g[2:3, :] .- g[1:1, :], G)
end

function linfit(d, Gk, Gc)
    wr, wi = vec(1 ./ d.σam), vec(1 ./ d.σph)
    cols = (vec(aX*Gk), vec(aX*im*λq/(4pi)*Gk), vec(Gc), vec(im*Gc))
    A = hcat([vcat(real(col).*wr, imag(col).*wi) for col in cols]...)
    b = vcat(vec(d.am).*wr, vec(d.ph).*wi)
    p = A\b
    χ2 = sum(abs2, b - A*p)/(length(b) - length(p))
    S = aX*(p[1] + im*p[2]*λq/(4pi))*Gk .+ complex(p[3], p[4])*Gc
    (p=p, cov=inv(A'A)*max(χ2, 1), χ2=χ2, S=S)
end

function carrier_basis(s, P, G1, G2, model)
    model === :linear && return G1
    a, b = ab[s]
    (a*G1 .+ b*P*G2)/(a + b*P)
end

function fit_set(s, data, G; model=:linear)
    Gk, G1, G2 = G
    map(powers) do p
        P = Pcam[(s, p)]
        sc = P/timescan_power
        linfit(data[p], sc*Gk, sc*carrier_basis(s, P, G1, G2, model))
    end
end

total_chi2(fits) = sum(f.χ2 for f in fits)

function best_t0(s, data, t0s; model=:linear, GDD=TimeScan.GDD, io=stdout)
    c2 = map(t0s) do t0
        x = total_chi2(fit_set(s, data, bases(t0; GDD); model))
        @printf(io, "    t0 = %7.1f fs  Σχ² = %.1f\n", t0, x)
        flush(io)
        x
    end
    i = clamp(argmin(c2), 2, length(c2) - 1)
    y1, y2, y3 = c2[i-1:i+1]
    t0s[i] + step(t0s)*(y1 - y3)/(2(y1 - 2y2 + y3))
end

# Anisotropy model of ../Nov_24/fit_angle_spectra.jl, with θ = φ − θ0:
# parallel X(θ) = X100 (1 − σ/2 sin²2θ), perpendicular X(θ) = X100 (1 − δ − σ/2 + σ sin²2θ)/2.
# θ0 = 310.4° from the Nov 24 angle scans (stable since Nov 19, and through a remount).
const θ0 = 310.4
aniso(φ, pol, X, σ, δ) = (s = sind(2(φ - θ0))^2;
    pol == "par" ? X*(1 - σ/2*s) : X*(1 - δ - σ/2 + σ*s)/2)

"""
    solve_aniso(v, e)

Weighted least squares for (X100, σ, δ) from the low-power coefficient `v[(s)]` ± `e[(s)]` of the four
sets (two angles × two polarizations), by Gauss–Newton. One degree of freedom is left as a check.
"""
function solve_aniso(v, e)
    keys_ = [s for (s, _) in sets]
    φ = Dict(s => θ for (s, (θ, _)) in sets)
    pol = Dict(s => p for (s, (_, p)) in sets)
    q = [v[8], -0.35, 0.2]
    resid(q) = [(aniso(φ[s], pol[s], q...) - v[s])/e[s] for s in keys_]
    for _ in 1:50
        r = resid(q)
        J = hcat([(resid(q .+ h .* (1:3 .== j)) .- r)./h for (j, h) in enumerate((1e-6*abs(q[1]), 1e-6, 1e-6))]...)
        q = q .- J \ r
    end
    r = resid(q)
    J = hcat([(resid(q .+ h .* (1:3 .== j)) .- r)./h for (j, h) in enumerate((1e-6*abs(q[1]), 1e-6, 1e-6))]...)
    χ2 = sum(abs2, r)
    (q=q, se=sqrt.(diag(inv(J'J)) .* max(χ2, 1)), χ2=χ2)
end

const Plow = 90.0   # µW; below this the per-power fits have reduced χ² ≲ 6

function main(; io=stdout)
    data = Dict(s => Dict(p => power_spectra(s, p) for p in powers) for (s, _) in sets)
    println(io, length(λ), " wavelengths, 900–950 nm, every $(thin)th point")
    t0 = Dict{Int,Float64}()
    tgrid = -80.0:10.0:0.0
    Gs = Dict(t => bases(t) for t in tgrid)
    for (s, _) in sets
        c2 = [total_chi2(fit_set(s, data[s], Gs[t])) for t in tgrid]
        i = clamp(argmin(c2), 2, length(c2) - 1)
        y1, y2, y3 = c2[i-1:i+1]
        t0[s] = tgrid[i] + step(tgrid)*(y1 - y3)/(2(y1 - 2y2 + y3))
    end
    fits = Dict()
    for (s, _) in sets
        G = bases(t0[s])
        for model in (:linear, :mixed)
            fits[(s, model)] = fit_set(s, data[s], G; model)
        end
    end

    rows = []
    for (s, (φ, pol)) in sets, model in (:linear, :mixed)
        f = fits[(s, model)]
        P = [Pcam[(s, p)] for p in powers]
        low = P .<= Plow
        @printf(io, "power%d %5.1f° %-4s t0 = %5.1f fs, carriers %-6s Σχ²/dof = %.0f (≤ %.0f µW: %.1f)\n",
                s, φ, pol, t0[s], model, total_chi2(f), Plow, total_chi2(f[low]))
        for (j, name, conv) in ((1, "n2", x -> 1e14to_cm2_per_W(x)), (2, "β", to_cm_per_GW))
            v = [fi.p[j] for fi in f]
            σv = [sqrt(fi.cov[j, j]) for fi in f]
            w = 1 ./ σv[low].^2
            m = sum(w .* v[low])/sum(w)
            sm = sqrt(1/sum(w))
            # relative change per 100 µW over all powers
            A = hcat(ones(length(P)), P)
            W = Diagonal(1 ./ σv.^2)
            c = (A'W*A) \ (A'W*v)
            @printf(io, "    %-2s ≤%.0f µW mean %.3f ± %.3f; change over all powers %+.0f%% per 100 µW\n",
                    name, Plow, conv(m), conv(sm), 100*c[2]*100/c[1])
            push!(rows, (; s, φ, pol, model, name, m, sm))
        end
    end

    for model in (:linear, :mixed), name in ("n2", "β")
        v = Dict(r.s => r.m for r in rows if r.model == model && r.name == name)
        e = Dict(r.s => r.sm for r in rows if r.model == model && r.name == name)
        a = solve_aniso(v, e)
        conv = name == "n2" ? (x -> 1e14to_cm2_per_W(x)) : to_cm_per_GW
        @printf(io, "%-6s %-2s: X100 = %.3f ± %.3f, σ = %.3f ± %.3f, δ = %.3f ± %.3f, χ² (1 dof) = %.1f\n",
                model, name, conv(a.q[1]), conv(a.se[1]), a.q[2], a.se[2], a.q[3], a.se[3], a.χ2)
        for (s, (φ, pol)) in sets
            @printf(io, "        power%d %5.1f° %-4s data %.3f model %.3f\n", s, φ, pol, conv(v[s]), conv(aniso(φ, pol, a.q...)))
        end
    end

    open(joinpath(dir, "fit_power_spectra.csv"), "w") do out
        println(out, "set,angle_deg,pol,carriers,nominal_uW,camera_uW,n2_1e-14cm2_per_W,err,beta_cm_per_GW,err,ReY,ImY,chi2")
        for (s, (φ, pol)) in sets, model in (:linear, :mixed), (p, fi) in zip(powers, fits[(s, model)])
            @printf(out, "power%d,%.1f,%s,%s,%d,%.1f,%.4f,%.4f,%.4f,%.4f,%.4e,%.4e,%.2f\n", s, φ, pol, model, p,
                    Pcam[(s, p)], 1e14to_cm2_per_W(fi.p[1]), 1e14to_cm2_per_W(sqrt(fi.cov[1, 1])),
                    to_cm_per_GW(fi.p[2]), to_cm_per_GW(sqrt(fi.cov[2, 2])), fi.p[3], fi.p[4], fi.χ2)
        end
    end

    colors = Dict(4 => :steelblue, 8 => :navy, 5 => :darkorange, 6 => :firebrick)
    fig = Figure(size=(1400, 1000))
    axs = [Axis(fig[1, 1], ylabel="n2 (10⁻¹⁴ cm²/W)", xlabel="pump power, camera (µW)", title="n2 (carriers: linear)"),
           Axis(fig[1, 2], ylabel="β (cm/GW)", xlabel="pump power, camera (µW)", title="β (carriers: linear)"),
           Axis(fig[1, 3], ylabel="reduced χ²", xlabel="pump power, camera (µW)", yscale=log10, title="fit quality")]
    for (s, (φ, pol)) in sets
        f = fits[(s, :linear)]
        P = [Pcam[(s, p)] for p in powers]
        lab = "power$s, $(φ)° $pol"
        for (ax, j, conv) in ((axs[1], 1, x -> 1e14to_cm2_per_W(x)), (axs[2], 2, to_cm_per_GW))
            v = conv.([fi.p[j] for fi in f])
            ev = conv.([sqrt(fi.cov[j, j]) for fi in f])
            errorbars!(ax, P, v, ev, color=colors[s])
            scatterlines!(ax, P, v, color=colors[s], label=lab)
        end
        scatterlines!(axs[3], P, [fi.χ2 for fi in f], color=colors[s], label=lab)
    end
    axislegend(axs[3], position=:lt)
    # spectra at a low and a high power for power8 and power6
    for (c, s) in enumerate((8, 6)), (r, p) in enumerate((30, 180))
        d = data[s][p]
        fi = fits[(s, :linear)][findfirst(==(p), powers)]
        ax = Axis(fig[1 + r, 2c - 1:2c], title="power$s, $p µW nominal: 0 fs (circles) and +1 ps (triangles), fits as lines",
                  xlabel="probe wavelength (nm)", ylabel="mrad")
        for (step, lab, mk) in ((1, "0 fs", :circle), (2, "+1 ps", :utriangle))
            scatter!(ax, 1e3λ, 1e3d.ph[step, :], color=:black, marker=mk, markersize=6, label="phase $lab")
            scatter!(ax, 1e3λ, 1e3d.am[step, :], color=:red, marker=mk, markersize=6, label="amplitude $lab")
            lines!(ax, 1e3λ, 1e3imag.(fi.S[step, :]), color=:black)
            lines!(ax, 1e3λ, 1e3real.(fi.S[step, :]), color=:red)
        end
        r == 1 && c == 1 && axislegend(ax, position=:lb, nbanks=2, labelsize=10)
    end
    save(joinpath(dir, "fit_power_spectra.png"), fig)
    (; data, fits, t0, rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
