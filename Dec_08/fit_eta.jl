# Joint fit of the 0 fs and +1 ps spectra of power8 and power9 (304°, parallel, 20–390 µW) with an
# instantaneous response that has a term quadratic in the pump irradiance:
#
#     S = aX (n2 + i β λq/4π) G_I  +  aX (n4 + i η λq/4π) G_I²  +  Y_p G_car(P),
#
# G_I and G_I² are the chirped-probe slab responses of ../Nov_19/fit-si-membrane-reflL.jl for a drive
# Ie I(t) and (Ie I(t))², scaled by P/48 µW and (P/48 µW)². So Δn = n2 I + n4 I² and
# Δα = β I + η I², with η the pump–pump–probe three-photon coefficient. Its local-field factor is
# taken to be the same aX as for the χ3 terms. The absolute values inherit the assumed irradiance of
# the model (see fit_power_spectra.jl); ratios between terms, and changes with power, do not.
#
# Carriers. The population is built up as a P ∫I dt + b P² ∫I² dt + c P³ ∫I³ dt (each normalized to
# the same final value), with a, b, c from the +1 ps power fit of power9.jl. Its spectral coupling Y_p
# is free at each power, so the +1 ps step of each power fixes the carrier term of its 0 fs step.
#
# n2, β, n4 and η are shared by all powers (and by both sets in the combined fit); everything is linear
# except the timing.
# - The model delays are nominal + t0. power9 uses t0 = −82 fs from the time scan
#   (fit_timescan.jl, taken with the same ND wheel setting).
# - power8 was taken at a different wheel angle, so its t0 is fitted.
# - τ0 = 38.8 fs and GDD = 8666 fs² are the time scan's.
#
# Weights. The statistical error of each point is the interval scatter. The model's shape errors are a
# few percent of the signal, so each spectrum (power × step × amplitude or phase) also gets an error
# f × its rms, with f set so that the full model has reduced χ² = 1.
#
# Writes fit_eta.png and fit_eta.csv.
#
# Run with threads, e.g. `julia -t auto Dec_08/fit_eta.jl`.

include(joinpath(@__DIR__, "fit_power_spectra.jl"))

using .TimeScan: GDD

const τ0_ts = 38.8          # fs, time-scan fit
const t0_power9 = -82.0     # fs, time-scan fit
const sets_eta = (8, 9)
const powers_eta = Dict(8 => [20, 30, 40, 55, 70, 85, 100, 125, 150, 180],
                        9 => [30, 40, 55, 70, 85, 100, 125, 150, 180, 240, 300, 390])
# S(+1 ps) = aP + bP² + cP³ (mrad, camera µW), power8 + power9, from power9.jl.
const abc = (-0.0922, -2.45e-4, -1.46e-6)

function camera_powers_eta()
    rows = readlines(joinpath(dir, "power9.csv"))[2:end]
    Dict((parse(Int, f[1][6:end]), parse(Int, f[2])) => parse(Float64, f[5])
         for f in (split(r, ",") for r in rows))
end
const Pc = camera_powers_eta()

to_cm4_per_GW2(n4) = n4*100      # µm⁴/W² → cm⁴/GW²
to_cm3_per_GW2(η) = η*1e6        # µm³/W² → cm³/GW²

"Carrier drive ∫I^m dt, normalized to the final population of ∫I dt."
drive_m(m) = (I, ts) -> cumsum(I.^m, dims=1)*(sum(I)/sum(I.^m))*step(ts)

"""
    bases_eta(t0)

Background-subtracted (0 fs, +1 ps) basis spectra at model delays nominal + `t0`: instantaneous drives
Ie I and (Ie I)², and carrier drives ∫I^m dt for m = 1, 2, 3.
"""
function bases_eta(t0)
    tds = [d + t0 for d in nominal_delays]
    ν = 2pi*c./λ .- 2pi*c/λq
    drives = ((I, ts) -> I, (I, ts) -> Ie .* I.^2, drive_m(1), drive_m(2), drive_m(3))
    G = [zeros(ComplexF64, 3, length(λ)) for _ in drives]
    Threads.@threads for (i, m) in collect(Iterators.product(1:3, eachindex(drives)))
        res = slab_signal_omega(nSi_smooth, D, λe, λq, 1.0 + 0im; τe, td=tds[i], τ0=τ0_ts, GDD, Ie,
                                drive=drives[m])
        νgrid = range(first(res.ν), last(res.ν), length=length(res.ν))
        itp = cubic_spline_interpolation(νgrid, res.S; extrapolation_bc=zero(ComplexF64))
        G[m][i, :] = itp.(ν)
    end
    map(g -> g[2:3, :] .- g[1:1, :], G)
end

function carrier_mix(P, G)
    a, b, c3 = abc
    (a*P*G[3] .+ b*P^2*G[4] .+ c3*P^3*G[5])/(a*P + b*P^2 + c3*P^3)
end

"""
    joint_fit(data, Gs; terms=(:n4, :η), f=0.0, fixed=Dict(), carrier=carrier_mix)

Weighted linear least squares over all (set, power) in `data`, with the shared instantaneous
coefficients (n2, β and those of `terms`) and a free carrier coupling per power. `Gs[s]` are the bases
of set `s`. Coefficients in `fixed` are held at the given value instead of fitted. `carrier(P, G)` gives
the carrier basis at power P from the bases G of a set.
"""
function joint_fit(data, Gs; terms=(:n4, :η), f=0.0, fixed=Dict{Symbol,Float64}(), carrier=carrier_mix)
    names = [n for n in (:n2, :β, :n4, :η) if (n in (:n2, :β) || n in terms) && !haskey(fixed, n)]
    keys_ = sort(collect(keys(data)))
    nY = 2length(keys_)
    blocks = []
    for (k, (s, p)) in enumerate(keys_)
        d = data[(s, p)]
        sc = Pc[(s, p)]/timescan_power
        G = Gs[s]
        shared = Dict(:n2 => aX*sc*G[1], :β => aX*im*λq/(4pi)*sc*G[1],
                      :n4 => aX*sc^2*G[2], :η => aX*im*λq/(4pi)*sc^2*G[2])
        Gc = sc*carrier(Pc[(s, p)], G)
        known = zeros(ComplexF64, size(d.am))
        for (n, v) in fixed
            known .+= v .* shared[n]
        end
        # per-spectrum model error: f × rms of that spectrum
        σam = sqrt.(d.σam.^2 .+ (f .* sqrt.(mean(abs2, d.am, dims=2))).^2)
        σph = sqrt.(d.σph.^2 .+ (f .* sqrt.(mean(abs2, d.ph, dims=2))).^2)
        wr, wi = vec(1 ./ σam), vec(1 ./ σph)
        cols = [shared[n] for n in names]
        A = zeros(2length(d.am), length(names) + nY)
        for (j, col) in enumerate(cols)
            A[:, j] = vcat(real(vec(col)).*wr, imag(vec(col)).*wi)
        end
        A[:, length(names) + 2k - 1] = vcat(real(vec(Gc)).*wr, imag(vec(Gc)).*wi)
        A[:, length(names) + 2k] = vcat(real(vec(im*Gc)).*wr, imag(vec(im*Gc)).*wi)
        b = vcat((vec(d.am) .- real(vec(known))).*wr, (vec(d.ph) .- imag(vec(known))).*wi)
        push!(blocks, (A=A, b=b, key=(s, p), shared=shared, Gc=Gc, known=known))
    end
    A = vcat((x.A for x in blocks)...)
    b = vcat((x.b for x in blocks)...)
    p = A\b
    r = b - A*p
    dof = length(b) - length(p)
    χ2 = sum(abs2, r)/dof
    cov = inv(A'A)*max(χ2, 1)
    coef = Dict(n => (p[j], sqrt(cov[j, j])) for (j, n) in enumerate(names))
    for (n, v) in fixed
        coef[n] = (v, 0.0)
    end
    # χ² and model spectra per (set, power)
    per = Dict()
    i0 = 0
    for (k, x) in enumerate(blocks)
        n = length(x.b)
        pk = vcat(p[1:length(names)], p[length(names) + 2k - 1:length(names) + 2k])
        S = x.known .+ sum(p[j]*x.shared[nm] for (j, nm) in enumerate(names)) .+ complex(pk[end-1], pk[end])*x.Gc
        per[x.key] = (χ2=sum(abs2, r[i0+1:i0+n])/n, S=S)
        i0 += n
    end
    (coef=coef, χ2=χ2, dof=dof, per=per, names=names)
end

"""
    joint_fit_emp(data, Gs; terms=(:n4, :η), f=0.0)

Like `joint_fit`, but the carrier part of each 0 fs spectrum is taken from that power's own +1 ps
spectrum, times the model's ratio of carrier signal at 0 fs to that at +1 ps (`R`, which carries the
buildup during the pulse as seen by each probe wavelength). Only the 0 fs steps are fitted, with the
shared instantaneous coefficients and no free carrier parameters.
"""
function joint_fit_emp(data, Gs; terms=(:n4, :η), f=0.0)
    names = [n for n in (:n2, :β, :n4, :η) if n in (:n2, :β) || n in terms]
    blocks = []
    for (s, p) in sort(collect(keys(data)))
        d = data[(s, p)]
        P = Pc[(s, p)]
        sc = P/timescan_power
        G = Gs[s]
        Gm = carrier_mix(P, G)
        R = Gm[1, :] ./ Gm[2, :]
        car = R .* complex.(d.am[2, :], d.ph[2, :])
        y = complex.(d.am[1, :], d.ph[1, :]) .- car
        σam = sqrt.(d.σam[1, :].^2 .+ (abs.(R).*d.σam[2, :]).^2 .+ (f*sqrt(mean(abs2, d.am[1, :])))^2)
        σph = sqrt.(d.σph[1, :].^2 .+ (abs.(R).*d.σph[2, :]).^2 .+ (f*sqrt(mean(abs2, d.ph[1, :])))^2)
        shared = Dict(:n2 => aX*sc*G[1][1, :], :β => aX*im*λq/(4pi)*sc*G[1][1, :],
                      :n4 => aX*sc^2*G[2][1, :], :η => aX*im*λq/(4pi)*sc^2*G[2][1, :])
        A = hcat([vcat(real(shared[n])./σam, imag(shared[n])./σph) for n in names]...)
        b = vcat(real(y)./σam, imag(y)./σph)
        push!(blocks, (A=A, b=b, key=(s, p), shared=shared, car=car))
    end
    A = vcat((x.A for x in blocks)...)
    b = vcat((x.b for x in blocks)...)
    p = A\b
    r = b - A*p
    dof = length(b) - length(p)
    χ2 = sum(abs2, r)/dof
    cov = inv(A'A)*max(χ2, 1)
    coef = Dict(n => (p[j], sqrt(cov[j, j])) for (j, n) in enumerate(names))
    per = Dict()
    i0 = 0
    for x in blocks
        n = length(x.b)
        S0 = x.car .+ sum(p[j]*x.shared[nm] for (j, nm) in enumerate(names))
        per[x.key] = (χ2=sum(abs2, r[i0+1:i0+n])/n, S=permutedims(hcat(S0, fill(NaN + NaN*im, length(S0)))))
        i0 += n
    end
    (coef=coef, χ2=χ2, dof=dof, per=per, names=names)
end

"Model-error fraction f for which `joint_fit` gives reduced χ² = 1 (bisection)."
function calibrate_f(data, Gs; kw...)
    lo, hi = 0.0, 0.3
    for _ in 1:30
        m = (lo + hi)/2
        joint_fit(data, Gs; f=m, kw...).χ2 > 1 ? (lo = m) : (hi = m)
    end
    (lo + hi)/2
end

function fit_t0(s, data, t0s, f; kw...)
    d = Dict(k => v for (k, v) in data if k[1] == s)
    c2 = [joint_fit(d, Dict(s => bases_eta(t)); f, kw...).χ2 for t in t0s]
    i = clamp(argmin(c2), 2, length(c2) - 1)
    y1, y2, y3 = c2[i-1:i+1]
    (t0s[i] + step(t0s)*(y1 - y3)/(2(y1 - 2y2 + y3)), c2)
end

function show_coef(io, label, fit)
    c = fit.coef
    @printf(io, "%-34s χ²/dof %6.3f  n2 %.3f ± %.3f  β %.3f ± %.3f", label, fit.χ2,
            1e14to_cm2_per_W(c[:n2][1]), 1e14to_cm2_per_W(c[:n2][2]), to_cm_per_GW(c[:β][1]), to_cm_per_GW(c[:β][2]))
    haskey(c, :η) && @printf(io, "  η %.3f ± %.3f", to_cm3_per_GW2(c[:η][1]), to_cm3_per_GW2(c[:η][2]))
    haskey(c, :n4) && @printf(io, "  n4 %.2e ± %.1e", to_cm4_per_GW2(c[:n4][1]), to_cm4_per_GW2(c[:n4][2]))
    println(io)
end

function main(; io=stdout)
    data = Dict((s, p) => power_spectra(s, p) for s in sets_eta for p in powers_eta[s])
    println(io, length(λ), " wavelengths; ", length(data), " powers")
    println(io, "units: n2 10⁻¹⁴ cm²/W, β cm/GW, η cm³/GW², n4 cm⁴/GW² (model irradiance)")

    # power8 timing, with the full model and f from power9
    G9 = bases_eta(t0_power9)
    d9 = Dict(k => v for (k, v) in data if k[1] == 9)
    f9 = calibrate_f(d9, Dict(9 => G9))
    t08, _ = fit_t0(8, data, -50.0:5.0:-15.0, f9)
    @printf(io, "f (power9) = %.3f; power8 t0 = %.1f fs (time scan −82 fs + %.0f fs)\n", f9, t08, t08 - t0_power9)
    Gs = Dict(9 => G9, 8 => bases_eta(t08))
    t09, _ = fit_t0(9, data, -95.0:5.0:-65.0, f9)
    @printf(io, "check: power9 t0 fitted from the power steps alone = %.1f fs\n", t09)

    f = calibrate_f(data, Gs)
    @printf(io, "f (both sets, full model) = %.3f\n", f)
    models = [("n2, β", (;terms=())), ("n2, β, η", (;terms=(:η,))), ("n2, β, n4", (;terms=(:n4,))),
              ("n2, β, η, n4", (;terms=(:n4, :η)))]
    fits = Dict()
    for (lab, kw) in models
        for (sl, d, G) in (("power8", Dict(k => v for (k, v) in data if k[1] == 8), Dict(8 => Gs[8])),
                           ("power9", d9, Dict(9 => G9)), ("both", data, Gs))
            fit = joint_fit(d, G; f, kw...)
            fits[(lab, sl)] = fit
            show_coef(io, "$sl  $lab", fit)
        end
    end
    full = fits[("n2, β, η, n4", "both")]
    noI2 = fits[("n2, β", "both")]
    Δχ2 = (noI2.χ2*noI2.dof - full.χ2*full.dof)
    @printf(io, "Δχ² for adding η and n4 (both sets) = %.0f\n", Δχ2)

    # per-power n2, β: free per power, with (η, n4) either zero or held at the joint values
    perpow = Dict()
    for (lab, fixed) in (("no I² term", Dict{Symbol,Float64}()),
                         ("η, n4 at joint values", Dict(:η => full.coef[:η][1], :n4 => full.coef[:n4][1])))
        for (s, p) in sort(collect(keys(data)))
            fit = joint_fit(Dict((s, p) => data[(s, p)]), Dict(s => Gs[s]); terms=(), f, fixed)
            perpow[(lab, s, p)] = fit.coef
        end
    end
    for lab in ("no I² term", "η, n4 at joint values"), s in sets_eta
        P = [Pc[(s, p)] for p in powers_eta[s]]
        β = [perpow[(lab, s, p)][:β] for p in powers_eta[s]]
        w = [1/e^2 for (_, e) in β]
        A = hcat(ones(length(P)), P)
        cβ = (A'*Diagonal(w)*A) \ (A'*Diagonal(w)*first.(β))
        n2 = [perpow[(lab, s, p)][:n2] for p in powers_eta[s]]
        cn = (A'*Diagonal(1 ./ last.(n2).^2)*A) \ (A'*Diagonal(1 ./ last.(n2).^2)*first.(n2))
        @printf(io, "per-power, %-22s power%d: β changes %+.0f%%, n2 %+.1f%% per 100 µW\n", lab, s,
                1e4cβ[2]/cβ[1], 1e4cn[2]/cn[1])
    end

    # share of the 0 fs amplitude and phase from each term, at a few powers of power9
    for p in (55, 180, 390)
        sc = Pc[(9, p)]/timescan_power
        c_ = full.coef
        kerr = aX*sc*(c_[:n2][1] .+ im*λq/(4pi)*c_[:β][1]).*G9[1][1, :]
        I2 = aX*sc^2*(c_[:n4][1] .+ im*λq/(4pi)*c_[:η][1]).*G9[2][1, :]
        rmsr(x) = sqrt(mean(abs2, real(x))); rmsi(x) = sqrt(mean(abs2, imag(x)))
        @printf(io, "power9 %3d µW, 0 fs: I² term / I term = %.2f in amplitude, %.3f in phase\n",
                p, rmsr(I2)/rmsr(kerr), rmsi(I2)/rmsi(kerr))
    end

    open(joinpath(dir, "fit_eta.csv"), "w") do out
        println(out, "set,nominal_uW,camera_uW,fixed,n2_1e-14cm2_per_W,err,beta_cm_per_GW,err,chi2_full_model")
        for lab in ("no I² term", "η, n4 at joint values"), (s, p) in sort(collect(keys(data)))
            c_ = perpow[(lab, s, p)]
            @printf(out, "power%d,%d,%.1f,%s,%.4f,%.4f,%.4f,%.4f,%.3f\n", s, p, Pc[(s, p)],
                    lab == "no I² term" ? "none" : "eta_n4_joint",
                    1e14to_cm2_per_W(c_[:n2][1]), 1e14to_cm2_per_W(c_[:n2][2]),
                    to_cm_per_GW(c_[:β][1]), to_cm_per_GW(c_[:β][2]), full.per[(s, p)].χ2)
        end
    end

    fig = Figure(size=(1400, 1000))
    axβ = Axis(fig[1, 1], xlabel="pump power, camera (µW)", ylabel="β (cm/GW)", title="β per power")
    axn = Axis(fig[1, 2], xlabel="pump power, camera (µW)", ylabel="n2 (10⁻¹⁴ cm²/W)", title="n2 per power")
    axc = Axis(fig[1, 3], xlabel="pump power, camera (µW)", ylabel="χ² per point", yscale=log10,
               title="joint fit (n2, β, η, n4), f = $(round(f, digits=3))")
    for (lab, mk) in (("no I² term", :circle), ("η, n4 at joint values", :utriangle)), s in sets_eta
        P = [Pc[(s, p)] for p in powers_eta[s]]
        col = s == 8 ? :steelblue : :firebrick
        for (ax, n, conv) in ((axβ, :β, to_cm_per_GW), (axn, :n2, x -> 1e14to_cm2_per_W(x)))
            v = [conv(perpow[(lab, s, p)][n][1]) for p in powers_eta[s]]
            e = [conv(perpow[(lab, s, p)][n][2]) for p in powers_eta[s]]
            errorbars!(ax, P, v, e, color=col)
            scatter!(ax, P, v, color=col, marker=mk, label="power$s, $lab")
        end
    end
    hlines!(axβ, [to_cm_per_GW(full.coef[:β][1])], color=:black, linestyle=:dash)
    hlines!(axn, [1e14to_cm2_per_W(full.coef[:n2][1])], color=:black, linestyle=:dash)
    axislegend(axβ, position=:lt, labelsize=10)
    for (s, col) in ((8, :steelblue), (9, :firebrick))
        P = [Pc[(s, p)] for p in powers_eta[s]]
        scatterlines!(axc, P, [full.per[(s, p)].χ2 for p in powers_eta[s]], color=col, label="power$s full")
        scatterlines!(axc, P, [noI2.per[(s, p)].χ2 for p in powers_eta[s]], color=col, linestyle=:dash,
                      marker=:xcross, label="power$s n2, β only")
    end
    axislegend(axc, position=:lt, labelsize=10)
    for (c_, p) in enumerate((55, 390))
        d = data[(9, p)]
        ax = Axis(c_ == 1 ? fig[2, 1:2] : fig[2, 3], xlabel="probe wavelength (nm)", ylabel="mrad",
                  title="power9 $p µW, 0 fs: full model (solid), n2 and β only (dashed)")
        scatter!(ax, 1e3λ, 1e3d.ph[1, :], color=:black, markersize=5, label="phase")
        scatter!(ax, 1e3λ, 1e3d.am[1, :], color=:red, markersize=5, label="amplitude")
        lines!(ax, 1e3λ, 1e3imag.(full.per[(9, p)].S[1, :]), color=:black)
        lines!(ax, 1e3λ, 1e3real.(full.per[(9, p)].S[1, :]), color=:red)
        lines!(ax, 1e3λ, 1e3imag.(noI2.per[(9, p)].S[1, :]), color=:black, linestyle=:dash)
        lines!(ax, 1e3λ, 1e3real.(noI2.per[(9, p)].S[1, :]), color=:red, linestyle=:dash)
        c_ == 1 && axislegend(ax, position=:lb, labelsize=10)
    end
    save(joinpath(dir, "fit_eta.png"), fig)
    (; data, Gs, f, fits, perpow, t08, t09)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
