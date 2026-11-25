# Fit the probe spectra of the crystal-angle scans SiThinFilm_angleScan_par1 (pump parallel to probe) and
# SiThinFilm_angleScan_perp1 (pump perpendicular) for n2 and β at each sample angle, then fit each to the
# cubic-crystal anisotropy model with its own σ and δ. The fixed model parameters (GDD, Ie, τe) come from
# Nov_19/fit-si-membrane-reflL.jl; the pump timing comes from the fit of this directory's time scan
# SiThinFilm_timeScan_1 with that model.
#
# Each angle has three delay steps: −1 ps (background), 0 ps, and +1 ps. The background step is subtracted
# from the other two interval by interval. At each angle the two remaining spectra (amplitude and phase,
# 900–950 nm) are fit to S = X G_kerr + Y G_car, with X = Re(ne) Re(nq) (n2 + i β λq/4π), using the
# chirped-probe slab model. The model depends on angle only through the coefficients and the thickness, so
# every angle is a weighted linear least-squares fit for (n2, β, Re Y, Im Y).
#
# The membrane thickness at each angle comes from the reflectivity zero measured at that angle in this
# directory (thickness_vs_angle.csv, written by thickness_vs_angle.jl from Si_angleRefl_3). The four angles
# with no reflection spectrum take the value interpolated between their neighbors.
#
# Absolute n2 and β inherit the assumed pump irradiance of Nov_19/fit-si-membrane-reflL.jl; the anisotropy
# parameters do not depend on it.
#
# Run with threads, e.g. `julia -t auto Nov_24/fit_angle_spectra.jl`.

module TimeScan
include(joinpath(@__DIR__, "..", "Nov_19", "fit-si-membrane-reflL.jl"))
end

using TA, SpectralInterferometry, LsqFit, LinearAlgebra, Statistics, Printf, CairoMakie
using .TimeScan: bases, aX, λq, cuts, λrange, to_cm2_per_W, to_cm_per_GW

const datadir = @__DIR__
const thickness_file = joinpath(@__DIR__, "thickness_vs_angle.csv")

# Pump timing from the fit of SiThinFilm_timeScan_1 (Nov_19 model, mean thickness of this directory, delays
# ≤ 2.5 ps): model delay = nominal time-scan delay + t0.
const t0_timescan = 507.6
const τ0 = 37.1

# In pp.log the time-scan 0 fs step is at −1.289417 mm and the angle-scan 0 ps step at −1.214490 mm (median
# over angles). At 2/c per mm of travel the angle-scan nominal delays are 499.9 fs earlier on the time-scan
# axis. The fitted shift δt absorbs any residual offset.
const angle_to_timescan = -499.9
const nominal_delays = (-1000.0, 0.0, 1000.0)     # from the angle scans' _pp.h5 files
const bgstep = 1

const scans = (par=(prefix="SiThinFilm_angleScan_par1", power=45.0),
               perp=(prefix="SiThinFilm_angleScan_perp1", power=48.0))
const timescan_power = 48.0                        # µW; the irradiance in `bases` is for the Nov_19 time scan
const angles = 0.0:10.0:350.0                      # sample angle φ (degrees), index k in the file names
const first_pump_on = 2

"""
    angle_spectra(prefix)

Background-subtracted phase and amplitude spectra for each angle of the scan `prefix`: arrays indexed
(delay step, wavelength, angle) for the 0 ps and +1 ps steps, with the standard error of the mean over
acquisition intervals, restricted to `λrange`. Wavelengths in µm.
"""
function angle_spectra(prefix)
    isfile(joinpath(datadir, "$(prefix)_0_binned.h5")) ||
        TA.bin4_and_output(prefix, 3, 0:(length(angles)-1); skip=50, intervals=50, dir=datadir)
    phf, amf = TA.SIfuncs(cuts...; phase_unwrap=false)
    steps = setdiff(1:3, bgstep)
    local λ, keep, ph, am, σph, σam
    for (k, _) in enumerate(angles)
        w, b = TA.load_binned("$(prefix)_$(k-1)", datadir; first_pump_on)
        nint = size(b, 4)
        P = stack(phf(w, b[:, s, 1, i], b[:, s, 2, i]) for s in axes(b, 2), i in 1:nint)  # λ × step × interval
        A = stack(amf(w, b[:, s, 1, i], b[:, s, 2, i]) for s in axes(b, 2), i in 1:nint)
        if k == 1
            o = SpectralInterferometry.linear_omega_range(w)
            wl = 1e-3*SpectralInterferometry.wavelength_range(SpectralInterferometry.omega_ds(o, size(P, 1)))
            keep = λrange[1] .<= wl .<= λrange[2]
            λ = wl[keep]
            ph, am, σph, σam = (zeros(length(steps), length(λ), length(angles)) for _ in 1:4)
        end
        for (j, s) in enumerate(steps)
            dP = P[keep, s, :] .- P[keep, bgstep, :]
            dA = A[keep, s, :] .- A[keep, bgstep, :]
            ph[j, :, k] = mean(dP, dims=2)
            am[j, :, k] = mean(dA, dims=2)
            σph[j, :, k] = std(dP, dims=2)/sqrt(nint)
            σam[j, :, k] = std(dA, dims=2)/sqrt(nint)
        end
    end
    (λ=λ, ph=ph, am=am, σph=σph, σam=σam)
end

"""
    angle_thickness(file=thickness_file)

Membrane thickness (µm) at each angle of `angles`, and whether it was measured there. Angles missing from
`file` take the linear interpolation between the nearest measured angles on either side, around the circle.
"""
function angle_thickness(file=thickness_file)
    rows = [parse.(Float64, split(l, ",")) for l in readlines(file)[2:end]]
    φm = [r[1] for r in rows]
    Dm = [r[3] for r in rows]
    measured = [φ in φm for φ in angles]
    D = map(angles) do φ
        i = findfirst(==(φ), φm)
        i === nothing || return Dm[i]
        lo = findlast(<(φ), φm)
        hi = findfirst(>(φ), φm)
        φlo, Dlo = lo === nothing ? (φm[end] - 360, Dm[end]) : (φm[lo], Dm[lo])
        φhi, Dhi = hi === nothing ? (φm[1] + 360, Dm[1]) : (φm[hi], Dm[hi])
        Dlo + (Dhi - Dlo)*(φ - φlo)/(φhi - φlo)
    end
    (D=D, measured=measured)
end

const Dmean = mean(angle_thickness().D)

"""
    signal_bases(λ, δt=0.0; D=Dmean)

Background-subtracted Kerr and carrier basis spectra (delay step × wavelength) for the 0 ps and +1 ps
steps at the time-scan pump power and membrane thickness `D`. `δt` shifts all angle-scan delays.
"""
function signal_bases(λ, δt=0.0; D=Dmean)
    tds = [d + angle_to_timescan + t0_timescan + δt for d in nominal_delays]
    Gk, Gc = bases(λ, tds, τ0; D)
    sig = setdiff(1:3, bgstep)
    Gk[sig, :] .- Gk[bgstep:bgstep, :], Gc[sig, :] .- Gc[bgstep:bgstep, :]
end

"""
    linfit_angle(d, k, Gk, Gc, scale)

Weighted least squares for `(n2, β, Re Y, Im Y)` at angle index `k` of the spectra `d`, with basis spectra
multiplied by `scale` (pump power relative to the time scan). Returns the parameters, their covariance
scaled by the reduced χ², the reduced χ², and the model `S` (delay step × wavelength).
"""
function linfit_angle(d, k, Gk, Gc, scale)
    wr = vec(1 ./ d.σam[:, :, k])
    wi = vec(1 ./ d.σph[:, :, k])
    G1, G2 = scale*Gk, scale*Gc
    cols = (vec(aX*G1), vec(aX*im*λq/(4pi)*G1), vec(G2), vec(im*G2))
    A = hcat([vcat(real(col).*wr, imag(col).*wi) for col in cols]...)
    b = vcat(vec(d.am[:, :, k]).*wr, vec(d.ph[:, :, k]).*wi)
    p = A\b
    χ2 = sum(abs2, b - A*p)/(length(b) - length(p))
    S = aX*(p[1] + im*p[2]*λq/(4pi))*G1 .+ complex(p[3], p[4])*G2
    (p=p, cov=inv(A'A)*χ2, χ2=χ2, S=S)
end

"Per-angle fits for both scans; `Gs[k]` holds the (Kerr, carrier) bases for angle index `k`."
fit_all(spec, Gs) = Dict(pol => [linfit_angle(spec[pol], k, Gs[k]..., scans[pol].power/timescan_power)
                                 for k in eachindex(angles)] for pol in keys(scans))
fit_all(spec, Gk::AbstractMatrix, Gc::AbstractMatrix) = fit_all(spec, fill((Gk, Gc), length(angles)))

total_chi2(fits) = sum(f.χ2 for pol in keys(fits) for f in fits[pol])

"""
    delay_check(spec; δts=-100.0:20.0:100.0, io=stdout)

Summed reduced χ² of all per-angle fits against a shift `δt` of the angle-scan delays from the time-scan
timing, refined to the minimum with a parabola through the three lowest grid points. Uses the mean
thickness at every angle.
"""
function delay_check(spec; δts=-100.0:20.0:100.0, io=stdout)
    λ = spec.par.λ
    c2 = map(δts) do δt
        x = total_chi2(fit_all(spec, signal_bases(λ, δt)...))
        @printf(io, "  δt = %6.1f fs  Σχ² = %.1f\n", δt, x)
        flush(io)
        x
    end
    i = clamp(argmin(c2), 2, length(c2) - 1)
    y1, y2, y3 = c2[i-1:i+1]
    δts[i] + step(δts)*(y1 - y3)/(2(y1 - 2y2 + y3)), δts, c2
end

# Anisotropy model, with θ = φ − θ0 the angle between the probe polarization and [100]:
# parallel pump  X(θ) = X100 (1 − σ/2 sin²2θ),
# perpendicular  X(θ) = X100 (1 − δ − σ/2 + σ sin²2θ)/2.
aniso_par(θ, X, σ) = X*(1 - σ/2*sin(2θ)^2)
aniso_perp(θ, X, σ, δ) = X*(1 - δ - σ/2 + σ*sin(2θ)^2)/2

"""
    fit_anisotropy(fits)

Joint weighted fit of n2(φ) and β(φ) for both pump polarizations, with separate (X100, σ, δ) for n2 and
for β and a shared θ0. Uncertainties are scaled by the reduced χ². Returns the fit, the parameter
standard errors, the reduced χ², and the per-angle values and errors used.
"""
function fit_anisotropy(fits; θ0_init=deg2rad(310.0))
    φ = deg2rad.(collect(angles))
    val(pol, i) = [f.p[i] for f in fits[pol]]
    err(pol, i) = [sqrt(f.cov[i, i]) for f in fits[pol]]
    y = vcat(val(:par, 1), val(:perp, 1), val(:par, 2), val(:perp, 2))
    σy = vcat(err(:par, 1), err(:perp, 1), err(:par, 2), err(:perp, 2))
    n = length(φ)
    function model(q)
        Xn, σn, δn, Xβ, σβ, δβ, θ0 = q
        θ = φ .- θ0
        vcat(aniso_par.(θ, Xn, σn), aniso_perp.(θ, Xn, σn, δn),
             aniso_par.(θ, Xβ, σβ), aniso_perp.(θ, Xβ, σβ, δβ))
    end
    # n2 and β differ by ~1e5 in these units, so X100 for each is fit in units of its mean parallel value
    sn, sβ = mean(val(:par, 1)), mean(val(:par, 2))
    unscale(u) = [u[1]*sn; u[2:3]; u[4]*sβ; u[5:7]]
    scl = vcat(fill(sn, 2n), fill(sβ, 2n))
    u0 = [1.0, -0.3, 0.5, 1.0, -0.3, 0.5, θ0_init]
    fit = curve_fit((_, u) -> model(unscale(u))./scl, φ, y./scl, (scl./σy).^2, u0)
    χ2 = mse(fit)
    q = unscale(coef(fit))
    se = unscale(stderror(fit)*sqrt(χ2)) .|> abs
    (q=q, se=se, χ2=χ2, model=model, φ=φ, y=y, σy=σy, n=n)
end

function report_anisotropy(io, a)
    Xn, σn, δn, Xβ, σβ, δβ, θ0 = a.q
    e = a.se
    @printf(io, "anisotropy fit: reduced χ² = %.2f, θ0 = %.1f° ± %.1f°\n", a.χ2, mod(rad2deg(θ0), 360),
            rad2deg(e[7]))
    @printf(io, "  n2: n2[100] = %.3g ± %.2g cm²/W, σ = %.3f ± %.3f, δ = %.3f ± %.3f, n2[110]/n2[100] = %.3f\n",
            to_cm2_per_W(Xn), to_cm2_per_W(e[1]), σn, e[2], δn, e[3], 1 - σn/2)
    @printf(io, "  β:  β[100] = %.3g ± %.2g cm/GW, σ = %.3f ± %.3f, δ = %.3f ± %.3f, β[110]/β[100] = %.3f\n",
            to_cm_per_GW(Xβ), to_cm_per_GW(e[4]), σβ, e[5], δβ, e[6], 1 - σβ/2)
    flush(io)
end

function plot_anisotropy(fits, a, file)
    fig = Figure(size=(1200, 900))
    φd = collect(angles)
    φf = range(0, 2pi, length=361)
    n = a.n
    Xn, σn, δn, Xβ, σβ, δβ, θ0 = a.q
    θf = φf .- θ0
    curves = ((aniso_par.(θf, Xn, σn), aniso_perp.(θf, Xn, σn, δn)),
              (aniso_par.(θf, Xβ, σβ), aniso_perp.(θf, Xβ, σβ, δβ)))
    labels = ("n2 (10⁻¹⁴ cm²/W)", "β (cm/GW)")
    conv = (x -> 1e14*to_cm2_per_W(x), to_cm_per_GW)
    for (r, (lab, cv, cur)) in enumerate(zip(labels, conv, curves))
        ax = Axis(fig[r, 1], xlabel="sample angle (°)", ylabel=lab, xticks=0:60:360)
        for (j, (pol, col)) in enumerate(((:par, :black), (:perp, :red)))
            idx = (2(r-1) + j - 1)*n .+ (1:n)
            errorbars!(ax, φd, cv.(a.y[idx]), cv.(a.σy[idx]), color=col)
            scatter!(ax, φd, cv.(a.y[idx]), color=col, label=String(pol))
            lines!(ax, rad2deg.(φf), cv.(cur[j]), color=col)
        end
        axislegend(ax, position=:rc)
    end
    ax = Axis(fig[3, 1], xlabel="sample angle (°)", ylabel="carrier Y (scaled)", xticks=0:60:360)
    for (pol, col) in ((:par, :black), (:perp, :red))
        scatter!(ax, φd, [f.p[3] for f in fits[pol]], color=col, label="Re Y, $pol")
        scatter!(ax, φd, [f.p[4] for f in fits[pol]], color=col, marker=:utriangle, label="Im Y, $pol")
    end
    axislegend(ax, position=:rc, nbanks=2)
    ax = Axis(fig[4, 1], xlabel="sample angle (°)", ylabel="reduced χ² per angle", xticks=0:60:360)
    for (pol, col) in ((:par, :black), (:perp, :red))
        scatter!(ax, φd, [f.χ2 for f in fits[pol]], color=col)
    end
    save(file, fig)
    file
end

function plot_spectra(spec, fits, file; ks=(1, 10, 27, 32))
    fig = Figure(size=(1400, 900))
    titles = ("amplitude, 0 ps", "phase, 0 ps", "amplitude, +1 ps", "phase, +1 ps")
    for (pol_i, pol) in enumerate((:par, :perp))
        d = spec[pol]
        λnm = 1e3*d.λ
        for (c, (step, part)) in enumerate(((1, real), (1, imag), (2, real), (2, imag)))
            ax = Axis(fig[pol_i, c], title="$pol: $(titles[c])", xlabel="probe wavelength (nm)")
            for (j, k) in enumerate(ks)
                col = Makie.wong_colors()[j]
                y = part === real ? d.am[step, :, k] : d.ph[step, :, k]
                scatter!(ax, λnm, y, markersize=3, color=col)
                lines!(ax, λnm, part.(fits[pol][k].S[step, :]), color=col,
                       label="$(Int(angles[k]))°")
            end
            c == 1 && pol_i == 1 && axislegend(ax, position=:lb)
        end
    end
    save(file, fig)
    file
end

"""
    main(; io=stdout, fit_delay=true, δt=0.0, per_angle_D=true)

Run the full analysis. With `fit_delay` the delay shift comes from `delay_check`; otherwise it is `δt`.
With `per_angle_D` each angle uses its own thickness from `angle_thickness`; otherwise all angles use the
mean thickness, and the figure names carry the suffix `_Dfixed`.
"""
function main(; io=stdout, fit_delay=true, δt=0.0, per_angle_D=true)
    spec = (par=angle_spectra(scans.par.prefix), perp=angle_spectra(scans.perp.prefix))
    @assert spec.par.λ == spec.perp.λ
    println(io, length(spec.par.λ), " wavelengths × 2 delays × ", length(angles), " angles × 2 polarizations")
    if fit_delay
        println(io, "delay check (shift from the time-scan timing):")
        δt, = delay_check(spec; io)
        @printf(io, "best δt = %.1f fs\n", δt)
    end
    if per_angle_D
        th = angle_thickness()
        @printf(io, "D = %.4f–%.4f µm (mean %.4f µm; %d of %d angles measured)\n",
                extrema(th.D)..., Dmean, count(th.measured), length(angles))
        Gs = [signal_bases(spec.par.λ, δt; D=Dk) for Dk in th.D]
        suffix = ""
    else
        Gs = fill(signal_bases(spec.par.λ, δt), length(angles))
        suffix = "_Dfixed"
    end
    fits = fit_all(spec, Gs)
    for pol in keys(scans)
        χ2s = [f.χ2 for f in fits[pol]]
        @printf(io, "%s: per-angle reduced χ² median %.2f, range %.2f–%.2f\n", pol, median(χ2s), extrema(χ2s)...)
    end
    a = fit_anisotropy(fits)
    report_anisotropy(io, a)
    println(io, "figures: ", plot_anisotropy(fits, a, joinpath(datadir, "angle_spectra_aniso$suffix.png")), ", ",
            plot_spectra(spec, fits, joinpath(datadir, "angle_spectra_fits$suffix.png")))
    flush(io)
    (spec=spec, fits=fits, aniso=a, δt=δt)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
