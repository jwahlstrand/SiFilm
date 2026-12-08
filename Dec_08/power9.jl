# High-power dependence of the +1 ps free-carrier signal: power9 (304°, parallel, 30–390 µW), compared
# with power8 (same angle and polarization, 20–180 µW).
#
# Signal, slips and camera power are as in power_dependence.jl. power9 has no frame-cycle slips.
#
# Power axes. Above ~200 µW the camera reads 3–4% below the meter, while the meter readings there are
# steady (spread ≤ 7%). So two power axes are used:
#   "camera":  camera sum / k, with k fitted to the steady meter readings at P ≤ 200 µW;
#   "meter":   camera sum mapped to the meter scale through a quadratic fit of camera vs. meter over
#              all steady readings, so that P follows the meter at high power.
# The truth is between or near one of them; a term that appears on both axes is not an artifact of the
# power scale.
#
# Models for S at +1 ps: polynomials in P, by weighted least squares. Each point's error combines the
# interval scatter of S with a power error σP/P = `relP` propagated through the model's slope, σS =
# (dS/dP) σP, iterated to convergence. The camera power of a single step scatters by 1.7–2.0% between the
# three steps of a scan, so relP = 0.02. Without the power error, the signal noise alone (~0.2 mrad)
# would make every model fail at the high-power points, where 2% of P is several mrad of S.
#
# Writes power9.png and power9.csv.

using TA, HDF5, Statistics, LinearAlgebra, Printf, CairoMakie

const dir = @__DIR__
const sets = Dict(8 => [20, 30, 40, 55, 70, 85, 100, 125, 150, 180],
                  9 => [30, 40, 55, 70, 85, 100, 125, 150, 180, 240, 300, 390])
const band = (900, 950)
const cuts = (80, 240)
const pad = 1600
const first_pump_on = 1
const steady = 0.10      # largest spread of the five meter readings for a usable reading
const Plin = 200.0       # µW; the camera calibration uses readings below this
const relP = 0.02        # relative error of the camera power of one step

prefix(s, p) = "SiThinFilm_power$(s)_$(p)uW"

const wls, _ = TA.load_raw_binned1(prefix(9, 100) * "_step_0_avg_0", dir)
const interp = TA.SpectralInterferometry.Interpolator(wls, zero(wls))
const extractor = TA.SpectralInterferometry.PhaseExtractor(length(wls), cuts[1], cuts[2], pad;
                                                           use_supergauss=true, use_window=true, downsample=false)
const ib = findall(w -> band[1] < w < band[2], TA.wavelength_range(TA.linear_omega_range(wls, pad)))

# Band-mean phase per interval of one step (power8 and power9 have no slips).
function band_phase(s, p, k)
    _, b = TA.load_raw_binned1(prefix(s, p) * "_step_$(k)_avg_0", dir)
    fon, foff = TA.calc_on_off(b, first_pump_on)
    qon = TA.phase_extract(extractor, TA.lambda2omega(fon, interp))
    qoff = TA.phase_extract(extractor, TA.lambda2omega(foff, interp))
    vec(mean(TA.W.(angle.(qon[ib, :]) .- angle.(qoff[ib, :])), dims=1))
end

function camera_sum(s, p, k)
    r = TA.read_raw_spot(joinpath(dir, prefix(s, p) * "_$(k)_spot.h5"))
    on = sum(Float64, view(r, :, :, 1:2:size(r, 3)))/length(1:2:size(r, 3))
    off = sum(Float64, view(r, :, :, 2:2:size(r, 3)))/length(2:2:size(r, 3))
    abs(on - off)
end

rows = map([(s, p) for s in (8, 9) for p in sets[s]]) do (s, p)
    v0, v2 = band_phase(s, p, 0), band_phase(s, p, 2)
    Pm, spread = h5open(joinpath(dir, prefix(s, p) * "_pp.h5")) do h
        r = attrs(h)["power_readings"]
        1e6*only(attrs(h)["avg_power"]), (maximum(r) - minimum(r))/mean(r)
    end
    (; s, p, Pm, spread, cam=camera_sum(s, p, 2), cam_mean=mean(camera_sum(s, p, k) for k in 0:2),
       S=mean(v2) - mean(v0), σ=hypot(std(v2)/sqrt(length(v2)), std(v0)/sqrt(length(v0))))
end

good = filter(r -> r.spread < steady, rows)
lin = filter(r -> r.Pm <= Plin, good)
const k1 = sum(r.cam_mean*r.Pm for r in lin)/sum(r.Pm^2 for r in lin)
# camera = k1 P (1 + ε P) against the meter, all steady readings
const ε = let x = [r.Pm for r in good], y = [r.cam_mean/(k1*r.Pm) - 1 for r in good]
    sum(x .* y)/sum(x.^2)
end
P_camera(r) = r.cam/k1
P_meter(r) = (sqrt(1 + 4ε*r.cam/k1) - 1)/(2ε)

@printf("camera calibration ≤ %.0f µW: %.1f counts/µW (%d readings)\n", Plin, k1, length(lin))
@printf("camera/meter over all steady readings: 1 %+.4f × P/100 µW (%d readings)\n", 100ε, length(good))
for r in filter(r -> r.s == 9 && r.spread < steady, rows)
    @printf("    power9 %3d µW: meter %6.1f, camera %6.1f, ratio %.3f\n", r.p, r.Pm, r.cam_mean/k1, r.cam_mean/(k1*r.Pm))
end

const models = [("aP+bP²", [1, 2]), ("aP+bP²+cP³", [1, 2, 3]), ("aP+cP³", [1, 3]),
                ("S0+aP+bP²", [0, 1, 2]), ("S0+aP+bP²+cP³", [0, 1, 2, 3])]

function fitS(rs, Pof, js; iters=5)
    P = Pof.(rs)
    y = [r.S for r in rs]
    σS = [r.σ for r in rs]
    A = hcat((P.^j for j in js)...)
    c = A \ y
    local C, χ2, w
    for _ in 1:iters
        dS = [sum((c[i]*j*Pq^(j - 1) for (i, j) in enumerate(js) if j > 0); init=0.0) for Pq in P]
        w = 1 ./ (σS.^2 .+ (dS .* relP .* P).^2)
        W = Diagonal(w)
        C = inv(A'W*A)
        c = C*(A'W*y)
    end
    χ2 = sum(w .* (y .- A*c).^2)/(length(y) - length(js))
    se = sqrt.(diag(C) .* max(χ2, 1))
    coef = Dict(j => (c[i], se[i]) for (i, j) in enumerate(js))
    f(Pq) = sum(c[i]*Pq^j for (i, j) in enumerate(js))
    (; coef, χ2, f, w)
end

fits = Dict()
open(joinpath(dir, "power9.csv"), "w") do io
    println(io, "set,nominal_uW,meter_uW,meter_spread,P_camera_uW,P_meter_uW,S_1ps_mrad,err_mrad")
    for r in rows
        @printf(io, "power%d,%d,%.2f,%.3f,%.2f,%.2f,%.3f,%.3f\n", r.s, r.p, r.Pm, r.spread, P_camera(r), P_meter(r),
                1e3r.S, 1e3r.σ)
    end
end
for (axname, Pof) in (("camera", P_camera), ("meter", P_meter))
    println("\npower axis: $axname")
    for (label, rs) in (("power8", filter(r -> r.s == 8, rows)), ("power9", filter(r -> r.s == 9, rows)),
                        ("power9 ≤ 180 µW", filter(r -> r.s == 9 && r.p <= 180, rows)),
                        ("power8 + power9", rows))
        for (name, js) in models
            f = fitS(rs, Pof, js)
            fits[(axname, label, name)] = f
            S0 = get(f.coef, 0, (0.0, 0.0)); a = get(f.coef, 1, (0.0, 0.0))
            b = get(f.coef, 2, (0.0, 0.0)); c = get(f.coef, 3, (0.0, 0.0))
            Pt = maximum(Pof.(rs))
            share(Pq, j, x) = x[1]*Pq^j/(f.f(Pq) - S0[1])
            @printf("  %-16s %-14s χ²/dof %5.2f  S0 %5.2f±%.2f mrad  a %.4f±%.4f  b %.2e±%.1e  c %.2e±%.1e  shares at 56 µW (P,P²,P³) %.2f %.2f %.2f, at %.0f µW %.2f %.2f %.2f\n",
                    label, name, f.χ2, 1e3S0[1], 1e3S0[2], 1e3a[1], 1e3a[2], 1e3b[1], 1e3b[2], 1e3c[1], 1e3c[2],
                    share(56, 1, a), share(56, 2, b), share(56, 3, c), Pt, share(Pt, 1, a), share(Pt, 2, b), share(Pt, 3, c))
        end
    end
end

fig = Figure(size=(1300, 900))
ax0 = Axis(fig[1, 1], title="camera / meter (steady readings)", xlabel="meter (µW)", ylabel="ratio")
for (s, c) in ((8, :navy), (9, :crimson))
    rs = filter(r -> r.s == s && r.spread < steady, rows)
    scatter!(ax0, [r.Pm for r in rs], [r.cam_mean/(k1*r.Pm) for r in rs], color=c, label="power$s")
end
lines!(ax0, 0:400, 1 .+ ε .* (0:400), color=:gray)
axislegend(ax0, position=:lb)
Pl = range(0, 400, length=200)
for (col, (axname, Pof)) in enumerate((("camera", P_camera), ("meter", P_meter)))
    ax = Axis(fig[1, col + 1], title="+1 ps, power axis: $axname", xlabel="P (µW)", ylabel="−S (mrad)")
    ax2 = Axis(fig[2, col + 1], title="−S/P, power axis: $axname", xlabel="P (µW)", ylabel="mrad/µW")
    for (s, c) in ((8, :navy), (9, :crimson))
        rs = filter(r -> r.s == s, rows)
        P = Pof.(rs)
        scatter!(ax, P, -1e3 .* [r.S for r in rs], color=c, label="power$s")
        scatter!(ax2, P, -1e3 .* [r.S for r in rs] ./ P, color=c, label="power$s")
    end
    for (name, ls) in (("aP+bP²", :dash), ("aP+bP²+cP³", :solid))
        f = fits[(axname, "power8 + power9", name)]
        lines!(ax, Pl, -1e3 .* f.f.(Pl), color=:black, linestyle=ls, label=name)
        lines!(ax2, Pl[2:end], -1e3 .* f.f.(Pl[2:end]) ./ Pl[2:end], color=:black, linestyle=ls, label=name)
    end
    axislegend(ax, position=:lt)
end
ax3 = Axis(fig[2, 1], title="normalized residuals, power8 + power9, camera axis", xlabel="P (µW)",
           ylabel="(S − fit)/σ, σ including 2% power error")
for (name, mk, dx) in (("aP+bP²", :circle, -3), ("aP+bP²+cP³", :utriangle, 3))
    f = fits[("camera", "power8 + power9", name)]
    scatter!(ax3, P_camera.(rows) .+ dx, (([r.S for r in rows] .- f.f.(P_camera.(rows))) .* sqrt.(f.w)),
             color=[r.s == 8 ? :navy : :crimson for r in rows], marker=mk, label=name)
end
axislegend(ax3, position=:lb)
hlines!(ax3, [0], color=:gray)
save(joinpath(dir, "power9.png"), fig)
