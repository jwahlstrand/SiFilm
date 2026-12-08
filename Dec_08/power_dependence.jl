# Pump-power dependence of the +1 ps free-carrier signal and the 0 fs signal (power4, 5, 6, 8).
#
# Each power is a separate three-step time scan (−1000, 0, +1000 fs) written by
# nls-expt/python/power_dependence.py, which sets the power with waveplate D and the pump polarization
# with polarizer C, takes the powers in random order, and records the meter reading taken before each
# scan as the file's `avg_power`.
#
# Signal: phase averaged over 900–950 nm and over the 138 intervals of each step, minus the −1000 fs
# step of the same scan (a constant +0.1–0.2 mrad offset).
#
# Power: the pump camera's on−off image sum during the step, divided by one counts-per-µW
# calibration fitted to the meter readings whose five values agree within 10%. The meter readings of
# power4 and power5 are erratic at low power (up to 110% spread within one reading).
#
# Fit at +1000 fs: S = a P + b P², i.e. S/P = a + b P, weighted by the interval scatter. a is the
# one-photon carrier signal per µW and b the two-photon term.
#
# Writes power_dependence.png and power_dependence.csv.

using TA, HDF5, Statistics, LinearAlgebra, Printf, CairoMakie

const dir = @__DIR__
const sets = [4 => (349.9, "par"), 5 => (349.9, "perp"), 6 => (304.0, "perp"), 8 => (304.0, "par")]
const powers = [20, 30, 40, 55, 70, 85, 100, 125, 150, 180]   # nominal, in the file names
const band = (900, 950)
const cuts = (80, 240)
const pad = 1600
const first_pump_on = 1

# Steps whose four-frame pump cycle slips, as (set, power, step) => (first interval after the slip,
# first_pump_on from there on). Found by comparing the band signal of the (1,3) and (2,4) frame pairs
# interval by interval: in each, the signal moves from pair (1,3) to (2,4) for good, at unchanged size.
const slips = Dict((5, 40, 2) => (39, 4), (6, 55, 2) => (67, 4))

prefix(s, p) = "SiThinFilm_power$(s)_$(p)uW"

const wls, _ = TA.load_raw_binned1(prefix(8, 100) * "_step_0_avg_0", dir)
const interp = TA.SpectralInterferometry.Interpolator(wls, zero(wls))
const extractor = TA.SpectralInterferometry.PhaseExtractor(length(wls), cuts[1], cuts[2], pad;
                                                           use_supergauss=true, use_window=true, downsample=false)
const wlo = TA.wavelength_range(TA.linear_omega_range(wls, pad))
const ib = findall(w -> band[1] < w < band[2], wlo)

# Per-interval phase and amplitude spectra of one step, with the frame cycle corrected for slips.
function step_si(s, p, k)
    _, b = TA.load_raw_binned1(prefix(s, p) * "_step_$(k)_avg_0", dir)
    fpo = haskey(slips, (s, p, k)) ?
        TA.slip_fpo_list(size(b, 3), first_pump_on, slips[(s, p, k)]) : first_pump_on
    fon, foff = TA.calc_on_off(b, fpo)
    qon = TA.phase_extract(extractor, TA.lambda2omega(fon, interp))
    qoff = TA.phase_extract(extractor, TA.lambda2omega(foff, interp))
    TA.W.(angle.(qon) .- angle.(qoff)), (abs.(qon) .- abs.(qoff)) ./ abs.(qoff)
end

# Band-mean phase of one step and its standard error over intervals, plus the interval-mean spectrum.
function step_signal(s, p, k)
    ph, _ = step_si(s, p, k)
    v = vec(mean(ph[ib, :], dims=1))
    (S=mean(v), σ=std(v)/sqrt(length(v)), spec=vec(mean(ph, dims=2)))
end

# Pump-camera image sum: the spot files alternate pump-on and pump-off frames.
function camera_sum(s, p, k)
    r = TA.read_raw_spot(joinpath(dir, prefix(s, p) * "_$(k)_spot.h5"))
    on = sum(Float64, view(r, :, :, 1:2:size(r, 3)))/length(1:2:size(r, 3))
    off = sum(Float64, view(r, :, :, 2:2:size(r, 3)))/length(2:2:size(r, 3))
    abs(on - off)
end

function meter(s, p)
    h5open(joinpath(dir, prefix(s, p) * "_pp.h5")) do h
        r = attrs(h)["power_readings"]
        (P=1e6*only(attrs(h)["avg_power"]), spread=(maximum(r) - minimum(r))/mean(r))
    end
end

rows = []
for (s, (θ, pol)) in sets, p in powers
    sig = [step_signal(s, p, k) for k in 0:2]
    cs = [camera_sum(s, p, k) for k in 0:2]
    push!(rows, (; s, θ, pol, p, meter(s, p)..., cam=cs, sig))
end

calib = filter(r -> r.spread < 0.10, rows)
const kcam = sum(mean(r.cam)*r.P for r in calib)/sum(r.P^2 for r in calib)
for (s, _) in sets
    rs = filter(r -> r.s == s, calib)
    isempty(rs) && continue
    @printf("camera/meter, power%d: %.1f counts/µW (%d readings)\n", s, sum(mean(r.cam)*r.P for r in rs)/sum(r.P^2 for r in rs), length(rs))
end
@printf("common calibration: %.1f counts/µW from %d readings\n\n", kcam, length(calib))

Pcam(r, k) = r.cam[k+1]/kcam
S1ps(r) = r.sig[3].S - r.sig[1].S
σ1ps(r) = hypot(r.sig[3].σ, r.sig[1].σ)
S0fs(r) = r.sig[2].S - r.sig[1].S

# weighted fit of S/P = a + b P
function fit_ab(rs)
    P = [Pcam(r, 2) for r in rs]
    y = S1ps.(rs) ./ P
    w = 1 ./ (σ1ps.(rs) ./ P).^2
    A = hcat(ones(length(P)), P)
    W = Diagonal(w)
    C = inv(A'W*A)
    c = C*(A'W*y)
    χ2 = sum(w .* (y .- A*c).^2)/(length(y) - 2)
    se = sqrt.(diag(C) .* max(χ2, 1))
    (a=c[1], b=c[2], σa=se[1], σb=se[2], χ2, P0=c[1]/c[2])
end

fits = Dict(s => fit_ab(filter(r -> r.s == s, rows)) for (s, _) in sets)
println("+1 ps fit S = aP + bP² (mrad, µW); P0 = a/b is the power where the two terms are equal")
for (s, (θ, pol)) in sets
    f = fits[s]
    @printf("  power%d  %5.1f° %-4s  a = %.4f ± %.4f  b = %.6f ± %.6f  P0 = %.0f µW  χ²/dof = %.1f\n",
            s, θ, pol, 1e3f.a, 1e3f.σa, 1e3f.b, 1e3f.σb, f.P0, f.χ2)
end
for (θ, sp, ss) in ((349.9, 4, 5), (304.0, 8, 6))
    fp, fs = fits[sp], fits[ss]
    @printf("%5.1f°: perp/par  a %.3f ± %.3f   b %.3f ± %.3f\n", θ, fs.a/fp.a,
            fs.a/fp.a*hypot(fs.σa/fs.a, fp.σa/fp.a), fs.b/fp.b, fs.b/fp.b*hypot(fs.σb/fs.b, fp.σb/fp.b))
end

# Room for a three-photon (P³) carrier source: χ²/dof of each combination of terms, and the
# P³ share of the signal in the three-term fit.
println("\n+1 ps model comparison, χ²/dof (unscaled)")
for (s, (θ, pol)) in sets
    rs = filter(r -> r.s == s, rows)
    P = [Pcam(r, 2) for r in rs]
    y = S1ps.(rs)
    W = Diagonal(1 ./ σ1ps.(rs).^2)
    out = String[]
    for (name, js) in (("aP+bP²", (1, 2)), ("aP+cP³", (1, 3)), ("bP²+cP³", (2, 3)), ("aP+bP²+cP³", (1, 2, 3)))
        A = hcat((P.^j for j in js)...)
        C = inv(A'W*A)
        c = C*(A'W*y)
        χ2 = sum(diag(W) .* (y .- A*c).^2)/(length(y) - length(js))
        push!(out, @sprintf("%s %.1f", name, χ2))
        if length(js) == 3
            se = sqrt.(diag(C) .* max(χ2, 1))
            share(Pq) = c[3]*Pq^3/(c[1]*Pq + c[2]*Pq^2 + c[3]*Pq^3)
            push!(out, @sprintf("c = %.2e ± %.2e mrad/µW³, P³ share %.2f at 56 µW, %.2f at 180 µW",
                                1e3c[3], 1e3se[3], share(56), share(180)))
        end
    end
    println("  power$s: ", join(out, ";  "))
end

open(joinpath(dir, "power_dependence.csv"), "w") do io
    println(io, "set,angle_deg,pol,nominal_uW,meter_uW,meter_spread,camera_uW_1ps,S_0fs_mrad,S_1ps_mrad,err_1ps_mrad")
    for r in rows
        @printf(io, "power%d,%.1f,%s,%d,%.2f,%.3f,%.2f,%.3f,%.3f,%.3f\n", r.s, r.θ, r.pol, r.p, r.P, r.spread,
                Pcam(r, 2), 1e3S0fs(r), 1e3S1ps(r), 1e3σ1ps(r))
    end
end

colors = Dict(4 => :steelblue, 8 => :navy, 5 => :darkorange, 6 => :firebrick)
fig = Figure(size=(1200, 800))
ax1 = Axis(fig[1, 1], title="power: camera vs. meter", xlabel="meter (µW)", ylabel="camera (µW)")
ablines!(ax1, 0, 1, color=:gray, linestyle=:dot)
ax2 = Axis(fig[1, 2], title="+1 ps phase, 900–950 nm", xlabel="pump power, camera (µW)", ylabel="−S (mrad)")
ax3 = Axis(fig[2, 1], title="+1 ps: S/P = a + bP", xlabel="pump power, camera (µW)", ylabel="−S/P (mrad/µW)")
ax4 = Axis(fig[2, 2], title="0 fs phase, 900–950 nm", xlabel="pump power, camera (µW)", ylabel="S (mrad)")
Pl = range(0, 190, length=100)
for (s, (θ, pol)) in sets
    rs = filter(r -> r.s == s, rows)
    c = colors[s]
    lab = "power$s, $(θ)° $pol"
    P = [Pcam(r, 2) for r in rs]
    scatter!(ax1, [r.P for r in rs], [mean(r.cam)/kcam for r in rs], color=c,
             marker=[r.spread < 0.10 ? :circle : :xcross for r in rs], label=lab)
    f = fits[s]
    errorbars!(ax2, P, -1e3 .* S1ps.(rs), 1e3 .* σ1ps.(rs), color=c)
    scatter!(ax2, P, -1e3 .* S1ps.(rs), color=c, label=lab)
    lines!(ax2, Pl, -1e3 .* (f.a .* Pl .+ f.b .* Pl.^2), color=c)
    scatter!(ax3, P, -1e3 .* S1ps.(rs) ./ P, color=c, label=lab)
    lines!(ax3, Pl, -1e3 .* (f.a .+ f.b .* Pl), color=c)
    scatter!(ax4, [Pcam(r, 1) for r in rs], 1e3 .* S0fs.(rs), color=c, label=lab)
end
axislegend(ax1, position=:lt)
axislegend(ax2, position=:lt)
save(joinpath(dir, "power_dependence.png"), fig)
