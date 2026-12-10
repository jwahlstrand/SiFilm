# Is there a pump-induced signal before the pump arrives, growing with power? The Dec 8 power scans
# power8 (20–180 µW) and power9 (30–390 µW), both 304°, parallel, pump parked at the overlap, have
# steps at −1000, 0 and +1000 fs. The −1000 fs step, pump on minus pump off, holds whatever the
# previous pump pulses leave behind (long-lived carriers, heat, trapped charge) plus noise; the
# +1000 fs step minus it is the signal analyzed in ../Dec_08/power9.jl.
#
# For each power: band-mean (900–950 nm) phase and amplitude at −1 ps and +1 ps (raw, no
# subtraction), with the standard error over intervals, against the camera power (all three steps'
# spot files, ÷343.9 counts/µW). Fits S(−1 ps) = S0 + aP + bP² by weighted least squares.
#
# Writes background_minus1ps.csv.

using TA, HDF5, Statistics, LinearAlgebra, Printf

const d8 = joinpath(@__DIR__, "..", "Dec_08")
const sets = Dict(8 => [20, 30, 40, 55, 70, 85, 100, 125, 150, 180],
                  9 => [30, 40, 55, 70, 85, 100, 125, 150, 180, 240, 300, 390])
const band = (900, 950)
prefix(s, p) = "SiThinFilm_power$(s)_$(p)uW"

const wls, _ = TA.load_raw_binned1(prefix(9, 100) * "_step_0_avg_0", d8)
const interp = TA.SpectralInterferometry.Interpolator(wls, zero(wls))
const extractor = TA.SpectralInterferometry.PhaseExtractor(length(wls), 80, 240, 1600;
                                                           use_supergauss=true, use_window=true, downsample=false)
const ib = findall(w -> band[1] < w < band[2], TA.wavelength_range(TA.linear_omega_range(wls, 1600)))

# power8 and power9 have no frame-cycle slips (../Dec_08/power9.jl).
function step_signal(s, p, k)
    _, b = TA.load_raw_binned1(prefix(s, p) * "_step_$(k)_avg_0", d8)
    fon, foff = TA.calc_on_off(b, 1)
    qon = TA.phase_extract(extractor, TA.lambda2omega(fon, interp))
    qoff = TA.phase_extract(extractor, TA.lambda2omega(foff, interp))
    ph = vec(mean(TA.W.(angle.(qon[ib, :]) .- angle.(qoff[ib, :])), dims=1))
    am = vec(mean((abs.(qon[ib, :]) .- abs.(qoff[ib, :])) ./ abs.(qoff[ib, :]), dims=1))
    (mean(ph), std(ph)/sqrt(length(ph)), mean(am), std(am)/sqrt(length(am)))
end

function camera_power(s, p)
    mean(0:2) do k
        r = TA.read_raw_spot(joinpath(d8, prefix(s, p) * "_$(k)_spot.h5"))
        abs(sum(Float64, view(r, :, :, 1:2:size(r, 3)))/length(1:2:size(r, 3)) -
            sum(Float64, view(r, :, :, 2:2:size(r, 3)))/length(2:2:size(r, 3)))
    end/343.9
end

function wfit(P, y, σ)
    A = hcat(ones(length(P)), P, P.^2) ./ σ
    c = A\(y ./ σ)
    χ2 = sum(abs2, y ./ σ .- A*c)/(length(y) - 3)
    c, sqrt.(diag(inv(A'A))*max(χ2, 1.0)), χ2
end

function main_bg(; io=stdout)
    rows = [(s=s, p=p, P=camera_power(s, p), m=step_signal(s, p, 0), z=step_signal(s, p, 1), q=step_signal(s, p, 2))
            for s in (8, 9) for p in sets[s]]
    @printf(io, "%-7s %6s  %-22s %-22s %-22s %-22s\n", "set", "P µW", "φ(−1 ps) mrad", "a(−1 ps) 1e-3", "φ(+1 ps) mrad", "a(+1 ps) 1e-3")
    for r in rows
        @printf(io, "power%d %6.1f  %+7.3f ± %.3f        %+7.3f ± %.3f        %+8.2f ± %.3f       %+7.3f ± %.3f\n",
                r.s, r.P, 1e3r.m[1], 1e3r.m[2], 1e3r.m[3], 1e3r.m[4], 1e3r.q[1], 1e3r.q[2], 1e3r.q[3], 1e3r.q[4])
    end
    for s in (8, 9), (lab, j) in (("phase", 1), ("amplitude", 3))
        rs = filter(r -> r.s == s, rows)
        c, e, χ2 = wfit([r.P for r in rs], [r.m[j] for r in rs], [r.m[j+1] for r in rs])
        Pt = maximum(r.P for r in rs)
        @printf(io, "power%d −1 ps %-9s: S0 %+.3f ± %.3f mrad, a %+.2e ± %.1e /µW, b %+.2e ± %.1e /µW² (χ² %.2f); at %.0f µW, aP+bP² = %+.3f mrad\n",
                s, lab, 1e3c[1], 1e3e[1], 1e3c[2], 1e3e[2], 1e3c[3], 1e3e[3], χ2, Pt, 1e3(c[2]*Pt + c[3]*Pt^2))
    end
    open(joinpath(@__DIR__, "background_minus1ps.csv"), "w") do f
        println(f, "set,nominal_uW,P_camera_uW,phase_m1ps_mrad,err,amp_m1ps_1e-3,err,phase_0fs_mrad,err,phase_p1ps_mrad,err,amp_p1ps_1e-3,err")
        for r in rows
            @printf(f, "power%d,%d,%.2f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n", r.s, r.p, r.P,
                    1e3r.m[1], 1e3r.m[2], 1e3r.m[3], 1e3r.m[4], 1e3r.z[1], 1e3r.z[2], 1e3r.q[1], 1e3r.q[2], 1e3r.q[3], 1e3r.q[4])
        end
    end
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_bg()
end
