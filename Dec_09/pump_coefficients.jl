# The pump's own two- and three-photon absorption coefficients β and η at 1024 nm from the +1 ps coarse
# raster series (SiThinFilm_coarse_power2, 309.5°, 22–360 µW), by the method of
# ../Dec_08/fit_internal.jl.
#
# At +1 ps the signal is from carriers only. Inside the membrane the pump irradiance is
# I_int(t, z) = Re(ne) Ie |E(t, z)|², with |E|² the internal pump intensity of the slab model
# (../Nov_19/fit-si-membrane-reflL.jl) for unit incident field, and the population is
#
#     ħω N(t, z) = ∫ [α I_int + β I_int²/2 + η I_int³/3] dt.
#
# With a common signal per carrier, the band-mean (900–950 nm) phase at the overlap peak is
#
#     S(P) = Y (α g1 qp1 P + β g2 qp2 P² + η g3 qp3 P³),
#
# with g_m the band-mean phase per µWᵐ of the model's +1 ps basis for the m-th term, and qp_m =
# ⟨Fᵐ⟩/⟨F⟩ᵐ, the probe-weighted average over the Gaussian pump spot at the overlap peak. The fit
# S/P = a + bP + cP² of coarse_raster_maps.csv (peak phase) then gives
#
#     β = α (b/a)(g1 qp1)/(g2 qp2),   η = α (c/a)(g1 qp1)/(g3 qp3).
#
# The summed maps give the same with qs_m = (1/m) ρ^(1−m) in place of qp_m, ρ = ⟨F⟩peak/F0 =
# Π σp/√(σp² + σq²): the sum over pump positions of the order-m map is F0ᵐ times the pump area/m.
#
# Irradiance. ⟨F⟩ at the peak comes from the peak-to-sum ratio r of the +1 ps fine raster
# (raster_beta.jl), divided by the superlinear correction Σsₙ/Σsₙ afₙ for the carrier shares sₙ of the
# same fit. The correction, ⟨Fᵐ⟩/⟨F⟩ᵐ and ρ all depend on the pump size, which is uncertain (see
# claude_coarse_raster_notes.md), so two cases are given:
#   camera   pump σ from the parked camera images of the time scan, probe weight from the +1 ps
#            fine-raster widths;
#   widths   pump and probe sizes from the narrowing of the +1 ps coarse maps with power
#            (coarse_overlap.csv).
#
# α(1024 nm) = 34.7 cm⁻¹, as in ../Dec_08/fit_internal.jl (Schinke, interpolated). β ∝ α and η ∝ α.
# Errors are from (a, b, c) only, with their covariance, scaled by √χ² when χ² > 1.
#
# Writes pump_coefficients.csv.

include(joinpath(@__DIR__, "raster_beta.jl"))

const α1024 = 34.7e-4                 # µm⁻¹
const ne_r = real(nSi_smooth(λe))
const Pref = 55.0                     # µW, scale at which the bases are computed
to_cm3_per_GW2(η) = η*1e6             # µm³/W² → cm³/GW²

"Band-mean phase per µWᵐ of the +1 ps carrier basis for the m-th order, at irradiance `Ipw` (W/µm² per µW)."
function carrier_g(Ipw)
    Ieref = Ipw*Pref
    wl = range(1e-3band[1], 1e-3band[2], length=101)
    ν = 2pi*c./wl .- 2pi*c/λq
    map(1:3) do m
        drive = (I, ts) -> cumsum((ne_r*Ieref .* I).^m, dims=1)*step(ts)/m
        res = slab_signal_omega(nSi_smooth, D, λe, λq, 1.0 + 0im; τe, td=1000.0 + t0, τ0, GDD, Ie=1.0, drive)
        νgrid = range(first(res.ν), last(res.ν), length=length(res.ν))
        itp = cubic_spline_interpolation(νgrid, res.S; extrapolation_bc=zero(ComplexF64))
        mean(imag.(itp.(ν)))/Pref^m
    end
end

# ⟨gⁿ w⟩/⟨g w⟩ⁿ per axis for pump g = exp(−u²/2σp²) (unit peak) and normalized Gaussian probe weight w.
qn_axis(n, σp, σq) = (sqrt(σp^2/n + σq^2)^-1*σp/sqrt(n))/(σp/sqrt(σp^2 + σq^2))^n

function cubic(file, col, secol)
    lines = readlines(file)
    h = split(lines[1], ",")
    rows = [split(l, ",") for l in lines[2:end] if occursin("power2", l)]
    get(r, k) = parse(Float64, r[findfirst(==(k), h)])
    P = [get(r, "P_uW") for r in rows]
    y = [get(r, col) for r in rows]
    σ = [get(r, secol) for r in rows]
    w = P ./ σ
    A = hcat(ones(length(P)), P, P.^2) .* w
    b = y ./ P .* w
    p = A\b
    χ2 = sum(abs2, b - A*p)/(length(b) - 3)
    p, inv(A'A)*max(χ2, 1.0), χ2
end

# Value and standard error of α (p[k]/p[1]) K for coefficient vector p with covariance C.
function ratio_se(p, C, k, K)
    v = α1024*p[k]/p[1]*K
    grad = zeros(3)
    grad[1] = -p[k]/p[1]^2
    grad[k] = 1/p[1]
    v, abs(α1024*K)*sqrt(grad'*C*grad)
end

function main_pump(; io=stdout)
    p, C, χ2 = cubic(joinpath(@__DIR__, "coarse_raster_maps.csv"), "peak_mrad", "peak_se")
    ps, Cs, χ2s = cubic(joinpath(@__DIR__, "coarse_raster_maps.csv"), "sum_phase", "sum_phase_se")
    @printf(io, "peak: a %.4g, b %.3g, c %.3g, χ² %.2f;  sum: a %.4g, b %.3g, c %.3g, χ² %.2f\n", p..., χ2, ps..., χ2s)
    @printf(io, "α: 1024 nm %.1f cm⁻¹ (Dec 8), from nSi_smooth %.1f cm⁻¹; 925 nm %.1f cm⁻¹\n", 1e4α1024,
            1e4*4pi*abs(imag(nSi_smooth(λe)))/λe, 1e4*4pi*abs(imag(nSi_smooth(λq)))/λq)

    m3 = load_map(maps[2])
    spots = [pump_spot("SiThinFilm_timescan1_$(k)_spot.h5") for k in 0:5:50]
    σcam = (mean(s.σx for s in spots)*um_per_px, mean(s.σy for s in spots)*um_per_px)
    ov = split(readlines(joinpath(@__DIR__, "coarse_overlap.csv"))[2], ",")
    σw = parse.(Float64, ov[9:10]); σqw = parse.(Float64, ov[11:12])
    pr0 = peak_ratio(m3, σcam..., (1.0, 0.0, 0.0))
    cases = (("camera", σcam, (pr0.σqx, pr0.σqy)), ("widths", Tuple(σw), Tuple(σqw)))

    rows = []
    for (name, σp, σq) in cases
        sh = (t = (p[1], p[2]*60.3, p[3]*60.3^2); t ./ sum(t))
        af = area_factors(σp..., σq...)
        corr = sum(sh)/sum(sh .* af)
        Ipw = pulse_energy(1.0)*pr0.r/corr/(sqrt(pi/2)*τe*1e-15)      # W/µm² per µW, ⟨I⟩ at the peak
        g = carrier_g(Ipw)
        qp = [qn_axis(m, σp[1], σq[1])*qn_axis(m, σp[2], σq[2]) for m in 1:3]
        ρ = prod(σp ./ sqrt.(σp.^2 .+ σq.^2))
        qs = [ρ^(1 - m)/m for m in 1:3]
        @printf(io, "%s: pump σ (%.1f, %.1f), probe σq (%.1f, %.1f) µm; correction ÷%.3f; ⟨I⟩ %.3f GW/cm² per µW; ⟨F²⟩/⟨F⟩² %.3f, ⟨F³⟩/⟨F⟩³ %.3f; g1:g2:g3 = 1 : %.3g : %.3g (per µWᵐ)\n",
                name, σp..., σq..., corr, 0.1Ipw, qp[2], qp[3], g[2]/g[1], g[3]/g[1])
        for (lab, pp, CC, q) in (("peak", p, C, qp), ("sum", ps, Cs, qs))
            β, σβ = ratio_se(pp, CC, 2, g[1]*q[1]/(g[2]*q[2]))
            η, ση = ratio_se(pp, CC, 3, g[1]*q[1]/(g[3]*q[3]))
            @printf(io, "  %-5s β %.3f ± %.3f cm/GW   η %.4f ± %.4f cm³/GW²\n", lab, to_cm_per_GW(β), to_cm_per_GW(σβ),
                    to_cm3_per_GW2(η), to_cm3_per_GW2(ση))
            push!(rows, (name, lab, 0.1Ipw, to_cm_per_GW(β), to_cm_per_GW(σβ), to_cm3_per_GW2(η), to_cm3_per_GW2(ση)))
        end
    end
    open(joinpath(@__DIR__, "pump_coefficients.csv"), "w") do f
        println(f, "spot_sizes,signal,GW_cm2_per_uW,beta_cm_per_GW,err,eta_cm3_per_GW2,err")
        for r in rows
            @printf(f, "%s,%s,%.4f,%.4f,%.4f,%.5f,%.5f\n", r...)
        end
    end
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_pump()
end
