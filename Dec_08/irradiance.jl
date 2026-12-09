# Pump irradiance at the probe for the Dec 8 power scans power8 and power9 (304°, parallel), from the
# +1 ps raster raster2 (same angle and polarization, 56 µW) and the pump camera.
#
# For a response linear in pump fluence F, the raster map summed over pump positions is the response
# per unit pulse energy times the pulse energy E: Σ S ΔA = κ E. Its value at a pump position X is
# κ ⟨F⟩_w(X), the pump fluence averaged over the probe's weight w. So
#
#     ⟨F⟩_w(X) = E S(X) / Σ S ΔA,
#
# whatever the spot sizes. This is the plane-wave fluence that the slab model's Ie stands for:
# Ie = ⟨F⟩_w / (√(π/2) τe) for the model's pulse exp(−2t²/τe²) in intensity.
#
# Corrections and inputs:
# - Superlinearity. The +1 ps signal at 56 µW is about 83% one-photon, 12% two-photon and 4%
#   three-photon carriers (power9.jl); the higher-order parts are narrower in the raster. With Gaussian
#   pump (σp, from the camera) and probe weight (σq² = σ_raster² − σp², per axis) the map is modeled
#   as the mix of n = 1, 2, 3 terms, and the linear-term ratio S₁(X)/ΣS₁ is used.
# - η-type terms see ⟨F²⟩_w rather than ⟨F⟩_w²; the ratio, for the same Gaussians, is printed.
# - E = 2 P / 3 kHz: the pump is chopped at 750 Hz with 50% duty, and the power meter reads it with the
#   chopper running (see ../Dec_04/NOTES.md for the laser settings).
# - Camera scale 0.56 µm/px.
#
# Writes irradiance.csv: the effective peak irradiance per µW for each set.

using TA, HDF5, Statistics, LinearAlgebra, Printf, LsqFit

include(joinpath(@__DIR__, "process.jl"))

const um_per_px = 0.56
const frep = 3000.0                       # Hz
const duty = 0.5                          # chopper transmission during the power reading
const τe = 250/sqrt(2log(2))              # fs, as in the slab model
const band = (900, 950)
const rbg = 40.0
const rsum = 40.0
const shares56 = (0.83, 0.12, 0.04)      # one-, two-, three-photon carrier shares at 56 µW

gauss2(X, p) = p[1] .* exp.(-(X[:, 1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:, 2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]

"Gaussian fit (amplitude, x, y, σx, σy, offset; px) to the mean pump-on minus pump-off camera image."
function pump_spot(file; half=60)
    r = TA.read_raw_spot(joinpath(@__DIR__, file))
    on = dropdims(mean(Float64.(view(r, :, :, 1:2:size(r, 3))), dims=3), dims=3)
    off = dropdims(mean(Float64.(view(r, :, :, 2:2:size(r, 3))), dims=3), dims=3)
    a = on .- off
    sum(a) < 0 && (a = -a)
    i = argmax(a)
    xs = max(1, i[1] - half):min(size(a, 1), i[1] + half)
    ys = max(1, i[2] - half):min(size(a, 2), i[2] + half)
    X = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    fit = curve_fit(gauss2, Float64.(X), vec(a[xs, ys]), [a[i], i[1], i[2], 15.0, 15.0, 0.0])
    p = fit.param
    (A=p[1], x=p[2], y=p[3], σx=abs(p[4]), σy=abs(p[5]), vol=2pi*p[1]*abs(p[4]*p[5]))
end

function raster_map(pars)
    h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        wl = read(h["wavelengths"])
        ib = findall(w -> band[1] < w < band[2], wl)
        ph = dropdims(mean(read(h["phase"])[ib, :, :], dims=1), dims=1)
        x, y = read(h["xrange"]) .* um_per_px, read(h["yrange"]) .* um_per_px
        dA = (x[2] - x[1])*(y[2] - y[1])
        i0 = argmin(ph)
        r = [hypot(xi - x[i0[1]], yi - y[i0[2]]) for xi in x, yi in y]
        ph = ph .- mean(ph[r .> rbg])
        Φ = sum(ph[r .<= rsum])*dA
        XY = hcat(vec([xi for xi in x, yi in y]), vec([yi for xi in x, yi in y]))
        fit = curve_fit(gauss2, XY, vec(ph), [ph[i0], x[i0[1]], y[i0[2]], 10.0, 10.0, 0.0])
        p = fit.param
        (Φ=Φ, A=p[1], x=p[2], y=p[3], σx=abs(p[4]), σy=abs(p[5]), se=stderror(fit))
    end
end

# 1D Gaussian overlap: pump fluence ∝ exp(−u²/2σp²)^n weighted by a probe exp(−(u−d)²/2σq²).
# Returns the value at offset d relative to the sum over d, for each order n (per axis).
ratio1d(n, σp, σq, d) = (s2 = σp^2/n + σq^2; exp(-d^2/(2s2))/sqrt(2pi*s2))

# ⟨F²⟩_w/⟨F⟩_w² per axis, from ∫ g^n w du = √(2π) (σp/√n) ratio1d(n, σp, σq, d) for g = exp(−u²/2σp²).
fsq_ratio(σp, σq, d) = (σp/sqrt(2))*ratio1d(2, σp, σq, d)/(sqrt(2pi)*σp^2*ratio1d(1, σp, σq, d)^2)

function main(; io=stdout)
    rm = raster_map(pardict["SiThinFilm_raster2"])
    @printf(io, "raster2 map: Σphase %.3f rad µm², peak %.2f mrad at (%.1f, %.1f) µm, σx %.2f, σy %.2f µm\n",
            rm.Φ, 1e3rm.A, rm.x, rm.y, rm.σx, rm.σy)
    @printf(io, "  Gaussian volume 2πAσxσy = %.3f rad µm²\n", 2pi*rm.A*rm.σx*rm.σy)

    spots = Dict(s => [pump_spot("SiThinFilm_power$(s)_$(p)uW_$(k)_spot.h5") for p in powers_eta[s] for k in (0, 2)]
                 for s in (8, 9))
    out = []
    for s in (8, 9)
        sp = spots[s]
        σpx = mean(x.σx for x in sp)*um_per_px
        σpy = mean(x.σy for x in sp)*um_per_px
        X = mean(x.x for x in sp)*um_per_px
        Y = mean(x.y for x in sp)*um_per_px
        @printf(io, "power%d pump spot: σx %.2f ± %.2f, σy %.2f ± %.2f µm (scatter); parked at (%.1f, %.1f) µm, %.1f µm from the raster peak\n",
                s, σpx, std(x.σx for x in sp)*um_per_px, σpy, std(x.σy for x in sp)*um_per_px, X, Y, hypot(X - rm.x, Y - rm.y))
        σqx = sqrt(max(rm.σx^2 - σpx^2, 1.0))
        σqy = sqrt(max(rm.σy^2 - σpy^2, 1.0))
        dx, dy = X - rm.x, Y - rm.y
        # map ratio S(X)/ΣS for the measured mix, and the same for the linear term alone
        r1 = ratio1d(1, σpx, σqx, dx)*ratio1d(1, σpy, σqy, dy)
        # Measured ratio at X: Gaussian fit of the map, relative to its sum.
        Sx = rm.A*exp(-dx^2/(2rm.σx^2) - dy^2/(2rm.σy^2))
        ratio_meas = Sx/rm.Φ
        # Superlinear correction: model map = Σ s_n S_n with S_n's sum ∝ s_n / n (fixed peak shares),
        # so the measured ratio at the peak overstates the linear one by Σ s_n / Σ (s_n/n) for σq ≪ σp.
        sumw = sum(sh*(σpx^2/n + σqx^2)^0.5*(σpy^2/n + σqy^2)^0.5/((σpx^2 + σqx^2)^0.5*(σpy^2 + σqy^2)^0.5) for (n, sh) in enumerate(shares56))
        corr = sum(shares56)/sumw
        ratio_lin = ratio_meas/corr
        # cross-check: linear ratio from the Gaussians alone
        @printf(io, "  probe weight σq ≈ (%.1f, %.1f) µm; S(X)/ΣS measured %.3e µm⁻², superlinear correction ÷%.3f, Gaussian-only %.3e µm⁻²\n",
                σqx, σqy, ratio_meas, corr, r1)
        Ffac = 1e-6/(frep*duty)*ratio_lin*1e8         # J/cm² per µW: pulse energy per µW (J) × µm⁻² → cm⁻²
        Ifac = Ffac/(sqrt(pi/2)*τe*1e-15)/1e9          # GW/cm² per µW
        q2 = fsq_ratio(σpx, σqx, dx)*fsq_ratio(σpy, σqy, dy)
        @printf(io, "  effective fluence %.3f mJ/cm² and peak irradiance %.3f GW/cm² per µW; at 48 µW: %.1f GW/cm² (model assumes 11.1); ⟨F²⟩/⟨F⟩² = %.3f\n",
                1e3Ffac, Ifac, 48Ifac, q2)
        push!(out, (; s, Ifac, q2, σpx, σpy, σqx, σqy, dist=hypot(dx, dy), corr))
    end
    open(joinpath(@__DIR__, "irradiance.csv"), "w") do f
        println(f, "set,GW_cm2_per_uW,F2_over_F_sq,sigma_pump_x_um,sigma_pump_y_um,sigma_probe_x_um,sigma_probe_y_um,offset_um,superlinear_corr")
        for o in out
            @printf(f, "power%d,%.5f,%.4f,%.2f,%.2f,%.2f,%.2f,%.2f,%.4f\n", o.s, o.Ifac, o.q2, o.σpx, o.σpy, o.σqx, o.σqy, o.dist, o.corr)
        end
    end
    (; rm, spots, out)
end

const powers_eta = Dict(8 => [20, 30, 40, 55, 70, 85, 100, 125, 150, 180],
                        9 => [30, 40, 55, 70, 85, 100, 125, 150, 180, 240, 300, 390])

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
