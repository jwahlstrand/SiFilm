# Camera pump spot of the coarse rasters vs. power: is the pump the same Gaussian at all powers, with no
# pedestal and no saturation? For save 0 of each raster, every 8th pump-on frame minus the mean
# pump-off frame is fitted with a 2D Gaussian within ±50 px (±28 µm) of its maximum. The wing
# fraction is the part of the image sum in that window not accounted for by the Gaussian.
#
# Run with `julia --project=. Dec_09/pump_spot_vs_power.jl`.

using TA, Statistics, LsqFit, Printf
include(joinpath(@__DIR__, "coarse_process.jl"))
gauss2(X, p) = p[1] .* exp.(-(X[:, 1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:, 2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]
function fitimg(a; half=50)
    i = argmax(a)
    xs = max(1, i[1] - half):min(size(a, 1), i[1] + half); ys = max(1, i[2] - half):min(size(a, 2), i[2] + half)
    X = Float64.(hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys])))
    f = curve_fit(gauss2, X, vec(a[xs, ys]), [a[i], i[1], i[2], 15.0, 15.0, 0.0])
    p = f.param
    # fraction of the image sum (within half) not accounted for by the Gaussian: wings or pedestal
    tot = sum(a[xs, ys] .- p[6]); g = 2pi*p[1]*abs(p[4]*p[5])
    (abs(p[4])*0.56, abs(p[5])*0.56, p[1], 1 - g/tot)
end
for s in 1:2, pol in coarse_pols
    p = coarse_prefix(s, pol)
    r = Float64.(TA.read_raw_spot(joinpath(coarse_dir, p * "-0_spot.h5")))
    mx = maximum(r)
    off = dropdims(mean(r[:, :, 2:2:end], dims=3), dims=3)
    on1 = dropdims(mean(r[:, :, 1:2:end], dims=3), dims=3)
    # The pump-on frames are the parity whose mean minus the other is positive.
    if sum(on1 .- off) < 0
        off = on1
        ks = 2:2:size(r, 3)
    else
        ks = 1:2:size(r, 3)
    end
    fits = [fitimg(r[:, :, k] .- off) for k in ks[1:8:end]]
    @printf("%-46s %6.1f µW  pump σ %.2f ± %.2f, %.2f ± %.2f µm  wing fraction %+.3f  peak %.0f counts, raw max %.0f\n", p,
            1e6camera_power(p), median(f[1] for f in fits), std(f[1] for f in fits), median(f[2] for f in fits), std(f[2] for f in fits),
            median(f[4] for f in fits), median(f[3] for f in fits), mx)
end
