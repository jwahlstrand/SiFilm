# Does the +1 ps signal depend on the local pump fluence at the probe, or on the total pump power?
# Each interval of every save of the power2 coarse rasters gives one point:
#   x = P_k exp(−dx²/2σ1x² − dy²/2σ1y²), the camera power of that interval's pump image (on − off sum
#       ÷343.9 counts/µW) times the linear overlap profile, with (dx, dy) the TA centroid of the pump
#       image relative to the probe center and σ1 the width of the 22 and 55 µW maps
#       (coarse_raster_maps.csv). A response linear in fluence is exactly S = κ x, whatever the probe
#       weight; the order-n carriers instead follow Pⁿ times a narrower profile. The pump size of each
#       raster (Gaussian fit to its mean centered pump image) is printed for reference.
#   S = band-mean (900–950 nm) phase of pump on minus pump off, with the frame assignment the raster
#       binning uses (first_pump_on and the slips of coarse_process.jl).
#
# If the superlinear part of S comes from the local fluence (two- and three-photon carriers), the
# points of all six rasters fall on one curve S(x). If it depends on the total power, each raster
# lies on its own line through the origin, S = κ(P) x. Both are fitted:
#   local:   S = a x + b x² + c x³ for all points together;
#   global:  S = κ_P x for each raster, plus c0 per raster (offset).
# Intervals assigned the wrong pump-on frames would give S near zero or of the wrong sign at large x;
# outliers beyond 5σ of the residual of the per-raster line are counted.
#
# Writes local_fluence.png and local_fluence.csv (per raster: κ, its error, outliers).

using TA, SpectralInterferometry, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "coarse_process.jl"))

const band = (900.0, 950.0)
const counts_per_uW = 343.9

gauss2(X, p) = p[1] .* exp.(-(X[:, 1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:, 2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]

# Linear overlap width (µm) from the two lowest-power +1 ps maps.
function linear_overlap_sigma()
    lines = readlines(joinpath(@__DIR__, "coarse_raster_maps.csv"))
    h = split(lines[1], ",")
    rows = [split(l, ",") for l in lines[2:end] if occursin("power2", l)]
    sort!(rows; by=r -> parse(Float64, r[findfirst(==("P_uW"), h)]))
    col(k) = mean(parse(Float64, r[findfirst(==(k), h)]) for r in rows[1:2])
    (col("sigx"), col("sigy"))
end

function raster_points(pars, σ1)
    cd(coarse_dir) do
        n = TA.num_sweep_files(pars.prefix)
        wls = TA.read_wavelengths(pars.prefix)
        itp = SpectralInterferometry.Interpolator(wls, zero(wls))
        ext = SpectralInterferometry.PhaseExtractor(length(wls), pars.cuts[1], pars.cuts[2], pars.pad;
                                                     use_supergauss=true, use_window=true, downsample=false)
        wlo = TA.wavelength_range(TA.linear_omega_range(wls, pars.pad))
        kb = findall(w -> band[1] <= w <= band[2], wlo)
        pc = pars.probe_center
        xs, Ss, Ps, dxs, dys = Float64[], Float64[], Float64[], Float64[], Float64[]
        acc = nothing
        for i in 0:n-1
            i in pars.bad_files && continue
            rp = TA.pump_on_spots(TA.read_raw_spot(pars.prefix * "$(i)_spot.h5"))
            _, b = TA.load_sweep_binned(pars, i)
            qon = TA.phase_extract(ext, TA.lambda2omega(b[:, 1, :], itp))
            qoff = TA.phase_extract(ext, TA.lambda2omega(b[:, 2, :], itp))
            S = vec(mean(TA.W.(angle.(qon[kb, :]) .- angle.(qoff[kb, :])), dims=1))
            for k in eachindex(rp)
                A = Float64.(rp[k])
                A .-= TA.calc_background(A)
                cx, cy = TA.centroids(A)
                push!(Ps, sum(A)/counts_per_uW)
                push!(dxs, pc[1] - cx)
                push!(dys, pc[2] - cy)
                push!(Ss, S[k])
                # centered pump image for the spot size
                ci, cj = round(Int, cx), round(Int, cy)
                if 41 <= ci <= size(A, 1) - 40 && 41 <= cj <= size(A, 2) - 40
                    w = A[ci-40:ci+40, cj-40:cj+40]
                    acc = acc === nothing ? copy(w) : acc .+ w
                end
            end
        end
        X = Float64.(hcat(vec([x for x in -40:40, y in -40:40]), vec([y for x in -40:40, y in -40:40])))
        g = curve_fit(gauss2, X, vec(acc), [maximum(acc), 0, 0, 17.0, 17.0, 0.0]).param
        σx, σy = abs(g[4]), abs(g[5])
        u = pars.um_per_px
        x = Ps .* exp.(-(u .* dxs).^2 ./ (2σ1[1]^2) .- (u .* dys).^2 ./ (2σ1[2]^2))
        (; x, S=Ss, σ=(σx, σy) .* pars.um_per_px)
    end
end

function main_local(; io=stdout)
    pd = coarse_pardict()
    ps = sort([coarse_prefix(2, pol) for pol in coarse_pols]; by=p -> pd[p].Pavg)
    σ1 = linear_overlap_sigma()
    @printf(io, "linear overlap σ1 = (%.2f, %.2f) µm\n", σ1...)
    D = [raster_points(pd[p], σ1) for p in ps]
    P = [1e6pd[p].Pavg for p in ps]

    rows = []
    for (p, Pw, d) in zip(ps, P, D)
        A = hcat(d.x, ones(length(d.x)))
        c = A\d.S
        r = d.S .- A*c
        s = std(r)
        out = count(abs.(r) .> 5s)
        κse = s*sqrt(inv(A'A)[1, 1])
        sel = d.x .> 0.5maximum(d.x)
        outhi = count(abs.(r[sel]) .> 5s)
        @printf(io, "%6.1f µW  pump σ (%.2f, %.2f) µm  κ = %.4f ± %.4f mrad/µW  offset %+.3f mrad  rms %.2f mrad  outliers >5σ: %d of %d (%d of %d with x > max/2)\n",
                Pw, d.σ..., 1e3c[1], 1e3κse, 1e3c[2], 1e3s, out, length(r), outhi, count(sel))
        push!(rows, (P=Pw, kappa=1e3c[1], kappa_se=1e3κse, offset=1e3c[2], rms=1e3s, outliers=out, n=length(r)))
    end

    # One local curve for all points against one line per raster
    x = vcat((d.x for d in D)...)
    S = vcat((d.S for d in D)...)
    id = vcat((fill(j, length(d.x)) for (j, d) in enumerate(D))...)
    off = hcat([Float64.(id .== j) for j in eachindex(D)]...)
    Aloc = hcat(x, x.^2, x.^3, off)
    Aglob = hcat([x .* (id .== j) for j in eachindex(D)]..., off)
    rl = S .- Aloc*(Aloc\S)
    rg = S .- Aglob*(Aglob\S)
    cl = Aloc\S
    @printf(io, "local curve S = a x + b x² + c x³: a %.4f, b %.3g, c %.3g (mrad, µW); rms %.3f mrad\n",
            1e3cl[1], 1e3cl[2], 1e3cl[3], 1e3std(rl))
    @printf(io, "one line per raster: rms %.3f mrad\n", 1e3std(rg))
    # Within the top raster, where x spans 0 to its maximum, is S superlinear in x?
    d = D[end]
    A3 = hcat(d.x, d.x.^2, ones(length(d.x)))
    c3 = A3\d.S
    e3 = std(d.S .- A3*c3)*sqrt.(diag(inv(A3'A3)))
    @printf(io, "%.1f µW alone, S = a x + b x² + c0: a %.4f ± %.4f, b %.3g ± %.2g; local curve predicts b/a at x = %.0f µW: %.3f, measured %.3f ± %.3f\n",
            P[end], 1e3c3[1], 1e3e3[1], 1e3c3[2], 1e3e3[2], maximum(d.x),
            (cl[2] + cl[3]*maximum(d.x))*maximum(d.x)/cl[1], c3[2]*maximum(d.x)/c3[1], e3[2]*maximum(d.x)/abs(c3[1]))

    open(joinpath(@__DIR__, "local_fluence.csv"), "w") do f
        println(f, "P_uW,kappa_mrad_per_uW,err,offset_mrad,rms_mrad,outliers_5sigma,n")
        for r in rows
            @printf(f, "%.1f,%.5f,%.5f,%.4f,%.4f,%d,%d\n", r...)
        end
    end

    fig = Figure(size=(1300, 500))
    ax1 = Axis(fig[1, 1], xlabel="pump power × linear overlap profile, x (µW)", ylabel="S (mrad)",
               title="+1 ps, every interval")
    ax2 = Axis(fig[1, 2], xlabel="x (µW)", ylabel="S/x (mrad/µW)", title="binned means of S/x, x > 10% of the raster's maximum")
    cols = Makie.wong_colors()
    for (j, (Pw, d)) in enumerate(zip(P, D))
        scatter!(ax1, d.x, 1e3 .* d.S, markersize=2, color=(cols[j], 0.4), label=@sprintf("%.0f µW", Pw))
        sel = d.x .> 0.1maximum(d.x)
        edges = range(0.1maximum(d.x), maximum(d.x), length=9)
        xm, ym, em = Float64[], Float64[], Float64[]
        for k in 1:8
            m = sel .& (edges[k] .<= d.x .< edges[k+1])
            count(m) < 5 && continue
            v = 1e3 .* d.S[m] ./ d.x[m]
            push!(xm, mean(d.x[m])); push!(ym, mean(v)); push!(em, std(v)/sqrt(count(m)))
        end
        errorbars!(ax2, xm, ym, em, color=cols[j])
        scatterlines!(ax2, xm, ym, color=cols[j], label=@sprintf("%.0f µW", Pw))
    end
    xx = range(0, maximum(x), length=200)
    lines!(ax2, xx, 1e3 .* (cl[1] .+ cl[2] .* xx .+ cl[3] .* xx.^2), color=:black, linestyle=:dash, label="one local curve")
    axislegend(ax2, position=:lb, framevisible=false)
    save(joinpath(@__DIR__, "local_fluence.png"), fig)
    (; D, P, rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_local()
end
