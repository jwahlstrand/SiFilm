# Power dependence of the Dec 9 coarse rasters (coarse_process.jl): power1 at 0 fs and power2 at
# +1 ps, six powers each from 16 to 360 µW (camera), 309.5°, parallel, 14 × 14 bins.
#
# For each raster:
# - band-mean (900–950 nm) phase and amplitude maps, minus the mean of the bins beyond `rbg` from the
#   signal peak, summed over the bins within `rsum` (as in fine_raster_maps.jl), with errors from the
#   scatter of the baseline bins;
# - a 2D Gaussian fit to the phase map: peak, center, widths;
# - the summed complex spectrum Σ(λ) = Σ (Δa + iΔφ) ΔA within `rsum`, and its projection k onto the
#   summed spectrum of the series' 55 µW raster, k = ⟨Σref, Σ⟩/⟨Σref, Σref⟩ (complex; its real part
#   is the scale, and Im k/Re k a rotation of the spectrum), with the rms of the residual Σ − kΣref
#   relative to |Σ| measuring how much the spectral shape changes.
#
# Across powers:
# - +1 ps: S/P = a + bP + cP², weighted, for the summed and the peak band-mean phase. a, bP and cP²
#   are the one-, two- and three-photon carrier shares of S/P at power P. In the sum each order is
#   weighted by its overlap area, so the higher-order shares are smaller than at the peak.
# - 0 fs: k/P against P, which is flat for a response linear in pump fluence.
# - +1 ps excess maps: the band-mean phase map per µW minus the mean of the 22 and 55 µW maps per µW,
#   fitted with a 2D Gaussian. This is the superlinear part alone; carriers made by two- and
#   three-photon absorption would give widths √(σp²/n + σq²) for n = 2, 3.
# - Pump and probe sizes from the +1 ps map widths. The order-n carrier map is the probe weight
#   (Gaussian, σq per axis) convolved with the pump fluence to the n-th power (σp/√n), so its width is
#   wₙ² = σp²/n + σq². With σ1² = σp² + σq² and f = σp²/σ1² per axis, the map at power P is modeled
#   as Σₙ Sₙ(P) Gₙ, with Sₙ the summed-phase shares of the cubic fit and Gₙ the normalized Gaussian of
#   widths wₙ, sampled on the raster grid and fitted with the same 2D Gaussian as the data. (σ1x, σ1y,
#   fx, fy) are fitted to the twelve measured widths.
#
# Writes coarse_raster_maps.png, coarse_raster_maps.csv and coarse_overlap.csv.

using TA, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "coarse_process.jl"))

const band = (900.0, 950.0)   # nm
const rbg = 40.0              # µm
const rsum = 40.0             # µm
const Pref = 55.0             # µW, reference raster for the spectral projection

gauss2(X, p) = p[1] .* exp.(-(X[:, 1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:, 2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]

function analyze(pars)
    h5open(joinpath(coarse_dir, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        wl = read(h["wavelengths"])
        S = read(h["amp"]) .+ im .* read(h["phase"])
        counts = read(h["counts"])
        xs = (read(h["xrange"]) .- mean(read(h["xrange"]))) .* pars.um_per_px
        ys = (read(h["yrange"]) .- mean(read(h["yrange"]))) .* pars.um_per_px
        dA = (xs[2] - xs[1])*(ys[2] - ys[1])
        ib = findall(w -> band[1] < w < band[2], wl)
        ph = dropdims(mean(imag.(S[ib, :, :]), dims=1), dims=1)
        am = dropdims(mean(real.(S[ib, :, :]), dims=1), dims=1)
        i0 = argmax(abs.(ph))
        r = [hypot(x - xs[i0[1]], y - ys[i0[2]]) for x in xs, y in ys]
        bg, sm = r .> rbg, r .<= rsum
        nb, ns = count(bg), count(sm)
        σsum(v) = std(v[bg])*sqrt(ns + ns^2/nb)*dA
        ph0, am0 = ph .- mean(ph[bg]), am .- mean(am[bg])
        XY = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
        fit = curve_fit(gauss2, XY, vec(ph0), [ph0[i0], xs[i0[1]], ys[i0[2]], 10.0, 10.0, 0.0])
        g, gse = fit.param, stderror(fit)
        Sbg = [mean(view(S, k, :, :)[bg]) for k in ib]
        Σspec = [sum(view(S, k, :, :)[sm] .- Sbg[j])*dA for (j, k) in enumerate(ib)]
        (; P=1e6pars.Pavg, counts_min=minimum(counts), empty=count(==(0), counts), nbg=nb,
         Φ=sum(ph0[sm])*dA, σΦ=σsum(ph), A=sum(am0[sm])*dA, σA=σsum(am),
         peak=g[1], peak_se=gse[1], x0=g[2], y0=g[3], σx=abs(g[4]), σx_se=gse[4], σy=abs(g[5]), σy_se=gse[5],
         wl=wl[ib], Σspec, ph=ph0, xs, ys)
    end
end

# Weighted fit of y/P = a + bP + cP²; returns coefficients, standard errors (scaled by √χ²), χ².
function cubic_fit(P, y, σ)
    w = P ./ σ
    A = hcat(ones(length(P)), P, P.^2) .* w
    b = y ./ P .* w
    p = A\b
    χ2 = sum(abs2, b - A*p)/(length(b) - 3)
    p, sqrt.(diag(inv(A'A))*max(χ2, 1.0)), χ2
end

function main(; io=stdout)
    pd = coarse_pardict()
    R = Dict(p => analyze(pd[p]) for p in coarse_prefixes)
    rows = []
    for s in 1:2
        ps = sort([coarse_prefix(s, pol) for pol in coarse_pols]; by=p -> R[p].P)
        ref = R[ps[argmin([abs(R[p].P - Pref) for p in ps])]]
        println(io, "power$s ($(s == 1 ? "0 fs" : "+1 ps")):")
        for p in ps
            a = R[p]
            kc = dot(ref.Σspec, a.Σspec)/dot(ref.Σspec, ref.Σspec)
            res = norm(a.Σspec .- kc .* ref.Σspec)/norm(a.Σspec)
            k = real(kc)
            @printf(io, "  %6.1f µW  Σφ %+7.3f ± %.3f  Σa %+7.3f ± %.3f rad µm²  peak %+6.2f mrad  center (%+.1f, %+.1f)  σ (%.2f ± %.2f, %.2f ± %.2f) µm  k/P %.4f per µW (×%.1f µW ref), Im k/Re k %+.3f  shape residual %.3f  min count %d, %d baseline bins\n",
                    a.P, a.Φ, a.σΦ, a.A, a.σA, 1e3a.peak, a.x0, a.y0, a.σx, a.σx_se, a.σy, a.σy_se, k/a.P, ref.P, imag(kc)/k, res,
                    a.counts_min, a.nbg)
            push!(rows, (prefix=p, delay=coarse_delay(p), P_uW=a.P, sum_phase=a.Φ, sum_phase_se=a.σΦ, sum_amp=a.A,
                         sum_amp_se=a.σA, peak_mrad=1e3a.peak, peak_se=1e3a.peak_se, x0=a.x0, y0=a.y0, sigx=a.σx,
                         sigx_se=a.σx_se, sigy=a.σy, sigy_se=a.σy_se, k_per_uW=k/a.P, ref_uW=ref.P, shape_resid=res))
        end
        if s == 2
            P = [R[p].P for p in ps]
            for (lab, y, σ) in (("summed phase (rad µm²)", [R[p].Φ for p in ps], [R[p].σΦ for p in ps]),
                                ("peak phase (mrad)", [1e3R[p].peak for p in ps], [1e3R[p].peak_se for p in ps]))
                c, e, χ2 = cubic_fit(P, y, σ)
                @printf(io, "  %s: S/P = a + bP + cP², a = %.4g ± %.2g, b = %.3g ± %.2g, c = %.3g ± %.2g, χ² = %.2f\n",
                        lab, c[1], e[1], c[2], e[2], c[3], e[3], χ2)
                for Pq in (P[2], 60.3)
                    t = (c[1], c[2]*Pq, c[3]*Pq^2)
                    @printf(io, "    shares at %.1f µW: %.3f, %.3f, %.3f\n", Pq, (t ./ sum(t))...)
                end
            end
        end
    end
    # Superlinear excess maps at +1 ps
    ps2 = sort([coarse_prefix(2, pol) for pol in coarse_pols]; by=p -> R[p].P)
    xs, ys = R[ps2[1]].xs, R[ps2[1]].ys
    XY = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    base = (R[ps2[1]].ph ./ R[ps2[1]].P .+ R[ps2[2]].ph ./ R[ps2[2]].P) ./ 2
    for p in ps2[3:end]
        ex = R[p].ph ./ R[p].P .- base
        f = curve_fit(gauss2, XY, vec(ex), [minimum(ex), 0, 0, 8.0, 8.0, 0.0])
        g, e = f.param, stderror(f)
        @printf(io, "  +1 ps excess at %.1f µW: %+.4f mrad/µW at the peak, σ (%.2f ± %.2f, %.2f ± %.2f) µm\n",
                R[p].P, 1e3g[1], abs(g[4]), e[4], abs(g[5]), e[5])
    end

    # Pump/probe sizes from the +1 ps widths
    P2 = [R[p].P for p in ps2]
    c, _, _ = cubic_fit(P2, [R[p].Φ for p in ps2], [R[p].σΦ for p in ps2])
    function model_widths(q)
        σ1x, σ1y, fx, fy = q
        mapreduce(vcat, P2) do Pw
            S = (c[1], c[2]*Pw, c[3]*Pw^2)
            m = zeros(length(xs), length(ys))
            for n in 1:3
                wx = σ1x*sqrt(1 - fx + fx/n)
                wy = σ1y*sqrt(1 - fy + fy/n)
                m .+= S[n]/(2pi*wx*wy) .* [exp(-x^2/(2wx^2) - y^2/(2wy^2)) for x in xs, y in ys]
            end
            g = curve_fit(gauss2, XY, vec(m), [m[argmax(abs.(m))], 0, 0, 10.0, 10.0, 0.0]).param
            [abs(g[4]), abs(g[5])]
        end
    end
    wmeas = mapreduce(p -> [R[p].σx, R[p].σy], vcat, ps2)
    wse = mapreduce(p -> [R[p].σx_se, R[p].σy_se], vcat, ps2)
    sf = curve_fit((_, q) -> model_widths(q) ./ wse, zeros(length(wmeas)), wmeas ./ wse, [11.0, 11.0, 0.5, 0.5];
                   lower=[5.0, 5.0, 0.0, 0.0], upper=[20.0, 20.0, 1.0, 1.0],
                   autodiff=LsqFit.AutoFiniteDiff(fdjtype=Val(:central)))
    q, qse = sf.param, stderror(sf)
    χ2w = sum(abs2, sf.resid)/(length(wmeas) - 4)
    σp = sqrt.(q[3:4]) .* q[1:2]
    σq = sqrt.(1 .- q[3:4]) .* q[1:2]
    @printf(io, "+1 ps widths: linear overlap σ1 = (%.2f ± %.2f, %.2f ± %.2f) µm, f = σp²/σ1² = (%.2f ± %.2f, %.2f ± %.2f), χ² = %.2f\n",
            q[1], qse[1], q[2], qse[2], q[3], qse[3], q[4], qse[4], χ2w)
    @printf(io, "  pump σp = (%.1f, %.1f) µm, probe weight σq = (%.1f, %.1f) µm\n", σp..., σq...)
    wm = model_widths(q)
    for (i, p) in enumerate(ps2)
        @printf(io, "  %6.1f µW: measured (%.2f, %.2f), model (%.2f, %.2f) µm\n", R[p].P, wmeas[2i-1], wmeas[2i], wm[2i-1], wm[2i])
    end
    open(joinpath(@__DIR__, "coarse_overlap.csv"), "w") do f
        println(f, "sigma1_x_um,err,sigma1_y_um,err,f_x,err,f_y,err,sigma_pump_x_um,sigma_pump_y_um,sigma_probe_x_um,sigma_probe_y_um,chi2")
        @printf(f, "%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f,%.2f,%.2f,%.2f,%.2f\n", q[1], qse[1], q[2], qse[2], q[3], qse[3],
                q[4], qse[4], σp..., σq..., χ2w)
    end

    open(joinpath(@__DIR__, "coarse_raster_maps.csv"), "w") do f
        println(f, join(string.(keys(rows[1])), ","))
        for r in rows
            println(f, join([v isa AbstractFloat ? @sprintf("%.5g", v) : string(v) for v in values(r)], ","))
        end
    end

    fig = Figure(size=(1500, 900))
    for (s, lab) in ((1, "0 fs"), (2, "+1 ps"))
        ps = sort([coarse_prefix(s, pol) for pol in coarse_pols]; by=p -> R[p].P)
        P = [R[p].P for p in ps]
        ax1 = Axis(fig[s, 1], title="$lab: summed phase per µW", xlabel="pump power, camera (µW)", ylabel="rad µm² / µW")
        errorbars!(ax1, P, [R[p].Φ/R[p].P for p in ps], [R[p].σΦ/R[p].P for p in ps])
        scatter!(ax1, P, [R[p].Φ/R[p].P for p in ps])
        ax2 = Axis(fig[s, 2], title="$lab: overlap widths (phase map)", xlabel="pump power, camera (µW)", ylabel="σ (µm)")
        scatter!(ax2, P, [R[p].σx for p in ps], label="σx")
        scatter!(ax2, P, [R[p].σy for p in ps], label="σy")
        axislegend(ax2, position=:rt)
        ax3 = Axis(fig[s, 3], title="$lab: summed spectrum per µW", xlabel="wavelength (nm)", ylabel="mrad µm² / µW")
        for p in ps
            a = R[p]
            lines!(ax3, a.wl, 1e3 .* imag.(a.Σspec) ./ a.P, label=@sprintf("%.0f µW", a.P))
            lines!(ax3, a.wl, 1e3 .* real.(a.Σspec) ./ a.P, linestyle=:dash)
        end
        s == 1 && axislegend(ax3, position=:lb, framevisible=false, labelsize=10)
        hi = ps[end]
        ax4 = Axis(fig[s, 4], title=@sprintf("%s: phase map at %.0f µW", lab, R[hi].P), aspect=DataAspect(),
                   xlabel="pump x (µm)", ylabel="pump y (µm)")
        lim = maximum(abs, R[hi].ph)
        heatmap!(ax4, R[hi].xs, R[hi].ys, R[hi].ph, colormap=:RdBu, colorrange=(-lim, lim))
    end
    save(joinpath(@__DIR__, "coarse_raster_maps.png"), fig)
    R
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
