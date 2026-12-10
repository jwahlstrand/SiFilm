# Spectra of the narrow and broad parts of the superlinear +1 ps signal (coarse power2 rasters).
#
# For each raster, the complex map S(λ, x, y) = Δa + iΔφ minus its outer-ring mean at each wavelength,
# per µW, minus the mean per-µW map of the 22 and 55 µW rasters, is the excess E(λ, x, y). At each
# wavelength E is fitted by linear least squares with two fixed spatial templates and a constant:
#   narrow  Gaussian of the two-photon carrier width √(σp²/2 + σq²) = (7.7, 7.2) µm (camera pump,
#           probe image);
#   broad   isotropic Gaussian, σ = 13 µm (the broad width fitted in claude_coarse_raster_notes.md);
# both centered on the Gaussian fit to the band-mean excess phase. Each template is normalized to unit
# integral, so the fitted coefficients are summed (area-integrated) spectra per µW, in rad µm²/µW,
# directly comparable with the summed spectrum of the linear (22 and 55 µW) map.
#
# What is compared is the shape of each spectrum, through the ratio of band-mean (900–950 nm) amplitude
# to band-mean phase, and the correlation of each with the linear spectrum. The templates overlap
# (correlation about 0.9 on this grid), so the two parts are separable only at 250 and 360 µW.
# Errors from the fit residual at each wavelength.
#
# Writes excess_spectra.png and excess_spectra.csv.

using TA, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "coarse_process.jl"))

const band = (900.0, 950.0)
const wn = (sqrt(10.4^2/2 + 2.4^2), sqrt(9.4^2/2 + 2.7^2))
const wb = 13.0

gauss2(X, p) = p[1] .* exp.(-(X[:, 1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:, 2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]

function load_coarse(pars)
    h5open(joinpath(coarse_dir, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        wl = read(h["wavelengths"])
        S = read(h["amp"]) .+ im .* read(h["phase"])
        xs = (read(h["xrange"]) .- mean(read(h["xrange"]))) .* pars.um_per_px
        ys = (read(h["yrange"]) .- mean(read(h["yrange"]))) .* pars.um_per_px
        nx, ny = size(S, 2), size(S, 3)
        ring = falses(nx, ny)
        ring[[1, 2, nx-1, nx], :] .= true
        ring[:, [1, 2, ny-1, ny]] .= true
        for k in axes(S, 1)
            S[k, :, :] .-= mean(view(S, k, :, :)[ring])
        end
        (; wl, S, xs, ys, dA=(xs[2] - xs[1])*(ys[2] - ys[1]), P=1e6pars.Pavg)
    end
end

template(xs, ys, x0, y0, σx, σy) = [exp(-(x - x0)^2/(2σx^2) - (y - y0)^2/(2σy^2)) for x in xs, y in ys] ./ (2pi*σx*σy)

function main_excess(; io=stdout)
    pd = coarse_pardict()
    ps = sort([coarse_prefix(2, pol) for pol in coarse_pols]; by=p -> pd[p].Pavg)
    M = [load_coarse(pd[p]) for p in ps]
    xs, ys, wl, dA = M[1].xs, M[1].ys, M[1].wl, M[1].dA
    ib = findall(w -> band[1] < w < band[2], wl)
    base = (M[1].S ./ M[1].P .+ M[2].S ./ M[2].P) ./ 2
    lin = [sum(view(base, k, :, :))*dA for k in axes(base, 1)]       # rad µm²/µW
    bm(v) = mean(v[ib])
    @printf(io, "linear (22, 55 µW) summed spectrum per µW: band-mean phase %+.4f, amplitude %+.4f rad µm²/µW, amp/phase %+.3f\n",
            imag(bm(lin)), real(bm(lin)), real(bm(lin))/imag(bm(lin)))
    XY = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    corr(a, b) = real(dot(a[ib], b[ib]))/(norm(a[ib])*norm(b[ib]))
    rows = []
    res = Dict()
    for m in M[3:end]
        E = m.S ./ m.P .- base
        ph = dropdims(mean(imag.(E[ib, :, :]), dims=1), dims=1)
        g = curve_fit(gauss2, XY, vec(ph), [minimum(ph), 0, 0, 10.0, 10.0, 0.0]).param
        Tn = template(xs, ys, g[2], g[3], wn...)
        Tb = template(xs, ys, g[2], g[3], wb, wb)
        A = hcat(vec(Tn), vec(Tb), ones(length(Tn)))
        C = inv(A'A)
        n, b = zeros(ComplexF64, length(wl)), zeros(ComplexF64, length(wl))
        σn, σb = zeros(ComplexF64, length(wl)), zeros(ComplexF64, length(wl))
        for k in eachindex(wl)
            y = vec(E[k, :, :])
            c = A\y
            r = y .- A*c
            s2r, s2i = var(real.(r))*length(r)/(length(r) - 3), var(imag.(r))*length(r)/(length(r) - 3)
            n[k], b[k] = c[1], c[2]
            σn[k] = complex(sqrt(C[1, 1]*s2r), sqrt(C[1, 1]*s2i))
            σb[k] = complex(sqrt(C[2, 2]*s2r), sqrt(C[2, 2]*s2i))
        end
        # band means and their errors (noise taken as independent between wavelengths would understate it;
        # the spectral extraction correlates neighbors over ~1/cut of the range, so errors use every 20th point)
        sub = ib[1:20:end]
        bme(σ) = complex(sqrt(sum(abs2, real.(σ[sub])))/length(sub), sqrt(sum(abs2, imag.(σ[sub])))/length(sub))
        for (lab, v, σ) in (("narrow", n, σn), ("broad", b, σb))
            r = real(bm(v))/imag(bm(v))
            e = bme(σ)
            re = abs(r)*hypot(real(e)/real(bm(v)), imag(e)/imag(bm(v)))
            @printf(io, "%6.1f µW %-6s: band-mean phase %+.4f ± %.4f, amplitude %+.4f ± %.4f rad µm²/µW, amp/phase %+.3f ± %.3f, correlation with linear %.3f\n",
                    m.P, lab, imag(bm(v)), imag(e), real(bm(v)), real(e), r, re, corr(v, lin))
            push!(rows, (P=m.P, part=lab, phase=imag(bm(v)), phase_se=imag(e), amp=real(bm(v)), amp_se=real(e),
                         ratio=r, ratio_se=re, corr_linear=corr(v, lin)))
        end
        res[m.P] = (; n, b)
    end
    open(joinpath(@__DIR__, "excess_spectra.csv"), "w") do f
        println(f, "P_uW,part,phase_rad_um2_per_uW,err,amp_per_uW,err,amp_over_phase,err,corr_with_linear")
        for r in rows
            @printf(f, "%.1f,%s,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f\n", r...)
        end
    end
    fig = Figure(size=(1300, 450))
    w = wl[ib]
    sc(v) = v[ib] ./ imag(bm(v))
    for (j, (lab, f)) in enumerate((("phase", imag), ("amplitude", real)))
        ax = Axis(fig[1, j], xlabel="wavelength (nm)", ylabel="$lab ÷ band-mean phase",
                  title="+1 ps summed spectra, $lab (each normalized to its band-mean phase)")
        lines!(ax, w, f.(sc(lin)), color=:black, linewidth=2, label="linear (22, 55 µW)")
        for (P, col) in ((249.5, :orange), (359.8, :red))
            k = argmin(abs.(collect(keys(res)) .- P))
            r = res[collect(keys(res))[k]]
            lines!(ax, w, f.(sc(r.n)), color=col, label=@sprintf("narrow, %.0f µW", P))
            lines!(ax, w, f.(sc(r.b)), color=col, linestyle=:dash, label=@sprintf("broad, %.0f µW", P))
        end
        j == 2 && axislegend(ax, position=:lt, framevisible=false)
    end
    save(joinpath(@__DIR__, "excess_spectra.png"), fig)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_excess()
end
