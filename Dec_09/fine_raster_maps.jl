# Maps of the Dec 9 fine rasters: SiThinFilm_fine_raster2 (0 fs) and SiThinFilm_fine_raster3 (+1 ps),
# 309.5°, parallel, 60.3 µW (camera), 20 × 20 bins over ±42 µm.
#
# For each map:
# - Overlap and mixing, by the method of ../Dec_07/raster_delay_leak.jl. The background-subtracted
#   map S(λ, X) = Δa + iΔφ over `band` is close to rank one, S ≈ u(λ) G(X), with ΣG real. A 2D
#   Gaussian fitted to Re G gives the overlap center and widths. Each wavelength is projected onto G
#   and its smoothed gradient, and the dipole coefficient along each axis is fitted as
#   D(λ) = a u + γ i u + c du/dλ + e (λ − λ̄) u. γ is a mixing length (S ≈ T + iγ·∇T). −c/σ² is the
#   spectral shift of the response per µm of pump position; `fs_per_nm` converts it to a delay
#   gradient.
# - Summed signal, as in ../Dec_08/raster_carriers.jl: the band-mean phase and amplitude summed over
#   bins within `rsum` of the signal peak, with the mean of the bins beyond `rbg` as the baseline.
# - Delay, from the time scan SiThinFilm_timescan1 taken just before: the peak spectrum u (S
#   projected onto Re G) is compared with the time-scan spectra, linearly interpolated in delay, with
#   a free real scale, over `sband` (the time-scan spectra are noisy below 900 nm). The delay of the
#   best match is printed with its misfit.
#
# Writes fine_raster_maps.png (Re G, Im G, γ·∇Re G), fine_raster_spectra.png (u against the matched
# time-scan spectrum) and fine_raster_maps.csv.

using TA, SpectralInterferometry, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "process.jl"))

const rasters = ["SiThinFilm_fine_raster2" => 0, "SiThinFilm_fine_raster3" => 1000]   # nominal delay, fs
const band = (890, 950)    # nm, rank-one and dipole fits (as on Dec 7)
const sband = (900, 950)   # nm, summed signal (as on Dec 8)
const rbg = 40.0           # µm
const rsum = 40.0          # µm
const σsmooth = 2.0        # µm, Gaussian smoothing before taking derivatives
const fs_per_nm = 22.8     # probe chirp measured from the Dec 7 time rasters
const tscan = "SiThinFilm_timescan1"
const tbg = -750.0         # time-scan steps at or before this delay are the background

function load_scan(pars)
    h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        d = (amp=read(h["amp"]), phase=read(h["phase"]), counts=read(h["counts"]),
             wl=read(h["wavelengths"]), x=read(h["xrange"]), y=read(h["yrange"]))
        any(==(0), d.counts) && error("$(pars.prefix) has empty bins")
        # positions in µm from the grid center
        merge(d, (xs=(d.x .- mean(d.x)) .* pars.um_per_px, ys=(d.y .- mean(d.y)) .* pars.um_per_px))
    end
end

# Complex map restricted to `band` (nm), minus the mean of the two outermost rings of bins at each
# wavelength.
function band_map(d, band)
    ib = findall(w -> band[1] < w < band[2], d.wl)
    S = d.amp[ib,:,:] .+ im .* d.phase[ib,:,:]
    nx, ny = size(S, 2), size(S, 3)
    ring = falses(nx, ny)
    ring[[1,2,nx-1,nx],:] .= true
    ring[:,[1,2,ny-1,ny]] .= true
    for i in axes(S, 1)
        S[i,:,:] .-= mean(view(S, i, :, :)[ring])
    end
    S, d.wl[ib]
end

# Spectrum u and spatial factor G of the leading singular pair, with ΣG real and positive.
function rank_one(S)
    F = svd(reshape(S, size(S, 1), :))
    G = reshape(F.Vt[1,:] .* F.S[1], size(S, 2), size(S, 3))
    p = angle(sum(G))
    F.U[:,1] .* cis(p), G .* cis(-p), F.S ./ F.S[1]
end

function smooth_along(A, σ, dim)
    h = ceil(Int, 4σ)
    k = [exp(-j^2/(2σ^2)) for j in -h:h]
    k ./= sum(k)
    n = size(A, dim)
    out = zero(A)
    for I in CartesianIndices(A), (m, j) in enumerate(-h:h)
        t = Tuple(I)
        out[I] += k[m]*A[Base.setindex(t, clamp(t[dim] + j, 1, n), dim)...]
    end
    out
end

# Gradient of the 2D map A (spacing dx) after Gaussian smoothing with standard deviation σ (µm);
# central differences, one-sided at the edges.
function smoothed_gradient(A, dx, σ)
    B = smooth_along(smooth_along(A, σ/dx, 1), σ/dx, 2)
    ntuple(2) do dim
        n = size(B, dim)
        D = similar(B)
        for I in CartesianIndices(B)
            t = Tuple(I)
            lo, hi = max(t[dim] - 1, 1), min(t[dim] + 1, n)
            D[I] = (B[Base.setindex(t, hi, dim)...] - B[Base.setindex(t, lo, dim)...])/((hi - lo)*dx)
        end
        D
    end
end

gauss2(X, p) = p[1] .* exp.(-(X[:,1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:,2] .- p[3]).^2 ./ (2p[5]^2)) .+ p[6]

# 2D Gaussian (amplitude, x0, y0, σx, σy, offset) fitted to the map G on axes xs, ys, with standard
# errors.
function gaussian_fit(G, xs, ys)
    XY = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    fit = curve_fit(gauss2, XY, vec(G), [maximum(G), 0, 0, 8, 8, 0])
    p = fit.param
    p[4:5] .= abs.(p[4:5])
    p, stderror(fit)
end

# Fit D = a u + γ iu + c du/dλ + e (λ - λ̄) u (a, γ, c, e real); returns coefficients, standard
# errors and the rms misfit as a fraction of the rms of D.
function dipole_fit(D, u, du, wl)
    cols = (u, im .* u, du, (wl .- mean(wl)) .* u)
    B = vcat(hcat((real.(v) for v in cols)...), hcat((imag.(v) for v in cols)...))
    y = vcat(real.(D), imag.(D))
    c = B \ y
    r = y - B*c
    se = sqrt.(diag(sum(abs2, r)/(length(y) - length(cols)) * inv(B'B)))
    c, se, norm(r)/norm(y)
end

function derivative(u, wl)
    n = length(u)
    map(1:n) do i
        lo, hi = max(i-1, 1), min(i+1, n)
        (u[hi] - u[lo])/(wl[hi] - wl[lo])
    end
end

function dipole(S, wl, Gref, dx)
    gx, gy = smoothed_gradient(Gref, dx, σsmooth)
    A = hcat(vec(Gref), vec(gx), vec(gy), ones(length(Gref)))
    C = A \ transpose(reshape(S, size(S, 1), :))
    u = C[1,:]
    du = derivative(u, wl)
    (x=dipole_fit(C[2,:], u, du, wl), y=dipole_fit(C[3,:], u, du, wl))
end

# Band-mean phase and amplitude summed over the bins within rsum of the peak (rad µm², µm²), minus
# the mean of the bins beyond rbg; errors from the scatter of the baseline bins.
function summed_signal(d)
    ib = findall(w -> sband[1] < w < sband[2], d.wl)
    ph = dropdims(mean(d.phase[ib,:,:], dims=1), dims=1)
    am = dropdims(mean(d.amp[ib,:,:], dims=1), dims=1)
    dA = (d.xs[2] - d.xs[1])*(d.ys[2] - d.ys[1])
    i0 = argmax(abs.(ph))
    r = [hypot(x - d.xs[i0[1]], y - d.ys[i0[2]]) for x in d.xs, y in d.ys]
    bg, sm = r .> rbg, r .<= rsum
    nb, ns = count(bg), count(sm)
    σsum(v) = std(v[bg])*sqrt(ns + ns^2/nb)*dA
    (Φ=sum(ph[sm] .- mean(ph[bg]))*dA, σΦ=σsum(ph), A=sum(am[sm] .- mean(am[bg]))*dA, σA=σsum(am),
     nbg=nb, baseline=mean(ph[bg]))
end

# Time-scan phase and amplitude spectra per step (wavelength × delay), minus the mean of the steps
# at t ≤ tbg, on the extraction's wavelength grid (sorted).
function timescan_spectra()
    t = h5open(f -> read(f["time"]), joinpath(@__DIR__, tscan * "_pp.h5"))
    wls, _ = TA.load_raw_binned1(tscan * "_step_0_avg_0", @__DIR__)
    interp = SpectralInterferometry.Interpolator(wls, zero(wls))
    ext = SpectralInterferometry.PhaseExtractor(length(wls), 80, 240, 1600;
                                                 use_supergauss=true, use_window=true, downsample=false)
    wlo = TA.wavelength_range(TA.linear_omega_range(wls, 1600))
    T = zeros(ComplexF64, length(wlo), length(t))
    for k in eachindex(t)
        _, b = TA.load_raw_binned1(tscan * "_step_$(k-1)_avg_0", @__DIR__)
        fon, foff = TA.calc_on_off(b, 1)
        qon = TA.phase_extract(ext, TA.lambda2omega(fon, interp))
        qoff = TA.phase_extract(ext, TA.lambda2omega(foff, interp))
        T[:, k] = vec(mean((abs.(qon) .- abs.(qoff)) ./ abs.(qoff) .+ im .* TA.W.(angle.(qon) .- angle.(qoff)), dims=2))
    end
    T .-= mean(T[:, t .<= tbg], dims=2)
    o = sortperm(wlo)
    (t=t, wl=wlo[o], T=T[o, :])
end

lininterp(x, y, xq) = (j = clamp(searchsortedlast(x, xq), 1, length(x) - 1);
                       f = (xq - x[j])/(x[j+1] - x[j]); (1 - f)*y[j] + f*y[j+1])

# Delay (fs) at which the time-scan spectrum, interpolated linearly between steps and scaled by a
# real factor, best matches u on the wavelengths wl; returns (delay, misfit, scale, matched spectrum).
function match_delay(ts, u, wl; step=1.0)
    T = [lininterp(ts.wl, view(ts.T, :, k), w) for w in wl, k in eachindex(ts.t)]
    best = (t=NaN, misfit=Inf, scale=NaN, spec=u)
    for tq in first(ts.t):step:last(ts.t)
        k = min(searchsortedlast(ts.t, tq), length(ts.t) - 1)
        f = (tq - ts.t[k])/(ts.t[k+1] - ts.t[k])
        Tq = (1 - f)*T[:, k] + f*T[:, k+1]
        c = real(dot(Tq, u))/sum(abs2, Tq)
        m = norm(u - c*Tq)/norm(u)
        m < best.misfit && (best = (t=tq, misfit=m, scale=c, spec=c*Tq))
    end
    best
end

function main()
    ts = timescan_spectra()
    rows = []
    fig = Figure(size=(900, 1100))
    fig2 = Figure(size=(1100, 450))
    for (j, (prefix, tnom)) in enumerate(rasters)
        pars = pardict[prefix]
        d = load_scan(pars)
        dx = d.xs[2] - d.xs[1]
        S, wl = band_map(d, band)
        _, G, sv = rank_one(S)
        # Re G of the 0 fs map is positive and of the +1 ps map negative in phase; normalize by the
        # extreme so that the Gaussian fit and the gradients refer to a positive peak.
        s = real.(G)[argmax(abs.(real.(G)))]
        Gr = real.(G) ./ s
        p, pse = gaussian_fit(Gr, d.xs, d.ys)
        gx, gy = smoothed_gradient(Gr, dx, σsmooth)
        γ0 = hcat(vec(gx), vec(gy), ones(length(Gr))) \ vec(imag.(G) ./ s)
        f = dipole(S, wl, Gr, dx)
        u = vec(reshape(S, size(S, 1), :) * vec(Gr) ./ sum(abs2, Gr))   # peak spectrum, rad
        im_ = findall(w -> sband[1] < w < sband[2], wl)
        m = match_delay(ts, u[im_], wl[im_])
        Σ = summed_signal(d)
        push!(rows, (prefix=prefix, delay_nominal=tnom, delay_matched=m.t, match_misfit=m.misfit,
                     match_scale=m.scale, counts_min=minimum(d.counts), counts_median=median(d.counts),
                     sv2=sv[2], peak_phase_mrad=1e3imag(u[argmax(abs.(imag.(u)))]),
                     center_x=p[2], center_y=p[3], sigma_x=p[4], sigma_x_se=pse[4], sigma_y=p[5], sigma_y_se=pse[5],
                     imG_rms=sqrt(mean(abs2, imag.(G)))/abs(s), gamma0_x=γ0[1], gamma0_y=γ0[2],
                     gamma_x=f.x[1][2], gamma_x_se=f.x[2][2], gamma_y=f.y[1][2], gamma_y_se=f.y[2][2],
                     fs_per_um_x=-fs_per_nm*f.x[1][3]/p[4]^2, fs_per_um_x_se=fs_per_nm*f.x[2][3]/p[4]^2,
                     fs_per_um_y=-fs_per_nm*f.y[1][3]/p[5]^2, fs_per_um_y_se=fs_per_nm*f.y[2][3]/p[5]^2,
                     resid_x=f.x[3], resid_y=f.y[3],
                     sum_phase=Σ.Φ, sum_phase_se=Σ.σΦ, sum_amp=Σ.A, sum_amp_se=Σ.σA, baseline_mrad=1e3Σ.baseline,
                     nbg=Σ.nbg, P_uW=1e6pars.Pavg))

        pred = γ0[1] .* gx .+ γ0[2] .* gy
        for (i, (A, ttl, lim)) in enumerate([(Gr, "Re G", 1.0), (imag.(G) ./ s, "Im G", 0.25), (pred, "γ·∇Re G", 0.25)])
            ax = Axis(fig[i, j], title="$(tnom) fs: $ttl", aspect=DataAspect(),
                      xlabel=i == 3 ? "pump x (µm)" : "", ylabel=j == 1 ? "pump y (µm)" : "")
            hm = heatmap!(ax, d.xs, d.ys, A, colormap=:RdBu, colorrange=(-lim, lim))
            j == length(rasters) && Colorbar(fig[i, j+1], hm)
        end
        ax = Axis(fig2[1, j], xlabel="wavelength (nm)", ylabel="mrad",
                  title=@sprintf("%d fs raster vs. time scan at %+.0f fs (×%.2f)", tnom, m.t, m.scale))
        lines!(ax, wl, 1e3 .* imag.(u), color=:black, label="raster phase")
        lines!(ax, wl, 1e3 .* real.(u), color=:gray, label="raster amplitude")
        lines!(ax, wl[im_], 1e3 .* imag.(m.spec), color=:red, linestyle=:dash, label="time scan")
        lines!(ax, wl[im_], 1e3 .* real.(m.spec), color=:red, linestyle=:dash)
        j == 1 && axislegend(ax, position=:lb, framevisible=false)
    end
    save(joinpath(@__DIR__, "fine_raster_maps.png"), fig)
    save(joinpath(@__DIR__, "fine_raster_spectra.png"), fig2)

    for r in rows
        @printf("%s (nominal %d fs, %.1f µW): counts min %d, median %.0f; σ2/σ1 %.3f\n",
                r.prefix, r.delay_nominal, r.P_uW, r.counts_min, r.counts_median, r.sv2)
        @printf("  time-scan match: %+.0f fs (misfit %.3f, scale %.3f)\n", r.delay_matched, r.match_misfit, r.match_scale)
        @printf("  peak phase %.2f mrad; center (%+.2f, %+.2f) µm; σ (%.2f ± %.2f, %.2f ± %.2f) µm; rms Im G/max %.3f\n",
                r.peak_phase_mrad, r.center_x, r.center_y, r.sigma_x, r.sigma_x_se, r.sigma_y, r.sigma_y_se, r.imG_rms)
        @printf("  γ·∇ only (%+.2f, %+.2f) µm; full: γ (%+.2f ± %.2f, %+.2f ± %.2f) µm, delay gradient (%+.2f ± %.2f, %+.2f ± %.2f) fs/µm, resid (%.2f, %.2f)\n",
                r.gamma0_x, r.gamma0_y, r.gamma_x, r.gamma_x_se, r.gamma_y, r.gamma_y_se,
                r.fs_per_um_x, r.fs_per_um_x_se, r.fs_per_um_y, r.fs_per_um_y_se, r.resid_x, r.resid_y)
        @printf("  Σphase %.3f ± %.3f rad µm² (%.4f per µW), Σamp %.3f ± %.3f µm², baseline %+.3f mrad (%d bins)\n",
                r.sum_phase, r.sum_phase_se, r.sum_phase/r.P_uW, r.sum_amp, r.sum_amp_se, r.baseline_mrad, r.nbg)
    end
    open(joinpath(@__DIR__, "fine_raster_maps.csv"), "w") do io
        println(io, join(string.(keys(rows[1])), ","))
        for r in rows
            println(io, join([v isa AbstractFloat ? @sprintf("%.5g", v) : string(v) for v in values(r)], ","))
        end
    end
    rows
end

main()
