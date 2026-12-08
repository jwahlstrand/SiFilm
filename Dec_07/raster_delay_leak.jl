# Odd, out-of-quadrature structure in the SiThinFilm_timeraster maps versus pump-probe delay.
#
# The method is the one in ../Dec_04/raster_odd_leak.jl. At a fixed delay every wavelength sees the
# same pump × probe overlap, so the background-subtracted map S(λ, X) = Δa + iΔφ is close to rank one,
# S ≈ u(λ) G(X), with the global phase chosen so that ΣG is real. Each wavelength of S is projected
# onto G, ∂xG and ∂yG, and the dipole coefficient along each axis is fitted as
#
#     D(λ) = a u(λ) + γ i u(λ) + c du/dλ + e (λ - λ̄) u(λ)        (a, γ, c, e real)
#
# γ is a mixing length (S ≈ T + iγ·∇T) and c a spectral shift of the response across the spot: for a
# Gaussian overlap of width σ the response shifts by -c/σ² nm per µm of pump position.
#
# With the chirped probe, a pump-probe delay that changes with pump position shifts the spectral
# response only where the response changes with delay. Near t = 0 the Kerr feature moves through the
# probe spectrum with delay; at +1000 fs the free-carrier response is nearly constant over tens of fs,
# so there a delay gradient gives no odd structure while a mixing γ would. The probe chirp (fs per nm)
# is measured from the shift of u(λ) between the −100…+100 fs maps.
#
# At −1000 fs there is no signal; that map is not analyzed. In the 100 fs map a few bins are empty
# (one save is left out, see process.jl); they are filled with the mean of their nonempty neighbors.
#
# Writes raster_delay_leak.png (Re G, Im G and γ·∇Re G per delay), raster_delay_summary.png
# (u(λ) and the fitted quantities versus delay) and raster_delay_leak.csv (one row per delay).

using TA, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "process.jl"))

const analyzed = [-100, -50, 0, 50, 100, 1000]
const band = (890, 950)
const σsmooth = 2.0   # µm, Gaussian smoothing applied before taking derivatives

function load_scan(pars)
    h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        (amp=read(h["amp"]), phase=read(h["phase"]), counts=read(h["counts"]),
         wl=read(h["wavelengths"]), x=read(h["xrange"]), y=read(h["yrange"]))
    end
end

# Complex map restricted to `band` (nm). Empty bins are filled with the mean of their nonempty
# neighbors, then the mean of the two outermost rings of bins is subtracted at each wavelength.
function band_map(d, band)
    ib = findall(w -> band[1] < w < band[2], d.wl)
    S = d.amp[ib,:,:] .+ im .* d.phase[ib,:,:]
    nx, ny = size(S, 2), size(S, 3)
    for I in findall(==(0), d.counts)
        nb = [J for J in CartesianIndices(d.counts)
              if sum(abs, Tuple(J - I)) == 1 && d.counts[J] > 0]
        S[:, I] .= vec(mean(S[:, nb], dims=2))
    end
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
    u = F.U[:,1]
    G = reshape(F.Vt[1,:] .* F.S[1], size(S, 2), size(S, 3))
    p = angle(sum(G))
    u .* cis(p), G .* cis(-p), F.S ./ F.S[1]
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

# Center and widths (µm) of a 2D Gaussian fitted to the real map G on axes xs, ys.
function gaussian_fit(G, xs, ys)
    XY = hcat(vec([x for x in xs, y in ys]), vec([y for x in xs, y in ys]))
    curve_fit(gauss2, XY, vec(G ./ maximum(G)), [1.0, 0, 0, 8, 8, 0]).param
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

function analyze(S, wl, Gref, dx)
    gx, gy = smoothed_gradient(Gref, dx, σsmooth)
    A = hcat(vec(Gref), vec(gx), vec(gy), ones(length(Gref)))
    C = A \ transpose(reshape(S, size(S, 1), :))
    u = C[1,:]
    du = derivative(u, wl)
    (x=dipole_fit(C[2,:], u, du, wl), y=dipole_fit(C[3,:], u, du, wl))
end

# Wavelength shift s (nm) that best maps u onto uref: maximizes the normalized overlap
# |⟨uref(λ), u(λ + s)⟩|/‖u(λ + s)‖ over λ in the window w, with u linearly interpolated.
# w ± smax must lie inside wl.
function spectral_shift(u, uref, wl, w; smax=6.0, ds=0.02)
    o = sortperm(wl)
    u, uref, wl = u[o], uref[o], wl[o]
    @assert wl[1] < w[1] - smax && w[2] + smax < wl[end]
    ib = findall(λ -> w[1] < λ < w[2], wl)
    interp(v, λ) = (j = searchsortedlast(wl, λ);
                    f = (λ - wl[j])/(wl[j+1] - wl[j]); (1 - f)*v[j] + f*v[j+1])
    ss = -smax:ds:smax
    score = map(ss) do s
        us = [interp(u, wl[i] + s) for i in ib]
        abs(sum(conj.(uref[ib]) .* us))/norm(us)
    end
    ss[argmax(score)]
end

function main()
    fig = Figure(size=(1500, 1000))
    rows = []
    us = Dict{Int,Any}()
    wl = Float64[]
    for (j, t) in enumerate(analyzed)
        pars = pardict[t]
        d = load_scan(pars)
        dx = (d.x[2] - d.x[1])*pars.um_per_px
        xs = (d.x .- mean(d.x)) .* pars.um_per_px
        ys = (d.y .- mean(d.y)) .* pars.um_per_px

        S, wl = band_map(d, band)
        u, G, sv = rank_one(S)
        Gr = real.(G) ./ maximum(real.(G))
        p = gaussian_fit(real.(G), xs, ys)
        gx, gy = smoothed_gradient(Gr, dx, σsmooth)

        # γ from Im G ≈ γ·∇Re G alone, without the spectral-shift term
        M = hcat(vec(gx), vec(gy), ones(length(Gr)))
        γ0 = M \ vec(imag.(G) ./ maximum(real.(G)))

        f = analyze(S, wl, Gr, dx)
        # u normalized to the projection of S onto Gr, so that |u| is the peak signal in rad
        us[t] =vec(reshape(S, size(S, 1), :) * vec(Gr) ./ sum(abs2, Gr))
        imG_rms = sqrt(mean(abs2, imag.(G)))/maximum(real.(G))
        push!(rows, (delay=t, sv2=sv[2], center_x=p[2], center_y=p[3], sigma_x=p[4], sigma_y=p[5],
                     peak_signal=maximum(abs, us[t]), imG_rms=imG_rms,
                     gamma0_x=γ0[1], gamma0_y=γ0[2],
                     gamma_x=f.x[1][2], gamma_x_se=f.x[2][2], gamma_y=f.y[1][2], gamma_y_se=f.y[2][2],
                     nm_per_um_x=-f.x[1][3]/p[4]^2, nm_per_um_x_se=f.x[2][3]/p[4]^2,
                     nm_per_um_y=-f.y[1][3]/p[5]^2, nm_per_um_y_se=f.y[2][3]/p[5]^2,
                     chirp_x=-f.x[1][4], chirp_y=-f.y[1][4], resid_x=f.x[3], resid_y=f.y[3]))

        s = maximum(real.(G))
        pred = (γ0[1] .* gx .+ γ0[2] .* gy)
        for (i, (A, ttl, lim)) in enumerate([(real.(G) ./ s, "Re G", 1.0), (imag.(G) ./ s, "Im G", 0.25),
                                             (pred, "γ·∇Re G", 0.25)])
            ax = Axis(fig[i, j], title="$(t) fs: $ttl", aspect=DataAspect(),
                      xlabel=i == 3 ? "x (µm)" : "", ylabel=j == 1 ? "y (µm)" : "")
            hm = heatmap!(ax, xs, ys, A, colormap=:RdBu, colorrange=(-lim, lim))
            j == length(analyzed) && Colorbar(fig[i, j+1], hm)
        end
    end
    save(joinpath(@__DIR__, "raster_delay_leak.png"), fig)

    # Probe chirp from the shift of the Kerr feature with delay, relative to 0 fs
    kerr = [-100, -50, 0, 50, 100]
    shifts = [spectral_shift(us[t], us[0], wl, (905, 935)) for t in kerr]
    fs_per_nm = 1/(hcat(ones(length(kerr)), kerr) \ shifts)[2]
    @printf("Kerr-feature shift vs delay: %s nm → %.1f fs/nm\n", string(shifts), fs_per_nm)

    for r in rows
        @printf("%5d fs  σ2/σ1 %.2f  peak %.1f mrad  center (%+.1f, %+.1f) µm  σ (%.1f, %.1f) µm  rms Im G/max %.3f\n",
                r.delay, r.sv2, 1000r.peak_signal, r.center_x, r.center_y, r.sigma_x, r.sigma_y, r.imG_rms)
        @printf("          γ·∇ only (%+.2f, %+.2f) µm   full: γ (%+.2f±%.2f, %+.2f±%.2f) µm  shift (%+.3f±%.3f, %+.3f±%.3f) nm/µm = (%+.1f, %+.1f) fs/µm  resid (%.2f, %.2f)\n",
                r.gamma0_x, r.gamma0_y, r.gamma_x, r.gamma_x_se, r.gamma_y, r.gamma_y_se,
                r.nm_per_um_x, r.nm_per_um_x_se, r.nm_per_um_y, r.nm_per_um_y_se,
                fs_per_nm*r.nm_per_um_x, fs_per_nm*r.nm_per_um_y, r.resid_x, r.resid_y)
    end

    rows = [merge(r, (fs_per_um_x=fs_per_nm*r.nm_per_um_x, fs_per_um_y=fs_per_nm*r.nm_per_um_y,
                      fs_per_nm=fs_per_nm)) for r in rows]
    open(joinpath(@__DIR__, "raster_delay_leak.csv"), "w") do io
        println(io, join(string.(keys(rows[1])), ","))
        for r in rows
            println(io, join([v isa AbstractFloat ? @sprintf("%.5g", v) : string(v) for v in values(r)], ","))
        end
    end

    fig2 = Figure(size=(1300, 800))
    cols = Makie.wong_colors()
    ax1 = Axis(fig2[1, 1], xlabel="wavelength (nm)", ylabel="Re u (mrad)", title="amplitude part of u(λ)")
    ax2 = Axis(fig2[2, 1], xlabel="wavelength (nm)", ylabel="Im u (mrad)", title="phase part of u(λ)")
    for (k, t) in enumerate(analyzed)
        lines!(ax1, wl, 1000 .* real.(us[t]), color=cols[k], label="$t fs")
        lines!(ax2, wl, 1000 .* imag.(us[t]), color=cols[k])
    end
    axislegend(ax1, position=:lb)
    dl = [r.delay for r in rows]
    pos = 1:length(dl)
    lab = (pos, string.(dl))
    ax3 = Axis(fig2[1, 2], xticks=lab, xlabel="delay (fs)", ylabel="γ (µm)", title="mixing length γ (full fit)")
    errorbars!(ax3, pos .- 0.08, [r.gamma_x for r in rows], [r.gamma_x_se for r in rows], color=cols[1])
    scatter!(ax3, pos .- 0.08, [r.gamma_x for r in rows], color=cols[1], label="x")
    errorbars!(ax3, pos .+ 0.08, [r.gamma_y for r in rows], [r.gamma_y_se for r in rows], color=cols[2])
    scatter!(ax3, pos .+ 0.08, [r.gamma_y for r in rows], color=cols[2], label="y")
    scatter!(ax3, pos .- 0.08, [r.gamma0_x for r in rows], color=cols[1], marker=:circle, strokewidth=1,
             strokecolor=cols[1], label="x, γ·∇ only")
    scatter!(ax3, pos .+ 0.08, [r.gamma0_y for r in rows], color=cols[2], marker=:circle, strokewidth=1,
             strokecolor=cols[2], label="y, γ·∇ only")
    hlines!(ax3, 0, color=:gray)
    axislegend(ax3, position=:lt)
    ax4 = Axis(fig2[2, 2], xticks=lab, xlabel="delay (fs)", ylabel="fs/µm",
               title=@sprintf("delay gradient (%.1f fs/nm)", fs_per_nm))
    for (o, key, se, c, l) in ((-0.08, :fs_per_um_x, :nm_per_um_x_se, cols[1], "x"),
                               (0.08, :fs_per_um_y, :nm_per_um_y_se, cols[2], "y"))
        v = [r[key] for r in rows]
        e = [fs_per_nm*r[se] for r in rows]
        errorbars!(ax4, pos .+ o, v, e, color=c)
        scatter!(ax4, pos .+ o, v, color=c, label=l)
    end
    hlines!(ax4, 0, color=:gray)
    axislegend(ax4, position=:rt)
    ax5 = Axis(fig2[1, 3], xticks=lab, xlabel="delay (fs)", ylabel="µm", title="overlap center")
    scatter!(ax5, pos, [r.center_x for r in rows], color=cols[1], label="x")
    scatter!(ax5, pos, [r.center_y for r in rows], color=cols[2], label="y")
    axislegend(ax5)
    ax6 = Axis(fig2[2, 3], xticks=lab, xlabel="delay (fs)", ylabel="", title="rms Im G / max Re G")
    scatter!(ax6, pos, [r.imG_rms for r in rows], color=cols[3])
    ylims!(ax6, 0, nothing)
    save(joinpath(@__DIR__, "raster_delay_summary.png"), fig2)
    rows
end

main()
