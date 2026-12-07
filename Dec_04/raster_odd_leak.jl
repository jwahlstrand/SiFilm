# Odd, out-of-quadrature structure in the SiThinFilm_rotation4 raster maps (par/perp × 10°, 20°, 30°).
#
# At a fixed delay every wavelength sees the same pump × probe overlap, so the background-subtracted
# map S(λ, X) = Δa + iΔφ is close to rank one: S ≈ u(λ) G(X). The leading singular pair gives the
# spectrum u and the spatial factor G, with the global phase chosen so that ΣG is real. A real G is
# the ideal case; the odd part of Im G is the derivative-shaped leak S ≈ T + iγ·∇T between amplitude
# and phase.
#
# Odd structure can also come from a response that shifts in wavelength across the spot (with the
# chirped probe, a pump-probe delay that varies with position). To separate the two, each wavelength
# of S is projected onto G, ∂xG and ∂yG, and the dipole coefficient D(λ) along each axis is fitted as
#
#     D(λ) = a u(λ) + γ i u(λ) + c du/dλ + e (λ - λ̄) u(λ)        (a, γ, c, e real)
#
# a is a registration shift, γ the mixing length, c a spectral shift and e a spatial chirp of the
# probe. For a Gaussian overlap of width σ the response shifts by -c/σ² nm per µm of pump position,
# and the probe centroid moves by -e µm per nm of probe wavelength.
#
# A pump steered by a mirror that rotates about an axis a distance r from the beam has its path
# changed by r cos θᵢ·Δx/f (tilt in the plane of incidence) or r·Δy/f (out of it) when its focus moves
# behind a lens of focal length f. For this setup that is about 1.1 fs/µm in x (horizontal) and
# 1.3 fs/µm in y; a pulse-front tilt of either beam at the focus adds to it. The fitted delay gradient
# is c/σ² converted with the probe chirp.
#
# The pump camera images both beams. spot-sweeper puts the bin-grid origin at the probe spot's center
# and returns the pump there, closed-loop on the camera, at the end of each set. `positions` compares,
# in camera coordinates, the probe centroid (first and last probe images of each scan), the peak of the
# signal (the Gaussian center of Re G), and the pump position at the start of each set (the first
# pump-on images of raster file 0).
#
# Writes raster_odd_leak.png (Re G, Im G and the fitted γ·∇Re G for each scan),
# raster_odd_leak.csv (one row per scan and band) and raster_positions.csv (one row per scan).

using TA, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "process.jl"))

const scans = [("par",10), ("par",20), ("par",30), ("perp",10), ("perp",20), ("perp",30)]
const bands = [(895, 945), (900, 915), (915, 928), (928, 942)]
const σsmooth = 2.0   # µm, Gaussian smoothing applied before taking derivatives
const GDD = 8666.0    # fs², probe chirp from the Nov 19 time-scan model

function load_scan(pars)
    h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        (amp=read(h["amp"]), phase=read(h["phase"]), counts=read(h["counts"]),
         wl=read(h["wavelengths"]), x=read(h["xrange"]), y=read(h["yrange"]))
    end
end

# Complex map restricted to `band` (nm), with the mean of the two outermost rings of bins
# subtracted at each wavelength.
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

function analyze(d, band, Gref, dx)
    S, wl = band_map(d, band)
    gx, gy = smoothed_gradient(Gref, dx, σsmooth)
    A = hcat(vec(Gref), vec(gx), vec(gy), ones(length(Gref)))
    C = A \ transpose(reshape(S, size(S, 1), :))
    u = C[1,:]
    du = similar(u)
    n = length(u)
    for i in 1:n
        lo, hi = max(i-1, 1), min(i+1, n)
        du[i] = (u[hi] - u[lo])/(wl[hi] - wl[lo])
    end
    (x=dipole_fit(C[2,:], u, du, wl), y=dipole_fit(C[3,:], u, du, wl))
end

function main()
    results = []
    fig = Figure(size=(1500, 1000))
    dtdλ = GDD*2π*299.792458/930.0^2   # fs per nm of probe wavelength near 930 nm
    for (j, k) in enumerate(scans)
        pars = pardict[k]
        d = load_scan(pars)
        dx = (d.x[2] - d.x[1])*pars.um_per_px
        xs = (d.x .- mean(d.x)) .* pars.um_per_px
        ys = (d.y .- mean(d.y)) .* pars.um_per_px

        S, _ = band_map(d, bands[1])
        u, G, sv = rank_one(S)
        Gr = real.(G) ./ maximum(real.(G))
        p = gaussian_fit(real.(G), xs, ys)
        gx, gy = smoothed_gradient(Gr, dx, σsmooth)

        # γ from Im G ≈ γ·∇Re G alone, without the spectral-shift term
        M = hcat(vec(gx), vec(gy), ones(length(Gr)))
        γ0 = M \ vec(imag.(G) ./ maximum(real.(G)))

        @printf("%-4s %2d°  σ2/σ1 = %.2f  center (%+.1f, %+.1f) µm  σ = (%.1f, %.1f) µm  γ·∇ only: γ = (%+.2f, %+.2f) µm\n",
                k..., sv[2], p[2], p[3], p[4], p[5], γ0[1], γ0[2])
        for band in bands
            f = analyze(d, band, Gr, dx)
            row = (pol=k[1], angle=k[2], band_lo=band[1], band_hi=band[2],
                   center_x=p[2], center_y=p[3], sigma_x=p[4], sigma_y=p[5],
                   shift_x=f.x[1][1], gamma_x=f.x[1][2], gamma_x_se=f.x[2][2], c_x=f.x[1][3], resid_x=f.x[3],
                   shift_y=f.y[1][1], gamma_y=f.y[1][2], gamma_y_se=f.y[2][2], c_y=f.y[1][3], resid_y=f.y[3],
                   leak_peak_x=f.x[1][2]/(p[4]*sqrt(exp(1))), leak_peak_y=f.y[1][2]/(p[5]*sqrt(exp(1))),
                   nm_per_um_x=-f.x[1][3]/p[4]^2, nm_per_um_y=-f.y[1][3]/p[5]^2,
                   fs_per_um_x=-dtdλ*f.x[1][3]/p[4]^2, fs_per_um_y=-dtdλ*f.y[1][3]/p[5]^2,
                   chirp_x=-f.x[1][4], chirp_x_se=f.x[2][4], chirp_y=-f.y[1][4], chirp_y_se=f.y[2][4])
            push!(results, row)
            @printf("    %d–%d nm  γ = (%+.2f±%.2f, %+.2f±%.2f) µm  peak leak (%.1f%%, %.1f%%)  shift (%.3f, %.3f) nm/µm = (%.1f, %.1f) fs/µm  spatial chirp (%+.3f±%.3f, %+.3f±%.3f) µm/nm  resid (%.2f, %.2f)\n",
                    band..., row.gamma_x, row.gamma_x_se, row.gamma_y, row.gamma_y_se,
                    100row.leak_peak_x, 100row.leak_peak_y, row.nm_per_um_x, row.nm_per_um_y,
                    row.fs_per_um_x, row.fs_per_um_y, row.chirp_x, row.chirp_x_se, row.chirp_y, row.chirp_y_se,
                    row.resid_x, row.resid_y)
        end

        s = maximum(real.(G))
        pred = (γ0[1] .* gx .+ γ0[2] .* gy)
        for (i, (A, t, lim)) in enumerate([(real.(G) ./ s, "Re G", 1.0), (imag.(G) ./ s, "Im G", 0.25),
                                          (pred, "γ·∇Re G", 0.25)])
            ax = Axis(fig[i, j], title="$(k[1]) $(k[2])°: $t", aspect=DataAspect(),
                      xlabel=i == 3 ? "x (µm)" : "", ylabel=j == 1 ? "y (µm)" : "")
            hm = heatmap!(ax, xs, ys, A, colormap=:RdBu, colorrange=(-lim, lim))
            j == length(scans) && Colorbar(fig[i, j+1], hm)
        end
    end
    save(joinpath(@__DIR__, "raster_odd_leak.png"), fig)

    open(joinpath(@__DIR__, "raster_odd_leak.csv"), "w") do io
        println(io, join(string.(keys(results[1])), ","))
        for r in results
            println(io, join([v isa AbstractFloat ? @sprintf("%.5g", v) : string(v) for v in values(r)], ","))
        end
    end
    results
end

function image_centroid(A; threshold=0.3)
    B = Float64.(A)
    B .-= median(B)
    B[B .< threshold*maximum(B)] .= 0
    s = sum(B)
    sum(B .* (1:size(B, 1)))/s, sum(B .* (1:size(B, 2))')/s
end

# Pump-on centroids (camera px) of the frames in a spot file.
function pump_centroids(fname)
    rp = TA.pump_on_spots(TA.read_raw_spot(joinpath(@__DIR__, fname)))
    TA.pump_spot_centroids(rp)
end

function positions(results; nstart=12)
    rows = []
    println("\nPositions on the pump camera (px; µm with um_per_px)")
    for k in scans
        pars = pardict[k]
        d = load_scan(pars)
        r = only(filter(r -> (r.pol, r.angle) == k && (r.band_lo, r.band_hi) == bands[1], results))
        grid_center = (mean(d.x), mean(d.y))
        peak = grid_center .+ (r.center_x, r.center_y) ./ pars.um_per_px
        pf, pl = h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_info.h5")) do h
            image_centroid(read(h["probeimage_first"])), image_centroid(read(h["probeimage_last"]))
        end
        probe = (pf .+ pl) ./ 2
        cx, cy = pump_centroids("$(pars.prefix)0_spot.h5")
        park = (mean(cx[1:nstart]), mean(cy[1:nstart]))
        row = (pol=k[1], angle=k[2], probe_first_x=pf[1], probe_first_y=pf[2],
               probe_last_x=pl[1], probe_last_y=pl[2], peak_x=peak[1], peak_y=peak[2],
               peak_minus_probe_x_um=(peak[1] - probe[1])*pars.um_per_px,
               peak_minus_probe_y_um=(peak[2] - probe[2])*pars.um_per_px,
               pump_start_x=park[1], pump_start_y=park[2],
               pump_start_minus_peak_x_um=(park[1] - peak[1])*pars.um_per_px,
               pump_start_minus_peak_y_um=(park[2] - peak[2])*pars.um_per_px)
        push!(rows, row)
        @printf("%-4s %2d°  probe (%.1f, %.1f) → (%.1f, %.1f)  signal peak (%.1f, %.1f)  peak − probe (%+.1f, %+.1f) µm  pump at start (%.1f, %.1f), − peak (%+.1f, %+.1f) µm\n",
                k..., pf..., pl..., peak..., row.peak_minus_probe_x_um, row.peak_minus_probe_y_um,
                park..., row.pump_start_minus_peak_x_um, row.pump_start_minus_peak_y_um)
    end
    open(joinpath(@__DIR__, "raster_positions.csv"), "w") do io
        println(io, join(string.(keys(rows[1])), ","))
        for r in rows
            println(io, join([v isa AbstractFloat ? @sprintf("%.5g", v) : string(v) for v in values(r)], ","))
        end
    end
    rows
end

positions(main())
