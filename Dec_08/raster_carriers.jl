# Free-carrier signal at +1 ps for parallel (raster2) and perpendicular (raster3) pump polarization.
#
# Summing the raster map over pump positions gives the response integrated over the pump spot,
# ∫ S(X) d²X, which does not depend on where the pump was parked or on the overlap width. For carriers
# made by one-photon absorption it is proportional to pulse energy; for two-photon carriers to
# ∫ I² dt d²r, which for the same pump spot and pulse is proportional to energy squared.
#
# The baseline at each wavelength is the mean over bins more than `rbg` from the signal peak; the sum
# is taken over bins within `rsum`, where it has converged (see the radial table printed below).
# Noise is estimated from the scatter of the baseline bins.
#
# raster1 is not used: the pump polarizer moved during it and the power was ~400 µW at its end.
#
# Writes raster_carriers.png and raster_carriers.csv.

using TA, HDF5, Statistics, LinearAlgebra, Printf, LsqFit, CairoMakie

include(joinpath(@__DIR__, "process.jl"))

const scans = ["SiThinFilm_raster2" => "par", "SiThinFilm_raster3" => "perp"]
const band = (900, 950)   # nm
const rbg = 40.0          # µm
const rsum = 40.0         # µm

function load_scan(pars)
    h5open(joinpath(@__DIR__, "$(pars.prefix)_$(pars.nxbins)_huge.h5")) do h
        (amp=read(h["amp"]), phase=read(h["phase"]), counts=read(h["counts"]), wl=read(h["wavelengths"]),
         x=read(h["xrange"]) .* pars.um_per_px, y=read(h["yrange"]) .* pars.um_per_px)
    end
end

gauss2(X, p) = p[1] .* exp.(-(X[:,1] .- p[2]).^2 ./ (2p[4]^2) .- (X[:,2] .- p[3]).^2 ./ (2p[5]^2))

function analyze(pars)
    d = load_scan(pars)
    ib = findall(w -> band[1] < w < band[2], d.wl)
    dA = (d.x[2] - d.x[1])*(d.y[2] - d.y[1])
    ph = dropdims(mean(d.phase[ib,:,:], dims=1), dims=1)
    am = dropdims(mean(d.amp[ib,:,:], dims=1), dims=1)
    i0 = argmin(ph)
    xc, yc = d.x[i0[1]], d.y[i0[2]]
    r = [hypot(x - xc, y - yc) for x in d.x, y in d.y]
    bgmask, summask = r .> rbg, r .<= rsum
    bgph, bgam = mean(ph[bgmask]), mean(am[bgmask])
    nb, ns = count(bgmask), count(summask)
    # white noise in the summed bins plus the error of the subtracted baseline
    σsum(v) = std(v[bgmask]) * sqrt(ns + ns^2/nb) * dA
    Φ = sum(ph[summask] .- bgph)*dA
    A = sum(am[summask] .- bgam)*dA
    # spectrum of the sum, full band
    S = d.amp .+ im .* d.phase
    Sbg = [mean(view(S, k, :, :)[bgmask]) for k in axes(S, 1)]
    spec = [sum(view(S, k, :, :)[summask] .- Sbg[k])*dA for k in axes(S, 1)]
    radial = [(R, sum((ph .- bgph)[r .<= R])*dA) for R in 5:5:50]
    XY = hcat(vec([x for x in d.x, y in d.y]), vec([y for x in d.x, y in d.y]))
    fit = curve_fit(gauss2, XY, vec(-(ph .- bgph)), [-ph[i0], xc, yc, 10.0, 10.0])
    (; d, ph=ph .- bgph, Φ, σΦ=σsum(ph), A, σA=σsum(am), spec, radial, gauss=fit.param,
       gauss_se=stderror(fit), xc, yc)
end

R = Dict(p => analyze(pardict[p]) for (p, _) in scans)
P = Dict(p => pardict[p].Pavg*1e6 for (p, _) in scans)   # µW

for (p, pol) in scans
    a = R[p]
    @printf("%s (%s, %.0f µW): Σphase = %.3f ± %.3f rad µm², Σamp = %.3f ± %.3f µm²\n",
            p, pol, P[p], a.Φ, a.σΦ, a.A, a.σA)
    g, s = a.gauss, a.gauss_se
    @printf("   Gaussian: peak %.2f mrad at (%.1f, %.1f) µm, σx = %.2f ± %.2f, σy = %.2f ± %.2f µm\n",
            -1e3g[1], g[2], g[3], abs(g[4]), s[4], abs(g[5]), s[5])
    println("   radial Σphase: ", join([@sprintf("%d:%.2f", r_, v) for (r_, v) in a.radial], " "))
end

par, perp = R[first(scans[1])], R[first(scans[2])]
Ppar, Pperp = P[first(scans[1])], P[first(scans[2])]
ρ = perp.Φ/par.Φ
σρ = ρ*hypot(perp.σΦ/perp.Φ, par.σΦ/par.Φ)
pr = Pperp/Ppar
@printf("\nperp/par summed phase: %.3f ± %.3f (power ratio %.3f)\n", ρ, σρ, pr)
@printf("  normalized by P:  %.3f ± %.3f\n", ρ/pr, σρ/pr)
@printf("  normalized by P²: %.3f ± %.3f\n", ρ/pr^2, σρ/pr^2)
@printf("perp/par peak (Gaussian fit): %.3f; overlap area σxσy: %.3f\n", perp.gauss[1]/par.gauss[1],
        abs(perp.gauss[4]*perp.gauss[5]/(par.gauss[4]*par.gauss[5])))

open(joinpath(@__DIR__, "raster_carriers.csv"), "w") do io
    println(io, "prefix,pol,P_uW,sum_phase_rad_um2,err,sum_amp_um2,err,peak_mrad,x0_um,y0_um,sigx_um,sigy_um")
    for (p, pol) in scans
        a = R[p]; g = a.gauss
        @printf(io, "%s,%s,%.1f,%.4f,%.4f,%.4f,%.4f,%.3f,%.2f,%.2f,%.2f,%.2f\n", p, pol, P[p], a.Φ, a.σΦ,
                a.A, a.σA, -1e3g[1], g[2], g[3], abs(g[4]), abs(g[5]))
    end
end

fig = Figure(size=(1100, 750))
lim = maximum(abs, par.ph)*1e3
for (k, (p, pol)) in enumerate(scans)
    a = R[p]
    ax = Axis(fig[1, k], title="$(pol), $(P[p]) µW: phase $(band[1])–$(band[2]) nm (mrad)",
              xlabel="pump x (µm)", ylabel="pump y (µm)", aspect=DataAspect())
    hm = heatmap!(ax, a.d.x, a.d.y, 1e3 .* a.ph, colormap=:RdBu, colorrange=(-lim, lim))
    k == 2 && Colorbar(fig[1, 3], hm)
end
ax = Axis(fig[1, 4], title="cumulative Σ phase", xlabel="radius (µm)", ylabel="rad µm² / µW")
for (p, pol) in scans
    rr = R[p].radial
    scatterlines!(ax, first.(rr), last.(rr) ./ P[p], label=pol)
end
axislegend(ax, position=:rt)
wl = par.d.wl
w = findall(x -> 885 < x < 965, wl)
ax1 = Axis(fig[2, 1:2], title="Σ over pump positions, per µW", xlabel="wavelength (nm)", ylabel="rad µm² / µW")
for (p, pol) in scans
    lines!(ax1, wl[w], imag.(R[p].spec[w]) ./ P[p], label="$(pol) phase")
    lines!(ax1, wl[w], real.(R[p].spec[w]) ./ P[p], linestyle=:dash, label="$(pol) amplitude")
end
axislegend(ax1, position=:lb)
ax2 = Axis(fig[2, 3:4], title="perp/par of Σ phase", xlabel="wavelength (nm)", ylabel="ratio")
wr = findall(x -> band[1] < x < band[2], wl)
lines!(ax2, wl[wr], imag.(perp.spec[wr]) ./ imag.(par.spec[wr]), label="raw")
lines!(ax2, wl[wr], imag.(perp.spec[wr]) ./ imag.(par.spec[wr]) ./ pr, label="/P")
lines!(ax2, wl[wr], imag.(perp.spec[wr]) ./ imag.(par.spec[wr]) ./ pr^2, label="/P²")
hlines!(ax2, [0.72], color=:gray, linestyle=:dot)
text!(ax2, band[1] + 1, 0.73, text="Nov 19 Y(perp)/Y(par)", fontsize=11, color=:gray)
ylims!(ax2, 0.6, 1.2)
axislegend(ax2, position=:rt)
save(joinpath(@__DIR__, "raster_carriers.png"), fig)
