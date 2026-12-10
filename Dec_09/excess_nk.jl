# Complex index change behind the +1 ps summed spectra (coarse power2 rasters), and a test of whether
# the superlinear part looks like a red shift of the indirect absorption edge (band-gap renormalization).
#
# The measured signal is S = Δa + iΔφ with Δa the fractional amplitude change, so for a small change it
# is δ ln t, where t is the normal-incidence field transmission of the membrane (thickness D, index
# nSi_smooth). A depth-uniform index change Δn̂ = Δn + iΔκ gives δ ln t = J Δn̂ with J = d ln t / dn̂,
# which carries the membrane's Fabry–Perot structure. Each summed spectrum (rad µm²/µW) is divided by J
# at every wavelength, giving the area-integrated Δn and Δα = 4πΔκ/λ per µW (µm²/µW and µm²·cm⁻¹/µW).
#
# The spectral shapes compared, over the band where the probe spectrum is strong:
#   free-carrier absorption  Δα ∝ λ²     (rises toward long wavelength)
#   edge red shift ΔE        Δα = ΔE dα/dE (falls toward long wavelength, since α falls steeply there)
# The superlinear excess (each raster's summed spectrum per µW minus the 22/55 µW mean) is fitted with
# Δα = A λ² + B dα/dE, and the share of B at band center is reported with its error from the fit
# residual. The linear part is fitted the same way as a control.
#
# Writes excess_nk.csv and excess_nk.png.

using HDF5, Statistics, LinearAlgebra, Printf, CairoMakie, NlsOptics

include(joinpath(@__DIR__, "..", "Oct_06", "si-smooth-index.jl"))
include(joinpath(@__DIR__, "excess_spectra.jl"))

const Dm = 1.6762                          # membrane thickness (µm), claude_timescan_notes.md
const fitband = (900.0, 955.0)             # nm; the probe spectrum is weak outside it

function lnt(n, λ)                         # λ in µm
    δ = 2pi*n*Dm/λ
    r = (n - 1)/(n + 1)
    log(4n/(n + 1)^2 * cis(δ)/(1 - r^2*cis(2δ)))
end

J(λ; h=1e-6) = (lnt(nSi_smooth(λ) + h, λ) - lnt(nSi_smooth(λ), λ))/h

alpha(λ) = 4pi*imag(nSi_smooth(λ))/(λ*1e-4)            # cm⁻¹, λ in µm
dalpha_dE(λ; h=1e-4) = (alpha(1.23984/(1.23984/λ + h)) - alpha(1.23984/(1.23984/λ - h)))/(2h)   # cm⁻¹/eV

summed(m) = [sum(view(m.S, k, :, :))*m.dA for k in axes(m.S, 1)] ./ m.P

function shape_fit(λnm, Δα)
    A = hcat((λnm ./ 925).^2, dalpha_dE.(λnm ./ 1000))
    c = A \ Δα
    r = Δα - A*c
    # neighbors are correlated by the spectral extraction; count about one independent point per 20
    neff = max(length(r) ÷ 20, 3)
    cov = inv(A'A) * sum(abs2, r)/(length(r) - 2) * length(r)/neff
    k0 = argmin(abs.(λnm .- 925))
    shareB = c[2]*A[k0, 2]/(A[k0, :]'c)
    # error of the share at band center from the coefficient covariance
    g = [-c[2]*A[k0, 2]*A[k0, 1], c[1]*A[k0, 1]*A[k0, 2]] ./ (A[k0, :]'c)^2
    (; c, shareB, shareB_se=sqrt(g'cov*g), ΔE_per=c[2], rms=sqrt(mean(abs2, r)), model=A*c)
end

function main_nk(; io=stdout)
    pd = coarse_pardict()
    ps = sort([coarse_prefix(2, pol) for pol in coarse_pols]; by=p -> pd[p].Pavg)
    M = [load_coarse(pd[p]) for p in ps]
    wl = M[1].wl
    ib = findall(w -> fitband[1] < w < fitband[2], wl)
    λ = wl[ib]
    Jv = J.(λ ./ 1000)
    tonk(S) = (Δ = S[ib] ./ Jv; (Δn=real.(Δ), Δα=4pi .* imag.(Δ) ./ (λ .* 1e-7)))   # Δα in µm²·cm⁻¹/µW
    lin = (summed(M[1]) .+ summed(M[2])) ./ 2
    L = tonk(lin)
    @printf(io, "J = d ln t/dn̂ over %g–%g nm: |J| %.2f–%.2f µm⁻¹·µm, arg %.0f°–%.0f°\n", fitband...,
            extrema(abs.(Jv))..., extrema(rad2deg.(angle.(Jv)))...)
    @printf(io, "α(900, 925, 955 nm) = %.0f, %.0f, %.0f cm⁻¹; dα/dE = %.0f, %.0f, %.0f cm⁻¹/eV\n",
            alpha.((0.900, 0.925, 0.955))..., dalpha_dE.((0.900, 0.925, 0.955))...)
    rows = []
    function report(lab, P, X)
        f = shape_fit(λ, X.Δα)
        bm(v) = mean(v)
        @printf(io, "%-18s Δn %+.3e, Δα %+.3e µm²·cm⁻¹/µW (band means), Δα/(k0 Δn) %+.3f; Δα(955)/Δα(900) %.2f; edge-shift share at 925 nm %.2f ± %.2f\n",
                lab, bm(X.Δn), bm(X.Δα), bm(X.Δα)/(2pi/0.925e-4*bm(X.Δn)),
                mean(X.Δα[end-30:end])/mean(X.Δα[1:30]), f.shareB, f.shareB_se)
        push!(rows, (; lab, P, Δn=bm(X.Δn), Δα=bm(X.Δα), share=f.shareB, share_se=f.shareB_se,
                       ratio_ends=mean(X.Δα[end-30:end])/mean(X.Δα[1:30])))
        f
    end
    fits = Dict()
    fits["linear"] = report("linear (22, 55 µW)", 0.0, L)
    Xs = Dict()
    for m in M[3:end]
        X = tonk(summed(m) .- lin)
        Xs[m.P] = X
        fits[m.P] = report(@sprintf("excess %5.1f µW", m.P), m.P, X)
    end
    open(joinpath(@__DIR__, "excess_nk.csv"), "w") do f
        println(f, "part,P_uW,dn_band_mean,dalpha_band_mean,edge_shift_share_925,err,dalpha_955_over_900")
        for r in rows
            @printf(f, "%s,%.1f,%.4e,%.4e,%.3f,%.3f,%.3f\n", r.lab, r.P, r.Δn, r.Δα, r.share, r.share_se, r.ratio_ends)
        end
    end
    fig = Figure(size=(1300, 450))
    ax1 = Axis(fig[1, 1], xlabel="wavelength (nm)", ylabel="Δα ÷ band mean", title="+1 ps Δα, normalized")
    ax2 = Axis(fig[1, 2], xlabel="wavelength (nm)", ylabel="Δn ÷ band mean", title="+1 ps Δn, normalized")
    lines!(ax1, λ, L.Δα ./ mean(L.Δα), color=:black, linewidth=2, label="linear")
    lines!(ax2, λ, L.Δn ./ mean(L.Δn), color=:black, linewidth=2, label="linear")
    for (P, col) in zip(sort(collect(keys(Xs))), (:gold, :orange, :red, :darkred))
        X = Xs[P]
        lines!(ax1, λ, X.Δα ./ mean(X.Δα), color=col, label=@sprintf("excess %.0f µW", P))
        lines!(ax2, λ, X.Δn ./ mean(X.Δn), color=col, label=@sprintf("excess %.0f µW", P))
    end
    fc = (λ ./ 925).^2; ed = dalpha_dE.(λ ./ 1000)
    lines!(ax1, λ, fc ./ mean(fc), color=:gray, linestyle=:dash, label="λ² (free carriers)")
    lines!(ax1, λ, ed ./ mean(ed), color=:blue, linestyle=:dash, label="dα/dE (edge shift)")
    axislegend(ax1, position=:lt, framevisible=false)
    save(joinpath(@__DIR__, "excess_nk.png"), fig)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_nk()
end
