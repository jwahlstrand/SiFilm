# Figure: linear characterization of the Si membrane, pump irradiance inside it, and the
# theoretical pump-probe signal in transmission.
#   (a) measured transmission (scaled) and the fitted three-layer model
#   (b) pump irradiance |E|² Re(n) inside the membrane for unit incident irradiance at λe
#   (c) phase shift and fractional amplitude change of the transmitted probe (long-pulse limit)
# The membrane thickness L and index offset Δn come from the transmission fit, as in
# fit_transmission_index.jl. Lengths in µm.

using XLSX
using CairoMakie
using LsqFit
using TransferMatrix, NlsOptics.RefractiveIndex

file = joinpath(@__DIR__, "20260924_YAG_SC.xlsx")
data = XLSX.readxlsx(file)[1][:]
λdata = Float64.(data[170:1350, 1])
Tdata = Float64.(data[170:1350, 4])

model_transmission(λnm, L, Δn) =
    [abs2(TransferMatrix.T12(nSi(lam / 1000) + Δn, L, lam / 1000)) for lam in λnm]
model(λnm, p) = p[3] .* model_transmission(λnm, p[1], p[2])

# The residual has a local minimum per fringe order, so start from a scan of L alone.
Ls = range(1.0, 3.0; length = 401)
L0 = Ls[argmin([sum(abs2, Tdata .- model(λdata, [L, 0.0, 1.0])) for L in Ls])]
fit = curve_fit(model, λdata, Tdata, [L0, 0.0, 1.0];
                autodiff = LsqFit.AutoFiniteDiff(fdjtype = Val(:central)))
L, Δn, A = fit.param
@info "Transmission fit" L_um = L Δn A

nfilm(λ) = nSi(λ) + Δn

# Pump and nonlinear coefficients. Irradiance in W/µm², n2 in µm²/W, β in µm/W.
λe = 1.024
Ie = 28e9 * 1e-8          # 28 GW/cm²
n2 = 1.22e-14 * 1e8       # 1.22e-14 cm²/W
β  = 0.863e-9 * 1e4       # 0.863 cm/GW

# (b) pump irradiance inside the membrane, normalized to the incident irradiance
sample = TransferMatrix.nonlinear_film(TransferMatrix.freestanding(), [nfilm], [λ -> 0.0], [L])
z = range(0.0, L; length = 801)
Irr = TransferMatrix.calc_irradiance(z, λe, sample)

# (c) probe signal S = ΔE/E in the long-pulse limit
λq = range(0.750, 0.975; length = 901)
S = map(λq) do lam
    ne, nq = nfilm(λe), nfilm(lam)
    slab_signal_cw(ne, nq, L, λe, lam, kerr_X(n2, β, lam, ne, nq); Ie)
end
phase = angle.(1 .+ S)
amplitude = abs.(1 .+ S) .- 1

colors = Makie.wong_colors()
# CairoMakie writes PDFs at 0.75 pt per figure unit.
cm = 72 / 2.54 / 0.75
fig = Figure(size = (13cm, 12cm), fontsize = 11)

axa = Axis(fig[1, 1]; xlabel = "wavelength (nm)", ylabel = "transmission")
lines!(axa, λdata, model_transmission(λdata, L, Δn); color = colors[2])
idots = 1:15:length(λdata)   # thin the dense spectrometer data so the dots stay distinct
scatter!(axa, λdata[idots], Tdata[idots] ./ A; color = colors[1], markersize = 4)

axb = Axis(fig[1, 2]; xlabel = "depth z (µm)", ylabel = "I(z) / I₀")
vspan!(axb, 0.0, L; color = (colors[1], 0.2))
lines!(axb, z, Irr; color = :black)
xlims!(axb, -0.1, L + 0.1)
ylims!(axb, 0, 1.6)

axc = Axis(fig[2, 1:2]; xlabel = "probe wavelength (nm)", ylabel = "signal (mrad or 10⁻³ ΔE/E)")
hlines!(axc, 0.0; color = :gray, linewidth = 0.5)
lines!(axc, 1000 .* λq, 1000 .* phase; color = :black)
lines!(axc, 1000 .* λq, 1000 .* amplitude; color = :red)
ylims!(axc, -10, 15)
xlims!(axc, 750, 975)

for (ax, label) in zip((axa, axb, axc), ("(a)", "(b)", "(c)"))
    text!(ax, 0, 1; text = label, space = :relative, offset = (5, -5), align = (:left, :top),
          fontsize = 14)
end

save(joinpath(@__DIR__, "Si_linear.pdf"), fig)
save(joinpath(@__DIR__, "Si_linear.png"), fig; px_per_unit = 3)
fig
