using XLSX
using GLMakie
using LsqFit
using TransferMatrix, NlsOptics.RefractiveIndex

file = joinpath(@__DIR__, "20260924_YAG_SC.xlsx")

# Row 1 of the sheet's data range holds the column headers.
data = XLSX.readxlsx(file)[1][:]
xlabel, ylabel = data[1, 1], data[1, 4]
λ = Float64.(data[170:1350, 1])
T = Float64.(data[170:1350, 4])

# Freestanding silicon film between air half-spaces, no pump. Lengths in µm.
# The polarization of the probe is not known, so s and p transmission are averaged.
# Parameters: thickness L, constant offset Δn added to the dispersive index nSi,
# angle of incidence θ (degrees), and overall normalization A.
function model_transmission(λnm, L, Δn, θ)
    map(λnm) do lam
        n = [1.0, nSi(lam / 1000) + Δn, 1.0]
        d = [Inf, L, Inf]
        Ts = abs2(TransferMatrix.coh_tmm(true, n, d, deg2rad(θ), lam / 1000).t)
        Tp = abs2(TransferMatrix.coh_tmm(false, n, d, deg2rad(θ), lam / 1000).t)
        (Ts + Tp) / 2
    end
end

model(λnm, p) = p[4] .* model_transmission(λnm, p[1], p[2], p[3])

# Fixed-parameter fits (the others held at their defaults) for comparison.
function fit(free, p0)
    default = [1.55, 0.0, 0.0, 1.0]
    idx = findall(free)
    full(q) = (p = convert(Vector{eltype(q)}, default); p[idx] .= q; p)
    f(x, q) = model(x, full(q))
    r = curve_fit(f, λ, T, p0[idx]; autodiff = LsqFit.AutoFiniteDiff(fdjtype = Val(:central)))
    p = full(r.param)
    (; p, rms = sqrt(sum(abs2, r.resid) / length(T)))
end

# The residual has a local minimum per fringe order, so start from a scan of L alone.
Ls = range(1.0, 3.0; length = 401)
L0 = Ls[argmin([sum(abs2, T .- model(λ, [L, 0.0, 0.0, 1.0])) for L in Ls])]
# Transmission is even in θ, so the fit needs a nonzero starting angle to move.
p0 = [L0, 0.0, 5.0, 1.0]

fits = (
    L          = fit([true, false, false, true], p0),
    L_Δn       = fit([true, true,  false, true], p0),
    L_θ        = fit([true, false, true,  true], p0),
    L_Δn_θ     = fit([true, true,  true,  true], p0),
)
for (name, f) in pairs(fits)
    @info "Fit $name" L_um = f.p[1] Δn = f.p[2] θ_deg = f.p[3] A = f.p[4] rms = f.rms
end

fig = Figure()
ax = Axis(fig[1, 1]; xlabel, ylabel)
lines!(ax, λ, T; label = "data", color = :black)
for (name, f) in pairs(fits)
    lines!(ax, λ, model(λ, f.p); label = "$name (rms = $(round(f.rms; digits = 4)))")
end
axislegend(ax; position = :lt)
fig
