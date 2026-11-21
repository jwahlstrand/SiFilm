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

# Freestanding silicon film between air half-spaces at normal incidence, no pump.
# Lengths in µm. T12 is the closed-form three-layer transmission amplitude, so
# s and p polarization coincide and there is no angle parameter.
# Parameters: thickness L, constant offset Δn added to the dispersive index nSi,
# and overall normalization A.
function model_transmission(λnm, L, Δn)
    map(λnm) do lam
        abs2(TransferMatrix.T12(nSi(lam / 1000) + Δn, L, lam / 1000))
    end
end

model(λnm, p) = p[3] .* model_transmission(λnm, p[1], p[2])

# Fixed-parameter fits (the others held at their defaults) for comparison.
function fit(free, p0)
    default = [1.55, 0.0, 1.0]
    idx = findall(free)
    full(q) = (p = convert(Vector{eltype(q)}, default); p[idx] .= q; p)
    f(x, q) = model(x, full(q))
    r = curve_fit(f, λ, T, p0[idx]; autodiff = LsqFit.AutoFiniteDiff(fdjtype = Val(:central)))
    p = full(r.param)
    (; p, rms = sqrt(sum(abs2, r.resid) / length(T)))
end

# The residual has a local minimum per fringe order, so start from a scan of L alone.
Ls = range(1.0, 3.0; length = 401)
L0 = Ls[argmin([sum(abs2, T .- model(λ, [L, 0.0, 1.0])) for L in Ls])]
p0 = [L0, 0.0, 1.0]

fits = (
    L      = fit([true, false, true], p0),
    L_Δn   = fit([true, true,  true], p0),
)
for (name, f) in pairs(fits)
    @info "Fit $name" L_um = f.p[1] Δn = f.p[2] A = f.p[3] rms = f.rms
end

fig = Figure()
ax = Axis(fig[1, 1]; xlabel, ylabel)
lines!(ax, λ, T; label = "data", color = :black)
for (name, f) in pairs(fits)
    lines!(ax, λ, model(λ, f.p); label = "$name (rms = $(round(f.rms; digits = 4)))")
end
axislegend(ax; position = :lt)
fig
