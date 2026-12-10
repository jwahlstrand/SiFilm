# Depth profile of the +1 ps index change: which depth distribution makes each summed spectrum
# consistent with a smooth complex index change?
#
# The membrane (thickness Dm, index nSi_smooth, in air, normal incidence; pump and probe enter at z = 0)
# is cut into N slices. Jz(λ, z) = d ln t / dn̂ per µm of a slice at depth z, from characteristic
# matrices. Its sum over slices reproduces the uniform J of excess_nk.jl.
#
# Depth profiles tried, each normalized to unit integral (µm):
#   uniform     constant over the membrane;
#   surfaces    25 nm layers at both faces;
#   center      a 50 nm layer at the middle.
# A thin layer gives the same spectral shape for any thickness well below λ/4n ≈ 64 nm. The membrane is
# symmetric and the transmission weight of a slice is the product of the forward and reverse solutions,
# so a layer at the entrance face and one at the exit face give identical J: transmission cannot tell
# the two faces apart (the script prints the check), only the distance from the middle.
# Each profile b carries a complex index change c_b (λ/925 nm)², constant in shape across the band (Drude
# scaling; over 900–955 nm the λ² factor changes by 12%). S(λ) = Σ_b c_b (λ/925)² ∫ Jz(λ, z) p_b(z) dz
# is fitted by linear least squares in the complex c_b, for each combination of profiles, and the rms
# residual is compared with the residual of a smooth (fifth-order polynomial) fit to the same spectrum,
# which estimates the noise.
#
# Writes excess_depth.csv and excess_depth.png.

using Printf, Statistics, LinearAlgebra, CairoMakie

include(joinpath(@__DIR__, "excess_nk.jl"))

const Nz = 100

# characteristic-matrix transmission of a stack of layers (indices ns, thicknesses ds, µm) in air
function stack_lnt(ns, ds, λ)
    M = Matrix{ComplexF64}(I, 2, 2)
    for (n, d) in zip(ns, ds)
        δ = 2pi*n*d/λ
        M = M * [cos(δ) -im*sin(δ)/n; -im*n*sin(δ) cos(δ)]
    end
    log(2/(M[1, 1] + M[1, 2] + M[2, 1] + M[2, 2]))
end

function Jz(λ; h=1e-6)
    dz = Dm/Nz
    n0 = nSi_smooth(λ)
    ns = fill(n0, Nz)
    base = stack_lnt(ns, fill(dz, Nz), λ)
    map(1:Nz) do i
        ns[i] = n0 + h
        v = (stack_lnt(ns, fill(dz, Nz), λ) - base)/h/dz
        ns[i] = n0
        v
    end
end

zc = ((1:Nz) .- 0.5) .* (Dm/Nz)
profiles = Dict(
    "uniform"  => fill(1/Dm, Nz),
    "entrance" => (zc .< 0.05) ./ 0.05,
    "exit"     => (zc .> Dm - 0.05) ./ 0.05,
    "surfaces" => ((zc .< 0.025) .| (zc .> Dm - 0.025)) ./ 0.05,
    "center"   => (abs.(zc .- Dm/2) .< 0.025) ./ 0.05,
)

function fit_profiles(S, B, names)
    A = hcat([B[n] for n in names]...)
    Ar = vcat(hcat(real(A), -imag(A)), hcat(imag(A), real(A)))
    y = vcat(real(S), imag(S))
    p = Ar \ y
    c = complex.(p[1:length(names)], p[length(names)+1:end])
    r = S - A*c
    (; c, rms=sqrt(mean(abs2, r)), model=A*c)
end

function smooth_rms(λ, S; order=5)
    x = (λ .- mean(λ)) ./ (maximum(λ) - minimum(λ))
    V = hcat([x.^p for p in 0:order]...)
    sqrt(mean(abs2, S - V*(V\S)))
end

function main_depth(; io=stdout)
    pd = coarse_pardict()
    ps = sort([coarse_prefix(2, pol) for pol in coarse_pols]; by=p -> pd[p].Pavg)
    M = [load_coarse(pd[p]) for p in ps]
    wl = M[1].wl
    ib = findall(w -> fitband[1] < w < fitband[2], wl)
    λ = wl[ib]
    Jzs = [Jz(l/1000) for l in λ]
    Juni = [sum(j)*Dm/Nz for j in Jzs]
    @printf(io, "uniform J from slices vs Airy, max relative difference %.1e\n",
            maximum(abs.(Juni .- J.(λ ./ 1000)) ./ abs.(J.(λ ./ 1000))))
    for n in ("entrance", "exit", "center")
        k = argmin(abs.(λ .- 925))
        Jb = sum(Jzs[k] .* profiles[n])*Dm/Nz
        @printf(io, "%-8s layer at 925 nm: J/J_uniform = %.2f at %+.0f°\n", n, abs(Jb/Juni[k]), rad2deg(angle(Jb/Juni[k])))
    end
    B = Dict(n => [sum(Jzs[k] .* profiles[n])*Dm/Nz * (λ[k]/925)^2 for k in eachindex(λ)] for n in keys(profiles))
    lin = (summed(M[1]) .+ summed(M[2])) ./ 2
    sets = [("linear (22, 55 µW)", 0.0, lin[ib])]
    for m in M[3:end]
        push!(sets, (@sprintf("excess %5.1f µW", m.P), m.P, (summed(m) .- lin)[ib]))
    end
    combos = [["uniform"], ["surfaces"], ["center"], ["uniform", "surfaces"], ["uniform", "center"],
              ["surfaces", "center"], ["uniform", "surfaces", "center"]]
    rows = []
    fits = Dict()
    for (lab, P, S) in sets
        sr = smooth_rms(λ, S)
        @printf(io, "%s: smooth-fit rms %.4f (rad µm²/µW)\n", lab, sr)
        for cmb in combos
            f = fit_profiles(S, B, cmb)
            cs = join([@sprintf("%s %+.4f%+.4fi", n, real(c), imag(c)) for (n, c) in zip(cmb, f.c)], ", ")
            @printf(io, "    %-18s rms %.4f (%.2f× smooth)   %s\n", join(cmb, "+"), f.rms, f.rms/sr, cs)
            push!(rows, (lab, P, join(cmb, "+"), f.rms, f.rms/sr, f.c))
            fits[(lab, join(cmb, "+"))] = f
        end
    end
    open(joinpath(@__DIR__, "excess_depth.csv"), "w") do fh
        println(fh, "set,P_uW,profiles,rms,rms_over_smooth,coef1_re,coef1_im,coef2_re,coef2_im,coef3_re,coef3_im")
        for (lab, P, cmb, r, rr, c) in rows
            cc = vcat(c, zeros(ComplexF64, 3 - length(c)))
            @printf(fh, "%s,%.1f,%s,%.5f,%.3f,%.5e,%.5e,%.5e,%.5e,%.5e,%.5e\n", lab, P, cmb, r, rr,
                    real(cc[1]), imag(cc[1]), real(cc[2]), imag(cc[2]), real(cc[3]), imag(cc[3]))
        end
    end
    fig = Figure(size=(1300, 800))
    for (i, (lab, P, S)) in enumerate(sets[[1, end]])
        for (j, (part, f)) in enumerate((("amplitude", real), ("phase", imag)))
            ax = Axis(fig[i, j], xlabel="wavelength (nm)", ylabel="$part (rad µm²/µW)", title="$lab, $part")
            lines!(ax, λ, f.(S), color=:black, linewidth=2, label="data")
            for (cmb, col) in (("uniform", :blue), ("surfaces", :green), ("uniform+surfaces", :orange), ("uniform+center", :purple))
                lines!(ax, λ, f.(fits[(lab, cmb)].model), color=col, label=cmb)
            end
            i == 1 && j == 1 && axislegend(ax, position=:lb, framevisible=false)
        end
    end
    save(joinpath(@__DIR__, "excess_depth.png"), fig)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_depth()
end
