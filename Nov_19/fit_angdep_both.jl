using LsqFit, JLD2, GLMakie, Distributions

# Fits the background-subtracted phase shift vs. sample angle, for parallel and
# perpendicular pump polarization, to the cubic-crystal χ3 anisotropy model.
# Run process_angle_scans.jl first to produce Nov_19.jld2.

## Load data

dataset = load("Nov_19.jld2")

# delay step to fit: 2 => 0 ps (Kerr), 3 => +1 ps (free carriers)
keys = [2]

# probe wavelengths
pwls = [dataset["probe_wls"][q] for q in keys]
npwls = length(pwls)

# sample angles
angs = deg2rad.(0:10:350)
nangs = length(angs)

# combine all data
xyz = zeros(nangs*npwls*2, 3)
xyz[:,1] = repeat(angs, npwls*2)
xyz[:,2] = repeat(pwls, inner=nangs, outer=2)
xyz[:,3] = repeat([1,0], inner=npwls*nangs)

data = zeros(nangs, npwls, 2)
sdata = zeros(nangs, npwls, 2)   # squared standard error
for (i, q) in enumerate(keys)
    data[:,i,1] = dataset["sigspar"][q]
    data[:,i,2] = dataset["sigsperp"][q]
    sdata[:,i,1] = dataset["stdspar"][q]
    sdata[:,i,2] = dataset["stdsperp"][q]
end

dataa = data[:]
dataa[isnan.(dataa)] .= 0.0

## Construct model and fit

# θ = φ - θ0 is the angle between the probe polarization and [100]. At sample angle φ ≈ 355° (set by eye,
# good to a few degrees) the membrane edges, which lie along <110>, are horizontal and vertical, so θ ≈ 45°
# there for either probe polarization. θ0 starts at 310° and is fit; the model has 90° period, and
# starting within a few degrees of the orientation keeps the fit on the σ branch that matches it.

function betapar(theta, sigma, pwl)
    940.0/pwl * (1.0 - sigma/2*sin(2*theta)^2)
end

function betaperp(theta, sigma, delta, pwl)
    940.0/pwl * ((1.0 - delta - sigma/2 + sigma*sin(2*theta)^2)/2)
end

# fit parameters
#      n2 (rad/μW), sigma, delta, theta0
pinit = [2.6e-4, -0.3, 0.6, deg2rad(310.0)]

function full_model(xyz, p)
    n2, sigma, delta, theta0 = p
    angs = xyz[:,1]
    pwls = xyz[:,2]
    ispar = xyz[:,3]
    g = n2*(ispar .* betapar.(angs .- theta0, sigma, pwls) .+ (1.0 .- ispar) .* betaperp.(angs .- theta0, sigma, delta, pwls))
    return g[:]
end

fit = curve_fit(full_model, xyz, dataa, 1.0 ./ sdata[:], pinit)

# Rescale the error estimates by the reduced χ², which is well above 1.
reduced_chi2 = mse(fit)
raw_resid = dataa .- full_model(xyz, fit.param)

corrected_se = stderror(fit) .* sqrt(reduced_chi2)

alpha = 0.05
tcrit = quantile(TDist(dof(fit)), 1 - alpha/2)

corrected_ci = [(p - tcrit*se, p + tcrit*se) for (p, se) in zip(coef(fit), corrected_se)]

for (name, p, se) in zip(("n2", "sigma", "delta", "theta0"), coef(fit), corrected_se)
    println(rpad(name, 8), p, " ± ", se)
end
println("reduced χ² = ", reduced_chi2)

## Plot results

function angslicepar(a, p, i)
    n2, sigma, delta, theta0 = p
    n2*betapar.(a .- theta0, sigma, pwls[i])
end

function angsliceperp(a, p, i)
    n2, sigma, delta, theta0 = p
    n2*betaperp.(a .- theta0, sigma, delta, pwls[i])
end

fangs = range(0, 2pi, length=361)
f = Figure()
for i in 1:npwls
    ax = Axis(f[i,1]; xlabel="sample angle (rad)", ylabel="phase / power (rad/μW)")
    scatter!(ax, angs, data[:,i,1]; color=:black, label="parallel")
    scatter!(ax, angs, data[:,i,2]; color=:red, label="perpendicular")
    lines!(ax, fangs, angslicepar(fangs, fit.param, i); color=:black)
    lines!(ax, fangs, angsliceperp(fangs, fit.param, i); color=:red)
    errorbars!(ax, angs, data[:,i,1], sqrt.(sdata[:,i,1]); color=:black)
    errorbars!(ax, angs, data[:,i,2], sqrt.(sdata[:,i,2]); color=:red)
    ax.title = "probe $(round(pwls[i], digits=1)) nm"
    axislegend(ax; position=:rc)
end

display(current_figure())
save("angdep_fit.png", f)
