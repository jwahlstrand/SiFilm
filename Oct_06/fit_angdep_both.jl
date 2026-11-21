using LsqFit, JLD2, GLMakie, Distributions

# this script fits the measured phase shift vs. sample angle, probe wavelength, and par/perp to the theory

## Load data

dataset = load("Oct_06.jld2")

#keys = collect(Base.keys(dataset["intervals"]))
keys = [1]

# probe wavelengths
pwls=[dataset["probe_wls"][q] for q in keys]
npwls = length(pwls)

# sample angles
angs=deg2rad.(0:10:350)
nangs=length(angs)

# combine all data
xyz = zeros(nangs*npwls*2,3)
xyz[:,1] = repeat(angs,length(pwls)*2)
xyz[:,2] = repeat(pwls,inner=length(angs),outer=2)
xyz[:,3] = repeat([1,0],inner=length(pwls)*length(angs))

data = zeros(nangs, npwls, 2)
sdata = zeros(nangs, npwls, 2)
i=1
for q in keys
    data[:,i,1] = dataset["sigspar"][q]
    data[:,i,2] = dataset["sigsperp"][q]
    sdata[:,i,1] = dataset["stdspar"][q]
    sdata[:,i,2] = dataset["stdsperp"][q]
    global i=i+1
end

dataa=data[:]
dataa[isnan.(dataa)] .= 0.0

## Construct model and fit

function betapar(theta,sigma,pwl)
    940.0/pwl *(1.0 - sigma/2*sin(2*theta)^2)
end

function betaperp(theta,sigma,delta,pwl)
    940.0/pwl * ((1.0 - delta - sigma/2 + sigma*sin(2*theta)^2)/2)
end

# fit parameters
#      n2,    sigma, delta, theta0, fR
pinit=[-8e-6, -0.36, 0.3, pi/4]

function full_model(xyz, p)
    n2, sigma, delta, theta0 = p
    angs = xyz[:,1]
    pwls = xyz[:,2]
    ispar = xyz[:,3]
    g = n2*(ispar .* betapar.(angs .- theta0, sigma, pwls) .+ (1.0 .- ispar) .* betaperp.(angs .- theta0, sigma, delta, pwls))
    return g[:]
end

fit=curve_fit(full_model, xyz, dataa, 1.0 ./sdata[:], pinit)

# correct error estimates, which are too narrow

reduced_chi2 = mse(fit)
raw_resid = dataa .- full_model(xyz, fit.param)

corrected_se = stderror(fit) .* sqrt(reduced_chi2)   # equivalent to sqrt.(diag(vcov(fit) .* reduced_chi2))

alpha = 0.05
tcrit = quantile(TDist(dof(fit)), 1 - alpha/2)

corrected_ci = [(p - tcrit*se, p + tcrit*se) for (p, se) in zip(coef(fit), corrected_se)]

## Plot results

function angslicepar(a, p, i)
    n2, sigma, delta, theta0 = p
    n2*betapar.(angs .- theta0, sigma, pwls[i])
end

function angsliceperp(a, p, i)
    n2, sigma, delta, theta0 = p
    n2*betaperp.(angs .- theta0, sigma, delta, pwls[i])
end

function wlslicepar(a, p, i)
    n2, sigma, delta, theta0 = p
    n2*betapar.(angs[i] .- theta0, sigma, a)
end

function wlsliceperp(a, p, i)
    n2, sigma, delta, theta0 = p
    n2*betaperp.(angs[i] .- theta0, sigma, delta, a)
end

if true  # plot angle slices
f=Figure()
for i in 1:length(pwls)
    ax = Axis(f[i % 2 + 1,i÷2 + 1])

    scatter!(ax,angs,data[:,i,1]; color=:black)
    scatter!(ax,angs,data[:,i,2]; color=:red)
    lines!(ax,angs,angslicepar(angs,fit.param,i); color=:black)
    lines!(ax,angs,angsliceperp(angs,fit.param,i); color=:red)
    errorbars!(ax,angs,data[:,i,1], sqrt.(sdata[:,i,1]); color=:black)
    errorbars!(ax,angs,data[:,i,2], sqrt.(sdata[:,i,2]); color=:red)
    ax.title = "$(pwls[i])"
end
else  # plot wavelength slices
f=Figure()
for i in 1:length(angs)
    local ax = Axis(f[i % 4 + 1,i÷4 + 1])

    scatter!(ax,pwls,data[i,:,1]; color=:black)
    scatter!(ax,pwls,data[i,:,2]; color=:red)
    lines!(ax,sort(pwls),wlslicepar(sort(pwls),fit.param,i); color=:black)
    lines!(ax,sort(pwls),wlsliceperp(sort(pwls),fit.param,i); color=:red)
    errorbars!(ax,pwls,data[i,:,1], sqrt.(sdata[i,:,1]); color=:black)
    errorbars!(ax,pwls,data[i,:,2], sqrt.(sdata[i,:,2]); color=:red)
    #ax.title = "$(angs[i])"
    ax.title = "$i"
end
end

display(current_figure())

#@save "diamond_aniso.jld2" pwls data fit sdata angs 
