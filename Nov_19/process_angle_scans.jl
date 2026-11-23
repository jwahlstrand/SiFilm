using TA, Statistics, SpectralInterferometry
using JLD2

# Processes the crystal-angle scans SiThinFilm_angleScan_2 (pump parallel) and
# SiThinFilm_angleScan_3 (pump perpendicular) into phase and amplitude vs. angle.
#
# Each angle has three delay steps: 1 => -1 ps, 2 => 0 ps (Kerr), 3 => +1 ps
# (free carriers). The -1 ps step is a background that is subtracted from the
# other two, interval by interval.

rfpo = 2     # first_pump_on; 1 pairs the bins so that the pump-induced signal cancels
steps = 3
nangles = 36
bgstep = 1

prefixes = Dict(:par => "SiThinFilm_angleScan_2", :perp => "SiThinFilm_angleScan_3")
powers = Dict(:par => 48.0, :perp => 51.0)   # average pump power, μW

# wavelength range of all data is the same -- just load one
wls = TA.get_wavelengths(prefixes[:par]*"_step_0_avg_0_0.spe")
o = SpectralInterferometry.linear_omega_range(wls)
wls2 = SpectralInterferometry.wavelength_range(o)

# Pixel window (linear-ω grid) averaged for each delay step. The 0 ps Kerr peak
# lies at ~932 nm for both polarizations.
intervals = Dict(2 => 620:640, 3 => 620:640)
probe_wls = Dict(q => wls2[round(Int, mean(intervals[q]))] for q in keys(intervals))

large = Dict(pol => zeros(length(wls2), nangles, steps) for pol in keys(prefixes))  # mean phase spectra
sigs = Dict(pol => Dict(q => Float64[] for q in keys(intervals)) for pol in keys(prefixes))
stds = deepcopy(sigs)    # squared standard error of the mean
asigs = deepcopy(sigs)
astds = deepcopy(sigs)

for (pol, prefix) in prefixes
    if !isfile(prefix*"_0_binned.h5")
        println("binning $prefix")
        TA.bin4_and_output(prefix, steps, 0:(nangles-1); skip=50, intervals=50)
    end
    Pw = powers[pol]
    for wp in 0:(nangles-1)
        local w, b = TA.load_binned("$(prefix)_$(wp)"; first_pump_on=rfpo)
        bigp, biga = TA.process_SI(b, w, 80, 240)
        nint = size(bigp, 3)
        for s in 1:steps
            large[pol][:, wp+1, s] .= vec(mean(bigp[:, s, :], dims=2))
        end
        for (q, r) in intervals
            # per-interval signal minus per-interval background, normalized by power
            dp = vec(mean(bigp[r, q, :] .- bigp[r, bgstep, :], dims=1)) ./ Pw
            da = vec(mean(biga[r, q, :] .- biga[r, bgstep, :], dims=1)) ./ Pw
            push!(sigs[pol][q], mean(dp))
            push!(stds[pol][q], var(dp) / nint)
            push!(asigs[pol][q], mean(da))
            push!(astds[pol][q], var(da) / nint)
        end
    end
end

sigspar, sigsperp = sigs[:par], sigs[:perp]
stdspar, stdsperp = stds[:par], stds[:perp]
asigspar, asigsperp = asigs[:par], asigs[:perp]
astdspar, astdsperp = astds[:par], astds[:perp]

@save "Nov_19.jld2" intervals probe_wls sigspar sigsperp stdspar stdsperp asigspar asigsperp astdspar astdsperp large wls2
