using TA, Statistics

# Parameters for processing the coarse power rasters (full-scan.py): 14 × 14 bins, 309.5°, parallel,
# power set with waveplate D. power1 is at 0 fs, power2 at +1 ps (delay_line_1_ps in the _power.h5
# files).
#
# The binned spectra are named <...>_rot3095_raster-<i>_binned.h5 and the spot files
# <...>_rot309.5_raster-<i>_spot.h5. TA builds both names from one prefix, so the scans are processed
# in coarse_raster/, which holds symbolic links to both under the rot309.5 names (and to the
# _power.h5 files). Outputs are written there.

const coarse_dir = joinpath(@__DIR__, "coarse_raster")
const coarse_pols = ("par", "par2", "par3", "par4", "par5", "par6")
coarse_prefix(s, pol) = "SiThinFilm_coarse_power$(s)__$(pol)_rot309.5_raster"
const coarse_prefixes = [coarse_prefix(s, p) for s in 1:2 for p in coarse_pols]
coarse_delay(prefix) = occursin("power1_", prefix) ? 0 : 1000   # fs

# Pump power (W) from the pump camera's on−off image sum averaged over the saves, with the
# 343.9 counts/µW calibration of ../Dec_08/power_dependence.jl. The meter readings in _power.h5
# (one per raster, at save 0) spread by up to 79% within a reading at low power.
function camera_power(prefix; dir=coarse_dir)
    n = TA.num_sweep_files(prefix*"-", dir)
    mean(0:n-1) do i
        r = TA.read_raw_spot(joinpath(dir, "$(prefix)-$(i)_spot.h5"))
        abs(sum(Float64, view(r, :, :, 1:2:size(r, 3)))/length(1:2:size(r, 3)) -
            sum(Float64, view(r, :, :, 2:2:size(r, 3)))/length(2:2:size(r, 3)))
    end/343.9*1e-6
end

# Same settings as the fine rasters (process.jl). The bin grid is read from each scan's first spot
# file.
function coarse_pars(prefix, skips=Dict{Int,TA.SlipList}(); bad_files=Int[], Pavg=NaN)
    pars = TA.SweepPars(prefix*"-"; dir=coarse_dir)
    pars.first_pump_on = 1
    pars.probe_center = (262,186)
    pars.cuts = (80,240)
    pars.bad_files = bad_files
    pars.skips = skips
    pars.center_pos = (7,7)
    pars.center_wl_px = 700
    pars.omega0 = 2.67
    pars.GDD = 4400.0
    pars.TOD = 0.0
    pars.um_per_px = 0.56
    pars.center_t_px = 567
    pars.L = 1.68e-6
    pars.n = 3.6
    pars.Pavg = Pavg
    pars
end

# Saves in which the four-frame pump cycle slips, as save => (first interval after the slip,
# first_pump_on from there on), from TA.find_sweep_skips (claude_coarse_raster_notes.md).
# power2 par3 save 10 slips twice, 1 → 4 → 3; find_sweep_skips sees only the second slip, because
# the signal between them is below its threshold.
coarse_skips = Dict{String,Dict{Int,TA.SlipList}}(p => Dict{Int,TA.SlipList}() for p in coarse_prefixes)
merge!(coarse_skips[coarse_prefix(1, "par2")], Dict(0 => (100, 4)))
merge!(coarse_skips[coarse_prefix(1, "par3")], Dict(17 => (44, 4)))
merge!(coarse_skips[coarse_prefix(1, "par5")], Dict(7 => (71, 4), 14 => (53, 4)))
merge!(coarse_skips[coarse_prefix(1, "par6")], Dict(2 => (36, 4), 3 => (77, 4), 8 => (51, 4), 12 => (133, 4), 15 => (128, 4)))
merge!(coarse_skips[coarse_prefix(2, "par3")], Dict(3 => (89, 4), 10 => [(56, 4), (83, 3)], 12 => (46, 4)))
merge!(coarse_skips[coarse_prefix(2, "par4")], Dict(0 => (29, 4), 1 => (8, 4), 13 => (98, 4)))
merge!(coarse_skips[coarse_prefix(2, "par5")], Dict(3 => (11, 4)))
merge!(coarse_skips[coarse_prefix(2, "par6")], Dict(3 => (87, 4), 9 => (121, 4), 17 => (18, 4)))

coarse_bad_files = Dict{String,Vector{Int}}(p => Int[] for p in coarse_prefixes)

coarse_pardict() = Dict(p => coarse_pars(p, coarse_skips[p]; bad_files=coarse_bad_files[p], Pavg=camera_power(p))
                        for p in coarse_prefixes)

if abspath(PROGRAM_FILE) == @__FILE__
    for (p, pars) in coarse_pardict()
        @time TA.process_sweep(pars; dir=coarse_dir)
    end
end
