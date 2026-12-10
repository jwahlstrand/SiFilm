using TA

# parameters for processing the fine raster scans

# Pump power in W from the pump camera's on−off image sum averaged over the saves, with the
# 343.9 counts/µW calibration of ../Dec_08/power_dependence.jl. These sets have no _power.h5 files.
const raster_power = Dict(
    "SiThinFilm_fine_raster2" => 60.3e-6,  # 0 fs
    "SiThinFilm_fine_raster3" => 60.3e-6,  # +1 ps
)

# The bin grid is read from each scan's first spot file, so the analysis bins
# are the ones spot-sweeper filled.
function raster_pars(prefix, skips=Dict{Int,Tuple{Int,Int}}(); bad_files=Int[])
    pars = TA.SweepPars(prefix*"-"; dir=@__DIR__)
    pars.first_pump_on = 1
    pars.probe_center = (262,186)
    pars.cuts = (80,240)
    pars.bad_files = bad_files
    pars.skips = skips
    pars.center_pos = (10,10)
    pars.center_wl_px = 700
    pars.omega0 = 2.67
    pars.GDD = 4400.0
    pars.TOD = 0.0
    pars.um_per_px = 0.56  # TODO: double check!

    pars.center_t_px = 567

    pars.L = 1.68e-6
    pars.n = 3.6
    pars.Pavg = raster_power[prefix]
    pars
end

prefixes = ["SiThinFilm_fine_raster2", "SiThinFilm_fine_raster3"]

# Saves in which the four-frame pump cycle of the spectra slips by one frame
# partway through, as save => (first interval after the slip, first_pump_on
# from there on), or a vector of these for a save that slips more than once,
# from TA.find_sweep_skips. The raster2 save 28 slip falls inside interval 4,
# which carries signal in both frame pairs (claude_fine_raster_notes.md).
skips = Dict(
    "SiThinFilm_fine_raster2" => Dict(28 => (4, 4)),
    "SiThinFilm_fine_raster3" => Dict{Int,Tuple{Int,Int}}(),
)

bad_files = Dict(
    "SiThinFilm_fine_raster2" => Int[],
    "SiThinFilm_fine_raster3" => Int[],
)

pardict = Dict(p => raster_pars(p, skips[p]; bad_files=bad_files[p]) for p in prefixes)
