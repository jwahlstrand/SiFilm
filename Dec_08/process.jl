using TA

# parameters for processing the raster scans

# Pump powers in W, from NOTES.md. These sets have no _power.h5 files.
const raster_power = Dict(
    "SiThinFilm_raster1" => NaN,
    "SiThinFilm_raster2" => 56e-6,  # parallel
    "SiThinFilm_raster3" => 59e-6,  # perpendicular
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

prefixes = ["SiThinFilm_raster1", "SiThinFilm_raster2", "SiThinFilm_raster3"]

# Saves in which the four-frame pump cycle of the spectra slips by one frame
# partway through, as save => (first interval after the slip, first_pump_on
# from there on), or a vector of these for a save that slips more than once,
# from TA.find_sweep_skips.
skips = Dict(
    "SiThinFilm_raster1" => Dict{Int,Tuple{Int,Int}}(),
    "SiThinFilm_raster2" => Dict{Int,Tuple{Int,Int}}(),
    "SiThinFilm_raster3" => Dict(0 => (30, 4)),
)

# Saves with no usable signal. The power-meter mirror was flipped up at
# 13:43:42, blocking the pump from interval 71 of raster2 save 40 through the
# end of save 41.
bad_files = Dict(
    "SiThinFilm_raster1" => Int[],
    "SiThinFilm_raster2" => [40, 41],
    "SiThinFilm_raster3" => Int[],
)

pardict = Dict(p => raster_pars(p, skips[p]; bad_files=bad_files[p]) for p in prefixes)
