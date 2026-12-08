using TA, HDF5, Statistics

# parameters for processing the raster scans

# Mean of the power readings saved with the set, in W.
function set_power(prefix; dir=@__DIR__)
    h5open(joinpath(dir, prefix*"_power.h5")) do h
        mean(read(h["index_0"])["readings"])
    end
end

# The bin grid is read from each scan's first spot file, so the analysis bins
# are the ones spot-sweeper filled.
function raster_pars(prefix, skips=Dict{Int,Tuple{Int,Int}}())
    pars = TA.SweepPars(prefix*"-"; dir=@__DIR__)
    pars.first_pump_on = 1
    pars.probe_center = (262,186)
    pars.cuts = (80,240)
    pars.bad_files = Int[]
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
    pars.Pavg = set_power(prefix)
    pars
end

prefix = "SiThinFilm_timeraster__par_rot0_"
delays = [-1000, -100, -50, 0, 50, 100, 1000]  # fs

# Saves in which the four-frame pump cycle of the spectra slips by one frame
# partway through, as save => (first interval after the slip, first_pump_on
# from there on), or a vector of these for a save that slips more than once,
# from TA.find_sweep_skips. At -1000 fs there is no signal, so slips there
# cannot be found.
skips = Dict(
    -1000 => Dict{Int,Tuple{Int,Int}}(),
    -100 => Dict{Int,Tuple{Int,Int}}(),
    -50 => Dict(4 => (115, 4), 25 => (55, 4)),
    0 => Dict(6 => (89, 4), 11 => (99, 4), 25 => (115, 4)),
    50 => Dict(10 => (39, 4), 11 => (18, 4), 37 => (111, 4)),
    100 => Dict(12 => (118, 4), 32 => [(64, 4), (72, 3)]),
    1000 => Dict{Int,Tuple{Int,Int}}(),
)

pardict = Dict(t => raster_pars(prefix*"t$(t)fs_raster", skips[t]) for t in delays)
