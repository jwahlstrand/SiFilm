using TA

# parameters for processing the raster scan

prefix::String = "Si_raster1-"
nbins::Int = 20

pars = TA.SweepPars(prefix, nbins, (190,330), nbins, (140,290))
pars.first_pump_on = 2
pars.probe_center = (258,210)
pars.cuts = (120,240)
pars.bad_files=[]
pars.center_pos = (10,10)
pars.center_wl_px = 730
pars.omega0 = 2.67
pars.GDD = 4400.0
pars.TOD = 0.0
pars.um_per_px = 0.56  # TODO: double check!

pars.center_t_px = 567

pars.L = 1.68e-6
pars.n = 3.6
pars.Pavg = 57e-6
