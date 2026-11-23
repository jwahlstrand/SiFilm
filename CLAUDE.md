# Phase-sensitive pump-probe data on silicon membrane

This directory contains data that will be used in a paper on extracting nonlinear coefficients from thin freestanding membranes using phase-sensitive pump-probe spectroscopy. This paper corresponds to part of the project "measuring-chi3-in-freestanding-membrane" in the LLM wiki `/home/wahlstrj/LLMwiki`. We also have silicon nitride data that was taken and processed a long time ago.

The sample is a silicon crystal membrane, oriented (100), that is nominally 2 microns thick. Our analysis so far seems to show that it's more like 1.6 microns thick.

Some of the data is transmission spectra for linear characterization of the sample and calibration images. The primary data is spectral interferometry data. There are four types of spectral interferometry datasets for this project:
1. a "time scan", which is a set of interferograms as a function of pump-probe time delay.
2. an "angle scan", which is a set of interferograms as a function of crystal angle θ (with respect to the fixed probe polarization) for a few pump-probe time delays (perhaps 3-10 points rather than the 20-100 points that are typical in time scans).
3. a "raster scan", which is a set of interferograms as a function of pump spot position at a fixed pump-probe time delay and crystal angle.
4. a "power dependence scan", which is a set of interferograms as a function of pump power for a fixed pump-probe time delay and crystal angle. These are typically taken by adjusting the pump power with an ND filter wheel and acquiring the traces one by one.

Time scans are used to find the probe chirp parameters, which primarily manifests in the slope of the response in a probe wavelength/time delay map, and to decide at what time delays the other scans should be acquired. Angle scans are used to find the anisotropy parameters of chi3. Raster scans are used to find the absolute nonlinear coefficients at one θ.

Data file types:
1. "$(prefix)_pp.h5" - pump-probe files, contain time delays acquired (with respect to the t=0 location set by the user). Used in time scans and angle scans.
2. "$(prefix)-$(index)_spot.h5" - spot files, contain images of the pump and probe spots acquired during raster scans.
3. SPE files containing spectral interferograms are acquired using Lightfield, proprietary software from Princeton Instruments. For time scans and angle scans these files ("$(prefix)_step_$(step)_avg_$(avg).spe" for time scans and "$(prefix)_step_$(step)_avg_$(avg)_$(angleindex).spe" for angle scans) are transferred to the primary Linux computer (vierling) for processing into smaller files in HDF5 format (see top-level `README.md` in the TA package for details). For raster scans the SPE files are processed (averaged down) into "$(prefix)-$(index)_binned.h5" files on the Windows 10 computer where Lightfield is installed and then transfered over to vierling.

## Analysis code and experimental software

We use a Julia package `/home/wahlstrj/jl/TA` to process the data. The spectral interferometry experimental data is taken using programs in `/home/wahlstrj/Projects/nls-expt`.

## Data directories

It should go without saying that data files should not be modified.

In addition, each data directory will have a `NOTES.md` file that contains information about the data sets. Log files from the data-taking programs `pp` and `spot-sweeper` will be present. These files should not be edited. You can add your own notes in new files inside data directories.

## Git tracking

Analysis scripts and text notes will be tracked by `git`. Raw data will generally not be.

## Processing data

If binned data is present (HDF5 format rather than SPE format) you should just use that. The subdirectory "Oct_06" contains our preliminary data and Julia processing scripts. You can use those scripts as examples for how to begin to process new data.
