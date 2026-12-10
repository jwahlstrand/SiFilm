#!/usr/bin/env python3
"""
SI time scans for two pump polarizations followed by a series of raster scans
of the pump spot, one for each pump polarization and sample angle in RASTERS,
run as one sequence through the lab applications' D-Bus interfaces:

  0. Unless NUM_BINS is None, set the number of bins of spot-sweeper's
     position histogram along X and Y.  Rotate polarizer C and waveplate D,
     which together set the pump polarization and power, to the first pump
     polarization used: perpendicular if TIME_SCANS, otherwise that of
     RASTERS' first entry.
  1. If RECORD_POWER, turn on power recording in pump-probe-app and measure
     the power once at that polarization, so that a power meter that does
     not answer stops the sequence before it starts.
  2. If TIME_SCANS, do a time scan at perpendicular pump polarization, then
     set it to parallel and do another.
  3. With delay line 0 at time zero, for each entry of RASTERS:
     a. Rotate polarizer C and waveplate D to the entry's pump polarization
        and waveplate B to its sample angle, and wait until spot-sweeper
        sees the chopped pump.
     b. Take a save-many run of PI spectra and pump spot images, named
        <PREFIX>_<par|perp>_rot<angle>_raster-<index>, while spot-sweeper
        steers the pump spot to fill every bin of its position histogram with
        BIN_TARGET points, and end the run once they are all filled.
     c. Wait for the last save to be written before moving anything.
        Turning bin filling off sends the pump spot back to (0, 0), and the
        next raster scan waits for it to get there before filling again.

Before starting, run pyAPT/waveplate_b.py, pyAPT/waveplate_c.py,
pyAPT/waveplate_d.py, pump-probe-app (pp) with PI spectrum saving on, and spot-sweeper with motor
control on, and set up the time range and other scan settings in
pump-probe-app's window.  With RECORD_POWER, each time scan records the
power measured at its start in its own file, and each raster scan adds a
power measurement to <prefix>_power.h5 before its first save and every
POWER_INTERVAL saves; without it, pump-probe-app's power recording is left
as set in its window.  In spot-sweeper, center the coordinates on the probe
and set the amplitude, which with NUM_BINS sets the histogram's grid (with
NUM_BINS None, set the number of bins there too); the grid stays the same
for every raster scan.  Fewer bins fill sooner, at the cost of a coarser
map of the signal against spot position.

The sequence stops at the first failure: a waveplate move that fails, a pump
that spot-sweeper does not see, spot-sweeper giving up on filling the bins,
or a raster scan that uses up RASTER_SAVES without filling them.  A raster
scan's save-many run is ended when its scan fails, and on Ctrl-C; the save in
progress is still written.  A time scan in progress is not; abort it from
pump-probe-app's window.

The sequence is a plain list of steps, each of which returns when it is done;
see python/nls_dbus.py for the available steps.
"""

import sys
import time

from nls_dbus import DBusError, PumpProbe, SpotImaging, Waveplate

PREFIX = "SiThinFilm_coarse_power2_"

RECORD_POWER = True
POWER_INTERVAL = 50       # saves between power measurements in a raster scan

TIME_SCANS = False
NUM_FRAMES = 10000        # frames per PI spectrum during the time scans
# (polarizer C, waveplate D) angles in degrees for each pump polarization,
# both giving about 55 uW average pump power
POLARIZATIONS = {
    "par": (48.6, -34.0),
    "par2": (48.6, -30.0),
    "par3": (48.6, -25.0),
    "par4": (48.6, -20.0),
    "par5": (48.6, -15.0),
    "par6": (48.6, -5.0),
    "perp": (138.6, 21.0),
    
}

# (pump polarization, waveplate B angle for the sample in degrees), one
# raster scan each, in this order
RASTERS = [
    ("par", 309.5),
    ("par2", 309.5),
    ("par3", 309.5),
    ("par4", 309.5),
    ("par5", 309.5),
    ("par6", 309.5),
]
RASTER_SAVES = 3000       # most saves per raster scan; it ends once filled
RASTER_FRAMES = 100000    # frames per PI spectrum during the raster scans
BIN_TARGET = 10           # pump spot images each position bin needs
# (X, Y) number of bins of the position histogram, each at least 2; None
# leaves spot-sweeper's setting
NUM_BINS = (14, 14)

CHOPPER_TIMEOUT_S = 120   # for spot-sweeper to see the pump after a move
CENTERING_TIMEOUT_S = 300 # for the pump spot to return to (0, 0)
FIRST_SAVE_TIMEOUT_S = 300
POLL_S = 5


def log(message):
    print(time.strftime("%H:%M:%S"), message, flush=True)


def raster_prefix(pol, sample_deg):
    return "%s_%s_rot%g_raster" % (PREFIX, pol, sample_deg)


def set_polarization(polarizer, wp, pol):
    """Rotates polarizer C and waveplate D to the angles for pump
    polarization @pol, a key of POLARIZATIONS."""
    polarizer_deg, wp_deg = POLARIZATIONS[pol]
    log("Setting the pump polarization to %s: polarizer C to %g degrees, "
        "waveplate D to %g degrees." % (pol, polarizer_deg, wp_deg))
    log("Polarizer C at %g degrees." % polarizer.move_to(polarizer_deg))
    log("Waveplate D at %g degrees." % wp.move_to(wp_deg))


def wait_until_idle(pp, ss):
    """Waits until the last save of a save-many run is written: its PI
    spectrum by pump-probe-app and its pump spot images by spot-sweeper."""
    pp.wait_for("SavingMany", False)
    pp.wait_for("Saving", False)
    ss.wait_for("Saving", False)


def start_power_recording(pp):
    pp.set_power_interval(POWER_INTERVAL)
    pp.set_record_power(True)
    log("Recording power, every %d saves in raster scans." % POWER_INTERVAL)
    log("Measuring the power.")
    average, readings = pp.measure_power()
    log("Power %g, from readings %s."
        % (average, ", ".join("%g" % r for r in readings)))


def time_scans(pp, polarizer, wp):
    """Runs the two time scans, starting with the pump polarization already
    set to perpendicular."""
    pp.set_frames(NUM_FRAMES)
    pp.set_save_pump_spot(False)
    log("Time scan for perpendicular polarization.")
    pp.scan(PREFIX + "_perp", 1)

    set_polarization(polarizer, wp, "par")
    log("Time scan for parallel polarization.")
    pp.scan(PREFIX + "_par", 1)


def raster_scan(pp, ss, prefix):
    """Runs one raster scan named @prefix with the waveplates already in
    place; returns once its last save is written."""
    pp.set_save_pump_spot(True)
    ss.set_bin_target(BIN_TARGET)
    log("Waiting for spot-sweeper to see the chopped pump.")
    try:
        ss.wait_for("ChopperOn", True, timeout_s=CHOPPER_TIMEOUT_S)
    except DBusError:
        raise DBusError("spot-sweeper does not see the chopped pump") from None
    if ss.centering:
        log("Waiting for the pump spot to return to (0, 0).")
        try:
            ss.wait_for("Centering", False, timeout_s=CENTERING_TIMEOUT_S)
        except DBusError:
            raise DBusError("the pump spot did not return to (0, 0)") from None

    log("Starting to fill the spot position bins, %d points each."
        % BIN_TARGET)
    ss.set_fill_bins(True)
    started = False
    try:
        log("Starting raster scan %s: at most %d saves of %d frames."
            % (prefix, RASTER_SAVES, RASTER_FRAMES))
        pp.save_many(prefix, RASTER_SAVES, RASTER_FRAMES, wait=False)
        started = True
        # BinsRemaining describes the previous scan until the first pump spot
        # save of this one clears the histogram and sets ScanPrefix.
        ss.wait_for("ScanPrefix", prefix, timeout_s=FIRST_SAVE_TIMEOUT_S)
        while True:
            if ss.bins_remaining == 0:
                log("All bins filled; ending the raster scan after the save "
                    "in progress.")
                pp.stop_save_many()
                break
            if not pp.saving_many:
                raise DBusError("%d saves did not fill %d bins"
                                % (RASTER_SAVES, ss.bins_remaining))
            if not ss.fill_bins:
                raise DBusError("spot-sweeper stopped filling bins; see its "
                                "log")
            time.sleep(POLL_S)
    except BaseException:
        # without steering, or without anyone watching the bins, further
        # saves would be wasted
        if started:
            log("Ending the raster scan after the save in progress.")
            pp.stop_save_many()
        raise
    finally:
        log("Stopping bin filling.")
        ss.set_fill_bins(False)
    wait_until_idle(pp, ss)
    log("Raster scan %s done." % prefix)


def main():
    prefixes = [raster_prefix(pol, sample) for pol, sample in RASTERS]
    if len(set(prefixes)) != len(prefixes):
        # a repeated prefix would resume the earlier run and its histogram
        raise DBusError("RASTERS has repeated entries")
    for pol, _ in RASTERS:
        if pol not in POLARIZATIONS:
            raise DBusError("RASTERS has unknown polarization %r" % pol)
    if NUM_BINS is not None and min(NUM_BINS) < 2:
        raise DBusError("NUM_BINS must be at least 2 along X and Y")

    polarizer = Waveplate("c")
    wp = Waveplate("d")
    sample = Waveplate("b")
    pp = PumpProbe()
    ss = SpotImaging()
    if not ss.motor_control:
        raise DBusError("motor control is off in spot-sweeper")
    # before the time scans, so a spot-sweeper that refuses it stops the
    # sequence before anything moves
    if NUM_BINS is not None:
        ss.set_num_bins(*NUM_BINS)

    log("Full scan, prefix %s, %d raster scans." % (PREFIX, len(RASTERS)))
    if NUM_BINS is not None:
        log("Position histogram of %d x %d bins." % NUM_BINS)
    set_polarization(polarizer, wp, "perp" if TIME_SCANS else RASTERS[0][0])
    if RECORD_POWER:
        start_power_recording(pp)
    if TIME_SCANS:
        time_scans(pp, polarizer, wp)

    log("Moving delay line 0 to time zero.")
    pp.move_delay_line(0, 1.0)
    for (pol, rot), prefix in zip(RASTERS, prefixes):
        set_polarization(polarizer, wp, pol)
        log("Moving the sample to %g degrees." % rot)
        log("Sample at %g degrees." % sample.move_to(rot))
        raster_scan(pp, ss, prefix)
    log("Full scan done.")


if __name__ == "__main__":
    try:
        main()
    except DBusError as e:
        sys.exit("error: %s" % e)
    except KeyboardInterrupt:
        sys.exit("interrupted")
