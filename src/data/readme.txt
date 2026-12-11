the DNS code writes all the output files to this folder by default

For the advective outlet (velocity BC 'A' at X max), provide data/u_adv
before starting the simulation: exactly ng(3) finite real velocities,
one per line, in global Z order (k = 1 ... ng(3), without halo values).
The profile is loaded once at startup, broadcast to all MPI ranks, and
used directly, including on restart. There is no averaging, smoothing,
minimum velocity or multiplicative 0.2 factor.

Tripping coefficients use the same suffix as the per-field checkpoints:
fld_0001_u.bin <-> trip_0001.dat (or the time-step suffix without a slot limit).
trip_save.dat is an independent copy of the latest coefficients. Without
rotation in overwrite mode, fld_u.bin etc. and trip_save.dat are written directly.
Old grouped fld.bin checkpoints remain readable when no fld_u.<ext> is present.
See ../../docs/LOCAL_CHANGES.md for the migration and restart rules.
