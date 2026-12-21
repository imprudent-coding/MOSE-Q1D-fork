# Input file

`input.ini` is an INI file. All keys, defaults and allowed values are in the [registry](reference/registry.md); a key
that MOSE-Q1D does not read gives a warning at start, and a missing required key or a value out of range stops the run.

## A complete example

```ini
[MOSE-Q1D-Parameters]
time-threshold = 0.20

[MOSE-Q1D-IO]
sol-dtime = 0.05
sol-overwrite = false
shell-diter = 100

[MOSE-Q1D-Physics]
equations = euler
chemistry = frozen

[MOSE-Q1D-Geometry]
cross-section = round-y

[MOSE-Q1D-Numerics]
cfl = 0.9
time-accurate = true
time-scheme = RK3
space-reconstruction = MUSCL
flux-limiter = mc
riemann-solver = HLLC
```

`time-scheme`, `cfl`, `time-accurate` and `space-reconstruction` are required.

## Time-accurate and steady runs

With `time-accurate = true` every cell advances with the smallest time step of the domain. With
`time-accurate = false` every cell takes its own time step, which only the converged, steady solution makes sense of.

A run stops when it reaches

- `iter-threshold` iterations of this run (after a restart, the count starts again), or
- the simulation time `time-threshold`, or
- for a steady run, a density residual below `res-threshold` times that of the first iteration.

The last time step is not shortened to land on `time-threshold` or on an output time.

## Reading the file again during a run

Every `ini-diter` iterations `input.ini` is read again: keys such as `cfl`, the thresholds and the output frequencies
take effect; keys that define the set-up keep their values. `ini-error` decides whether a wrong file is ignored with a
warning or stops the run.
