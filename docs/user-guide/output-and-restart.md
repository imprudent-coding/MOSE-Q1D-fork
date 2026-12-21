# Output and restart

## Solutions

`OUTPUT/field.tec` (`.vtm` or `.szplt` with `sol-format`) is written at the end of the run and every `sol-diter`
iterations or `sol-dtime` seconds. With `sol-overwrite = false` the solutions are numbered `field1`, `field2`, ...

The variables at the cell centres are `rho(1..nsc)`, `u`, `v`, `w`, `p`, `T` and, with `sol-variables = thermo`
(default), the ratio of specific heats `g`, the gas constant `R` and the cross-section area `A`. The solution time of a
steady run is minus the iteration.

## Residual history

`OUTPUT/residual-history.dat` has, every `res-diter` iterations: iteration, time, and the norms over the cells of the
changes of density, velocity and pressure in one step.

## Probes

A probe writes the history of chosen variables in one cell.

```ini
[MOSE-Q1D-Probes]
probe1 = exit

[exit]
index-position = 1 100     ; block and cell; or: position = 0.95 (nearest cell centre)
variables = p T u M
diter = 10                 ; every 10 iterations; or: dtime = 1e-5
```

`OUTPUT/exit.txt` has one row per output: the iteration (`diter`) or the time (`dtime`) and the variables, among
`rho(n)`, `u`, `v`, `w`, `p`, `T`, `M`.

## Restart

```ini
[MOSE-Q1D-Parameters]
newrun = false
```

restarts from `OUTPUT/field.*`, or from the last numbered solution. The boundary conditions, the mesh and the gas files
are read again from `INPUT/`. The residual history and the probe files are continued. A restarted run gives the same
bytes as an uninterrupted one.

A steady solution can start a time-accurate run (at time 0), and a time-accurate one a steady run.
