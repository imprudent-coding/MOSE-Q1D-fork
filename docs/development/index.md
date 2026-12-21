# Developer Guide

## Source layout

The layout is that of MOSE.

```
src/
├── app/               # main program, DocGen (registry page of the documentation)
└── lib/
    ├── base/          # global sizes, data types, time series, timers
    ├── config/        # parameter registry, input.ini, set-up of the schemes
    ├── io/            # gas files, solutions, boundary conditions, probes
    ├── physics/       # chemistry
    ├── numerics/
    │   ├── fluxes/    # residual, shock detectors, riemann/, bc/
    │   ├── space/     # reconstruction, limiters, ghost cells
    │   └── time/      # time step, explicit/ (Runge-Kutta, update, Strang)
    ├── diagnostic/    # residual norms
    └── driver/        # setup, solve and postprocess wrappers
```

A run is `setup`, then `solve` and `postprocess` until the end (`src/app/main.f90`). `solve` takes an external
subroutine, called after each residual, through which a program linking the library can add source terms.

Modules are named `MOSE_Q1D_...`. Primitive arrays are `P(1:nsc+2, 1-gc:ni+gc)`: partial densities, velocity along
growing `i`, pressure; `gc = 2` ghost cells.

## Adding a parameter

Register it in one of `src/lib/config/Register_*.f90` with its default and allowed values, then run `bin/DocGen` from
the repository root to regenerate the [registry page](../user-guide/reference/registry.md).

## Pages

- [Testing](testing.md)
- [Versioning](versioning.md)
