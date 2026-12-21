# Quick Start: the Sod shock tube

The folder `test/1D/Sod79` is a complete case: a duct of length 1 with a pressure and density jump in the middle.

```
Sod79/
├── input.ini          # run control and numerical options
└── INPUT/
    ├── ic.tec         # grid and initial condition
    ├── bc.txt         # boundary conditions at the two ends
    ├── phase.txt      # species of the gas
    └── thermo.dat     # thermodynamic tables
```

Run it from the case folder:

```bash
cd test/1D/Sod79
../../../bin/MOSE-Q1D
```

The run ends at the time `time-threshold` of `input.ini`. The results are in `OUTPUT/`:

- `field.tec`: the grid, the initial mesh variables and `rho(1)`, `u`, `v`, `w`, `p`, `T`, `g`, `R`, `A` at the cell
  centres;
- `residual-history.dat`: iteration, time and the norms of the changes of density, velocity and pressure.

The verification script compares the solution with the exact one on three grids:

```bash
python3 verify.py
```
