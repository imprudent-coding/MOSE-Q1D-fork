# User Guide

MOSE-Q1D is run from a case folder, without arguments:

```
case/
├── input.ini                     # run control and options
├── INPUT/
│   ├── ic.tec                    # grid and initial condition
│   ├── bc.txt                    # boundary conditions
│   ├── phase.txt                 # species of the gas
│   ├── thermo.dat                # thermodynamic tables
│   ├── composition.txt           # elements of the species (equilibrium chemistry)
│   └── chemistry-*.dat, *.txt    # reaction tables (finite-rate chemistry)
└── OUTPUT/                       # written by the run
```

```bash
export OMP_NUM_THREADS=4
/path/to/bin/MOSE-Q1D
```

| Page | Content |
|---|---|
| [Input file](input-file.md) | the sections of `input.ini` and how a run ends |
| [Grid and initial condition](initial-conditions.md) | the format of `INPUT/ic.*` |
| [Boundary conditions](boundary-conditions.md) | the records of `INPUT/bc.txt` |
| [Gas and chemistry](gas-and-chemistry.md) | phase, thermodynamic and reaction files |
| [Output and restart](output-and-restart.md) | solutions, probes, residual history, restart |
| [Parameter registry](reference/registry.md) | every key, its default and allowed values |

## Running a MOSE case

A one-dimensional inviscid MOSE case (one cell in `j` and `k`) runs in MOSE-Q1D after renaming the sections of
`input.ini` from `[MOSE-...]` to `[MOSE-Q1D-...]`. The initial condition, `bc.txt` and the gas files are read as they are.
The cross-section areas come from the nodes of the mesh, as `[MOSE-Q1D-Geometry] cross-section` says.
