<p align="center">
  <h1 align="center">MOSE-Q1D</h1>
  <p align="center"><b>Quasi-one-dimensional solver for compressible reacting flows</b></p>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/language-Fortran-734f96.svg" alt="Language: Fortran">
  <img src="https://img.shields.io/badge/license-GPLv3-blue.svg" alt="License: GPLv3">
</p>

---

MOSE-Q1D solves the quasi-one-dimensional Euler equations for multi-species gas mixtures in ducts of variable cross
section, with frozen, finite-rate or equilibrium chemistry, on multi-block domains. It is the quasi-1D sibling of
MOSE: same case format, same source structure and same libraries, so a one-dimensional MOSE case runs in MOSE-Q1D with
its sections renamed from `[MOSE-...]` to `[MOSE-Q1D-...]`.

## Features

- **Flow**: time-accurate and steady runs; round or rectangular cross sections taken from the mesh; block connections
  and periodicity.
- **Numerics**: MUSCL reconstruction with five limiters, thirteen Riemann solvers, shock detectors, explicit Runge–Kutta
  with local time stepping.
- **Reacting gases**: multi-species mixtures, finite-rate kinetics or chemical equilibrium.
- **Boundaries**: reservoir, mass-flux, velocity and supersonic inlets, back-pressure and ambient outlets, a choked
  nozzle inlet, time-dependent profiles, a manifold.
- **Parallel execution**: OpenMP.
- **Input and output**: Tecplot (ASCII and binary) and VTK, probes, exact restarts.

## Quick Start

### Prerequisites

| Requirement | Details |
|---|---|
| **CMake** | ≥ 3.23 |
| **Fortran compiler** | GNU (`gfortran`) or Intel/oneAPI (`ifx`) |
| **C/C++ compiler** | Required: the CMake project enables C and C++ |
| **Python 3 with numpy** | For the tests only |

### Build

```bash
git clone --recurse-submodules https://github.com/MarcoGrossi92/MOSE-Q1D.git
cd MOSE-Q1D
./install.sh build --compilers=gnu --use-openmp
```

The executable is placed in `bin/MOSE-Q1D`. See [Installation](docs/getting-started/installation.md) for all options.

### Run the Sod shock tube

```bash
cd test/1D/Sod79
../../../bin/MOSE-Q1D          # reads input.ini and INPUT/, writes OUTPUT/
```

See the [Quick Start](docs/getting-started/quick-start.md) for a walkthrough.

### Test

```bash
ctest --test-dir build --output-on-failure -j 4
```

## Dependencies

| Library | Role |
|---|---|
| [FLINT](https://github.com/MarcoGrossi92/FLINT) | Thermodynamic and chemical kinetics database |
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format I/O (Tecplot, VTK) |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE solver library (stiff chemistry integration) |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser |

Optional external libraries: **OpenMP**, **TecIO**.

## Project Structure

```
MOSE-Q1D/
├── src/
│   ├── app/           # Main application and the generator of the parameter registry
│   └── lib/           # Solver library sources
├── lib/               # Dependencies (ORION, OSLO, FLINT releases; FiNeR submodule)
├── test/              # Test suite (CTest) and verification cases
│   ├── 1D/            #   verification cases
│   ├── checks/        #   boundary conditions, restart, OpenMP, chemistry, input errors
│   └── common/        #   shared gas tables and Python helpers
├── docs/              # Documentation source (Zensical, mkdocs.yml)
├── cmake/             # CMake modules
├── install.sh         # Build helper script
└── CMakeLists.txt
```

## Documentation

The documentation source is in [`docs/`](docs/index.md): installation, user guide with the parameter and
boundary-condition reference, theory and development. Build the site with `pip install -r requirements-docs.txt` and
`zensical serve`.

## License

MOSE-Q1D is free and open-source software released under the [GNU General Public License v3.0](LICENSE).
