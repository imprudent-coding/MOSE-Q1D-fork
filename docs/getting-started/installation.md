# Installation

## Prerequisites

| Requirement | Details |
|---|---|
| CMake | 3.23 or later |
| Fortran compiler | GNU (`gfortran`) or Intel oneAPI (`ifx`) |
| C and C++ compilers | the CMake project enables C and C++ |
| Git and network access | the configure step fetches ORION, OSLO, FLINT and the libraries of FiNeR |
| Python 3 with numpy | tests only |

## Build

```bash
git clone --recurse-submodules https://github.com/MarcoGrossi92/MOSE-Q1D.git
cd MOSE-Q1D
./install.sh build --compilers=gnu --use-openmp
```

The executable is `bin/MOSE-Q1D`. The script writes `CMakePresets.json`, so later rebuilds are:

```bash
./install.sh compile
```

| Option of `build` | Effect |
|---|---|
| `--compilers=gnu` or `intel` | compiler family; without it CMake decides |
| `--use-openmp` | OpenMP parallel loops |
| `--use-tecio` | binary Tecplot files (`.szplt`) through TecIO |
| `--no-ipo` | no link-time optimization |
| `--include-orion=<path>`, `--include-flint=<path>`, `--include-oslo=<path>`, `--include-finer=<path>` | build a local checkout of a library |
| `--update-deps` | select again the newest accepted releases of ORION, OSLO and FLINT |

## Building with CMake directly

```bash
git submodule update --init lib/FiNeR
cmake -B build -DCMAKE_BUILD_TYPE=RELEASE -DUSE_OPENMP=ON
cmake --build build -j
```

`CMAKE_BUILD_TYPE` is `RELEASE`, `TESTING` or `DEBUG`. The libraries and their releases are described in
[Versioning](../development/versioning.md).

## Run the tests

```bash
ctest --test-dir build --output-on-failure -j 4
```
