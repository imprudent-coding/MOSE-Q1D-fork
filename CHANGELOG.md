# Changelog

All notable changes to MOSE-Q1D are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and MOSE-Q1D follows
[Semantic Versioning](docs/development/versioning.md).

## [Unreleased]

### Fixed

- Mixtures with many species: a line of `bc.txt` and the list of the output variables were cut at 1024 characters, so
  that an inlet with the mass fractions of about 50 species or more could not be read. The limit is now 32768, and a
  longer line of `bc.txt` stops the run with a message that names it.

## [1.0.0] - 2026-12-21

First release: the quasi-one-dimensional solver of the family of MOSE, with its case format, source structure and
libraries.

### Added

- Quasi-1D Euler equations for multi-species ideal-gas mixtures on multi-block domains: round or rectangular cross
  sections from the mesh, frozen, finite-rate (with Strang splitting) and equilibrium chemistry.
- MUSCL reconstruction with five limiters; Riemann solvers `HLLC`, `HLLC+Tramel`, `HLLC+Chen`, `HLLE`, `HLLE++`,
  `SLAU`, `SLAU2`, `AUSM+`, `AUSM+M`, `LMRoe`, `MiczekRoe`, `LLF`/`Rusanov` and `exact`; Tramel and Chen shock
  detectors.
- Explicit Euler, RK2 and RK3, on conservative or primitive variables; time-accurate runs and local time stepping.
- Boundary conditions of MOSE that apply to a duct end: `101`, `201`, `300`, `400`, `401` to `408`, `410`, `420` and
  `501`, in the `bc.txt` format of MOSE.
- `input.ini` with a parameter registry, checked at start and read again during the run.
- Tecplot (ASCII and binary) and VTK initial conditions and solutions, probes, residual history, exact restarts.
- OpenMP.
- Test suite with CTest, documentation site, `install.sh`, semantic versioning of the dependencies.
