# Input Parameters

MOSE-Q1D reads `input.ini` again every `ini-diter` iterations. The column *During the run* says what such a reading does with each key:

- **taken**: the run takes the value written.
- **fixed**: the run keeps the value it read at its start; another value is an error of the reading, which `ini-error` decides.
- **start only**: the key serves the start of the run; a reading leaves it as it was.

## MOSE-Q1D-Parameters

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| newrun | true | true , false |  no | start only | Start a new simulation (false = restart) |
| res-threshold | 1e-10 | > 0 |  no | taken | Residual convergence threshold, relative to the first iteration (steady runs only) |
| time-threshold | 1e30 | > 0 |  no | taken | Maximum simulation time |
| iter-threshold | 1000000000 | > 0 |  no | taken | Maximum number of iterations |

## MOSE-Q1D-IO

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| ic-format | tecplot ascii | tecplot ascii, tecplot binary, vtk ascii, vtk raw |  no | start only | Initial condition (INPUT/ic.*) format |
| sol-format | tecplot ascii | tecplot ascii, tecplot binary, vtk ascii, vtk raw |  no | fixed | Solution (OUTPUT/field.*) format |
| sol-diter | 1000000000 | > 0 |  no | taken | Solution output iter frequency |
| sol-dtime | 1e30 | > 0 |  no | taken | Solution output time frequency |
| sol-overwrite | true | true, false |  no | taken | Overwrite solution files |
| sol-variables | thermo |  |  no | fixed | Extra solution variables: thermo (adds g, R and the cross-section area A), none |
| res-diter | 1 | > 0 |  no | taken | Residual history iter frequency |
| shell-diter | 1 | > 0 |  no | taken | Shell update iter frequency |
| ini-diter | 10000 | > 0 |  no | taken | input.ini update iter frequency |
| ini-error | warn | warn, stop |  no | taken | input.ini read again with an error: warn and keep the values held before the reading, or stop (at set-up every error stops) |

## MOSE-Q1D-Probes

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| probe1 | probe-placeholder |  |  no | fixed | Probe file name |

## <probe-name>

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| variables | none |  |  no | fixed | Probe variables to write |
| dtime | 1e30 | > 0 |  no | fixed | Probe output time frequency |
| diter | 1000000000 | > 0 |  no | fixed | Probe output iter frequency |
| index-position | 0 0 | >= 0 |  no | fixed | Probe location by index: block and cell |
| position | 0.0 |  |  no | fixed | Probe location by abscissa x [m] |

## MOSE-Q1D-Numerics

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| time-scheme | euler | euler, RK2, RK3 | yes | fixed | Time integration solver |
| cfl | 0.5 | > 0 | yes | taken | CFL number of the convective spectral radius |
| cfl-rise-threshold | 0 | >= 0 |  no | taken | CFL rise threshold |
| time-accurate | .false. | logical | yes | fixed | Time accurate switch |
| integration-variables | cons | cons, prim |  no | fixed | Integration variables: cons, prim (linearised primitive update) |
| space-reconstruction |  | MUSCL, first-order | yes | fixed | Space reconstruction method |
| flux-limiter |  | vanalbada, minmod, superbee, vanleer, mc |  no | fixed | Flux limiter for MUSCL reconstruction (van Leer if omitted; ignored with first-order) |
| riemann-solver | HLLC | HLLC, HLLC+Tramel, HLLC+Chen, HLLE, HLLE++, SLAU, SLAU2, LMRoe, MiczekRoe, AUSM+, AUSM+M, LLF, Rusanov, exact |  no | fixed | Riemann solver |
| shock-detector |  | Tramel, Chen |  no | fixed | Pressure sensor that weighs the reconstruction slopes and the AUSM+M dissipation (AUSM+M: Chen when omitted) |
| riemann-options-Mco | 0.0 | >= 0 |  no | taken | Low-Mach acoustic-dissipation cutoff Mach (floor) |

## MOSE-Q1D-Geometry

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| cross-section | round-y | round-y, round-z, rectangular |  no | fixed | Cross section of the duct, from the mesh: round-y, round-z (radius = largest |y| or |z| of the nodes of a station), rectangular (height in y times width in z) |

## MOSE-Q1D-Physics

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| equations | euler | euler |  no | fixed | Gas dynamics equations |
| chemistry | frozen | frozen, finite-rate, equilibrium |  no | fixed | Chemistry model |

## MOSE-Q1D-Chemistry

| Parameter | Default | Allowed | Required | During the run | Description |
|-----------|---------|---------|----------|----------------|-------------|
| exclude-blocks | none |  |  no | fixed | Blocks to exclude from chemistry (finite-rate and equilibrium) |
| ode-solver | H-radau5 | H-radau5, H-rodas, H-sdirk4, H-dopri5, radau2a, lobatto3c, gauss, radau1a, ros2, ros3, ros4, rodas3, rodas4, sdirk2a, sdirk2b, sdirk3a, sdirk4a, sdirk4b, dodesol |  no | fixed | ODE solver for chemistry |
| ode-max-steps | 100000 | > 0 |  no | fixed | Maximum ODE integration steps |
| ode-analytical-jacobian | .false. | logical |  no | fixed | Use the mechanism analytical Jacobian instead of finite differences |
| ode-relative-tol-species | 1e-5 | > 0 |  no | fixed | ODE relative tolerance for species |
| ode-relative-tol-temperature | 1e-5 | > 0 |  no | fixed | ODE relative tolerance for temperature |
| ode-absolute-tol-species | 1e-5 | > 0 |  no | fixed | ODE absolute tolerance for species |
| ode-absolute-tol-temperature | 1e-5 | > 0 |  no | fixed | ODE absolute tolerance for temperature |
