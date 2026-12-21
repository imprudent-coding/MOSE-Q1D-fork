# Numerical methods

## Finite volumes

Each cell \(i\), of volume \(V_i\) between the faces \(i-1\) and \(i\), evolves as

$$
V_i \frac{d\mathbf{U}_i}{dt} + \mathbf{F}_i A_i - \mathbf{F}_{i-1} A_{i-1}
  = \left(0,\; \bar p_i (A_i - A_{i-1}),\; 0\right)^T
$$

where \(\bar p_i\) is the mean of the reconstructed pressures at the two faces of the cell, on the side of the cell.
The volume of a cell is that of a cylinder of the mean radius of its two faces times its length.

## Reconstruction

`first-order`, or `MUSCL`: the partial densities, velocity and pressure are reconstructed linearly with one of the
limiters `minmod`, `vanalbada`, `vanleer`, `mc` or `superbee`, on cells of any length. A shock detector (`Tramel`,
`Chen`) can scale the slopes: it is used by the solvers that need it, and by `shock-detector`.

## Riemann solvers

| `riemann-solver` | Family |
|---|---|
| `HLLC`, `HLLE` | Harten, Lax, van Leer |
| `HLLC+Tramel`, `HLLC+Chen`, `HLLE++` | shock-stable and low-Mach variants, with a shock detector |
| `AUSM+`, `AUSM+M` | advection upstream splitting |
| `SLAU`, `SLAU2` | low-dissipation AUSM-type |
| `LMRoe`, `MiczekRoe` | low-Mach Roe |
| `LLF`, `Rusanov` | local Lax–Friedrichs |
| `exact` | Godunov, exact Riemann solver |

`AUSM+M`, `HLLC+Chen` and `LMRoe` need a cutoff Mach number, `riemann-options-Mco`.

## Boundaries

The flux of a boundary face is computed from the state of the end cell and the data of the condition, along the
Riemann invariant that leaves the domain. Connections and assigned states use the interior scheme with ghost cells.
See [Boundary conditions](../user-guide/boundary-conditions.md).

## Time integration

Explicit `euler`, `RK2` or `RK3` (strong stability preserving), updating the conservative variables (`cons`) or, with
`prim`, the primitive ones through a linearised update. The time step of a cell is

$$
\Delta t_i = \mathrm{CFL} \, \frac{\Delta x_i}{|u_i| + a_i}
$$

Time-accurate runs use the smallest one everywhere; steady runs use local time steps. `cfl-rise-threshold` ramps the
CFL number linearly over the first iterations. Finite-rate chemistry is split from the flow with Strang's scheme.
