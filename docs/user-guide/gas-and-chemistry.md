# Gas and chemistry

The gas is a mixture of ideal gases with temperature-dependent properties, described by the files of the
[FLINT](https://github.com/MarcoGrossi92/FLINT) library, as in MOSE.

| File of `INPUT/` | Content | Needed |
|---|---|---|
| `phase.txt` | names and molecular weights of the species | always |
| `thermo.dat` | thermodynamic tables | always |
| `composition.txt` | elements of the species | `chemistry = equilibrium` |
| `chemistry-Arrhenius.dat`, `chemistry-info.txt` and other reaction tables | kinetic mechanism | `chemistry = finite-rate` |

## Chemistry models

`[MOSE-Q1D-Physics] chemistry` selects:

- `frozen`: the composition is carried by the flow;
- `finite-rate`: the kinetics of each cell is integrated over the time step, at constant volume, with Strang splitting:
  half a flow step, the chemistry step, half a flow step;
- `equilibrium`: every cell is brought to chemical equilibrium at constant energy and volume.

`[MOSE-Q1D-Chemistry]` sets the ODE solver, its tolerances and the blocks excluded from chemistry; see the
[registry](reference/registry.md). The default tolerances are loose: for conservation of the mass to round-off, tighten
`ode-absolute-tol-species` (for instance `1e-12`).
