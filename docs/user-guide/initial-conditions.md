# Grid and initial condition

`INPUT/ic.tec` (or `ic.vtm`, `ic.szplt`, with `ic-format`) gives both the grid and the initial state, in the format of
MOSE: a structured multi-block file with **one cell in `j` and in `k`**, one zone per block.

- **Nodes**: `x`, `y`, `z`. The abscissae `x` must be strictly monotonic along `i`; they may decrease. The `y` and `z`
  of the four nodes of a station give the cross-section area, according to `[MOSE-Q1D-Geometry] cross-section`:

    | Value | Area of a station |
    |---|---|
    | `round-y` | circle of radius the largest `|y|` of its nodes (default) |
    | `round-z` | circle of radius the largest `|z|` |
    | `rectangular` | (range of `y`) × (range of `z`) |

- **Cell centres**, in this order: `rho(1)` to `rho(nsc)` (partial densities, in the order of the species of
  `phase.txt`), `u` (the velocity along `x`), `v`, `w` (ignored), `p`. Further variables are ignored.

All quantities are in SI units. A solution of MOSE-Q1D can be used as initial condition.

```
VARIABLES = "x" "y" "z" "rho(1)" "u" "v" "w" "p"
ZONE T="B1", I=3, J=2, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED)
0.0 0.5 1.0  0.0 0.5 1.0  0.0 0.5 1.0  0.0 0.5 1.0
0.0 0.0 0.0  0.1 0.1 0.1  0.0 0.0 0.0  0.1 0.1 0.1
0.0 0.0 0.0  0.0 0.0 0.0  0.1 0.1 0.1  0.1 0.1 0.1
1.18 1.18
0.0 0.0
0.0 0.0
0.0 0.0
101325.0 101325.0
```
