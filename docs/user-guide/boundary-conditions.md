# Boundary conditions

`INPUT/bc.txt` has the format of MOSE: a line

```
<block> <i> <j> <k> <face> <type>
```

followed, for the types that have data, by a property line. Each block needs a record for **face 1** (`i = 1`) and for
**face 2** (`i = ni`), with `j = k = 1`. Faces 3 to 6 are the lateral ones: they may be listed, with the types `0`,
`101`, `200`, `201`, `300` or `400`, and have no effect.

## Types

| Type | Condition | Property line |
|:----:|---|---|
| `101` | block connection | `bs is js ks fs d11 d12 d21 d22` |
| `201` | periodic connection | `bs is js ks fs d11 d12 d21 d22` |
| `300` | slip wall | none |
| `400` | extrapolation | none |
| `401` | inlet: total temperature and pressure | `T0, p0, alpha, beta, rel, massf` |
| `402` | inlet: total temperature, total pressure in time | `T0, p0_file, alpha, beta, rel, massf` |
| `403` | inlet: mass flux and total temperature | `T0, g, alpha, beta, rel, massf` |
| `404` | inlet: mass flux and static temperature | `T, g, alpha, beta, rel, massf` |
| `405` | supersonic inlet | `mach, T, p, alpha, beta, rel, massf` |
| `406` | outlet: back pressure | `p_back, rel` |
| `407` | ambient | `T0, p0, p_back, alpha, beta, rel, massf` |
| `408` | inlet: velocity and static temperature | `T, un, alpha, beta, rel, massf` |
| `410` | assigned state from a file | `file[, periodic]` |
| `420` | choked nozzle inlet | `T0, p0, p_sub, p_sup, g, rel, massf` |
| `501` | manifold | `gid, role, K, rel, mdot_ratio, p0_ratio, dh0` |

- `alpha`, `beta`: the flow enters along the axis, so both are `normal` (or 0).
- `g` (kg/(m² s)) and `un` (m/s) are positive into the domain.
- `rel`, between 0 and 1: weight of the imposed value in `404` (mass flux), `405` (Mach number and pressure), `408`
  (velocity), `406` (back pressure) and `501` (outlet pressure), against that of the end cell; 1 imposes it in full.
  The other types ignore it.
- `massf`: one mass fraction per species.

## Behaviour

**Connections (`101`, `201`)**: each record names the donor block, its end cell and face; the two records point at each
other. The flux of the face is that of the interior scheme.

**Outlet (`406`)**: a subsonic exit takes the back pressure; a supersonic one keeps the state of the end cell. When the
gas of the end cell moves into the domain, the face is a wall.

**Inlets at total conditions (`401`, `402`, `407`)**: the gas enters when the reservoir can push it in, sonic at most.
Otherwise `401` and `402` are walls, and `407` is an outlet to `p_back`.

**Other inlets (`403`, `404`, `405`, `408`, `420`)**: they let no gas out, and are walls while the gas of the end cell is
at rest or moves out (`420` also when `p >= p0`). A duct at rest starts from a `401`, `402` or `407` end.

**Velocity inlet and reflections**: a velocity or mass-flux inlet against a back pressure imposed in full reflects
acoustic waves with little damping, and a steady run may not converge. Relaxing the outlet (`406` with `rel` of about
0.1) lets the waves out and leaves the steady state unchanged.

**Choked nozzle (`420`)**: the pressure `p` of the end cell selects the state:

| Pressure | Inflow |
|---|---|
| `p_sub <= p < p0` | subsonic, with the total state (`T0`, `p0`) |
| `p_shock <= p < p_sub` | subsonic, with `T0` and the mass flux `g` |
| `p < p_shock` | supersonic, the design exit state of the nozzle of mass flux `g` |

`p_shock` is the pressure behind a normal shock at the design state. `p_sup` selects nothing: it is checked
(`0 < p_sup <= p_sub < p0`). `g` cannot exceed the choked mass flux of the reservoir.

**Manifold (`501`)**: the gas leaving the outlet ends of group `gid` (`role = 1`), mixed, comes back through its inlet
ends (`role = 2`) with mass flux `mdot_ratio * mdot_out / A_in` and total enthalpy `h0_out - dh0`. The outlet pressure
follows from the total pressure `p0_in / p0_ratio + K q_out`. The records of a group share `K`, `rel`, `mdot_ratio`,
`p0_ratio` and `dh0`. With `K = 0`, both ratios 1 and `dh0 = 0` the plenum is loss-free.

**Assigned state in time (`402`)**: the file holds pairs `time p0` in SI units, one per line, in increasing time; a line
with the word `periodic` repeats the table. Values are interpolated linearly; steady runs take that of time 0.

**Assigned state (`410`)**: the state across the face is read from a Tecplot ASCII file, one zone per block and time,
with `SOLUTIONTIME` and the title `T="B<block>_..."`. The variables are found by name: `u`, `p` and at least one
`rho(N)`. Of the zones of a block at one time, the nearest to the face in `x` is used, with the mean of its values.
`periodic` after the file name repeats the file in time.

```
VARIABLES = "x" "y" "z" "p" "u" "v" "w" "rho(1)"
ZONE T="B1_T1", I=2, J=2, SOLUTIONTIME=0.0
0 0 0 0
0 1 0 1
0 0 1 1
101325.0
50.0
0.0
0.0
1.18
```

## Example

A reservoir at one end and a back pressure at the other, one block of 100 cells, one species:

```
1 1 1 1 1 401
300.0, 200000.0, normal, normal, 1.0, 1.0
1 100 1 1 2 406
101325.0, 1.0
```
