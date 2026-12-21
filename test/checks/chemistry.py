"""Chemistry in a closed duct with a uniform hot gas (H2/O2/Ar, the mechanism of 1D/Fer14), a constant-volume reactor:
finite-rate chemistry reaches in time the state that equilibrium chemistry gives at once, and both keep the mass and
leave the gas at rest."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common" / "python"))
from mose_q1d_test import RU, case, check, finish, run, solution, write_bc, write_ini, Block  # noqa: E402

SOURCE = HERE.parent / "1D" / "Fer14"
# H2 O2 H O OH HO2 H2O2 H2O AR
W = np.array([2.016, 31.998, 1.008, 15.999, 17.007, 33.006, 34.014, 18.015, 39.95])
Y = np.array([0.0127, 0.1013, 0, 0, 0, 0, 0, 0, 0.886])
T0, P0, N = 1500.0, 1.0e5, 10


def solve(model, time):
    folder = case(f"reactor-{model}", SOURCE)
    block = Block(0.0, 1.0, N, p=P0)
    rho = P0 / (RU * np.sum(Y / W) * T0)
    with open(folder / "INPUT" / "ic.tec", "w") as f:
        names = " ".join(f'"rho({s+1})"' for s in range(W.size))
        f.write(f'VARIABLES = "x" "y" "z" {names} "u" "v" "w" "p"\n')
        f.write(f'ZONE T="B1", I={N+1}, J=2, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-16]=CELLCENTERED)\n')
        ones = np.ones(N + 1)
        data = [np.tile(block.x, 4), np.concatenate([0 * ones, ones, 0 * ones, ones]),
                np.concatenate([0 * ones, 0 * ones, ones, ones])]
        data += [np.full(N, rho * y) for y in Y] + [np.zeros(N)] * 3 + [np.full(N, P0)]
        for values in data:
            f.write("\n".join(f"{v:.17e}" for v in values) + "\n")
    write_bc(folder, [block], [((300, None), (300, None))])
    write_ini(folder, Parameters={"time-threshold": time}, IO={"shell-diter": 100},
              Physics={"equations": "euler", "chemistry": model},
              Numerics={"cfl": 0.5, "time-accurate": True, "time-scheme": "RK2", "space-reconstruction": "MUSCL"})
    with open(folder / "input.ini", "a") as f:     # tight tolerances: the integration keeps the mass
        f.write("[MOSE-Q1D-Chemistry]\node-relative-tol-species = 1e-9\node-absolute-tol-species = 1e-12\n"
                "ode-relative-tol-temperature = 1e-9\node-absolute-tol-temperature = 1e-8\n")
    run(folder)
    return solution(folder)[0], rho


finite, rho = solve("finite-rate", 5.0e-3)
equilibrium, _ = solve("equilibrium", 1.0e-4)
for name, zone in (("finite-rate", finite), ("equilibrium", equilibrium)):
    partial = np.array([zone[f"rho({s+1})"] for s in range(W.size)])
    check(f"{name}: change of density", np.abs(partial.sum(0) - rho).max() / rho, 1.0e-10)
    check(f"{name}: velocity [m/s]", np.abs(zone["u"]).max(), 1.0e-8)
    print(f"  {name}: T = {zone['T'][0]:.2f} K, p = {zone['p'][0]:.1f} Pa")
check("difference of T", np.abs(finite["T"] - equilibrium["T"]).max() / equilibrium["T"][0], 5.0e-3)
check("difference of p", np.abs(finite["p"] - equilibrium["p"]).max() / equilibrium["p"][0], 5.0e-3)
for s, name in ((7, "H2O"), (1, "O2")):
    difference = np.abs(finite[f"rho({s+1})"] - equilibrium[f"rho({s+1})"]).max() / rho
    check(f"difference of the mass fraction of {name}", difference, 2.0e-3)
finish()
