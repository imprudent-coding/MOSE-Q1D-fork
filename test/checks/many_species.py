"""An inlet with the mass fractions of 100 species: its property line in bc.txt and the list of the output variables are
longer than 1024 characters. The species have the properties of air, so that the flow stays uniform while the gas of
the inlet replaces the one of the duct."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common" / "python"))
from mose_q1d_test import GAMMA, R_AIR, RU, case, check, finish, require, run, solution, write_bc, write_ini, Block  # noqa: E402

NS, N = 100, 10
T, P, U = 300.0, 1.0e5, 100.0
CP = GAMMA * R_AIR / (GAMMA - 1)

folder = case("many-species", air=False)
with open(folder / "INPUT" / "phase.txt", "w") as f:
    f.write("ideal-gas phase\n" + "".join(f"s{s+1} {RU / R_AIR:.6f}\n" for s in range(NS)))
with open(folder / "INPUT" / "thermo.dat", "w") as f:
    f.write('TITLE = "Mass Thermodynamic Properties"\n'
            'VARIABLES = "Temperature", "Cp", "Enthalpy", "Entropy", "dCp"\n')
    table = "".join(f"{t:.1f} {CP:.6f} {CP * t:.6f} {CP * np.log(t):.6f} 0.0\n" for t in range(1, 601))
    for s in range(NS):
        f.write(f'ZONE T="s{s+1}"\nI=600, F=POINT\n{table}')

block = Block(0.0, 1.0, N)
rho = P / (R_AIR * T)
inlet = np.arange(1.0, NS + 1)
inlet /= inlet.sum()
with open(folder / "INPUT" / "ic.tec", "w") as f:
    names = " ".join(f'"rho({s+1})"' for s in range(NS))
    f.write(f'VARIABLES = "x" "y" "z" {names} "u" "v" "w" "p"\n')
    f.write(f'ZONE T="B1", I={N+1}, J=2, K=2, DATAPACKING=BLOCK, '
            f'VARLOCATION=([1-3]=NODAL,[4-{NS+7}]=CELLCENTERED)\n')
    one, zero = np.ones(N + 1), np.zeros(N + 1)
    data = [np.tile(block.x, 4), np.concatenate([zero, one, zero, one]), np.concatenate([zero, zero, one, one])]
    data += [np.full(N, rho / NS)] * NS + [np.full(N, U), np.zeros(N), np.zeros(N), np.full(N, P)]
    for values in data:
        f.write("\n".join(f"{v:.17e}" for v in values) + "\n")

T0 = T + U**2 / (2 * CP)
p0 = P * (T0 / T)**(GAMMA / (GAMMA - 1))
line = f"{T0:.12f}, {p0:.12e}, normal, normal, 1.0, " + ", ".join(f"{y:.16e}" for y in inlet)
require(f"the property line has more than 1024 characters ({len(line)})", len(line) > 1024)
write_bc(folder, [block], [((401, line), (406, f"{P}, 1.0"))])
write_ini(folder, Parameters={"time-threshold": 0.1}, IO={"shell-diter": 100}, Physics={"equations": "euler"},
          Numerics={"cfl": 0.5, "time-accurate": True, "time-scheme": "RK2", "space-reconstruction": "MUSCL"})
run(folder)

zone = solution(folder)[0]
partial = np.array([zone[f"rho({s+1})"] for s in range(NS)])
check("mass fractions against those of the inlet", np.abs(partial / partial.sum(0) - inlet[:, None]).max(), 1.0e-8)
check("velocity", np.abs(zone["u"] - U).max() / U, 1.0e-5)
check("pressure", np.abs(zone["p"] - P).max() / P, 1.0e-5)
check("temperature", np.abs(zone["T"] - T).max() / T, 1.0e-5)
finish()
