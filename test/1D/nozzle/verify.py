"""Steady flow in a converging-diverging duct, from a reservoir (401) to a back pressure (406), against the exact
quasi-1D solution of a perfect gas: supersonic exit, a normal shock in the diverging part, subsonic throughout.

The duct has A(x) = 0.01 (1 + 1.5 (2x - 1)^2) m2 on [0, 1], a round section; the run starts from the reservoir
pressure at 50 m/s and converges with local time steps."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "common" / "python"))
from mose_q1d_test import (Block, GAMMA as G, R_AIR, case, check, finish, require, run, solution, write_bc,  # noqa: E402
                       write_ic, write_ini)

P0, T0 = 2.0e5, 300.0
area = lambda x: 1.0e-2 * (1.0 + 1.5 * (2.0 * x - 1.0) ** 2)


def area_ratio(M):
    return (2.0 / (G + 1.0) * (1.0 + 0.5 * (G - 1.0) * M * M)) ** ((G + 1.0) / (2.0 * (G - 1.0))) / M


def mach(ratio, supersonic):
    """Mach number of the area ratio A/A*, on the chosen branch"""
    low, high = (1.0, 20.0) if supersonic else (1.0e-8, 1.0)
    for _ in range(100):
        M = 0.5 * (low + high)
        if (area_ratio(M) < ratio) == supersonic:
            low = M
        else:
            high = M
    return M


def pressure(M, total=P0):
    return total * (1.0 + 0.5 * (G - 1.0) * M * M) ** (-G / (G - 1.0))


def exact(x, p_back):
    """Pressure, Mach number and shock position (None) for the exit static pressure p_back"""
    A, A_exit, A_throat = area(x), area(1.0), area(0.5)
    M_sub, M_sup = mach(A_exit / A_throat, False), mach(A_exit / A_throat, True)
    if p_back >= pressure(M_sub):                       # subsonic throughout
        M_exit = np.sqrt(2.0 / (G - 1.0) * ((P0 / p_back) ** ((G - 1.0) / G) - 1.0))
        M = np.array([mach(a / (A_exit / area_ratio(M_exit)), False) for a in A])
        return pressure(M), M, None

    def behind(Ms):
        """exit pressure, total pressure and A* behind a shock of upstream Mach number Ms"""
        total = P0 * ((G + 1.0) * Ms**2 / ((G - 1.0) * Ms**2 + 2.0)) ** (G / (G - 1.0)) \
            * ((G + 1.0) / (2.0 * G * Ms**2 - (G - 1.0))) ** (1.0 / (G - 1.0))
        star = A_throat * P0 / total
        return pressure(mach(A_exit / star, False), total), total, star

    if p_back > behind(M_sup)[0]:                       # a shock in the diverging part
        low, high = 1.0 + 1.0e-9, M_sup
        for _ in range(100):
            Ms = 0.5 * (low + high)
            if behind(Ms)[0] > p_back:
                low = Ms
            else:
                high = Ms
        _, total, star = behind(Ms)
        x_shock = 0.5 + 0.5 * np.sqrt((area_ratio(Ms) - 1.0) / 1.5)
        M = np.array([mach(a / A_throat, xx > 0.5) if xx < x_shock else mach(a / star, False) for xx, a in zip(x, A)])
        return np.where(x < x_shock, pressure(M), pressure(M, total)), M, x_shock

    M = np.array([mach(a / A_throat, xx > 0.5) for xx, a in zip(x, A)])
    return pressure(M), M, None


def solve(name, n, p_back, section="round-y", reverse=False):
    folder = case(name)
    radius = lambda x: np.sqrt(area(x) / np.pi)
    width = 1.0
    if section == "rectangular":
        width, radius = 0.1, lambda x: area(x) / 0.1
    block = Block(0.0, 1.0, n, p=P0, u=50.0, T=T0, height=radius)
    if reverse:     # the nodes run with decreasing x (the duct is symmetric): the gas moves towards decreasing x
        block.x = block.x[::-1]
        block.u = -block.u
    write_ic(folder, [block], width=width, height_in_z=section == "round-z")
    write_bc(folder, [block], [((401, f"{T0}, {P0}, normal, normal, 1.0, 1.0"), (406, f"{p_back}, 1.0"))])
    write_ini(folder, Parameters={"iter-threshold": 40000, "res-threshold": 1e-9}, IO={"shell-diter": 1000},
              Physics={"equations": "euler"}, Geometry={"cross-section": section},
              Numerics={"cfl": 0.8, "time-accurate": False, "time-scheme": "RK2", "space-reconstruction": "MUSCL",
                        "flux-limiter": "vanalbada", "riemann-solver": "HLLC"})
    run(folder)
    return solution(folder)[0]


def errors(zone, n, p_back):
    """L1 errors of p / p0 and of the Mach number, away from the shock"""
    x = (np.arange(n) + 0.5) / n
    p, M, x_shock = exact(x, p_back)
    away = np.ones(n, bool) if x_shock is None else np.abs(x - x_shock) > 0.05
    computed = np.abs(zone["u"]) / np.sqrt(G * R_AIR * zone["T"])
    return np.mean(np.abs(zone["p"] - p)[away]) / P0, np.mean(np.abs(computed - M)[away])


for label, p_back, limit_p, limit_M in (("supersonic", 1.0e4, 1.5e-4, 2.5e-4),
                                        ("shock", 1.3e5, 2.2e-4, 1.4e-4),
                                        ("subsonic", 1.96e5, 7.5e-4, 1.7e-3)):
    coarse = errors(solve(f"nozzle-{label}-50", 50, p_back), 50, p_back)
    fine = errors(solve(f"nozzle-{label}-100", 100, p_back), 100, p_back)
    check(f"{label}: L1 of p/p0 on 100 cells", fine[0], limit_p)
    check(f"{label}: L1 of the Mach number on 100 cells", fine[1], limit_M)
    order = np.log2(np.array(coarse) / np.array(fine))
    require(f"{label}: order above 1.8 (p {order[0]:.2f}, M {order[1]:.2f})", order.min() > 1.8)

# the same duct described in the other ways of the mesh
reference = solve("nozzle-reference", 100, 1.0e4)
for label, keywords in (("round-z section", {"section": "round-z"}), ("rectangular section", {"section": "rectangular"}),
                        ("nodes with decreasing x", {"reverse": True})):
    zone = solve("nozzle-" + label.replace(" ", "-"), 100, 1.0e4, **keywords)
    sign = -1.0 if "reverse" in keywords else 1.0
    check(f"{label}: difference of p/p0", np.abs(zone["p"] - reference["p"]).max() / P0, 1.0e-10)
    check(f"{label}: difference of u", np.abs(sign * zone["u"] - reference["u"]).max() / 500.0, 1.0e-10)
finish()
