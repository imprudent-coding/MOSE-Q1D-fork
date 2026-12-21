"""Boundary conditions.

inlets      steady state of a constant-area duct between each inlet and a back pressure: the uniform flow that the
            imposed quantities determine, at either end of the duct
profile     the state of a 410 file, taken by a supersonic duct
connection  101: two blocks give the solution of one
closed      walls (300) conserve mass; a periodic duct (201) conserves mass and momentum and advects an entropy wave
manifold    501: with no losses the two ducts that it joins carry one and the same flow
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common" / "python"))
from mose_q1d_test import (Block, GAMMA as G, R_AIR, case, check, connection, difference, finish, run,  # noqa: E402
                       solution, write_bc, write_ic, write_ini)

N = 40
CP = G / (G - 1.0) * R_AIR
NN = "normal, normal"


def numerics(accurate, solver="HLLC"):
    return {"cfl": 0.8, "time-accurate": accurate, "time-scheme": "RK2", "space-reconstruction": "MUSCL",
            "flux-limiter": "vanleer", "riemann-solver": solver}


def solve(name, blocks, ends, accurate=False, time=None, files=None, iters=60000):
    folder = case(name)
    write_ic(folder, blocks)
    write_bc(folder, blocks, ends)
    for path, text in (files or {}).items():
        (folder / path).write_text(text)
    parameters = {"iter-threshold": iters, "res-threshold": 1e-11}
    if time is not None:
        parameters["time-threshold"] = time
    write_ini(folder, Parameters=parameters, IO={"shell-diter": 1000}, Physics={"equations": "euler"},
              Numerics=numerics(accurate))
    run(folder)
    return solution(folder)


def state(zones):
    """(p, u, T) of every cell"""
    return tuple(np.concatenate([z[name] for z in zones]) for name in ("p", "u", "T"))


def uniform(label, zones, p, u, T, tolerance):
    got = state(zones)
    for name, value, expected, scale in zip(("p", "u", "T"), got, (p, u, T), (p, max(abs(u), 1.0), T)):
        check(f"{label}: {name} = {expected:.6g}", np.abs(value - expected).max() / scale, tolerance)


def from_total(p0, T0, p):
    """velocity and temperature of the isentropic expansion from (p0, T0) to p"""
    T = T0 * (p / p0) ** ((G - 1.0) / G)
    return np.sqrt(2.0 * CP * (T0 - T)), T


def from_mass_flux_total(flux, T0, p):
    """velocity and temperature of the flow of mass flux rho u and total temperature T0 at the pressure p"""
    a = 0.5 / CP * (flux * R_AIR / p) ** 2
    T = (-1.0 + np.sqrt(1.0 + 4.0 * a * T0)) / (2.0 * a)
    return flux * R_AIR * T / p, T


def inlets():
    pb = 101325.0
    # label, type, property line, expected (p, u, T), initial velocity. A velocity imposed in full (408 with rel = 1)
    # against a fixed back pressure keeps reflecting the acoustic waves of the start: the outlet of the 408 case is
    # relaxed (rel = 0.1), which lets them out
    u1, T1 = from_total(150000.0, 320.0, pb)
    u3, T3 = from_mass_flux_total(120.0, 320.0, pb)
    table = [
        ("401 total state", 401, f"320, 150000, {NN}, 1.0, 1.0", (pb, u1, T1), 50.0),
        ("403 mass flux, total temperature", 403, f"320, 120, {NN}, 1.0, 1.0", (pb, u3, T3), 50.0),
        ("404 mass flux, temperature", 404, f"300, 120, {NN}, 1.0, 1.0", (pb, 120.0 * R_AIR * 300 / pb, 300.0), 50.0),
        ("408 velocity, temperature", 408, f"300, 80, {NN}, 1.0, 1.0", (pb, 80.0, 300.0), 50.0),
    ]
    for label, code, line, expected, u0 in table:
        for face in (1, 2):
            sign = 1.0 if face == 1 else -1.0
            inlet, outlet = (code, line), (406, f"{pb}, {0.1 if code == 408 else 1.0}")
            ends = (inlet, outlet) if face == 1 else (outlet, inlet)
            zones = solve(f"inlet-{code}-face{face}", [Block(0, 1, N, u=sign * u0)], [ends])
            p, u, T = expected
            uniform(f"{label}, face {face}", zones, p, sign * u, T, 2e-3)

    # 402: the total pressure from a file of times; at the end it holds its last value
    u2, T2 = from_total(160000.0, 320.0, pb)
    zones = solve("inlet-402", [Block(0, 1, N, u=50.0)], [((402, f"320, INPUTp0, {NN}, 1.0, 1.0"), (406, f"{pb}, 1.0"))],
                  files={"INPUTp0": "0.0 120000\n0.001 160000\n"}, accurate=True, time=0.3, iters=1000000)
    uniform("402 total pressure in time", zones, pb, u2, T2, 2e-3)

    # 405: supersonic inflow; the outlet lets it go
    zones = solve("inlet-405", [Block(0, 1, N, u=600.0)], [((405, f"2.0, 300, 101325, {NN}, 1.0, 1.0"),
                                                           (406, "101325, 1.0"))])
    uniform("405 supersonic", zones, 101325.0, 2.0 * np.sqrt(G * R_AIR * 300.0), 300.0, 2e-3)

    # 407: ambient at both ends; the higher total pressure drives the flow into the other
    u7, T7 = from_total(130000.0, 300.0, pb)
    zones = solve("ambient-407", [Block(0, 1, N, u=50.0)],
                  [((407, f"300, 130000, 101325, {NN}, 1.0, 1.0"), (407, f"300, 101325, 101325, {NN}, 1.0, 1.0"))])
    uniform("407 ambient", zones, pb, u7, T7, 2e-3)

    # 420: the reservoir of a nozzle follows the pressure of the end cell; the three regimes of
    # p0 = 200000, p_sub = 190000, p_sup = 100000 and mass flux 200
    u_total, T_total = from_total(200000.0, 300.0, 195000.0)
    u_flux, T_flux = from_mass_flux_total(200.0, 300.0, 150000.0)
    for label, pb_, expected in (("total pressure", 195000.0, (195000.0, u_total, T_total)),
                                 ("mass flux", 150000.0, (150000.0, u_flux, T_flux))):
        zones = solve(f"nozzle-inlet-{int(pb_)}", [Block(0, 1, N, p=pb_, u=expected[1])],
                      [((420, "300, 200000, 190000, 100000, 200, 1.0, 1.0"), (406, f"{pb_}, 1.0"))])
        uniform(f"420 {label} regime", zones, *expected, 2e-3)
    zones = solve("nozzle-inlet-supersonic", [Block(0, 1, N, p=50000.0, u=400.0)],
                  [((420, "300, 200000, 190000, 100000, 200, 1.0, 1.0"), (406, "20000, 1.0"))])
    p, u, T = state(zones)
    check("420 supersonic regime: mass flux = 200", np.abs(p / (R_AIR * T) * u - 200.0).max() / 200.0, 2e-3)
    check("420 supersonic regime: subsonic nowhere", float((u / np.sqrt(G * R_AIR * T)).min() < 1.0), 0.0)


def profile():
    p, u, T = 120000.0, 600.0, 340.0
    text = 'VARIABLES = "x" "y" "z" "p" "u" "v" "w" "rho(1)"\n'
    for i, t in enumerate((0.0, 1.0)):
        text += f'ZONE T="B1_T{i+1}", I=2, J=2, SOLUTIONTIME={t}\n0 0 0 0\n0 1 0 1\n0 0 1 1\n'
        text += f"{p}\n{u}\n0\n0\n{p / (R_AIR * T)!r}\n"
    zones = solve("profile-410", [Block(0, 1, N, u=500.0)], [((410, "INPUT/q2d.tec"), (400, None))],
                  files={"INPUT/q2d.tec": text}, accurate=True, time=0.02)
    uniform("410 profile", zones, p, u, T, 1e-6)


def connections():
    sod = lambda x: np.where(x < 0.5, 3e5, 1e5)
    one = solve("connection-one", [Block(0, 1, 100, p=sod)], [((400, None), (400, None))], accurate=True, time=1e-3)
    two = solve("connection-two", [Block(0, 0.4, 40, p=sod), Block(0.4, 1, 60, p=sod)],
                [((400, None), (101, connection(2, 1, 60))), ((101, connection(1, 2, 40)), (400, None))],
                accurate=True, time=1e-3)
    check("101 two blocks against one", difference(one, two, ["rho(1)", "u", "p", "T"]), 1e-12)


def closed():
    jump = lambda x: np.where(x < 0.5, 2e5, 1e5)
    block = Block(0, 1, 100, p=jump)
    zones = solve("walls-300", [block], [((300, None), (300, None))], accurate=True, time=3e-3)
    mass0 = np.sum(block.rho) / block.n
    check("300 walls: change of mass", abs(np.sum(zones[0]["rho(1)"]) / block.n - mass0) / mass0, 1e-12)

    # an entropy wave of period 1 carried at u = 100 m/s returns after 0.01 s
    ends = lambda n: [((201, connection(1, 2, n)), (201, connection(1, 1, n)))]
    errors = []
    for n in (50, 100):
        wave = Block(0, 1, n, u=100.0, T=lambda x: 300.0 / (1.0 + 0.2 * np.sin(2 * np.pi * x)))
        zone = solve(f"periodic-{n}", [wave], ends(n), accurate=True, time=0.01)[0]
        for name, before, after in (("mass", wave.rho, zone["rho(1)"]),
                                    ("momentum", wave.rho * wave.u, zone["rho(1)"] * zone["u"])):
            check(f"201 periodic, {n} cells: change of {name}", abs(after.sum() - before.sum()) / abs(before.sum()),
                  1e-12)
        shifted = R_AIR ** -1 * 101325.0 / 300.0 * (1.0 + 0.2 * np.sin(2 * np.pi * (zone["xc"] - 100.0 * zone["_time"])))
        errors.append(np.mean(np.abs(zone["rho(1)"] - shifted)))
    check("201 periodic: L1 density error on 100 cells", errors[1], 1.0e-2)
    check("201 periodic: order (1.5 - observed)", 1.5 - np.log2(errors[0] / errors[1]), 0.0)


def manifold():
    blocks = [Block(0, 1, N, u=50.0), Block(2, 3, N, u=50.0)]
    record = "1, {role}, 0.0, 1.0, 1.0, 1.0, 0.0"
    ends = [((401, f"320, 130000, {NN}, 1.0, 1.0"), (501, record.format(role=1))),
            ((501, record.format(role=2)), (406, "101325, 1.0"))]
    zones = solve("manifold-501", blocks, ends)
    u, T = from_total(130000.0, 320.0, 101325.0)
    uniform("501, upstream duct", zones[:1], 101325.0, u, T, 2e-3)
    uniform("501, downstream duct", zones[1:], 101325.0, u, T, 2e-3)


inlets()
profile()
connections()
closed()
manifold()
finish()
