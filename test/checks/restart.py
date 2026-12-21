"""A run cut in two by a restart gives the bytes of the uninterrupted one: solution, residual history and probes, with
Tecplot and VTK solutions. The case is the reactive shock tube of 1D/Fer14."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common" / "python"))
from mose_q1d_test import case, finish, identical, require, run  # noqa: E402

PROBES = """
[MOSE-Q1D-Probes]
probe1 = by-iteration
probe2 = by-time
[by-iteration]
index-position = 1 350
variables = p T u
diter = 10
[by-time]
position = 0.03
variables = p M rho(1)
dtime = 5e-6
"""


def ini(folder, sol_format, iters, newrun):
    (folder / "input.ini").write_text(f"""
[MOSE-Q1D-Parameters]
newrun = {"true" if newrun else "false"}
iter-threshold = {iters}
[MOSE-Q1D-IO]
shell-diter = 100
sol-format = {sol_format}
sol-diter = 200
sol-overwrite = false
[MOSE-Q1D-Physics]
equations = euler
chemistry = finite-rate
[MOSE-Q1D-Numerics]
cfl = 0.5
time-accurate = true
time-scheme = RK2
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC+Tramel
""" + PROBES)


source = HERE.parent / "1D" / "Fer14"
for sol_format, tag, final in (("tecplot ascii", "tec", ["field.tec"]), ("vtk raw", "vtk", None)):
    whole, cut = case(f"restart-{tag}-whole", source), case(f"restart-{tag}-cut", source)
    ini(whole, sol_format, 600, True)
    run(whole)
    ini(cut, sol_format, 437, True)
    run(cut)
    ini(cut, sol_format, 600 - 437, False)
    run(cut)
    if final is None:
        final = sorted(str(f.relative_to(whole / "OUTPUT")) for f in (whole / "OUTPUT" / "vtk" / "field").rglob("*.vts")) \
            or sorted(str(f.relative_to(whole / "OUTPUT")) for f in (whole / "OUTPUT" / "vtk").glob("field*.vts"))
    require(f"{tag}: solution files found", len(final) > 0)
    for name in final + ["residual-history.dat", "by-iteration.txt", "by-time.txt"]:
        require(f"{tag}: {name} identical", identical(whole / "OUTPUT" / name, cut / "OUTPUT" / name))
finish()
