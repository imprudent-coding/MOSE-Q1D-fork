"""A wrong set-up stops the run with a message that names what is wrong."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common" / "python"))
from mose_q1d_test import case, finish, require, run, write_bc, write_ic, write_ini, Block  # noqa: E402


def attempt(label, expected, numerics=None, ends=None, blocks=None, ic=None, extra=None, remove=None):
    folder = case("input-" + label.replace(" ", "-"))
    blocks = blocks or [Block(0, 1, 10)]
    write_ic(folder, blocks)
    write_bc(folder, blocks, ends or [((400, None), (400, None))])
    sections = {"Parameters": {"iter-threshold": 1}, "Physics": {"equations": "euler"},
                "Numerics": dict({"cfl": 0.5, "time-accurate": True, "time-scheme": "RK2",
                                 "space-reconstruction": "MUSCL"}, **(numerics or {}))}
    sections.update(extra or {})
    write_ini(folder, **sections)
    if remove:
        (folder / remove).unlink()
    result = run(folder, fails=True)
    require(f"{label}: stops with '{expected}'", result.returncode != 0 and expected in result.log)


attempt("unknown limiter", "flux-limiter must be one of", numerics={"flux-limiter": "vanleerr"})
attempt("unknown solver", "riemann-solver must be one of", numerics={"riemann-solver": "Riemann"})
attempt("low-Mach solver without Mco", "riemann-options-Mco must be defined", numerics={"riemann-solver": "LMRoe"})
attempt("unknown boundary type", "boundary condition type not available", ends=[((999, None), (400, None))])
attempt("transverse inlet", "no transverse velocity",
        ends=[((401, "300, 2e5, 0.5, normal, 1.0, 1.0"), (400, None))])
attempt("relaxation out of range", "rel must be between 0 and 1", ends=[((400, None), (406, "1e5, 2.0"))])
attempt("line too long", "line is longer than", ends=[((401, "300, 2e5, normal, normal, 1.0, 1.0" + " " * 40000 + "0"),
                                                       (400, None))])
attempt("unknown probe variable", "unknown variable", extra={"Probes": {"probe1": "a"}, "a_": {"variables": "q"}})
attempt("no boundary file", "bc.txt is missing", remove="INPUT/bc.txt")
attempt("no initial condition", "does not exist", remove="INPUT/ic.tec")
attempt("no input file", "input.ini is missing", remove="input.ini")
finish()
