"""The results do not depend on the number of OpenMP threads (1 and 4): the reactive shock tube of 1D/Fer14, the bytes of
the solution and of the residual history. In a build without OpenMP the two runs are the same run."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common" / "python"))
from mose_q1d_test import case, finish, identical, require, run  # noqa: E402

runs = {}
for threads in (1, 4):
    runs[threads] = case(f"openmp-{threads}", HERE.parent / "1D" / "Fer14")
    run(runs[threads], threads=threads)
for name in ("field.tec", "residual-history.dat"):
    require(f"{name} identical", identical(runs[1] / "OUTPUT" / name, runs[4] / "OUTPUT" / name))
finish()
