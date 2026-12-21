"""Sod shock tube (Sod 1978) against the exact solution"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "common" / "python"), str(HERE.parent)]
from mose_q1d_test import check, finish, require  # noqa: E402
from riemann_case import errors, orders  # noqa: E402

table = errors(HERE, (1.0, 0.0, 1.0), (0.125, 0.0, 0.1), 0.20)
for n, row in zip((100, 200, 400), table):
    print(f"  {n:4d} cells  L1: rho {row[0]:.3e}  u {row[1]:.3e}  p {row[2]:.3e}")
print("  observed order:", orders(table))
for i, (name, limit) in enumerate((("density", 1.75e-3), ("velocity", 3.4e-3), ("pressure", 1.25e-3))):
    check(f"L1 {name} on 400 cells", table[-1][i], limit)
require("order of density and pressure above 0.75", orders(table)[[0, 2]].min() > 0.75)
finish()
