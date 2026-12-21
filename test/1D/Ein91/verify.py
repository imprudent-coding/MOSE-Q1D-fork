"""Einfeldt 1-2-0-3 problem (Einfeldt et al. 1991): two rarefactions and a near-vacuum against the exact solution"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "common" / "python"), str(HERE.parent)]
from mose_q1d_test import check, finish, require  # noqa: E402
from riemann_case import errors, orders  # noqa: E402

table = errors(HERE, (1.0, -2.0, 0.4), (1.0, 2.0, 0.4), 0.15)
for n, row in zip((100, 200, 400), table):
    print(f"  {n:4d} cells  L1: rho {row[0]:.3e}  u {row[1]:.3e}  p {row[2]:.3e}")
print("  observed order:", orders(table))
for i, (name, limit) in enumerate((("density", 3.1e-3), ("velocity", 1.35e-2), ("pressure", 1.6e-3))):
    check(f"L1 {name} on 400 cells", table[-1][i], limit)
require("order of density and pressure above 0.75", orders(table)[[0, 2]].min() > 0.75)
finish()
