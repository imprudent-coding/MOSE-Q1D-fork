"""Verification of a shock tube case against the exact solution of its Riemann problem, on 100, 200 and 400 cells"""
import numpy as np

from exact_solutions import riemann
from mose_q1d_test import Block, GAMMA, case, run, solution, write_bc, write_ic


def errors(source, left, right, time, cells=(100, 200, 400), x0=0.5):
    """L1 errors of density, velocity and pressure of the case in folder source, one row per number of cells"""
    table = []
    for n in cells:
        folder = case(f"{source.name}-{n}", source)
        side = lambda i: (lambda x: np.where(x < x0, left[i], right[i]))
        block = Block(0.0, 1.0, n, rho=side(0), u=side(1), p=side(2))
        write_ic(folder, [block])
        write_bc(folder, [block], [((400, None), (400, None))])
        run(folder)
        zone = solution(folder)[0]
        exact = riemann(zone["xc"], time, x0, left, right, GAMMA)
        table.append([np.mean(np.abs(zone[name] - exact[key]))
                      for name, key in (("rho(1)", "density"), ("u", "velocity"), ("p", "pressure"))])
    return np.array(table)


def orders(table):
    """Observed order of accuracy between the coarsest and the finest grid (grid halved at each row)"""
    return np.log2(table[0] / table[-1]) / (len(table) - 1)
