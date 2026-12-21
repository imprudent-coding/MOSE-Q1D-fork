"""Finite-rate reactive shock tube (Ferrer et al. 2014) against the published profiles of reference/*.csv.

The series 1, 2 and 3 of the files are the solutions at 170, 190 and 230 microseconds (field17, 19, 23). --plot saves
Fer14.svg in the run folder (matplotlib)."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "common" / "python"))
from mose_q1d_test import case, check, finish, run, solution  # noqa: E402

folder = case("Fer14", HERE)
run(folder)
fields = {1: solution(folder, "field17")[0], 2: solution(folder, "field19")[0], 3: solution(folder, "field23")[0]}

for name, key, scale, limit in (("temperature", "T", 2000.0, 0.015), ("velocity", "u", 500.0, 0.025)):
    data = np.loadtxt(HERE / "reference" / f"{name}.csv", delimiter=",", skiprows=1)
    for series, zone in fields.items():
        points = data[data[:, 0] == series]
        difference = np.abs(np.interp(points[:, 1], zone["xc"], zone[key]) - points[:, 2])
        # the median is not moved by the few points that fall across the detonation front
        check(f"{name}, series {series}: median difference / {scale:g}", np.median(difference) / scale,
              limit)

if "--plot" in sys.argv:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for axis, name, key, label in zip(axes, ("temperature", "velocity"), ("T", "u"), ("T [K]", "u [m/s]")):
        data = np.loadtxt(HERE / "reference" / f"{name}.csv", delimiter=",", skiprows=1)
        for series, color, time in ((1, "C3", 170), (2, "C2", 190), (3, "C0", 230)):
            points = data[data[:, 0] == series]
            axis.plot(fields[series]["xc"], fields[series][key], color=color, label=f"{time} us")
            axis.plot(points[:, 1], points[:, 2], "o", color=color, markersize=3)
        axis.set_xlabel("x [m]")
        axis.set_ylabel(label)
        axis.legend()
    fig.tight_layout()
    fig.savefig(folder / "Fer14.svg")
    print(f"  figure: {folder / 'Fer14.svg'}")
finish()
