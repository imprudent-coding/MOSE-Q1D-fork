"""Helpers of the MOSE-Q1D tests: input files, runs, solutions and checks.

The solver is bin/MOSE-Q1D of the repository, or the program named by MOSE_Q1D_BIN. Cases are run in a fresh folder under
MOSE_Q1D_TEST_WORK (default: a temporary folder), so the folders of test/ are left as they are.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

TEST = Path(__file__).resolve().parents[2]
REPO = TEST.parent
SOLVER = os.environ.get("MOSE_Q1D_BIN", str(REPO / "bin" / "MOSE-Q1D"))
AIR = TEST / "common" / "Air"

RU = 8314.46261815324            # universal gas constant [J/(kmol K)]
R_AIR = RU / 28.970418           # gas constant of the one-species air of common/Air
GAMMA = 1.4

_failures = []
_work = None


# ---------------------------------------------------------------------------- checks

def check(label, value, limit):
    """value must not exceed limit (both numbers); every check is printed"""
    ok = np.isfinite(value) and value <= limit
    print(f"  {'ok  ' if ok else 'FAIL'} {label}: {value:.3e} (limit {limit:.1e})")
    if not ok:
        _failures.append(label)


def require(label, condition):
    print(f"  {'ok  ' if condition else 'FAIL'} {label}")
    if not condition:
        _failures.append(label)


def finish():
    """Exit status of the test: 1 when a check failed"""
    if _failures:
        print(f"{len(_failures)} check(s) failed")
        sys.exit(1)
    print("all checks passed")


# ---------------------------------------------------------------------------- folders and runs

def work():
    global _work
    if _work is None:
        _work = Path(os.environ.get("MOSE_Q1D_TEST_WORK") or tempfile.mkdtemp(prefix="mose-q1d-test-"))
        _work.mkdir(parents=True, exist_ok=True)
    return _work


def case(name, source=None, air=True):
    """A new run folder with INPUT/ and OUTPUT/; source is a case folder whose input.ini and INPUT/ are copied"""
    folder = work() / name
    shutil.rmtree(folder, ignore_errors=True)
    if source is None:
        (folder / "INPUT").mkdir(parents=True)
        if air:
            for f in ("phase.txt", "thermo.dat"):
                shutil.copy(AIR / f, folder / "INPUT")
    else:
        shutil.copytree(Path(source) / "INPUT", folder / "INPUT")
        shutil.copy(Path(source) / "input.ini", folder)
    (folder / "OUTPUT").mkdir()
    return folder


def run(folder, threads=1, fails=False):
    """Runs MOSE-Q1D in folder. A run that ends with an error stops the test, unless fails is set"""
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    result = subprocess.run([SOLVER], cwd=folder, capture_output=True, text=True, env=env, timeout=1800)
    result.log = result.stdout + result.stderr
    (Path(folder) / "log").write_text(result.log)
    if result.returncode != 0 and not fails:
        print(result.log[-3000:])
        sys.exit(f"MOSE-Q1D failed in {folder}")
    return result


# ---------------------------------------------------------------------------- input files

def write_ini(folder, **sections):
    """write_ini(folder, Parameters={...}, Numerics={...}); 'MOSE-Q1D-' is put before the names of the sections.
    A section whose name ends with '_' keeps the name without it (the section of a probe)."""
    text = []
    for name, keys in sections.items():
        head = name[:-1] if name.endswith("_") else f"MOSE-Q1D-{name}"
        text.append(f"[{head}]")
        for key, value in keys.items():
            if isinstance(value, bool):
                value = "true" if value else "false"
            text.append(f"{key.replace('_', '-')} = {value}")
        text.append("")
    (Path(folder) / "input.ini").write_text("\n".join(text))


class Block:
    """A block of the initial condition: nodes x, cross-section height h(x) (radius for round sections) and the cell
    values of the densities (species x cells), u and p. Numbers or functions of the cell abscissa are accepted."""

    def __init__(self, x0, x1, n, p=101325.0, u=0.0, T=300.0, rho=None, R=R_AIR, height=None):
        self.n = n
        self.x = np.linspace(x0, x1, n + 1)
        self.xc = 0.5 * (self.x[1:] + self.x[:-1])
        self.p = self._cells(p)
        self.u = self._cells(u)
        self.rho = self._cells(rho) if rho is not None else self.p / (R * self._cells(T))
        self.h = np.ones(n + 1) if height is None else np.asarray(height(self.x), float)

    def _cells(self, value):
        return np.asarray(value(self.xc) if callable(value) else np.full(self.n, value), float)


def write_ic(folder, blocks, width=1.0, name="INPUT/ic.tec", height_in_z=False):
    """Initial condition of one species in Tecplot ASCII: one cell in j and k; y in [0, h], z in [0, width], or the
    other way round with height_in_z"""
    with open(Path(folder) / name, "w") as f:
        f.write('VARIABLES = "x" "y" "z" "rho(1)" "u" "v" "w" "p"\n')
        for b, blk in enumerate(blocks, 1):
            n = blk.n
            f.write(f'ZONE T="B{b}", I={n+1}, J=2, K=2, DATAPACKING=BLOCK, '
                    'VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED), SOLUTIONTIME=0.0\n')
            x = np.tile(blk.x, 4)
            y = np.concatenate([0 * blk.h, blk.h, 0 * blk.h, blk.h])
            z = np.concatenate([np.zeros(2 * (n + 1)), np.full(2 * (n + 1), width)])
            zero = np.zeros(n)
            if height_in_z:     # h along z (k), width along y (j)
                y = np.concatenate([np.zeros(n + 1), np.full(n + 1, width)] * 2)
                z = np.concatenate([0 * blk.h, 0 * blk.h, blk.h, blk.h])
            for data in (x, y, z, blk.rho, blk.u, zero, zero, blk.p):
                f.write("\n".join(f"{v:.17e}" for v in data) + "\n")


def write_bc(folder, blocks, ends):
    """ends[b] = (face 1, face 2); a face is (type, property line or None)"""
    with open(Path(folder) / "INPUT" / "bc.txt", "w") as f:
        for b, blk in enumerate(blocks, 1):
            for face, (code, line) in enumerate(ends[b - 1], 1):
                f.write(f"{b} {1 if face == 1 else blk.n} 1 1 {face} {code}\n")
                if line is not None:
                    f.write(line + "\n")


def connection(block, face, ni):
    """Property line of a connection (101, 201) to the face of a block of ni cells"""
    return f"{block} {1 if face == 1 else ni} 1 1 {face} 1 0 0 1"


# ---------------------------------------------------------------------------- solutions

def read_tec(path):
    """Zones of a Tecplot ASCII file with BLOCK ordering: a dict {variable: array} per zone, '_time' its time"""
    names, zones, current = [], [], None
    for line in Path(path).read_text().split("\n"):
        s = line.strip()
        if not s:
            continue
        low = s.lower()
        if low.startswith("variables"):
            names = [a or b for a, b in re.findall(r'"([^"]*)"|([^\s,="]+)', s.split("=", 1)[1])]
        elif low.startswith("zone"):
            current = {"header": s, "data": []}
            zones.append(current)
        elif current is not None and s[0] in "0123456789+-.":
            current["data"] += [float(v) for v in s.replace(",", " ").split()]
    out = []
    for zone in zones:
        dims = [int(re.search(r"\b%s=\s*(\d+)" % k, zone["header"], re.I).group(1)) for k in "IJK"]
        nodes = dims[0] * dims[1] * dims[2]
        cells = (dims[0] - 1) * max(dims[1] - 1, 1) * max(dims[2] - 1, 1)
        data, at, fields = np.array(zone["data"]), 0, {}
        for i, name in enumerate(names):
            size = nodes if i < 3 else cells
            fields[name] = data[at:at + size]
            at += size
        assert at == data.size, f"{path}: {data.size} values, {at} expected"
        time = re.search(r"SOLUTIONTIME=\s*([^\s,]+)", zone["header"])
        fields["_time"] = float(time.group(1)) if time else None
        fields["xc"] = 0.5 * (fields["x"][1:dims[0]] + fields["x"][:dims[0] - 1])
        out.append(fields)
    return out


def solution(folder, name="field"):
    return read_tec(Path(folder) / "OUTPUT" / f"{name}.tec")


def difference(a, b, names):
    """Largest difference of the variables of two lists of zones, relative to the largest value of a"""
    worst = 0.0
    for name in names:
        va = np.concatenate([z[name] for z in a])
        vb = np.concatenate([z[name] for z in b])
        worst = max(worst, float(np.abs(va - vb).max() / max(np.abs(va).max(), 1e-300)))
    return worst


def identical(a, b):
    return Path(a).read_bytes() == Path(b).read_bytes()
