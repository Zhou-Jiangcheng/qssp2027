"""Time complete cold builds, with a new private directory per run.

Use python tests/benchmark.py path/to/qssp2024 path/to/qssp2027 --repeat 3.
The executable and NumPy are the only dependencies outside the stdlib.
"""
import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MT = ("mrr", "mtt", "mpp", "mrt", "mrp", "mtp")
TEMPLATE = [s for s in (ROOT / "InputFile/qssp2027.inp").read_text().splitlines()
            if s and not s.startswith("#")][1:]
assert TEMPLATE[19] == "0 0.3" and TEMPLATE[24] == "138 0 0"


def deck(depth=3, flags=(1, 6), stations=3, component=None, limit=24,
         analytic=1, basis=True, gravity=False):
    lines = TEMPLATE.copy()
    lines[0] = str(depth)
    lines[7] = "0.012 8" if gravity else "0 0"
    lines[14] = " ".join(str(int(i in flags)) for i in range(1, 12))
    lines[20] = str(stations)
    lines[21:24] = [f"{2.3+i*0.2:.6f} {i*0.03:.6f} 'R{i}' 0"
                    for i in range(stations)]
    if component is None:
        lines.insert(0, f"QSSP2027 {int(basis)} {limit} {analytic}")
    else:
        if component == "spec":
            lines[14] = "0 " * 11
        else:
            lines[10] = "10 0 'green' 0"
            mt = " ".join(str(int(component == x)) for x in MT)
            lines[12] = "1 " + mt + " 0 0 10 0 16 0"
            lines[15] = f"'syn_{component}'"
    return "\n".join(lines) + "\n"


def run(exe, folder, data):
    (folder / "case.inp").write_text(data, encoding="ascii")
    start = perf_counter()
    p = subprocess.run([str(exe)], cwd=folder, text=True, input="case.inp\n",
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
    elapsed = perf_counter() - start
    if p.returncode or "End of computations" not in p.stdout:
        raise RuntimeError(str(exe) + "\n" + p.stdout[-1800:])
    return elapsed, p.stdout


def read(folder, prefix="syn_"):
    out = {}
    for path in sorted(folder.iterdir()):
        if path.name.startswith(prefix) and path.suffix == ".dat":
            raw = re.sub(r"(\.\d{8})([+-]\d{3})", r"\1E\2", path.read_text())
            a = np.loadtxt(raw.splitlines(), skiprows=1, ndmin=2)
            if not np.isfinite(a).all() or a.shape[0] != 32:
                raise ValueError(f"Invalid trace {path}")
            out[path.name[len(prefix):]] = a
    if not out:
        raise ValueError("No output")
    return out


def compare(ref, new):
    if ref.keys() != new.keys():
        raise AssertionError(ref.keys() ^ new.keys())
    result = {}
    for name in ref:
        a, b = ref[name], new[name]
        assert a.shape == b.shape and np.array_equal(a[:, 0], b[:, 0])
        kind = name.split("_")[1]
        group = result.setdefault(kind, [0., 0., 0., 0.])
        x = a[:, 1:]
        d = b[:, 1:] - x
        group[0] += float(np.sum(d*d))
        group[1] += float(np.sum(x*x))
        group[2] = max(group[2], float(np.max(abs(d))))
        group[3] = max(group[3], float(np.max(abs(x))))
    return {k: dict(rel_l2=(a/max(b, 1e-300))**0.5, abs_peak=c, peak=d)
            for k, (a, b, c, d) in result.items()}


def build(exe, old, **kwargs):
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        if old:
            t, _ = run(exe, folder, deck(component="spec", stations=0))
            for m in MT:
                t += run(exe, folder, deck(component=m, **kwargs))[0]
        else:
            t, log = run(exe, folder, deck(**kwargs))
            assert log.count("mHz: spectra read:") == 17
        return t, read(folder)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old", type=Path)
    ap.add_argument("new", type=Path)
    ap.add_argument("--repeat", type=int, default=3)
    args = ap.parse_args()
    old, new = args.old.resolve(), args.new.resolve()
    for label, kw in [("disp", dict(stations=24, flags=(1,))),
                      ("disp_stress", dict(stations=12))]:
        times = [[], []]
        for n in range(args.repeat):
            for k in (n % 2, 1 - n % 2):
                t, data = build((old, new)[k], k == 0, **kw)
                times[k].append(t)
                if not k:
                    ref = data
                else:
                    val = data
            error = compare(ref, val)
            if max(g["rel_l2"] for g in error.values()) > 1e-5:
                raise AssertionError(error)
        print(json.dumps(dict(case=label, seconds=times, files=len(ref),
                              speedup=median(times[0])/median(times[1]), error=error)))
    for lim in (16, 24, 32, 48):
        t, data = build(new, False, limit=lim, **kw)
        print(json.dumps(dict(expos=lim, seconds=t, error=compare(ref, data))))
    for flags in (range(1, 12), (6,), (1,), (11,), (8, 9)):
        with tempfile.TemporaryDirectory() as td:
            folder = Path(td)
            inp = deck(basis=False, flags=flags, gravity=True)
            run(old, folder, inp.split("\n", 1)[1])
            truth = read(folder)
        with tempfile.TemporaryDirectory() as td:
            folder = Path(td)
            run(new, folder, inp.replace("0 24 1", "0 24 0", 1))
            result = read(folder)
        assert truth.keys() == result.keys()
        assert all(np.array_equal(truth[k], result[k]) for k in truth), flags
        print(f"gravity flags={list(flags)}, identical files={len(result)}")
    with tempfile.TemporaryDirectory() as td:
        _, log = run(new, Path(td), deck(stations=0))
        assert "spectra read" not in log
        print("cold spectrum-only run: zero reads")


if __name__ == "__main__":
    main()
