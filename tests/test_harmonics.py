"""Check adaptive spectra against the pre-change executable and high-degree runs.

Run from the repository with Python and NumPy. Time complete cold, binary,
six-moment solves. Each process uses a fresh directory and a single solver thread.
"""
import argparse
import json
from pathlib import Path
import re
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = [x for x in (ROOT / "InputFile/qssp2027.inp").read_text().splitlines()
            if x and not x.startswith("#")]
# Source depth, receiver depths, high-degree reference, disk radius (km).
CASES = {"near": (10, [3], 28000, 0), "deep": (100, [3], 2400, 0),
         "multi": (40, [15, 0, 3], 8500, 0), "plane": (10, [10], 32000, 0),
         "disk": (40, [3], 6000, 8), "gravity": (100, [3], 2400, 0)}
DEGREE = re.compile(r"cut-off degree =\s*(\d+)")


def deck(case, mode, fmax, reuse=False):
    source, depths, ref, radius = CASES[case]
    lines = TEMPLATE.copy()
    assert lines[9] == "1 1 60 800" and lines[25] == "138 0 0"
    lines[3] = str(fmax)
    lines[4] = "0.4"
    lines[20] = "0 0.4"
    if case == "gravity":
        lines[8] = "0.012 8"
    lines[9] = "1 1 6000 25000"
    if mode in ("auto", "previous", "prior", "tight", "cap", "mix", "loose"):
        lines[4] = "0"
        lines[20] = "0 0"
        lines[9] = "1 1 0 0"
        if mode == "prior":
            lines[0] += " 0"
        if mode == "loose":
            lines[0] += " 1e-3"
        if mode == "tight":
            lines[0] += " 1e-6"
        if mode == "cap":
            lines[9] = "1 1 0 80"
        if mode == "mix":
            lines[9] = "1 1 100 2500"
            lines[0] += " 1e-4"
    elif mode in ("ref", "ref2"):
        n = ref if mode == "ref" else ref * 5 // 4
        lines[0] = "QSSP2027 1 48 1"
        lines[9] = f"1 1 {n} {n}"
    elif mode == "tutorial":
        lines[4] = "0.3"
        lines[20] = "0 0.3"
        lines[9] = "1 1 60 800"
    lines[11] = f"{source} {radius} 'green' {int(not reuse)}"
    lines[13] = f"1 1 0 0 0 0 0 0 0 {source} 0 16 0"
    lines[15] = " ".join(["1"] * 11)
    distances = [0, 1, 10, 30, 100, 300, 900]
    if case == "plane":
        distances = [10, 30, 100, 300, 900]
    lines[21] = str(len(distances))
    lines[22:25] = [f"{r / 111.19492664:.12f} 0 'R{i}' 0"
                    for i, r in enumerate(distances)]
    lines[1] = str(depths[0])
    if len(depths) > 1:
        lines[1:2] = [f"MULTI {len(depths)}"] + [
            f"{z} 'z{i}_' 'z{i}_'" for i, z in enumerate(depths)]
    return "\n".join(lines) + "\n", distances


def solve(exe, folder, case, mode, fmax, reuse=False):
    text, stations = deck(case, mode, fmax, reuse)
    (folder / "run.inp").write_text(text, encoding="ascii")
    t = perf_counter()
    p = subprocess.run([exe, "--binary"], cwd=folder, input="run.inp\n", text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=1800)
    elapsed = perf_counter() - t
    if p.returncode or "End of computations" not in p.stdout:
        raise RuntimeError(p.stdout[-2000:])
    files = {}
    for path in sorted(folder.glob("*.bin")):
        a = np.fromfile(path, dtype=np.float32).astype(float)
        assert np.isfinite(a).all() and a.size == 32 * len(stations)
        files[path.name] = a.reshape(len(stations), 32)
    assert len(files) == 258 * len(CASES[case][1])
    deg = list(map(int, DEGREE.findall(p.stdout)))
    if not reuse:
        assert len(deg) == 1 + round(fmax * 256)
    if mode == "auto" and not reuse:
        assert "QSSP2027 harmonic controls" in p.stdout
        assert "pass=2" in p.stdout
        if case != "plane":
            assert "harmonic tolerance unmet" not in p.stdout
        else:
            assert "WARNING: same-depth point source" in p.stdout
    if mode == "cap":
        assert max(deg) <= 80 and "harmonic tolerance unmet" in p.stdout
    return files, dict(sec=elapsed, degrees=deg, trials=p.stdout.count("Harmonic trial:"),
                       unmet=p.stdout.count("harmonic tolerance unmet"))


def errors(actual, ref):
    assert actual.keys() == ref.keys()
    summary = {}
    for family in ("disp", "stress", "strain", "rota", "gravitation", "gravimeter"):
        keys = [k for k in ref if f"_{family}" in k and "_rate_" not in k]
        assert keys, family
        a = np.stack([actual[k] for k in keys])
        b = np.stack([ref[k] for k in keys])
        ds = ((a - b) ** 2).sum(axis=(0, 2))
        bs = (b ** 2).sum(axis=(0, 2))
        summary[family] = [float(np.sqrt(ds.sum() / max(1e-300, bs.sum()))),
                           float(np.sqrt(ds / np.maximum(1e-300, bs)).max())]
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("old", type=Path)
    ap.add_argument("new", type=Path)
    ap.add_argument("--case", choices=CASES, default="deep")
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--bins", type=int, choices=range(2, 33), default=5)
    ap.add_argument("--modes", nargs="+", choices=(
        "manual", "fixed", "auto", "loose", "tight", "prior", "mix", "cap",
        "tutorial", "previous", "ref", "ref2"), default=["manual", "fixed", "auto", "ref", "ref2"])
    args = ap.parse_args()
    old, new = args.old.resolve(strict=True), args.new.resolve(strict=True)
    times = {mode: [] for mode in args.modes}
    waves = {}
    fmax = (args.bins - 1) / 256
    for i in range(args.repeat):
        for mode in args.modes[::1 if i % 2 == 0 else -1]:
            if i and mode in ("ref", "ref2", "cap"):
                continue
            # The unregularized equal-radius series has no reliable
            # high-degree reference. Check two corrected cutoffs instead.
            baseline = mode in ("manual", "previous", "tutorial")
            if mode in ("ref", "ref2") and args.case != "plane":
                baseline = True
            exe = old if baseline else new
            with TemporaryDirectory() as tmp:
                folder = Path(tmp)
                a, info = solve(exe, folder, args.case, mode, fmax)
                times[mode].append(info["sec"])
                print(json.dumps(dict(case=args.case, mode=mode, **info)), flush=True)
                if mode == "auto" and not i:
                    saved, _ = solve(exe, folder, args.case, mode, fmax, True)
                    assert saved.keys() == a.keys()
                    assert all(np.array_equal(saved[k], a[k]) for k in a)
                waves[mode] = a
    if args.case != "plane" and {"manual", "fixed"} <= waves.keys():
        assert all(np.array_equal(waves["manual"][k], waves["fixed"][k])
                   for k in waves["manual"]), "Manual regression"
    ref = waves.get("ref2", waves.get("ref"))
    if ref and "auto" in waves and args.case != "plane" and 2 <= args.bins <= 17:
        # Regression thresholds for these AK135 fixtures, not a universal bound.
        delta = errors(waves["auto"], ref)
        assert delta["disp"][0] < 1e-4 and delta["stress"][0] < 1e-4, delta
    if ref and "auto" in waves and args.case == "plane" and 2 <= args.bins <= 17:
        delta = errors(waves["auto"], ref)
        assert delta["disp"][0] < 1e-5 and delta["stress"][0] < 1e-5, delta
        if "ref2" in waves and "ref" in waves:
            assert errors(waves["ref"], ref)["stress"][0] < 1e-5
    print(json.dumps(dict(case=args.case,
                          seconds={k: median(v) for k, v in times.items()},
                          errors={k: errors(v, ref) for k, v in waves.items()}
                          if ref else {})), flush=True)


if __name__ == "__main__":
    main()
