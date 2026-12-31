"""Compare one MULTI solve with separate single-depth calls.

Pass the same QSSP2027 executable twice to measure batching in one build.
"""
import argparse
import json
import tempfile
from pathlib import Path
from statistics import median

import numpy as np

from benchmark import compare, deck, read, run


def batch(depths, **kw):
    lines = deck(**kw).splitlines()
    lines[1:2] = [f"MULTI {len(depths)}"] + [
        f"{z} 'd{i}_' 'd{i}_'" for i, z in enumerate(depths)]
    return "\n".join(lines) + "\n"


def compute(exe, depths, together, **kw):
    times, results = [], {}
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        if together:
            t, log = run(exe, folder, batch(depths, **kw))
            assert log.count("cut-off degree =") == 17
            assert log.count("mHz: spectra read:") == 17 * len(depths)
            times.append(t)
            for i, z in enumerate(depths):
                results[z] = read(folder, f"d{i}_")
        else:
            for i, z in enumerate(depths):
                single = folder / str(i)
                single.mkdir()
                times.append(run(exe, single, deck(depth=z, **kw))[0])
                results[z] = read(single)
    return sum(times), results


def trial(single, multi, depths, repeat, **kw):
    times = [[], []]
    for n in range(repeat):
        for k in (n % 2, 1 - n % 2):
            t, data = compute((single, multi)[k], depths, bool(k), **kw)
            times[k].append(t)
            if k:
                val = data
            else:
                ref = data
        errors = {z: compare(ref[z], val[z]) for z in depths}
        # Regression tolerances for this shallow, constant-speed fixture.
        for z, obs in errors.items():
            if any(e["peak"] <= 0 or e["rel_l2"] > 1e-8 for e in obs.values()):
                raise AssertionError((z, obs))
    maxerr = {kind: max(e[kind]["rel_l2"] for e in errors.values())
              for kind in errors[depths[0]]}
    print(json.dumps(dict(depths=depths, seconds=times, max_rel_l2=maxerr,
                          speedup=median(times[0])/median(times[1]),
                          files=sum(map(len, val.values())))), flush=True)
    return errors


def check_reuse(exe):
    depths = [10, 0, 15, 3]
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        # Unsorted depths, receiver on source plane, self-gravity and
        # the independent scalar-source path. Reuse the spectra once.
        inp = batch(depths, gravity=True, basis=False, flags=range(1, 12))
        run(exe, folder, inp)
        before = read(folder, "d0_")
        assert len(before) == 43
        inp2 = inp.replace("10 0 'green' 1", "10 0 'green' 0")
        for i in range(len(depths)):
            inp2 = inp2.replace(f"'d{i}_' 'd{i}_'", f"'d{i}_' 'r{i}_'")
        _, log = run(exe, folder, inp2)
        assert "cut-off degree =" not in log
        for i in range(len(depths)):
            a, b = read(folder, f"d{i}_"), read(folder, f"r{i}_")
            assert a.keys() == b.keys() and all(np.array_equal(a[k], b[k]) for k in a)
        print("Self-gravity spectrum reuse: 172 files identical")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("single", type=Path)
    ap.add_argument("multi", type=Path)
    ap.add_argument("--repeat", type=int, default=3)
    args = ap.parse_args()
    single, multi = args.single.resolve(), args.multi.resolve()
    for depths, flags, gravity in [([0, 3, 10, 15], (1, 6), False),
                                   ([24, 0, 7, 20, 3, 13], (6,), False),
                                   ([3, 10, 0], (1, 6), True)]:
        trial(single, multi, depths, args.repeat, flags=flags, gravity=gravity)
    check_reuse(multi)


if __name__ == "__main__":
    main()
