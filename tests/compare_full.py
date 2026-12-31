"""Compare old six-source total outputs to one MULTI run, by observable.

Run with ordinary builds, or compile both with the amplitude field of
transfs2t.f changed from E16.8 to 1X,ES26.17E3 in disposable copies.
No change to time samples or values used in calculations is necessary.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

from benchmark import MT, compare, deck, read, run
from benchmark_multi import batch


def fixed_grid(data, depths):
    """Put receiver radii into the model before either solver subdivides it."""
    head, text = data.split("138 0 0\n")
    model = np.loadtxt(text.splitlines())[:, 1:]
    rows = []
    for left, right in zip(model[:-1], model[1:]):
        rows.append(left)
        for z in sorted(depths):
            if left[0] < z < right[0]:
                t = (z - left[0]) / (right[0] - left[0])
                v = (1 - t) * left + t * right
                v[0] = z
                rows.append(v)
    rows.append(model[-1])
    return head + f"{len(rows)} 0 0\n" + "".join(
        f"{i} " + " ".join(f"{x:.16g}" for x in row) + "\n"
        for i, row in enumerate(rows, 1))


def check(old, new, depths, gravity=False, fixed=False):
    def prepare(inp):
        return fixed_grid(inp, depths) if fixed else inp

    print("depths", depths, "gravity", gravity, "fixed", fixed)
    kw = dict(gravity=gravity, flags=(1, 6))
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)
        run(new, path, prepare(batch(depths, **kw)))
        errors = []
        for i, z in enumerate(depths):
            folder = path / str(i)
            folder.mkdir()
            run(old, folder, prepare(deck(depth=z, stations=0, component="spec", **kw)))
            for component in MT:
                run(old, folder, prepare(deck(depth=z, component=component, **kw)))
            ref = read(folder)
            val = read(path, f"d{i}_")
            summary = compare(ref, val)
            assert len(ref) == 54
            errors.append([summary[k]["rel_l2"] for k in ("disp", "stress")])
            print(z, *errors[-1])
        maxima = np.max(errors, axis=0)
        print("maxima per depth, disp and stress", maxima)
        # Automatic insertion in the gradient fixture changes the model.
        # Do not use that deliberately different grid for a tight tolerance.
        limit = 3e-3 if not fixed and max(depths) > 35 else 1e-8
        if not np.all(maxima < limit):
            raise AssertionError((depths, maxima, limit))


if __name__ == "__main__":
    a, b = [Path(x).resolve() for x in sys.argv[1:]]
    check(a, b, [24, 0, 7, 20, 3, 13, 10])
    check(a, b, [0, 3, 10], gravity=True)
    check(a, b, [0, 50, 90])
    check(a, b, [0, 50, 90], fixed=True)
