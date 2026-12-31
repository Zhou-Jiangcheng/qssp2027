"""Test coincident-radius Abel sums against closed forms and independent quadrature.

Run with python tests/test_abel.py SourceCode/qssp2027.bin. With --measure,
report the discrepancy for older executables without enforcing the new bounds.
"""
import argparse
from pathlib import Path
from struct import pack
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from test_kummer import deck, record, RECEIVER, SOURCE, STATIONS


def solve(exe, limit, mode):
    text = deck(limit).replace(f"\n{RECEIVER}\n", f"\n{SOURCE}\n")
    # An on-axis station must not change the branch for any other station.
    with TemporaryDirectory() as td:
        folder = Path(td)
        (folder / "case.inp").write_text(text, encoding="ascii")
        header = record(pack("=iidiidi", 64, 64, 4., 32, 2, 1/256, limit))
        degree = record(pack("=i", limit))
        half = np.arange(limit + 1) + 0.5
        for ch in "UVWEFGPQ":
            a = np.zeros((3 if ch in "WG" else 6, limit + 1), dtype=np.complex128)
            if mode == "unit":
                if ch in "UE":
                    a[1, 0] = 1
            elif mode == "contact" and ch == "U":
                a[1] = 2 * half
            elif mode == "inverse" and ch == "U":
                a[1] = 1 / half
            elif mode == "abel":
                if ch == "U":
                    a[1] = 1
                elif ch == "E":
                    a[1] = half ** 2
            blocks = degree + record(bytes(a.nbytes)) + degree + record(a.tobytes())
            (folder / f"{ch}_green").write_bytes(header + blocks)
        p = subprocess.run([exe, "--binary"], cwd=folder, text=True,
                           input="case.inp\n", stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=90)
        assert p.returncode == 0 and "End of computations" in p.stdout, p.stdout[-1200:]
        result = [np.fromfile(folder / f"syn_mrr_{name}.bin", np.float32)
                  .astype(float).reshape(len(STATIONS), 32)
                  for name in ("disp_z", "stress_zz")]
        assert all(np.isfinite(a).all() for a in result)
        return result


def angles():
    lat, lon = np.radians(np.array(STATIONS[1:]).T)
    # Chord distance on a unit sphere, including very small angles.
    return 2 * np.sqrt(np.sin(lat / 2)**2 + np.cos(lat)*np.sin(lon / 2)**2)


def inverse_sum(chord):
    # Substitute z=t^2 in the generating-function integral. Subdivide
    # near t=1 on the angular scale, independent of the solver's basis.
    x, w = np.polynomial.legendre.leggauss(48)
    acc = 0.
    edge = 0.
    while edge < 1:
        step = min(1 - edge, max(edge, chord))
        d = edge + (1 + x)*step/2
        z = (1 - d)**2
        acc += step * np.sum(w / np.sqrt((d*(2 - d))**2 + z*chord**2))
        edge += step
    return acc


def relative(a, b):
    return (np.linalg.norm(a - b, axis=1) / np.linalg.norm(b, axis=1)).max()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    ap.add_argument("--measure", action="store_true")
    args = ap.parse_args()
    exe = args.exe.resolve(strict=True)
    d = angles()[:, None]
    inv = np.array([inverse_sum(v) for v in d.ravel()])[:, None]
    for n in (512, 2048):
        u0, e0 = solve(exe, n, "unit")
        u, e = solve(exe, n, "abel")
        contact, _ = solve(exe, n, "contact")
        inverse, _ = solve(exe, n, "inverse")
        # Time wavelet, moment weights and transform normalization cancel.
        err = dict(displacement=relative(u[1:], u0[1:]/d),
                   stress=relative(e[1:], -e0[1:]/d**3),
                   contact=relative(contact[1:] + u0[1:], u0[1:]),
                   inverse=relative(inverse[1:], u0[1:]*inv))
        print(n, err)
        if not args.measure:
            assert max(err.values()) < 1e-5, err


if __name__ == "__main__":
    main()
