"""Check native QSSP panels against independently positioned point sources."""

from math import asin, atan2, cos, degrees, hypot, radians, sin
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

INPUT = Path(__file__).resolve().parents[1] / "InputFile"


def records(name):
    return [r for r in (INPUT / name).read_text().splitlines()
            if r and not r.startswith("#")]


def run(exe, deck, error=None):
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "case.inp").write_text("\n".join(deck) + "\n")
        result = subprocess.run([exe, "--binary"], cwd=root, input="case.inp\n",
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if error:
            assert result.returncode and error in result.stdout, result.stdout[-1400:]
            return
        assert not result.returncode and "End of computations" in result.stdout, result.stdout[-1400:]
        data = {p.name: np.fromfile(p, dtype=np.float32) for p in root.glob("syn*.bin")}
        assert data and all(a.size == 96 and np.all(np.isfinite(a)) for a in data.values())
        return data


def gaussian_reference(exe, sample):
    """Apply a heat-kernel multiplier to saved point spectra before synthesis.

    This checks the production window against a separate NumPy calculation.
    The fixture uses gfortran's native four-byte sequential record markers.
    """
    import struct

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        for flag in (1, 0):
            deck = sample.copy()
            deck[11] = f"10 0 'green' {flag}"
            (root / "case.inp").write_text("\n".join(deck) + "\n")
            result = subprocess.run([exe, "--binary"], cwd=root, input="case.inp\n",
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            assert not result.returncode and "End of computations" in result.stdout, result.stdout[-1400:]
            if not flag:
                break
            for prefix in "UVWEFGPQ":
                path = root / f"{prefix}_green"
                raw = bytearray(path.read_bytes())
                offset = 8 + struct.unpack_from("i", raw)[0]
                while offset < len(raw):
                    marker, degree, tail, size = struct.unpack_from("4i", raw, offset)
                    assert marker == tail == 4
                    coeff = np.frombuffer(raw, dtype=np.complex128,
                                          count=size // 16, offset=offset + 16)
                    ell = np.arange(degree + 1)
                    coeff.reshape(-1, ell.size)[:] *= np.exp(-ell * (ell + 1) * (20 / 6361)**2 / 2)
                    offset += size + 20
                assert offset == len(raw)
                path.write_bytes(raw)
        return {p.name: np.fromfile(p, dtype=np.float32) for p in root.glob("syn*.bin")}


def points(deck, uniform=False):
    """Reference for the example, using the great-circle destination formula."""
    rows = []
    for j, line in enumerate(deck[15:19]):
        weight, rake, delay, duration = map(float, line.split())
        if uniform:
            weight, rake, delay, duration = 1, 90, 0, 16
        if not weight:
            continue
        u, v = 3 + 6 * (j % 2), 2 + 4 * (j // 2)
        strike = dip = radians(30)
        az = strike + atan2(v * cos(dip), u)
        distance = hypot(u, v * cos(dip)) / 6371
        lat = degrees(asin(sin(distance) * cos(az)))
        lon = degrees(atan2(sin(az) * sin(distance), cos(distance)))
        time = hypot(u - 3, v - 2) / 2.5 + delay
        depth = 9 + v / 2
        moment = weight * 1e17 / 4
        rows.append(f"{moment} 30 30 {rake} {lat} {lon} {depth} {time} {duration} 0")
    return deck[:13] + [f"{len(rows)} 2"] + rows + deck[19:]


def compare(label, left, right):
    assert left.keys() == right.keys()
    a, b = [np.concatenate([data[k] for k in sorted(data)]).astype(float) for data in (left, right)]
    peak = np.max(np.abs(a - b))
    rel = np.linalg.norm(a - b) / np.linalg.norm(b)
    print(label, len(a), "max abs", peak, "relative L2", rel, flush=True)
    for k in left:
        np.testing.assert_allclose(left[k], right[k], rtol=1e-6, atol=1e-7 * abs(right[k]).max())


def cases():
    sample = records("qssp2027.inp")
    deck = records("qssp_fault.inp")
    assert deck[13] == "1 4" and deck[19] == "0"
    deck[20] = " ".join(["1"] * 11)
    uniform = deck[:13] + ["1 3", deck[14]] + deck[19:]
    disk = sample.copy()
    disk[11] = "10 20 'green' 1"
    gaussian = disk.copy()
    gaussian[11] += " GAUSSIAN"
    return sample, disk, gaussian, deck, uniform


def check_sources(exe, reference):
    sample, disk, gaussian, deck, uniform = cases()
    run(exe, deck[:12] + ["14 0 'green14' 1"] + deck[13:], "Missing Green depth")
    run(exe, deck[:15] + ["-1 90 0 16"] + deck[16:], "Bad cell weight")
    run(exe, [sample[0]] + deck[1:], "basis 0")
    run(exe, sample[:11] + [sample[11] + " GAUSSIAN"] + sample[12:], "width must be positive")
    point = run(exe, sample)
    compare("point", point, run(reference, sample))
    compare("disk", run(exe, disk), run(reference, disk))
    blurred = run(exe, gaussian)
    compare("independent Gaussian", blurred, gaussian_reference(reference, sample))
    assert any(np.any(point[k] != blurred[k]) for k in point)
    tiny = gaussian.copy()
    tiny[11] = "10 1e-9 'green' 1 GAUSSIAN"
    compare("narrow Gaussian", run(exe, tiny), point)
    rectangle = run(exe, uniform)
    compare("uniform", rectangle, run(reference, points(deck, True)))
    equal = deck[:15] + ["1 90 0 16"] * 4 + deck[19:]
    compare("equal weights", run(exe, equal), rectangle)
    compare("weighted", run(exe, deck), run(reference, points(deck)))
    multi = deck.copy()
    multi[1] = "MULTI 2\n3 'g3_' 'syn3_'\n6 'g6_' 'syn6_'"
    compare("multi-depth", run(exe, multi), run(reference, points(multi)))


if __name__ == "__main__":
    programs = [Path(p).resolve() for p in sys.argv[1:]]
    check_sources(programs[0], programs[-1])
