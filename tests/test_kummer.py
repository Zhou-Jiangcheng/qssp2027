"""Check Kummer synthesis against a long, exponentially converged direct sum.

From the repository root run
    python tests/test_kummer.py SourceCode/qssp2027.bin

Only NumPy and the bundled AK135 input are required. The two runs reuse
manufactured native Green spectra and never call the radial solver.
"""

import argparse
import re
import subprocess
import tempfile
from pathlib import Path
from struct import pack

import numpy as np


LIMIT, REFERENCE = 512, 8192
SOURCE, RECEIVER = 53, 3  # km below the surface
Z = (6371 - SOURCE) / (6371 - RECEIVER)
# Include the axis, small angles, both transition regions and oblique paths.
STATIONS = ((0, 0), (1e-6, 0), (0.18, -0.09), (0.7, 0), (0.8, 0.4),
            (1.8, -0.6), (5, 2), (11, 0), (12, -3), (35, 41))


def deck(limit):
    model = Path(__file__).resolve().parents[1] / "InputFile/qssp2027.inp"
    text = model.read_text(encoding="ascii")
    return "\n".join([
        "QSSP2027 1 24 1", str(RECEIVER), "252 4", "0.00390625", "0.3",
        "0.01", "0 0 6371", "6371 1", "0.012 8", f"1 1 {limit-1} {limit}",
        "1 './'", f"{SOURCE} 0 'green' 0", "1 1",
        f"1 1 0 0 0 0 0 0 0 {SOURCE} 0 16 0", "0",
        "1 1 1 1 1 1 1 1 1 1 1", "'syn_'", "124", "0 0 1", "0 0 1",
        "0 0.3", str(len(STATIONS)),
        *(f"{lat} {lon} 'R{i}' 0" for i, (lat, lon) in enumerate(STATIONS)),
        text[text.index("138 0 0\n"):],
    ])


def record(payload):
    """Native sequential unformatted record with four-byte markers."""
    length = pack("=i", len(payload))
    return length + payload + length


def spectra(folder, limit):
    # The high-degree run extends the *same* sequence. Its exponential
    # decay exponent reaches 64.6, versus 4.04 at the short cutoff.
    header = record(pack("=iidiidi", 64, 64, 4., 32, 2, 1/256, limit))
    degree = record(pack("=i", limit))
    ell = np.arange(limit + 1, dtype=float)
    t = ell / LIMIT - 1
    # Keep angular and radial contributions comparable in the gradients.
    scales = (1, 1/LIMIT, 1/LIMIT, 2.5e6, 5000, 5000, 12000, 1)
    for k, (field, scale) in enumerate(zip("UVWEFGPQ", scales)):
        a = np.zeros((6, limit + 1), dtype=np.complex128)
        for j, m in ((2, 0), (3, 0), (5, 1), (6, 2)):
            if field in "WG" and m == 0:
                continue
            # Distinct complex polynomials prevent cancellation between
            # source columns. Orders 0, 1 and 2 start at ell = m.
            c = np.exp(1j * (0.7*k + 0.4*j))
            poly = c + (0.25+0.1j)*t + 0.13*c.conjugate()*t**2 + 0.07j*t**3
            beta = np.ones_like(ell)
            for i in range(1, m+1):
                beta /= ell + i
            a[j-1, m:] = (scale * Z**ell * beta * poly)[m:]
        if field in "WG":
            a = a[3:]
        # Only the first positive frequency carries signal.
        blocks = degree + record(bytes(a.nbytes)) + degree + record(a.tobytes())
        (folder / f"{field}_green").write_bytes(header + blocks)


def run(exe, folder, limit):
    folder.mkdir()
    spectra(folder, limit)
    (folder / "case.inp").write_text(deck(limit), encoding="ascii")
    proc = subprocess.run([str(exe), "--binary"], input="case.inp\n", cwd=folder,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, timeout=120)
    if proc.returncode or "End of computations" not in proc.stdout:
        raise RuntimeError(proc.stdout[-1600:])
    fits = re.findall(r"Kummer fits:\s*(\d+)", proc.stdout)
    # U, V, E, F, P and Q each have four active columns, W and G two.
    if fits != (["28"] if limit == LIMIT else ["0"]):
        raise AssertionError(f"Unexpected Kummer activity for L={limit}: {fits}")
    return {p.name: np.fromfile(p, dtype=np.float32).astype(float)
            for p in folder.iterdir() if p.suffix == ".bin"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--tmp", type=Path, help="Parent directory for temporary runs")
    args = parser.parse_args()
    exe = args.exe.resolve(strict=True)
    with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
        short = run(exe, Path(tmp) / "short", LIMIT)
        ref = run(exe, Path(tmp) / "direct", REFERENCE)
    # Six basis tensors times 43 components across eleven observables.
    if len(ref) != 258 or short.keys() != ref.keys():
        raise AssertionError("Incomplete basis output")
    errors = {}
    for name, expected in ref.items():
        actual = short[name]
        if expected.size != 32 * len(STATIONS) or actual.shape != expected.shape:
            raise AssertionError(f"Incorrect waveform size for {name}")
        if not np.isfinite(expected).all() or not np.isfinite(actual).all():
            raise AssertionError(f"Non-finite waveform in {name}")
        norm = np.linalg.norm(expected)
        if name in ("syn_mrr_rota_z.bin", "syn_mrr_rota_rate_z.bin"):
            if norm != 0 or np.any(actual):
                raise AssertionError(f"Expected exact zero in {name}")
            continue
        if norm == 0:
            raise AssertionError(f"Missing signal in {name}")
        delta = actual - expected
        errors[name] = np.linalg.norm(delta) / norm
        # Check individual receivers as well. Use an absolute floor for
        # symmetry zeros and components close to a radiation node.
        station = np.linalg.norm(expected.reshape(-1, 32), axis=1)
        error = np.linalg.norm(delta.reshape(-1, 32), axis=1)
        if np.any(error > 2e-7 * station + 1e-12 * norm):
            raise AssertionError(f"Station waveform mismatch in {name}")
    worst = max(errors, key=errors.get)
    print(f"{len(ref)} waveforms, worst relative L2 = {errors[worst]:.3e} ({worst})")
    if errors[worst] > 2e-7:
        raise AssertionError("Kummer synthesis disagrees with the direct reference")


if __name__ == "__main__":
    main()
