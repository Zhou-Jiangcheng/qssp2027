"""Compare meridional QSSP2027 modes 1 and 2 using only NumPy and the AK135 example.

Run python tests/compare_compact.py SourceCode/qssp2027.bin --repeat 3 --extended
from the project root. Each process starts with an empty output directory.
"""
import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path
from statistics import median
from struct import pack, unpack
from time import perf_counter

import numpy as np

MODEL = (Path(__file__).resolve().parents[1] / "InputFile/qssp2027.inp").read_text()
MODEL = MODEL[MODEL.index("138 0 0\n"):]
MT = ("mrr", "mtt", "mpp", "mrt", "mrp", "mtp")
OBS = ("disp", "velo", "acce", "strain", "strain_rate", "stress", "stress_rate",
       "rota", "rota_rate", "gravitation", "gravimeter")
DEPTHS = (0, 3, 10, 15)
DIST = (2.697965, 5.395930, 8.093894, 0, 90, 120, 180, 180.5)
SHIFT = (0, 0, 0, 0, 2.25, -4.5, 0, 0)


def deck(basis, depths, case, spec_only=False, reuse=False):
    long = case == "long"
    full = case == "all"
    flags = OBS if full else (("disp", "stress") if long else (case,))
    stations = list(zip(DIST, SHIFT)) if full else (
        [(DIST[0], 0)] if long else [(0.5 + 0.15*i, 0) for i in range(200)])
    if spec_only:
        stations = []
    depth_rows = [str(depths[0])] if len(depths) == 1 else [
        f"MULTI {len(depths)}", *(f"{z} 'z{z}_' 'z{z}_'" for z in depths)]
    rows = [
        f"QSSP2027 {basis} 24 1", *depth_rows,
        "8192 1" if long else ("252 4" if full else "252 1"),
        "0.00060" if long else "0.0625", "0.3", "0.01", "0 0 6371", "6371 1",
        "0.012 8" if full else "0 0", "1 1 20 64" if long else "1 1 60 800",
        "1 './'", f"10 0 'green' {int(not reuse)}", "1 1",
        "1 1 0 0 0 0 0 0 0 10 0 16 0", "0",
        " ".join(str(int(k in flags)) for k in OBS), "'syn_'",
        "8192" if long else "124", "0 0 1", "2 0.04 1" if full else "0 0 1",
        "0 0.3", str(len(stations)),
        *(f"{d:.6f} 0 'R{i}' {t}" for i, (d, t) in enumerate(stations)), MODEL]
    return "\n".join(rows), flags, len(stations)


def solve(exe, folder, text, reject=None, *, options=()):
    (folder / "case.inp").write_text(text, encoding="ascii")
    start = perf_counter()
    p = subprocess.run([str(exe), *options], cwd=folder, input="case.inp\n", text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
    elapsed = perf_counter() - start
    if reject:
        if not p.returncode or reject not in p.stdout:
            raise AssertionError((reject, p.stdout[-500:]))
    elif p.returncode or "End of computations" not in p.stdout:
        raise RuntimeError(p.stdout[-1200:])
    if "--binary" in options and "Waveform output: float32 (binary)" not in p.stdout:
        raise AssertionError("Missing binary output marker")
    return elapsed


def read(folder, basis, depths, case, flags, nr):
    times = np.arange(8193) if case == "long" else np.arange(0, 125, 4 if case == "all" else 1)
    files = {f.name: f for f in folder.iterdir() if f.suffix == ".dat"}
    data = {}
    for z in depths:
        prefix = "syn_" if len(depths) == 1 else f"z{z}_"
        for obs in flags:
            tensor = obs.startswith(("strain", "stress"))
            components = ("ee", "en", "ez", "nn", "nz", "zz") if tensor else (
                ("",) if obs == "gravimeter" else ("e", "n", "z"))
            for mt in MT:
                for c in components:
                    odd = c in ("n", "z") if obs.startswith("rota") else c in ("e", "en", "ez")
                    if basis == 2 and odd != (mt in MT[4:]):
                        continue
                    name = prefix + "_".join(filter(None, (mt, obs, c))) + ".dat"
                    text = files.pop(name).read_text(encoding="ascii")
                    text = re.sub(r"(\.\d{8})([+-]\d{3})", r"\1E\2", text)
                    a = np.loadtxt(text.splitlines(), skiprows=1, ndmin=2)
                    if (a.shape != (len(times), nr + 1) or not np.all(np.isfinite(a))
                            or not np.array_equal(a[:, 0], times)):
                        raise AssertionError(name)
                    data[obs, z, mt, c] = a[:, 1:]
    if files:
        raise AssertionError(list(files)[:5])
    return data


def check_binary(args, depths, basis):
    # A fresh directory makes any intermediate ASCII waveform visible.
    with tempfile.TemporaryDirectory(dir=args.tmp) as t, tempfile.TemporaryDirectory(dir=args.tmp) as b:
        text_dir, bin_dir = Path(t), Path(b)
        inp, flags, nr = deck(basis, depths, "all")
        solve(args.exe, text_dir, inp, options=("--text",))
        solve(args.exe, bin_dir, inp, options=("--binary",))
        read(text_dir, basis, depths, "all", flags, nr)
        remaining = {p.name for p in bin_dir.iterdir()}
        count = 0
        for f in text_dir.iterdir():
            if f.suffix != ".dat":
                if f.read_bytes() != (bin_dir / f.name).read_bytes():
                    raise AssertionError(f"Changed spectrum or input {f.name}")
                remaining.remove(f.name)
                continue
            target = bin_dir / f.with_suffix(".bin").name
            expected = np.loadtxt(f, dtype=np.float32, skiprows=1, ndmin=2)[:, 1:].T
            if expected.tobytes() != target.read_bytes():
                raise AssertionError(f"Binary mismatch in {target.name}")
            remaining.remove(target.name)
            count += 1
        if remaining:
            raise AssertionError(sorted(remaining)[:5])
        print(json.dumps(dict(binary_files=count, stations=nr, depths=depths, basis=basis)), flush=True)


def compare(ref, compact):
    errors = {}
    for obs in sorted({k[0] for k in ref}):
        den = kept = num = loss = 0.
        for key, a in ref.items():
            if key[0] != obs:
                continue
            power = float(np.sum(a*a))
            den += power
            if key in compact:
                kept += power
                num += float(np.sum((compact[key]-a)**2))
            else:
                loss += power
        if not kept:
            raise AssertionError(f"No signal in {obs}")
        errors[obs] = dict(all=((num+loss)/den)**0.5, kept=(num/kept)**0.5)
        if errors[obs]["all"] > 1e-5 or errors[obs]["kept"] > 1e-7:
            raise AssertionError((obs, errors[obs]))
    return errors


def trial(args, case, depths, separate=False):
    seconds, results = {1: [], 2: []}, {}
    jobs = [(z,) for z in depths] if separate else [depths]
    for r in range(args.repeat):
        for basis in ((1, 2) if r % 2 == 0 else (2, 1)):
            elapsed, data, spectra, size = 0., {}, {}, 0
            for job in jobs:
                with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
                    folder = Path(tmp)
                    text, flags, nr = deck(basis, job, case)
                    elapsed += solve(args.exe, folder, text)
                    data.update(read(folder, basis, job, case, flags, nr))
                    size += sum(f.stat().st_size for f in folder.iterdir() if f.suffix == ".dat")
                    for z in job:
                        prefix = "" if len(job) == 1 else f"z{z}_"
                        for c in "UVWEFGPQ":
                            spectra[z, c] = (folder / f"{prefix}{c}_green").read_bytes()
            seconds[basis].append(elapsed)
            results[basis] = dict(seconds=seconds[basis], median_s=median(seconds[basis]),
                                  files=len(data), wave_bytes=size,
                                  spec_bytes=sum(map(len, spectra.values())))
            if basis == 1:
                ref, original = data, spectra
            else:
                packed, actual = data, spectra
        if actual != original:
            raise AssertionError("Spectra changed")
        errors = compare(ref, packed)
    print(json.dumps(dict(case=case, depths=depths, separate=separate, stations=nr,
                          modes=results, speedup=median(seconds[1])/median(seconds[2]),
                          rel_l2=errors)), flush=True)
    return ref, packed


def check_degree_two(exe, folder, text, nr):
    """Isolate the angular kernels from the radial propagation and FFT."""
    # Reuse the frequency grid, replacing spectra only in a private fixture.
    case = folder / "degree2"
    case.mkdir()
    header = (folder / "U_green").read_bytes()[:44]
    if unpack("=i", header[:4])[0] != 36:
        raise AssertionError("Expected native four-byte Fortran record markers")
    nfcut = unpack("=i", header[24:28])[0]
    for field in "UVWEFGPQ":
        # With ldegf=4, t_2=1 whereas t_3=1/2. Moving a derivative to
        # degree 3 before tapering therefore breaks the analytical limit.
        values = np.zeros((3 if field in "WG" else 6, 5), dtype=np.complex128)
        if field == "U":
            values[1:3, 2] = 1  # unit Mrr radial reference
        if field == "V":
            values[4:6, 2] = 1  # m=1 and m=2 horizontal kernels
        size = pack("=i", values.nbytes)
        block = pack("=iii", 4, 4, 4) + size + values.tobytes() + size
        (case / f"{field}_green").write_bytes(header + block * nfcut)
    solve(exe, case, text.replace("10 0 'green' 1", "10 0 'green' 0"), options=("--binary",))

    def axial(name):
        raw = np.fromfile(case / f"syn_{name}.bin", dtype=np.float32)
        return raw.reshape(nr, 32)[0].astype(np.float64)

    # P'_2(1)=P''_2(1)=3. The off-diagonal source carries no extra 1/2.
    reference = axial("mrr_disp_z")
    if not np.any(reference):
        raise AssertionError("Empty degree-two reference")
    radius = (6371 - 3) * 1000
    for name, scale, factor in (("mrt_disp_n", 1, -3), ("mrp_disp_e", 1, 3),
                                ("mtp_strain_en", radius, -6), ("mtp_rota_z", radius, 0)):
        error = np.linalg.norm(scale * axial(name) - factor * reference)
        if not error < 1e-6 * np.linalg.norm(reference):
            raise AssertionError(f"Incorrect axial coefficient for {name}")
    print("Degree-two analytical coefficients verified", flush=True)


def check_axis(args):
    """Check a signed axial limit independently of the compact reconstruction."""
    offsets = ((0, 0), (1e-8, 0), (-1e-8, 0), (0, 1e-8), (0, -1e-8), (1e-5, 0))
    text, flags, nr = deck(1, (3,), "all")
    rows = text.splitlines()
    first = next(i for i, line in enumerate(rows) if "'R0'" in line)
    rows[first - 1:first + nr] = [str(len(offsets))] + [
        f"{lat:.17g} {lon:.17g} 'R{i}' 0" for i, (lat, lon) in enumerate(offsets)
    ]
    with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
        folder = Path(tmp)
        text = "\n".join(rows) + "\n"
        solve(args.exe, folder, text)
        data = read(folder, 1, (3,), "all", flags, len(offsets))
        check_degree_two(args.exe, folder, text, len(offsets))

    def agree(a, b):
        scale = np.linalg.norm(b)
        if not scale or np.linalg.norm(a - b) > 1e-5 * scale:
            raise AssertionError("Inconsistent zero-distance response")

    for obs, north, east, sign in (
        ("disp", "n", "e", -1), ("stress", "nz", "ez", -1),
        ("strain", "nz", "ez", -1), ("gravitation", "n", "e", -1),
        ("rota", "e", "n", 1),
    ):
        a = data[obs, 3, "mrt", north]
        b = data[obs, 3, "mrp", east]
        agree(a[:, 0], sign * b[:, 0])
        for i in range(1, len(offsets)):
            agree(a[:, i], a[:, 0])
            agree(b[:, i], b[:, 0])
    # At the axis a horizontal deviatoric moment has no vertical spin.
    if np.any(data["rota", 3, "mtp", "z"][:, 0]):
        raise AssertionError("Spurious axial rotation")
    agree(data["stress", 3, "mtp", "en"][:, 0],
          data["stress", 3, "mtt", "ee"][:, 0] - data["stress", 3, "mpp", "ee"][:, 0])
    # A small nonzero northward offset must not collapse to the axis.
    vertical = data["disp", 3, "mrt", "z"]
    if np.any(vertical[:, 0]) or not np.any(vertical[:, 1]):
        raise AssertionError("Lost sub-centimetre epicentral distance")
    agree(vertical[:, 1], -vertical[:, 2])
    print("Axial symmetry and signed near-axis limits verified", flush=True)


def check_adaptive_orders(args):
    """Check both former switches and a scalar series with known cutoffs."""
    degree = 400
    arc = 360 / (degree + 3)
    points = (arc, np.sqrt(180 * arc), .1, 1., 3., 30., 90., 120., 150., 179.)
    angles = np.array([0., *(p + h for p in points for h in (-1e-8, 1e-8)), 180.])
    text, flags, nr = deck(1, (3,), "all")
    rows = text.replace("1 1 60 800", f"1 1 {degree - 1} {degree}").splitlines()
    first = next(i for i, line in enumerate(rows) if "'R0'" in line)
    rows[first - 1:first + nr] = [str(len(angles))] + [
        f"{d:.17g} 0 'R{i}' 0" for i, d in enumerate(angles)]
    text = "\n".join(rows) + "\n"
    with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
        folder = Path(tmp)
        solve(args.exe, folder, text)
        data = read(folder, 1, (3,), "all", flags, len(angles))
        for obs in flags:
            traces = np.vstack([a for key, a in data.items() if key[0] == obs])
            left, right = traces[:, 1:-1:2], traces[:, 2:-1:2]
            norms = np.maximum(np.linalg.norm(left, axis=0), np.linalg.norm(right, axis=0))
            if np.any(norms == 0) or np.any(np.linalg.norm(left - right, axis=0) > 1e-5 * norms):
                raise AssertionError(f"Discontinuous {obs} near a summation transition")

        # The extended meridional profile is a rotation of an equatorial
        # profile. A radial source must retain the same along-path sign.
        distances = (89.999999, 90, 90.000001, 120, 179.5)
        stations = [(a, b) for d in distances for a, b in ((d, 0), (0, d))]
        profile = rows.copy()
        profile[first - 1:first + len(angles)] = [str(len(stations))] + [
            f"{a:.17g} {b:.17g} 'R{i}' 0" for i, (a, b) in enumerate(stations)]
        solve(args.exe, folder, "\n".join(profile).replace("10 0 'green' 1", "10 0 'green' 0"))
        profiles = read(folder, 1, (3,), "all", flags, len(stations))
        for obs, north, east in (("disp", "n", "e"), ("stress", "nz", "ez")):
            a = profiles[obs, 3, "mrr", north][:, ::2]
            b = profiles[obs, 3, "mrr", east][:, 1::2]
            if np.any(np.linalg.norm(a - b, axis=0) > 1e-5 * np.linalg.norm(b, axis=0)):
                raise AssertionError(f"Inconsistent {obs} beyond the pole")

        # A single harmonic near the taper edge distinguishes the three
        # finite sums. Use polynomial multiplication independent of D_m.
        header = (folder / "U_green").read_bytes()[:44]
        assert unpack("=i", header[36:40])[0] == degree
        nf = unpack("=i", header[24:28])[0]
        reuse = text.replace("10 0 'green' 1", "10 0 'green' 0")
        x = np.cos(np.deg2rad(angles))
        # Isolate displacement so that only U enters the power estimates.
        for channel, ncol in (("V", 6), ("W", 3)):
            blank = bytes(16 * ncol * (degree + 1))
            size = pack("=i", len(blank))
            record = pack("=iii", 4, degree, 4) + size + blank + size
            (folder / f"{channel}_green").write_bytes(header + record * nf)

        def taper(upper):
            start = 4 * upper // 5
            j = np.arange(degree + 1)
            phase = np.clip((j - start) / (upper + 1 - start), 0., 1.)
            return np.where(j <= upper, np.cos(np.pi * phase / 2)**2, 0.)

        for ell in (2, 313, 357, 390):
            values = np.zeros((6, degree + 1), dtype=np.complex128)
            values[1:3, ell] = 1
            size = pack("=i", values.nbytes)
            block = pack("=iii", 4, degree, 4) + size + values.tobytes() + size
            (folder / "U_green").write_bytes(header + block * nf)
            solve(args.exe, folder, reuse, options=("--binary",))
            y = np.fromfile(folder / "syn_mrr_disp_z.bin", dtype=np.float32)
            y = y.reshape(len(angles), 32).astype(np.float64)
            if ell == 2:
                reference = y[0]
                assert np.linalg.norm(reference) > 0
            coef = np.zeros(degree + 1)
            coef[ell] = 1.
            terms, errors = [], []
            for order in range(3):
                # legmul removes trailing zero coefficients.
                coef = np.pad(coef, (0, max(0, degree + 1 - coef.size)))
                upper = degree - 1 - order
                window = taper(upper)
                terms.append(np.polynomial.legendre.legval(x, coef[:degree + 1] * window))
                change = coef[:degree + 1] * (window - taper(9 * upper // 10))
                errors.append(np.linalg.norm(change / np.sqrt(2 * np.arange(degree + 1) + 1)))
                coef = np.polynomial.legendre.legmul(coef, [1., -1.])
            gain = np.array(terms[0])
            if errors[0] > 0:
                # Independently solve the constrained quadratic on every
                # nonempty face of the simplex. Avoid a small-angle inverse.
                for i in np.flatnonzero(angles > 0.):
                    e = np.array(errors) / (1 - x[i])**np.arange(3)
                    if np.min(e[1:]) >= 2 * e[0]:
                        continue
                    matrix = np.diag(e**2) + np.outer(e, e)
                    choices = []
                    for mask in range(1, 8):
                        a = np.flatnonzero(mask & (1 << np.arange(3)))
                        weights = np.zeros(3)
                        weights[a] = np.linalg.solve(matrix[np.ix_(a, a)], np.ones(a.size))
                        weights /= weights.sum()
                        if min(weights) >= 0.:
                            choices.append((weights @ matrix @ weights, weights))
                    best = min(choices, key=lambda choice: choice[0])[1]
                    gain[i] = best @ (np.array(terms)[:, i] / (1 - x[i])**np.arange(3))
            expected = gain[:, None] * reference
            error = np.linalg.norm(y - expected, axis=1) / np.linalg.norm(reference)
            if not np.max(error) < 2e-6:
                raise AssertionError((ell, np.max(error)))
            print(f"Degree {ell} adaptive kernel, max normalized L2 {np.max(error):.3g}")


def check_windows(args):
    with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
        folder = Path(tmp)
        job = (3,)
        text, flags, nr = deck(2, job, "long")
        solve(args.exe, folder, text)
        cold = read(folder, 2, job, "long", flags, nr)
        if len(cold) != 30 or not any(a.any() for a in cold.values()):
            raise AssertionError("Expected 30 nonempty waveforms")
        with tempfile.TemporaryDirectory(dir=args.tmp) as other:
            reuse = Path(other)
            solve(args.exe, reuse, deck(2, job, "long", spec_only=True)[0])
            solve(args.exe, reuse, deck(2, job, "long", reuse=True)[0])
            read(reuse, 2, job, "long", flags, nr)
            for f in folder.iterdir():
                if f.suffix == ".dat" and f.read_bytes() != (reuse / f.name).read_bytes():
                    raise AssertionError(f.name)
        for window in ("-1", "8193"):
            solve(args.exe, folder, text.replace("\n8192\n", f"\n{window}\n"), "Output window")
        for window in ("1e20", "536870912"):
            solve(args.exe, folder, text.replace("8192 1", f"{window} 1"), "FFT index range")
        print(json.dumps(dict(samples=8193, reused=len(cold), invalid_cases=4)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--extended", action="store_true", help="Add separate depths and 200-station timings")
    parser.add_argument("--tmp", type=Path, help="Existing parent for private test directories")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    args.exe = args.exe.resolve(strict=True)
    check_axis(args)
    check_adaptive_orders(args)
    check_windows(args)
    check_binary(args, (3,), 1)
    check_binary(args, DEPTHS, 2)
    trial(args, "all", (3,))
    batch = trial(args, "all", DEPTHS)
    if args.extended:
        single = trial(args, "all", DEPTHS, separate=True)
        print(json.dumps(dict(batch_vs_separate={
            i+1: compare(single[i], batch[i]) for i in range(2)})), flush=True)
        trial(args, "disp", (3,))
        trial(args, "stress", (3,))
