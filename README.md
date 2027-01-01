<p align="center">
  <img src="Manual/receiver-depths.svg" alt="QSSP2027 · Spherical Earth with a source at 10 km and receivers at 0, 3, 10 and 15 km" width="100%">
</p>

<p align="center">
  <a href="SourceCode/Makefile"><img src="https://img.shields.io/badge/Fortran-gfortran-164960" alt="GNU Fortran"></a>
  <a href="InputFile/qssp_multi.inp"><img src="https://img.shields.io/badge/receivers-multiple_depths-087d7a" alt="Multiple receiver depths"></a>
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027.html"><img src="https://img.shields.io/badge/waveforms-float32-335c89" alt="float32 waveforms"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-654783" alt="GNU GPL v3"></a>
</p>

<h2 align="center">QSSP2027 &mdash; Green’s functions and synthetic seismograms<br />for a spherically layered, self-gravitating Earth</h2>

<p align="center">
  <strong>English</strong> · <a href="README.zh-CN.md">简体中文</a><br />
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027.html">Online manual</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/backends/qssp2027-derivation.html">Mathematical derivation</a> ·
  <a href="Manual/QSSP2027-en.pdf">English PDF</a> ·
  <a href="Manual/QSSP2027-zh.pdf">中文 PDF</a> ·
  <a href="Manual/QSSP2027-en.md">Code guide (Markdown)</a>
</p>

The [four-depth example](InputFile/qssp_multi.inp) computes displacement and stress at the surface and at 3, 10 and 15 km depth. Each depth has its own Green spectra, so you can synthesize new waveforms from compatible spectra without repeating the propagation step.

## Features

- **Spherical Earth.** Model spheroidal and toroidal motion in a radially layered Earth with solid and fluid regions. Include self-gravity when needed.
- **Multiple receiver depths.** For each frequency and spherical harmonic degree, the solver propagates the boundary solutions and matches the source once for the group. It then synthesizes waveforms at each depth.
- **Adaptive harmonic cutoff.** Estimate the required slowness and refine the degree range at each frequency. Choose separate limits when needed.
- **Moment tensors and point forces.** Use the supplied source model, all six unit moments or a compact moment basis. Under meridional symmetry the compact basis needs just 10 displacement traces or 20 stress traces per station and depth.
- **Eleven observables.** Select motion, strain, stress, rotation, their supported rates, gravitational acceleration and gravimeter response. Export `float32` waveforms as text or binary data.

## Quick install

Install GNU Make and GNU Fortran (`gfortran`). The standalone solver needs no Python environment. Choose one set of commands from the repository root. Use a fresh `run/` directory to keep spectra from different models separate.

**Linux or WSL**

```sh
make -C SourceCode && mkdir run && (
  cd run && printf '%s\n' ../InputFile/qssp_multi.inp | ../SourceCode/qssp2027.bin
)
```

<details>
<summary><strong>Windows PowerShell</strong></summary>

```powershell
make -C SourceCode
if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
New-Item -ItemType Directory -Path .\run -ErrorAction Stop | Out-Null
Push-Location -LiteralPath .\run
try {
    '../InputFile/qssp_multi.inp' | & '..\SourceCode\qssp2027.exe'
} finally {
    Pop-Location
}
```

</details>

The solver reads the **input file path** from standard input. Relative paths start in the working directory. For a single receiver depth of 3 km, use [qssp2027.inp](InputFile/qssp2027.inp).

### Check the four-depth example

Look for `End of computations with qssp2027`. The six unit moments produce **32 spectrum files and 216 text waveforms** in `run/`. The single-depth example produces eight spectra and 54 waveforms.

| File at 3 km | Contents |
| --- | --- |
| `z03_U_green` | One of eight native Green spectrum files at this depth |
| `z03_mrr_disp_z.dat` | Vertical displacement for the unit radial moment |
| `z03_mrr_stress_ee.dat` | East–east normal stress for the same source |

Each waveform has the header `TIME R1 R2 R3` and 32 samples from 0 to 124 s. In the input, `252 4` sets a 252 s spectral window and a 4 s sampling interval. The later `124` selects the output window.

The example uses harmonic settings `60 800` for a short test. Before interpreting amplitudes, check convergence at your distances and frequencies with higher harmonic limits.

### Automatic harmonic cutoff

To try automatic estimation, copy [qssp2027.inp](InputFile/qssp2027.inp) and replace these four records in place. The remaining records stay in their original order.

| Record | Fixed example | Automatic run |
| --- | --- | --- |
| Basis, decay controls and optional spectral tolerance | `QSSP2027 1 24 1` | `QSSP2027 1 24 1 1e-4` |
| Maximum slowness after the frequency cutoff (s/km) | `0.3` | `0` |
| Wave types and harmonic degrees | `1 1 60 800` | `1 1 0 0` |
| Slowness filter before the station count | `0 0.3` | `0 0` |

Choose zero independently for maximum slowness, the low-frequency degree estimate and the maximum degree. A positive maximum degree is a hard limit of at least 12 and must cover the low-frequency input. Use `0 0` for the full slowness range.

The optional tolerance is in $[0,1)$. It defaults to `1e-4` if any control is automatic and to zero for three positive controls. Zero disables refinement. With a positive tolerance, QSSP2027 tests displacement, gradients and gravity at every receiver depth and extends the computed range when needed. See [Section 7 of the manual](Manual/QSSP2027-en.md) for the derivation.

With a positive tolerance, an accepted cutoff can guide the next frequency. Each frequency still has its own tests. At a point source's depth, the tests compare two tapered residual sums and check the untapered high-degree residual against the original spectral power. The gravity check combines radial and tangential acceleration.

Check `Harmonic trial` and `cut-off degree` in the log. A cap below the estimated propagation band triggers `degree limit below estimated band`. If `harmonic tolerance unmet` appears, the solver saved the spectrum despite a failed truncation or band coverage check. Increase the limit or review the path filter and recompute. Compare near-source stress separately, especially at equal depth. A smaller spectral indicator need not imply a smaller error at a particular station.

### Write a binary library

The default and `--text` produce text tables with nine significant digits. Use `--binary` for waveform samples. The spectrum files keep their native format.

```sh
mkdir library && (
  cd library && printf '%s\n' ../InputFile/qssp_multi.inp | ../SourceCode/qssp2027.bin --binary
)
```

In PowerShell, run the solver in a new `library/` directory and append `--binary` after `'..\SourceCode\qssp2027.exe'` in the example. Each waveform name ends in `.bin` in place of `.dat`. Each file stores native-endian `float32` values in station order, with contiguous samples for each station and **no header, time column or record markers**.

<details>
<summary><strong>Read binary waveforms with NumPy and choose pygrnwang options</strong></summary>

```python
import numpy as np

z = np.fromfile("library/z03_mrr_disp_z.bin", dtype=np.float32).reshape(3, 32)
r2 = z[1]                        # second station, 32 samples
seconds = np.arange(32) * 4.0    # this example has zero station shifts
```

Each example file contains `3 × 32 × 4 = 384` bytes. Keep the input with the data to recover the station order, time window and shifts. [pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang) requests binary output by default and preserves `GreenSpec`, `GreenFunc` and the six moment directories. Set `convert_pd2bin=False` for text only or `convert_pd2bin=True, remove_pd=False` to keep both formats.

</details>

## Input and verification

Choose mode 0 or 1 for arbitrary source and station coordinates. Mode 2 requires the symmetric geometry described below. Rebuild spectra made before the linear-density gravity correction.

<details>
<summary><strong>Receiver depths, moment bases and waveform counts</strong></summary>

The example starts with the following records.

```text
QSSP2027 1 24 1
MULTI 4
0  'z00_' 'z00_'
3  'z03_' 'z03_'
10 'z10_' 'z10_'
15 'z15_' 'z15_'
```

Each receiver row gives the depth in km, spectrum prefix and waveform prefix. Depths must be distinct. Each prefix column must also be unique. Create any directories first and include the final path separator for directory prefixes. Keep the later records `1 './'` and `'syn_'` in their original positions. In multi-depth mode the per-depth prefixes take precedence.

The optional first line selects the source basis, positive evanescent decay threshold and decay integration method. The third number selects analytic integration (`1`) or numerical quadrature (`0`). A fourth number sets the optional harmonic tolerance. Omitting the line is equivalent to `QSSP2027 0 24 0`.

| First line | Source and geometry |
| --- | --- |
| `QSSP2027 0 24 1` | Use the supplied source model, including composite sources and forces. |
| `QSSP2027 1 24 1` | Compute all six unit moments in `rr tt pp rt rp tp` order. This is the example setting. |
| `QSSP2027 2 24 1` | Use reflection symmetry for a source at `(0, 0)` and stations at `(angular distance in degrees, 0)`. Use a nonnegative distance. |

Modes 1 and 2 require one type-1 moment tensor and no forces. They replace the supplied amplitude and tensor components, retaining the source location, origin time and wavelet. For arbitrary source and station coordinates, choose mode 0 or 1.

### Finite faults and source windows

Run [qssp_fault.inp](InputFile/qssp_fault.inp) with basis 0 to synthesize a dipping rectangle with three active cells at two depths. Format 3 divides the panel moment evenly. Format 4 reads each cell's relative moment, rake, extra delay and duration. Each active row needs a matching Green depth.

For a single depth, `10 5 'green' 1 GAUSSIAN` selects a 5 km standard deviation. Omit the keyword to select a tapered cap of radius 5 km. Set the size to zero for a point. See [manual sections 11–13](Manual/QSSP2027-en.md) for the derivation, input fields and Python examples.

### Zero epicentral distance

A receiver directly above or below a source has no unique azimuth. At the same latitude and longitude, QSSP2027 uses the northward limit for both the source and receiver frames. Both angles are measured from south toward east.

```math
\Delta=0,\qquad a=b=\pi,\qquad
(u_E,u_N,u_U)=(-u_\phi,u_\theta,u_r).
```

For small epicentral angles the solver sums the angular derivatives at their original harmonic degree, with the same taper as the displacement. This preserves axial symmetry and gives zero rotation about the vertical axis. Compare the signed ENU components at zero and progressively smaller offsets with a fixed bandwidth. An ideal point source remains singular at its own position.

For full wavefields, the solver compares two cutoffs per frequency and chooses direct summation, first or second differences, or a combination. For point sources it tests a Kummer reference on held-out degrees. If the fit passes, the solver sums the reference analytically and applies the numerical sum to the residual.

**At the source depth**, high degrees lack the radial decay present at other depths. For a full wavefield at nonzero offset and a cutoff degree of at least 48, the solver uses the Abel limit of the fitted reference. If a station coincides exactly with a point source, the solver warns and reports only the finite-band sum there. Exclude that value from physical interpretation and interpolation.

Check `Kummer fits` and `Primary orders (0/1/2)` in the log. Zero fits means the solver used the original spectra. To test convergence, increase the degrees actually computed and compare signed waveforms at fixed distances. A continuous profile can still have large errors close to the source.

On extended meridional profiles, the first station coordinate measures distance along the profile. The horizontal basis follows the profile across 90°. After upgrading, rebuild automatic or adaptive spectra and traces. For fixed manual limits, reuse matching radial spectra and resynthesize traces for equal-depth point sources and profiles that cross the pole. [The manual](Manual/QSSP2027-en.md) gives the angular kernels in Sections 9–10, the convergence checks in Section 16 and the reuse procedure in Section 18.

### How many files should a library contain?

The eleven output switches select the quantities in the table, in order. Counts are per observable and receiver depth. Each file contains all stations.

| Observable | Full basis | Compact basis |
| --- | ---: | ---: |
| Displacement, velocity, acceleration | 18 each | 10 each |
| Strain, strain rate, stress, stress rate | 36 each | 20 each |
| Rotation, rotation rate | 18 each | 8 each |
| Gravitational acceleration | 18 | 10 |
| Gravimeter response | 6 | 4 |
| **All eleven** | **258** | **140** |

Changing only the first line of the four-depth example to `QSSP2027 2 24 1` reduces displacement and stress output from **216 to 120 files**. The 32 spectrum files and station start times are unchanged. In pygrnwang, `basis_mode="spgrn"` selects the compact basis by default. Use `basis_mode="full"` for all six unit responses.

</details>

<details>
<summary><strong>Spectrum reuse, gravity and memory</strong></summary>

- To generate spectra alone, set the station count to `0` and remove the station rows. Keep the Earth model immediately after the count. In `10 0 'green' 1` the last value requests new spectra. Change it to `0` to read compatible spectra for waveform synthesis.
- Keep the same model, depth grid, spectral sampling, truncation, decay settings and compiler conventions. When comparing separate depths against a batch, include all receiver interfaces in the same model to avoid differences from layer subdivision.
- **Recompute spectra made before the linear-density gravity correction.** The solver uses the exact shell mass for a linear density profile at interfaces and interior sampling radii. In pygrnwang, set `cal_spec=True` and rerun the spectrum stage first. The third number after `QSSP2027` selects the evanescent decay integration method. The optional fourth number sets the harmonic tolerance. Neither changes the shell mass integral.
- Propagation, gravity and native complex spectra retain double precision. Time arrays grow with the sampling grid, subject to memory and FFT index limits. Budget up to 128 MiB per process for the Legendre cache in addition to the model, spectra and FFT workspace.

</details>

<details>
<summary><strong>Run the checks and inspect earlier benchmarks</strong></summary>

With Python 3 and NumPy, run `python tests/compare_compact.py SourceCode/qssp2027.bin` from the repository root. On Windows substitute `SourceCode/qssp2027.exe`. The [test](tests/compare_compact.py) checks compact and full responses, native binary output, long records and spectrum reuse.

For the [equal-depth Abel check](tests/test_abel.py), run `python tests/test_abel.py SourceCode/qssp2027.bin`. It tests nonzero offsets against analytic solutions and an independent quadrature. To compare adaptive cutoffs with two fixed high-degree runs, see [test_harmonics.py](tests/test_harmonics.py).

To run the two independent Fortran checks on Linux or WSL, use a new build directory.

```sh
mkdir check && (
  cd check || exit 1
  set -e
  gfortran -O3 -std=legacy -ffixed-line-length-none ../SourceCode/qpalloc.f \
    ../SourceCode/qpdifmats.f ../SourceCode/qpdifmatl.f ../SourceCode/qpdifmat0.f \
    ../tests/test_linear_gravity.f90 -o test_linear_gravity
  ./test_linear_gravity
  gfortran -O3 -std=legacy -ffixed-line-length-none ../SourceCode/four1w.f \
    ../SourceCode/transfs2t.f ../tests/test_float32.f90 -o test_float32
  ./test_float32
)
```

The [manual](Manual/QSSP2027-en.md) covers library preparation and restart in sections 12–16, symmetry and shell gravity in sections 17–19, and the code in B1–B2. The [single-depth](Manual/single.md) and [multi-depth](Manual/multi.md) benchmarks predate the gravity and output precision updates.

</details>

## Contact

Report QSSP2027 problems on [GitHub Issues](https://github.com/Zhou-Jiangcheng/qssp2027/issues) or contact [Zhou Jiangcheng](mailto:zhou-jiangcheng@outlook.com). [Rongjiang Wang](mailto:wang@gfz-potsdam.de) developed the original QSSP. For Python library issues, use [pygrnwang Issues](https://github.com/Zhou-Jiangcheng/pygrnwang/issues). Include the Earth model, receiver depths, harmonic limits and whether you reused spectra.

## Citation and license

QSSP2027 extends Rongjiang Wang’s QSSP 2024 at revision [`7e67712`](https://github.com/RongjiangWang/QSSP_2024/commit/7e677124e1fa770f6a2db5484b21e917d8f5770a). The original copyright and [GNU GPL v3](LICENSE) are retained.

- Wang, R. et al. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model](https://doi.org/10.1093/gji/ggx259).
- Wang, R. & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x).
