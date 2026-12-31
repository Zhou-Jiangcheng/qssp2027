# Batch tests / 多接收深度实测

> Historical tests. These results predate the corrected gravity integral and float32 waveform output. See [Section 19](QSSP2027-en.md#19--layer-gravity-and-waveform-precision) for the current formats and solver checks.
>
> 本文保留重力积分修正和 float32 波形输出之前的历史对照。当前算法及验证见[手册第 19 节](QSSP2027-zh.md#19--线性密度层的重力与波形精度)。

The timing comparison used repeated calls to the optimized single-depth
solver as its reference. The accuracy comparison used QSSP 2024. For the
Windows builds, GNU Fortran used `-O3 -std=legacy -ffixed-line-length-none -static`.
See [single-depth validation](single.md) for the six-moment comparison.

## Measure batching with the current build / 测量当前版本的多深度加速比

Build QSSP2027 and install NumPy. From the repository root on Windows,
pass the same executable twice to isolate the effect of batching. On Linux
or WSL use `SourceCode/qssp2027.bin` for both paths.

```text
python tests/benchmark_multi.py SourceCode/qssp2027.exe SourceCode/qssp2027.exe --repeat 3
```

The [benchmark](../tests/benchmark_multi.py) runs each depth separately,
then as a batch, alternating the order across trials. It checks file sets,
finite values, time axes and spectrum reuse. The results describe your
build and hardware. The tables below report the historical measurements.

在仓库根目录执行上述命令，两个参数使用同一个可执行文件，分别测量逐深度运行和一次计算全部深度的耗时。下表为历史测量值，当前版本的结果取决于编译设置和硬件。

## Cold-build wall times / 冷建库实测

Three distances, six moment bases, 17 frequency bins, 32 output samples.
Gravity uses a 0.012 Hz cutoff and degree 8. Every batch logged 17
cut-off degrees, independent of receiver count. Timing includes spectral
and waveform file I/O. Speedup is the median time for all separate calls
divided by the median time for a batch. The single-depth benchmark uses
a different reference, so the two speedups cannot be multiplied.

| Depths (km) | Outputs | Single times (s) | MULTI times (s) | Speedup | Files |
|---|---|---|---|---:|---:|
| 0, 3, 10, 15 | Displacement + stress | 3.089, 3.289, 3.217 | 0.959, 0.970, 1.032 | 3.32× | 216 |
| 24, 0, 7, 20, 3, 13 | Stress | 4.726, 4.681, 4.713 | 1.000, 0.997, 1.075 | 4.71× | 216 |
| 3, 10, 0 | Displacement + stress, gravity | 2.575, 2.541, 2.522 | 1.006, 0.973, 0.954 | 2.61× | 162 |

The self-gravity reuse test first wrote fresh spectra, then used those
files without recomputation in a new set of output prefixes. All 172
files covering 11 selectors at four depths were identical. WSL gfortran
14.2.0 also passed the example and reuse test with array bounds checking.

## Maximum per-depth relative L2 / 分深度最大相对 L₂

Each depth and physical quantity pools components, six unit moments,
stations and times. This is the largest of those depth-wise relative
norms. See Section 15 of the manual. The baseline in this table is the
**unmodified 2024 algorithm**. For this historical comparison,
[compare_full.py](../tests/compare_full.py) read outputs from builds with
`E16.8` replaced by `1X,ES26.17E3` in both versions of `transfs2t.f`.
The current writer rounds samples to `float32` before formatting.

| Depths (km) | Displacement | Stress |
|---|---:|---:|
| 24, 0, 7, 20, 3, 13, 10 | 2.435e-13 | 1.524e-13 |
| 0, 3, 10 with gravity | 1.605e-12 | 6.851e-13 |
| 0, 50, 90 automatic layer insertion | 1.554e-3 | 1.726e-3 |
| 0, 50, 90 fixed interfaces | 2.310e-14 | 7.434e-14 |

**Important.** The shared model contains every requested depth. In a
gradient or water column, adding an interface can change the discrete
material coefficients. In the last row both inputs include the same
linearly interpolated receiver rows from the start. This controls the
model change. Harmonic and attenuation envelopes may still differ.
A separate two-kilometre ocean check found 1.19e-4 relative surface
displacement difference when only MULTI inserted a 1 km interface.
With a fixed 0, 1, 2 km water grid the difference was at most 1.29e-16.
The free-surface stress was near zero. Absolute differences there were
below 5e-34 Pa. A path-filter test spanning 25–100 km gave a maximum
stress difference of 2.38e-10 relative to individual 2027 solutions.

**使用建议。** 计时对照采用优化后的单深度程序逐深度运行，高精度对照采用原始
2024 算法。两表基准不同。固定所有接收界面后再用同一模型比较。若要逐深度
保留原模型的离散方式，可把 Python 参数 `receiver_depth_batch_size` 设为 1。
海水、梯度层、近源和强共振问题应结合实际频带检查误差。不要用近零信号作分母。
