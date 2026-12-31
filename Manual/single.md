# Single-depth validation / 单接收深度验证

> Historical tests. These results predate the corrected gravity integral and float32 waveform output. See [Section 19](QSSP2027-en.md#19--layer-gravity-and-waveform-precision) for the current formats and solver checks.
>
> 本文保留重力积分修正和 float32 波形输出之前的历史对照。当前算法及验证见[手册第 19 节](QSSP2027-zh.md#19--线性密度层的重力与波形精度)。

The two Windows programs were built separately with GNU Fortran and
`-O3 -std=legacy -ffixed-line-length-none -static`, compiling `qpalloc.f`
first. The [single-depth benchmark](../tests/benchmark.py) assumes matching
output precision for its exact comparisons. The current `float32` writer
can change those comparisons. To measure the effect of batching with a
single current executable, see the [multi-depth benchmark](multi.md).

The fixture uses the 138 numeric rows from the pygrnwang AK135 tutorial,
source 10 km, receiver 3 km, 252 s spectral window, 4 s sampling, 0.0625 Hz,
17 frequency bins, 0.3 s/km, harmonic settings 60 and 800, 124 s output,
32 samples, 16 s sin-squared source. Unit moments have strength 1 N m.
Each replicate uses an empty output directory and includes native program
startup, propagation, file I/O and synthesis. Timings exclude preparing
inputs and reading the comparison arrays. Run order alternates. The 2024
build makes one spectral call and six synthesis calls, 2027 makes one call.
Concurrent CPU activity may have affected timings. Use these values as
measurements for this test environment.

| Case / 算例 | 2024 seconds (3 runs) | 2027 seconds (3 runs) | Median ratio | Files |
|---|---|---|---:|---:|
| 24 stations, displacement | 1.115, 1.162, 1.094 | 0.791, 0.822, 0.796 | 1.40 | 18 |
| 12 stations, displacement + stress | 1.026, 1.024, 1.018 | 0.851, 0.847, 0.841 | 1.21 | 54 |

For each observable, concatenate the six basis traces over all stations,
components and times. Both relative L2 error and peak absolute difference
were zero **at the E16.8 output precision**. Reference peaks were
6.8898032e-22 m and 1.5660075e-15 Pa. The separate self-gravity check used
0.012 Hz and degree 8, one tensor and the legacy integration switch.
All 43 files across the eleven selectors, and isolated stress, displacement,
gravimeter and rotation runs, matched the 2024 time series. The spectrum-only
check logged no spectrum reads. A GNU Fortran debug build on WSL also
completed the example with array bounds checking enabled.

| Analytic threshold | Seconds (one run) | Displacement and stress relative L2 vs 2024 |
|---:|---:|---:|
| 16 | 0.809 | 0 |
| 24 | 0.863 | 0 |
| 32 | 0.907 | 0 |
| 48 | 0.980 | 0 |

源深 10 km、接收深度 3 km。每轮均在空目录中冷建库，交替测试顺序，
统计原生程序启动、传播、合成和读写的总时间，取三次中位数之比。2024 版先写谱再分别合成
六个矩张量分量，2027 版一次完成。各物理量分别汇总所有基源、分量、台站和时间样本。
文本输出精度内误差为零不能证明内部双精度结果逐位相同。不同阈值各测一次，
此例中均与原版一致，不能据此保证长周期、自重力或其他模型的收敛性。
当前版本采用默认阈值 24。对真实模型应加长时间窗、提高球谐度并比较阈值后再选定参数。
