<p align="center">
  <img src="Manual/receiver-depths.svg" alt="QSSP2027 · 球对称地球示意图，震源深度 10 km，接收深度为 0、3、10 和 15 km" width="100%">
</p>

<p align="center">
  <a href="SourceCode/Makefile"><img src="https://img.shields.io/badge/Fortran-gfortran-164960" alt="GNU Fortran"></a>
  <a href="InputFile/qssp_multi.inp"><img src="https://img.shields.io/badge/receivers-multiple_depths-087d7a" alt="Multiple receiver depths"></a>
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027.html"><img src="https://img.shields.io/badge/waveforms-float32-335c89" alt="float32 waveforms"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-654783" alt="GNU GPL v3"></a>
</p>

<h2 align="center">QSSP2027 &mdash; 球对称自引力地球模型中的格林函数与合成地震图</h2>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong><br />
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027.html">在线手册</a> ·
  <a href="https://zhou-jiangcheng.github.io/pygrnwang/zh/qssp2027-derivation.html">数学推导</a> ·
  <a href="Manual/QSSP2027-en.pdf">English PDF</a> ·
  <a href="Manual/QSSP2027-zh.pdf">中文 PDF</a> ·
  <a href="Manual/QSSP2027-zh.md">源码导读（Markdown）</a>
</p>

用[随附示例](InputFile/qssp_multi.inp)一次计算地表和地下 3、10、15 km 处的位移与应力。程序为各接收深度分别保存格林函数频谱。改变震源机制后，只要频谱与新设置相容，就能直接复用频谱合成波形。

## 主要功能

- **球对称地球模型。** 在径向分层地球中计算球型与环型运动，支持固体层和流体层，可计入自引力。
- **多接收深度计算。** 对每个频率和球谐度，同组接收深度共享边界解的传播与源面匹配，再分别合成时域波形。
- **自适应球谐截断。** 根据速度模型和源、接收点深度估算慢度与初始球谐度，按频谱变化逐频率调整截断度。
- **矩张量源和单力源。** 可使用给定震源模型、完整六基源或紧凑基。在满足子午面对称条件时，紧凑基在每个深度、每个台站只需存储 10 条位移记录或 20 条应力记录。
- **11 类物理量。** 可选地面运动、应变、应力、旋转及其相应变化率，还可输出引力加速度和重力仪响应。波形样点按 `float32` 写入文本或二进制文件。

## 快速安装

安装 GNU Make 和 GNU Fortran（`gfortran`）后即可独立运行，无需 Python。在仓库根目录按系统选择一组命令。请使用新的 `run/` 目录，避免混用不同模型的频谱。

**Linux 或 WSL**

```sh
make -C SourceCode && mkdir run && (
  cd run && printf '%s\n' ../InputFile/qssp_multi.inp | ../SourceCode/qssp2027.bin
)
```

<details>
<summary><strong>Windows PowerShell 命令</strong></summary>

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

程序从标准输入读取**输入文件路径**。相对路径从运行目录算起。只计算 3 km 接收深度时，可将文件名改为 [qssp2027.inp](InputFile/qssp2027.inp)。

### 核对四深度示例

日志末尾应出现 `End of computations with qssp2027`。六个单位矩张量源在 `run/` 中共生成 **32 个频谱文件和 216 个文本波形文件**。单深度示例则生成 8 个频谱文件和 54 个波形文件。

| 3 km 接收深度处的文件 | 内容 |
| --- | --- |
| `z03_U_green` | 该深度的 8 个原生格林函数频谱文件之一 |
| `z03_mrr_disp_z.dat` | 单位径向矩张量分量激发的垂向位移 |
| `z03_mrr_stress_ee.dat` | 同一震源激发的东西向正应力 |

波形表头为 `TIME R1 R2 R3`。其后的 32 行数据覆盖 0–124 s。输入中的 `252 4` 指定 252 s 的频谱时窗和 4 s 的采样间隔，后面的 `124` 指定输出时窗。

示例为快速测试采用球谐参数 `60 800`。解读振幅前，请按实际震中距与频带提高球谐截断参数，检查结果是否收敛。

### 自动估算球谐度与自适应截断

复制 [qssp2027.inp](InputFile/qssp2027.inp)，按下表在原位置替换四条记录，其余记录保持不变。

| 输入记录 | 固定参数示例 | 自动估算示例 |
| --- | --- | --- |
| 基源、衰减控制与可选的频谱容差 | `QSSP2027 1 24 1` | `QSSP2027 1 24 1 1e-4` |
| 截止频率之后的最大慢度（s/km） | `0.3` | `0` |
| 波型与球谐度 | `1 1 60 800` | `1 1 0 0` |
| 台站数之前的慢度滤波范围 | `0 0.3` | `0 0` |

最大慢度、低频球谐度初值、最高球谐度上限均可单独置零以启用自动估算。若指定正的球谐度上限，实际计算不会超过此值。上限应至少为 12，且不小于输入的低频参数。合成慢度范围填 `0 0` 时使用完整范围。

首行可选的容差取值为 $[0,1)$。任一参数自动估算时，默认容差为 `1e-4`。三项均为正时默认为 0。容差为 0 时不追加球谐度，取正值时程序逐频率检验每个接收深度的位移、梯度和重力谱，必要时扩大计算范围。推导见[手册第 7 节](Manual/QSSP2027-zh.md)。

容差为正时，上一频率通过检验的截断度可用于估算下一频率的初值。各频率仍须单独检验。对同深度点源，程序比较两个截断度的加窗残差，并用原谱功率衡量未加窗的高阶残差。重力检验合并径向和切向加速度。

查看日志中的 `Harmonic trial` 和 `cut-off degree`。若上限低于估算的传播频段，日志会提示 `degree limit below estimated band`。出现 `harmonic tolerance unmet` 时，该频率的谱仍会写入，但未通过截断或频段覆盖检查。请提高上限或检查路径滤波后复算。近源应力应单独核验，尤其是同深度点源。频谱指标变小，具体台站的误差仍可能增大。

### 写入二进制格林函数库

默认模式和 `--text` 输出保留 9 位有效数字的文本表格。`--binary` 将波形样点直接写为二进制文件，频谱文件仍保留原生格式。

```sh
mkdir library && (
  cd library && printf '%s\n' ../InputFile/qssp_multi.inp | ../SourceCode/qssp2027.bin --binary
)
```

在 PowerShell 中，新建 `library/` 目录并进入该目录，再在前面示例的 `'..\SourceCode\qssp2027.exe'` 后加 `--binary`。每个波形文件的后缀从 `.dat` 变为 `.bin`。数据采用本机字节序的 `float32`，依次存储各台站的完整时间序列，**无表头、时间列和记录标记**。

<details>
<summary><strong>用 NumPy 读取二进制波形与 pygrnwang 建库选项</strong></summary>

```python
import numpy as np

z = np.fromfile("library/z03_mrr_disp_z.bin", dtype=np.float32).reshape(3, 32)
r2 = z[1]                        # 第 2 个台站的 32 个采样点
seconds = np.arange(32) * 4.0    # 本例各台站的时间偏移均为零
```

本例每个二进制波形文件有 `3 × 32 × 4 = 384` 字节。请保存输入文件，以便恢复台站顺序、时窗和时间偏移。[pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang) 建库时默认由 Fortran 直接写出二进制波形，保留 `GreenSpec`、`GreenFunc` 和六个矩张量分量目录。指定 `convert_pd2bin=False` 只保留文本，指定 `convert_pd2bin=True, remove_pd=False` 可同时保留两种格式。

</details>

## 输入设置与验证

任意震源和台站坐标可用模式 0 或 1。模式 2 仅适用于规定的对称几何。复用旧库前请核对频谱设置，线性密度层重力积分修正前的频谱需重算。

<details>
<summary><strong>接收深度、矩张量基与各分量文件数</strong></summary>

示例开头的控制记录如下。

```text
QSSP2027 1 24 1
MULTI 4
0  'z00_' 'z00_'
3  'z03_' 'z03_'
10 'z10_' 'z10_'
15 'z15_' 'z15_'
```

每一行接收记录依次给出深度（km）、频谱前缀和波形前缀。深度不能重复，两列前缀也要各自在本列内唯一。前缀若包含目录，需事先建好目录，并在目录名后保留路径分隔符。后面的 `1 './'` 和 `'syn_'` 仍须保留在原位置，多深度模式使用各行指定的前缀。

可选的首行依次指定基源模式、正的倏逝波衰减阈值和衰减积分方式。第三个数为 `1` 时使用解析积分，为 `0` 时使用数值积分。可追加第四个数指定球谐截断容差。省略首行等价于 `QSSP2027 0 24 0`。

| 首行 | 震源及几何条件 |
| --- | --- |
| `QSSP2027 0 24 1` | 按输入的震源模型计算，可使用复合震源和单力。 |
| `QSSP2027 1 24 1` | 按 `rr tt pp rt rp tp` 顺序计算完整的六个单位矩张量响应。随附示例使用此设置。 |
| `QSSP2027 2 24 1` | 利用镜像对称性，仅限震源位于 `(0, 0)`，台站坐标写成 `(非负角距，0)`，角距单位为度。 |

模式 1 和 2 要求恰好一个类型 1 的矩张量源，且没有单力源。程序用单位基源替换输入的振幅和张量分量，保留震源位置、发震时间和子波。使用任意震源和台站坐标时，请选择模式 0 或 1。

### 有限断层与源窗

以模式 0 运行 [qssp_fault.inp](InputFile/qssp_fault.inp)，可计算倾斜矩形断层上分布在两个深度的三个有效子源。格式 3 均匀分配矩形总标量矩，格式 4 逐单元读取相对标量矩、滑动角、额外延迟和持续时间。每行有效子源都需有对应的格林函数源深。

在源深记录中，`10 5 'green' 1 GAUSSIAN` 选择标准差 5 km 的高斯窗。省略关键词时采用半径 5 km 的渐消球冠，尺寸为零时使用点源。推导、参数和 Python 示例见[手册第 11–13 节](Manual/QSSP2027-zh.md)。

### 零震中距

接收点位于震源正上方或正下方时，方位角没有唯一值。当两点经纬度相同时，QSSP2027 在源端和接收端均沿正北方向取极限。两个角均从正南向正东计量。

```math
\Delta=0,\qquad a=b=\pi,\qquad
(u_E,u_N,u_U)=(-u_\phi,u_\theta,u_r).
```

小震中角下，程序在原球谐阶次上计算角导数，与位移共用同一窗函数，从而保持轴对称性。轴上的竖直旋转为零。可固定频带和球谐截断，依次减小震中距，比较东、北、上各分量的带符号波形。理想点源与接收点完全重合时仍存在物理奇异性。

全波场计算中，程序逐频率比较两个截断度的结果，据此选择直接求和、一阶或二阶差分求和，或组合使用。对点源，用预留的高阶谱检验 Kummer 参考项。通过检验后，程序解析求和参考项，对残差进行数值求和。

**接收点与点源同深度时**，高阶谱缺少径向衰减。计算非零震中距的全波场时，若截断度至少为 48，程序对拟合通过的参考项取 Abel 极限。若接收点与点源完全重合，程序会警告并仅给出有限频带的截断和。该值不能用于物理解释或插值。

日志中的 `Kummer fits` 表示通过检验的参考谱数量，零表示使用原始谱。`Primary orders (0/1/2)` 统计各阶占主导的次数。即使剖面连续，近源误差仍可能很大。请提高实际参与计算的球谐阶数，在相同震中距比较带符号波形。

在扩展子午线剖面上，台站的第一坐标表示沿剖面的角距离。水平基向量随剖面跨过 90°，保持沿线方向连续。升级后，自动估算或自适应截断的库需要重建径向谱和波形。固定手动参数时可复用匹配的径向谱，重新合成同深度点源或跨极剖面的波形。[手册](Manual/QSSP2027-zh.md)第 9–10 节给出角向核公式，第 16 节说明收敛性检查，第 18 节介绍径向谱复用方法。

### 如何核对建库文件数量

输入文件的 11 个开关依次对应下表中的物理量。文件数量按每种物理量、每个接收深度统计，每个文件包含全部台站。

| 物理量 | 完整基 | 紧凑基 |
| --- | ---: | ---: |
| 位移、速度、加速度 | 各 18 | 各 10 |
| 应变、应变率、应力、应力率 | 各 36 | 各 20 |
| 旋转、旋转率 | 各 18 | 各 8 |
| 引力加速度 | 18 | 10 |
| 重力仪响应 | 6 | 4 |
| **全部 11 类** | **258** | **140** |

仅将四深度示例首行改为 `QSSP2027 2 24 1`，位移与应力波形文件总数便从 **216 个减为 120 个**。频谱仍是 32 个文件，各台站的记录起点不变。pygrnwang 默认使用紧凑基 `basis_mode="spgrn"`，需要完整的六基源响应时可指定 `basis_mode="full"`。

</details>

<details>
<summary><strong>频谱复用、重力积分与内存</strong></summary>

- 只计算频谱时，将台站数改为 `0`，删去台站记录，后面紧接地球模型。`10 0 'green' 1` 的最后一项为 `1` 时计算新频谱，改为 `0` 时读取已有的相容频谱来合成波形。
- 复用频谱时，保持地球模型、深度网格、频谱采样、截断、衰减设置和编译器文件格式约定一致。比较逐深度与多深度结果时，建议事先在同一模型中插入全部接收深度界面，避免层划分差异影响比较。
- **在线性密度层重力积分修正前生成的频谱需要重算。** 当前程序在层界面和层内采样点统一使用线性密度分布的精确球壳质量积分。使用 pygrnwang 时设 `cal_spec=True`，先重跑频谱阶段。`QSSP2027` 后的第三个数选择倏逝波衰减积分方式，可选的第四个数设置球谐截断容差。两者均不改变球壳质量积分。
- 内部传播、重力计算和原生复数频谱保留双精度。时间数组按采样网格动态分配，受内存和 FFT 索引范围约束。除模型、频谱和 FFT 工作区外，每个进程还需为勒让德函数缓存预留最多 128 MiB。

</details>

<details>
<summary><strong>运行验证脚本与查阅历史测试</strong></summary>

安装 Python 3 和 NumPy 后，在仓库根目录运行 `python tests/compare_compact.py SourceCode/qssp2027.bin`，Windows 下改用 `SourceCode/qssp2027.exe`。[测试脚本](tests/compare_compact.py)检查紧凑基与完整基响应、原生二进制输出、长记录和频谱复用。

执行 `python tests/test_abel.py SourceCode/qssp2027.bin` 可运行[同深度 Abel 求和检验](tests/test_abel.py)，以解析解和独立数值积分核对非零震中距的结果。自适应截断与两档固定高阶结果的对比见 [test_harmonics.py](tests/test_harmonics.py)。

在 Linux 或 WSL 下，可用新的构建目录运行两个独立的 Fortran 测试。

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

[手册](Manual/QSSP2027-zh.md)第 12–16 节介绍建库和续算，第 17–19 节推导对称性与球壳重力积分，B1–B2 节说明公式与程序的对应关系。[单深度测试](Manual/single.md)与[多深度测试](Manual/multi.md)记录的是重力积分和输出精度更新之前的结果。

</details>

## 联系方式

有关 QSSP2027 的问题，请提交至 [GitHub Issues](https://github.com/Zhou-Jiangcheng/qssp2027/issues) 或联系 [Zhou Jiangcheng](mailto:zhou-jiangcheng@outlook.com)。QSSP 原作者为 [Rongjiang Wang](mailto:wang@gfz-potsdam.de)。Python 建库或读取问题请提交至 [pygrnwang Issues](https://github.com/Zhou-Jiangcheng/pygrnwang/issues)，并附上地球模型、接收深度、球谐截断参数和频谱复用设置。

## 引用与许可

QSSP2027 基于 Rongjiang Wang 的 QSSP 2024 开发，基准版本为 [`7e67712`](https://github.com/RongjiangWang/QSSP_2024/commit/7e677124e1fa770f6a2db5484b21e917d8f5770a)。保留原始版权声明，采用 [GNU GPL v3](LICENSE) 许可证。

- Wang, R. et al. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model](https://doi.org/10.1093/gji/ggx259).
- Wang, R. & Wang, H. (2007). [A fast converging and anti-aliasing algorithm for Green’s functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x).
