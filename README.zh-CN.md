<div align="center">

# bhtunnel

### 黑洞灰体因子与霍金辐射的量子模拟

[English](README.md) | 简体中文

[![tests](https://github.com/hastikacheddy/bhtunnel/actions/workflows/tests.yml/badge.svg)](https://github.com/hastikacheddy/bhtunnel/actions/workflows/tests.yml)
[![License: Apache 2.0](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)
[![Qiskit 2.x](https://img.shields.io/badge/Qiskit-2.x-6929C4.svg)](https://www.ibm.com/quantum/qiskit)

<img src="docs/images/spacetime.png" width="820" alt="波包在 Regge–Wheeler 势垒处分裂">

<sub>一个 <i>l</i> = 1 的波包在 8 个量子比特上模拟：它撞上黑洞的势垒后发生分裂——一部分隧穿进入视界，其余部分被反射回无穷远处。</sub>

</div>

---

从黑洞逃逸的波必须隧穿包围黑洞的 **Regge–Wheeler 势垒**。能够穿过势垒的比例称为**灰体因子** $`\Gamma_l(\omega)`$，正是它把霍金理想的黑体谱变成了黑洞实际辐射的能谱。

`bhtunnel` 把这一散射问题编码到量子比特上：它构建了一个计算 $`\Gamma_l(\omega)`$ 的量子算法，并逐个环节地测量在模拟器和 IBM 硬件上运行它所需的代价。除物理内容之外，项目还包括：

- 端到端的误差预算，
- 量子门成本研究，
- 噪声与误差缓解实验，
- 针对隧穿尾部的振幅估计分析，
- 用 VQE 求解有质量标量场的准束缚态。

> **一句话说明范围。** 这是一个笔记本电脑就能精确求解的一维问题。本项目定量研究的是*对它进行量子模拟需要付出多少代价、在哪里会失效*，而不是宣称量子优势。

## 目录

- [亮点](#亮点)
- [物理背景](#物理背景)
- [量子算法](#量子算法)
- [结果](#结果)
- [交互式演示](#交互式演示)
- [快速开始](#快速开始)
- [仓库结构](#仓库结构)
- [范围与局限](#范围与局限)
- [路线图](#路线图)
- [引用](#引用)

## 亮点

| | 结果 |
|---|---|
| **经典参考解** | 精确的 $`\Gamma_l`$ 求解器；标量场霍金辐射总功率 **7.437 × 10⁻⁵ M⁻²**（文献值：7.44 × 10⁻⁵） |
| **算法** | 在 $`2^n`$ 个格点上的分裂算符线路；只需**一个量子比特**即可读出透射率 |
| **精度（模拟器）** | 8 个量子比特、60 个 Trotter 步时 $`\lvert\Delta P_T\rvert \approx 4\times10^{-3}`$；线路与其经典孪生实现的保真度达 $`1-10^{-14}`$ |
| **成本** | 精确势能项每步需要 $`2^n-2`$ 个 CZ 门，从 $`n\approx 6`$ 起成为主要开销；动能项仅需 $`n(n+1)/2`$ 个旋转门 |
| **硬件规模** | 5 个量子比特、2 步 = IBM Heron 上 **390 个 CZ**；读出误差缓解 + ZNE 恢复到 0.715，理想值 0.756（原始值 0.571） |
| **振幅估计** | 隧穿尾部的理想加速比为 35–112 倍，但仅在单次 oracle 保真度 λ ≈ 0.63–0.93 以上成立；实测 λ ≈ 0.28–0.48 |
| **VQE（有质量标量场）** | 5 个量子比特上的 2p 准束缚态：保真度 0.99993，$`M\omega = 0.29622`$ |

## 物理背景

采用单位制 $`G=c=\hbar=1`$，黑洞质量 $`M=1`$，因此频率为无量纲的 $`M\omega`$。

在 Schwarzschild 背景上，自旋为 $`s`$、多极数为 $`l`$ 的无质量场可以化为乌龟坐标下的一维波动方程：

```math
\frac{d^2\psi}{dr_*^2} + \bigl[\omega^2 - V_l(r)\bigr]\psi = 0,
\qquad
r_* = r + 2M\ln\!\left(\frac{r}{2M}-1\right),
```

```math
V_l(r) = \left(1-\frac{2M}{r}\right)\left[\frac{l(l+1)}{r^2} + \frac{2M(1-s^2)}{r^3}\right].
```

视界位于 $`r_*\to-\infty`$，空间无穷远位于 $`r_*\to+\infty`$。从无穷远入射的波一部分被反射，一部分被吸收：

```math
\psi \sim
\begin{cases}
e^{-i\omega r_*}, & r_*\to-\infty \ \ (\text{进入视界}),\\[2pt]
A_\text{in}\,e^{-i\omega r_*} + A_\text{out}\,e^{+i\omega r_*}, & r_*\to+\infty,
\end{cases}
\qquad
\Gamma_l(\omega) = \frac{1}{\lvert A_\text{in}\rvert^2}.
```

灰体因子同时决定了每个自由度的吸收截面和霍金辐射率：

```math
\sigma_\text{abs}(\omega) = \frac{\pi}{\omega^2}\sum_l (2l+1)\,\Gamma_l(\omega),
\qquad
\frac{d^2N}{dt\,d\omega} = \frac{1}{2\pi}\sum_l \frac{(2l+1)\,\Gamma_l(\omega)}{e^{\omega/T_H}-1},
\qquad
T_H = \frac{1}{8\pi M}.
```

量子计算机只负责估计 $`\Gamma_l`$。热分布因子是精确已知的，因此霍金谱只是经典的后处理。

## 量子算法

```mermaid
flowchart LR
    A["Schwarzschild 场<br/>（Klein–Gordon）"] --> B["乌龟坐标下的<br/>Regge–Wheeler 方程"]
    B --> C["2ⁿ 格点上的<br/>截断势"]
    C --> D["分裂算符线路<br/>QFT + 对角相位"]
    D --> E["测量符号比特<br/>→ 透射概率 P_T"]
    D --> F["测量全部比特<br/>→ 每个频率区间的 Γ"]
    E --> G["灰体因子 Γ_l(ω)"]
    F --> G
    G --> H["霍金谱<br/>（经典后处理）"]
    B -. "精确 ODE 求解器（参考）" .-> G
```

**编码。** $`n`$ 个量子比特在 $`r_*`$ 方向一个盒子内的 $`N=2^n`$ 个格点上存储波函数。哈密顿量为

```math
H = -\frac{\partial^2}{\partial r_*^2} + V_l(r_*), \qquad H\psi = \omega^2\psi,
```

因此能量为 $`\omega^2`$ 的定态恰好满足 Regge–Wheeler 方程。这里没有 ½ 因子：本征值是 $`\omega^2`$，而不是 $`\omega^2/2`$。

**演化。** 每个 Strang 步交替施加对角的势能相位和在动量空间中施加的动能相位：

```math
e^{-iH\,\delta t} \approx
e^{-iV\delta t/2}\;\mathrm{QFT}\;e^{-iK\delta t}\;\mathrm{QFT}^\dagger\;e^{-iV\delta t/2},
\qquad K = \mathrm{diag}\bigl(k_m^2\bigr),\quad k_m = \frac{2\pi m'}{L}.
```

动量指标 $`m'`$ 是寄存器的二进制补码值，因此它是 Pauli 算符 $`Z_q`$ 的线性组合。于是 $`k^2`$ 只包含单比特和双比特项，动能相位只需 $`n(n+1)/2`$ 个旋转门。

**读出。** 最后一次 $`\mathrm{QFT}^\dagger`$ 之后，最高位量子比特就是*动量的符号*。入射波包朝视界方向运动（$`k\lt 0`$），因此

```math
P_T = P\bigl(q_{n-1}=1\bigr) = \frac{1-\langle Z_{n-1}\rangle}{2},
\qquad
\Gamma\bigl(\lvert k_m\rvert\bigr) = \frac{P_\text{after}(m)}{P_\text{before}(m)}\quad (k_m\lt 0).
```

单个量子比特的期望值即可给出透射率；测量整个寄存器则能在一次运行中解析出波包内每个频率处的 $`\Gamma`$。

<p align="center">
  <img src="docs/images/circuit.png" width="860" alt="硬件规模线路">
  <br><sub>在硬件上运行的 5 量子比特、2 步线路。
  ψ₀：波包制备 · V、V/2：势能相位 · QFT†、K、QFT：动能相位。</sub>
</p>

每个线路都在同一网格上与 NumPy 实现的**经典孪生**逐门比对验证（保真度 $`1-10^{-14}`$）。这样就能把总误差拆分为可以分别测量的若干环节：

```mermaid
flowchart LR
    X["Γ 精确值<br/>（ODE）"] -- "有限盒子<br/>7×10⁻⁴" --> Y["Γ 盒子"]
    Y -- "2⁸ 格点<br/>1.1×10⁻³" --> Z["Γ 网格"]
    Z -- "60 个 Trotter 步<br/>3.9×10⁻³" --> W["Γ Trotter"]
    W -- "10⁴ 次采样<br/>5×10⁻³" --> S["Γ 采样"]
    S -- "设备噪声<br/>见下文" --> D["Γ 硬件"]
```

## 结果

所有图表都可以通过 [`scripts/`](scripts/) 中的脚本从 `data/` 重新生成。

### 1. 经典参考解

精确求解器从近视界区域深处开始积分，然后在大半径处与渐近级数 $`e^{\pm i\omega r_*}\sum_k a_k r^{-k}`$ 匹配。该级数精确处理了长程的 $`l(l+1)/r^2`$ 尾部。

<p align="center">
  <img src="figures/greybody.png" width="900" alt="灰体因子">
</p>
<p align="center">
  <img src="figures/hawking_spectrum.png" width="49%" alt="霍金谱">
  <img src="figures/cross_section.png" width="49%" alt="吸收截面">
</p>

| 验证项 | 结果 |
|---|---|
| 通量守恒 $`\Gamma+\mathcal{R}=1`$ | $`s=0,1,2`$ 时 < 10⁻⁹（典型值 10⁻¹²） |
| 低频极限 $`\sigma_\text{abs}\to16\pi M^2`$（视界面积） | ✓ |
| 高频光子球公式 | $`M\omega\ge0.8`$ 时误差 < 0.5 % |
| 标量场霍金辐射总功率 | 7.437 × 10⁻⁵ M⁻²，文献值 7.44 × 10⁻⁵ |

### 2. 算法在模拟器上复现 Γ

<p align="center">
  <img src="figures/error_budget_resolved.png" width="900" alt="按频率解析的灰体因子">
</p>

每个多极数使用三个波包，即可在透射边缘附近恢复 $`\Gamma_l(\omega)`$。对于 $`M\omega\approx0.3`$ 处的 $`l=1`$ 波包（$`P_T\approx0.52`$），误差预算如下：

| 环节 | $`\lvert\Delta P_T\rvert`$ |
|---|---|
| 有限盒子（窗口 $`r_*\in[-25,30]`$） | 7.0 × 10⁻⁴ |
| 网格离散化（$`n=8`$） | 1.1 × 10⁻³ |
| Trotter 化（60 个 Strang 步） | 3.9 × 10⁻³ |
| 采样噪声（10⁴ 次采样，1σ） | 5.0 × 10⁻³ |

在势垒顶部附近，有限盒子带来的误差很小；但在隧穿尾部它会成为主要误差。对于 $`M\omega=0.1`$ 处的 $`l=2`$，把窗口截断在 $`r_*=30`$ 会使 $`\Gamma`$ 改变 97 %。

### 3. 资源开销

<p align="center">
  <img src="figures/resources.png" width="900" alt="每步门成本与精度-成本权衡">
</p>

| 量子比特数 $`n`$ | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| 势能项（精确对角） | 14 | 30 | 62 | 126 | 254 | 510 |
| QFT + QFT† | 20 | 36 | 56 | 80 | 108 | 140 |
| 动能相位 | 12 | 20 | 30 | 42 | 56 | 72 |

<sub>每个 Strang 步的 CZ 门数，在全连接条件下编译到 {cz, rz, sx, x}。</sub>

局域化的势垒在 **Walsh 基下并不稀疏**：在 $`n=8`$ 时，要达到 1 × 10⁻³ 的精度需要 255 项中的约 100 项。因此默认采用精确的对角线路合成。

### 4. 噪声与误差缓解

要做到忠实的 Trotter 化，波包每一步移动的距离必须小于势垒宽度。这意味着需要 8–30 步和数千个 CZ 门，超出了当前设备的能力。因此，硬件规模的运行（1–2 步）属于**设备基准测试**：它们与*相同步数下*的经典孪生结果进行比较。测试点选在 $`P_T`$ 远离 ½ 的位置，因为完全退极化的设备会返回 ½。

<img src="figures/noise.png" width="560" align="right" alt="含噪模拟器结果">

| 线路 | 孪生值 | 原始值 | 读出缓解 + ZNE | λ |
|---|---|---|---|---|
| 5 个量子比特，1 步（264 CZ） | 0.808 | 0.647 | **0.822** | 0.48 |
| 5 个量子比特，2 步（399 CZ） | 0.756 | 0.571 | **0.715** | 0.28 |

<sub>使用 IBM Fez（Heron）噪声模型的含噪 Aer 模拟。ZNE 采用全局折叠（缩放因子 1、3、5）并做指数拟合。λ 为线路单次作用的有效退极化存活率。</sub>

<br clear="right">

### 5. 隧穿尾部的振幅估计

采样法以相对误差 $`\varepsilon`$ 估计概率 $`p`$ 需要约 $`1/(p\,\varepsilon^2)`$ 次采样。最大似然振幅估计使用 Grover 算符 $`Q = A S_0 A^\dagger S_\chi`$，满足

```math
P_m = \lambda^{2m+1}\sin^2\!\bigl((2m+1)\theta\bigr) + \frac{1-\lambda^{2m+1}}{2},
\qquad p=\sin^2\theta .
```

<p align="center">
  <img src="figures/amplitude_estimation.png" width="900" alt="振幅估计与采样对比">
</p>

在理想设备上，该方法可达到 $`\propto N^{-1}`$ 的标度，在 $`p=10^{-3}`$ 时比采样快 35 倍，在 $`p=10^{-4}`$ 时快 112 倍。但在有噪声的情况下，只有当单次 oracle 保真度高于盈亏平衡点 **λ ≈ 0.63–0.93**（取决于 $`p`$）时它才占优。实测的 λ ≈ 0.28–0.48 低于该平衡点，因此在当今硬件上采样仍是更好的估计方法。这一分析给出了振幅估计开始产生收益所需的具体保真度目标。

### 6. 有质量标量场：VQE 的用武之地

质量为 $`\mu`$ 的标量场在势垒后方存在类氢的准束缚态：

```math
\omega_n \simeq \mu\left[1-\frac{(M\mu)^2}{2n^2}\right], \qquad n = l+1+n_r .
```

在势垒顶部设置 Dirichlet 边界后问题变为厄米的，其基态因而成为合法的 VQE 求解目标。在 5 个量子比特上，取 $`M\mu=0.3`$、$`l=1`$：

<p align="center">
  <img src="figures/vqe_bound_state.png" width="900" alt="VQE 准束缚态">
</p>

| | $`M\omega`$ |
|---|---|
| VQE（25 个参数，保真度 0.99993） | 0.29622 |
| 网格上的精确基态 | 0.29622 |
| 收敛的盒子（$`N\to\infty`$） | 0.29624 |
| 类氢公式 | 0.29662 |

该哈密顿量包含 63 个 Pauli 项，可分为 17 个逐比特对易的分组。厄米盒子只能给出 $`\mathrm{Re}\,\omega`$；$`\mathrm{Im}\,\omega`$ 列入了路线图。

## 交互式演示

一个 Streamlit 应用（[`app/`](app/)）把整条流水线放在了滑块后面。屏幕上的每个数字都是实时计算或从精确数据表中读取的。

<p align="center">
  <img src="docs/images/app_wavepacket.png" width="820" alt="波包视图"><br>
  <sub><b>波包。</b> 可针对任意 l、频率、量子比特数和 Trotter 深度播放散射动画，此处暂停在波包刚刚分裂之后。下方按频率区间解析出 Γ。</sub>
</p>

<table>
  <tr>
    <td width="50%"><img src="docs/images/app_greybody.png" alt="灰体因子与霍金辐射视图"><br>
      <sub><b>灰体因子与霍金辐射。</b> 自旋 0、1、2 的 Γ_l 及 WKB 近似叠加，随后是霍金谱与黑体谱的对比以及吸收截面。</sub></td>
    <td width="50%"><img src="docs/images/app_amplitude.png" alt="振幅估计视图"><br>
      <sub><b>振幅估计。</b> 相对于采样法的优势随单次 oracle 噪声的变化，并标出了硬件规模线路实测的 λ。</sub></td>
  </tr>
</table>

<p align="center">
  <img src="docs/images/app_circuit.png" width="820" alt="线路视图"><br>
  <sub><b>线路。</b> 真实的 Qiskit 线路、它在 IBM Fez 上的 CZ 成本，以及实时的 Aer 与孪生实现对比，两者一致到 3 × 10⁻¹²。</sub>
</p>

```bash
pip install -e ".[quantum,app]"
streamlit run app/streamlit_app.py
```

基于 Docker 的 Hugging Face Space 配置位于 [`deploy/hf-space/`](deploy/hf-space/)。

## 快速开始

**安装**（Python ≥ 3.10）：

```bash
git clone https://github.com/hastikacheddy/bhtunnel.git
cd bhtunnel
pip install -r requirements-lock.txt   # 生成结果时使用的确切版本
pip install -e ".[dev,quantum]"
```

**测试。** 测试套件覆盖物理极限、线路与孪生实现的等价性以及应用本身：

```bash
pytest -m "not slow"   # 约 20 秒
pytest                 # 完整测试，约 2 分钟
```

**复现结果**

| 脚本 | 生成内容 | 用时* |
|---|---|---|
| `scripts/make_reference.py` | `figures/greybody.png`、`hawking_spectrum.png`、`cross_section.png` | 约 3 分钟 |
| `scripts/error_budget.py` | `figures/error_budget_*.png` | 约 3 分钟 |
| `scripts/resource_study.py` | `figures/resources.png` | 约 20 秒 |
| `scripts/noise_study.py` | `figures/noise.png`、`data/noise.json` | 约 1.5 分钟 |
| `scripts/amplitude_estimation.py` | `figures/amplitude_estimation.png`（需要 `data/noise.json`） | 约 30 秒 |
| `scripts/vqe_bound_state.py` | `figures/vqe_bound_state.png` | 约 2 分钟 |
| `scripts/make_app_tables.py` | 应用使用的灰体因子数据表 | 约 3 分钟 |
| `scripts/make_readme_figures.py`、`make_readme_screenshots.py` | `docs/images/` | 约 1 分钟 |

<sub>*在 12 核笔记本电脑上测得。</sub>

**在 IBM Quantum 上运行。** 除非传入 `--submit`，否则脚本只会在含噪模拟器上进行试运行：

```bash
python scripts/run_ibm.py                                # 试运行，含噪 Aer（FakeFez）
python scripts/run_ibm.py --submit --backend ibm_fez     # 使用你保存的账号和 QPU 时长
python scripts/run_ibm.py --retrieve <job_id>
```

真实运行使用 Runtime Estimator，弹性级别为 2（TREX + ZNE），并启用门与测量的随机化（twirling）以及 XY4 动态解耦。

## 仓库结构

```text
src/bhtunnel/
├── schwarzschild.py   势函数（含质量项）、乌龟坐标、势垒峰值
├── greybody.py        精确散射求解器、吸收截面
├── wkb.py             WKB、低频与光子球近似
├── hawking.py         由灰体因子计算辐射谱
├── window.py          有限支撑的势及其精确透射率
├── grid.py            经典孪生：网格、Walsh 工具、分裂算符、可观测量
├── circuits.py        Qiskit 线路，与孪生实现逐门一致
├── presets.py         命名的模拟器规模与硬件规模实验
├── ae.py              Grover 算符、MLAE、考虑噪声的 Cramér–Rao 成本模型
├── bound.py           有质量标量场的准束缚态
└── data/              预先计算的灰体因子数据表（供应用使用）
app/                   Streamlit 演示
scripts/               每项研究一个脚本 → data/、figures/
tests/                 物理、线路等价性与应用测试
notebooks/             用于演示汇报的结果概览
deploy/hf-space/       Hugging Face Space（Docker）
docs/                  相关工作、README 图片
```

## 范围与局限

- **不宣称任何量子优势。** 该问题是一维的，用经典方法很容易求解。本项目的贡献在于成本与误差分析。
- **在能够忠实运行数千个 CZ 门的线路之前，硬件结果只是设备基准测试**，而非物理测量。
- **霍金谱并不是“模拟”出来的。** 被模拟的只有 $`\Gamma_l`$；热分布因子是解析的。
- **准束缚态用厄米盒子近似**，能得到 $`\mathrm{Re}\,\omega`$，但得不到衰减率。
- **噪声模型为全局退极化**，在含噪模拟器上校准。真实设备还存在相干误差和关联误差。

## 路线图

- [ ] 在 IBM 硬件上运行 [`scripts/run_ibm.py`](scripts/run_ibm.py)，并在噪声表中加入实测数据列
- [ ] 通过 Leaver 连分式或复吸收势计算准束缚态的 $`\mathrm{Im}\,\omega`$
- [ ] 对*截断* Walsh 级数进行 Gray 码合成，使截断在大 $`n`$ 时真正带来收益
- [ ] Reissner–Nordström 和 Schwarzschild–de Sitter 背景
- [ ] 部署 Hugging Face Space

本项目与已有工作的关系见 [`docs/related_work.md`](docs/related_work.md)。

## 引用

如果你使用了本代码，请按以下方式引用（[`CITATION.cff`](CITATION.cff)）：

```bibtex
@software{cheddy_bhtunnel_2026,
  author  = {Cheddy, Hastika},
  title   = {bhtunnel: Quantum simulation of black-hole greybody factors and Hawking emission},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/hastikacheddy/bhtunnel}
}
```

## 许可证

Apache License 2.0，详见 [`LICENSE`](LICENSE)。基于 [Qiskit](https://github.com/Qiskit/qiskit)、[Qiskit Aer](https://github.com/Qiskit/qiskit-aer) 和 [Qiskit IBM Runtime](https://github.com/Qiskit/qiskit-ibm-runtime) 构建。
