# CubeSat ADCS Simulation

[![CI](https://github.com/2243961240a-ops/cubesat-adcs-sim/actions/workflows/ci.yml/badge.svg)](https://github.com/2243961240a-ops/cubesat-adcs-sim/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-3.9%2B-blue.svg)

基于 Python（NumPy / SciPy / Matplotlib / PyYAML）自建的 3U CubeSat 姿态确定与控制（ADCS）闭环仿真项目，完整覆盖轨道环境、传感器噪声、TRIAD 静态定姿、右乘 MEKF 姿态估计、三轴反作用轮执行器（含限幅、一阶滞后、饱和门控与跨步冲量修正），以及 PD / LQR 姿态控制对比与蒙特卡洛鲁棒性评估。

[最终技术报告](docs/final_report.md) · [实验汇总表](outputs/metrics/summary_all_experiments.md) · [可追溯 JSON 索引](outputs/metrics/summary_all_experiments.json) · [Exp-7 公平整定分析](docs/exp7_fair_tuning_principles.md)

## 简介

项目以刚体动力学、多速率调度与真值隔离为核心约束：

- **物理对象**：3U 立方星，质量 $m=3.6$ kg，本体系右手主轴边长为 $a=0.10$ m 、 $b=0.10$ m 、 $c=0.34$ m（长轴为 $z_B$ ）。均匀长方体基准惯量为 $\mathrm{diag}(0.03768,0.03768,0.00600)\ \mathrm{kg\,m^2}$ ，仿真标称惯量为 $J_0=\mathrm{diag}(0.0380,0.0365,0.0065)\ \mathrm{kg\,m^2}$ 。
- **数学约定**：采用标量在前的 Hamilton 单位四元数 $q_{IB}=[q_w,q_x,q_y,q_z]$ ，满足 $v_I=R_{IB}v_B$ ；MEKF 采用右乘误差定义 $q_{\mathrm{true}}=\hat q\otimes\delta q$ 与 $\delta b=b_{\mathrm{true}}-\hat b$ 。
- **执行器与多速率**：三轴反作用轮上限为力矩 $2.0\ \mathrm{mN\cdot m}$ 、角动量 $5.7\ \mathrm{mN\cdot m\cdot s}$ （6000 RPM）、一阶滞后 $T_w=0.15$ s（带宽 $6.67\ \mathrm{rad/s}$ ）。动力学与飞轮以 20 Hz（0.05 s）RK4 推进，陀螺、MEKF 预测与控制运行于 10 Hz，磁强计与太阳敏感器运行于 2 Hz。
- **真值隔离**：控制器 `compute` 仅接受 `EstimatorState` 与目标四元数，由签名注解、AST 静态检查、运行时类型检查及重放测试共同保证禁止真值闭环。

## 核心结果

下表所有数字均直接取自 `outputs/metrics/` 下的对应 JSON 文件：

| 实验 | 核心指标 | 实测结果 | 单位 | 来源 |
|---|---|---|---|---|
| Exp-1 估计对比 | 共同有效 6859 拍估计 RMSE | MEKF 0.14433 ，纯陀螺 23.0646 ，TRIAD 2.75982 | ° | [JSON](outputs/metrics/stage4_exp1_estimation.json) |
| Exp-2 标称机动 | 2% 调节时间 / 最大回升 | PD 38.4 / 2.64044 ，LQR 28.4 / 0.505578 | s / ° | [JSON](outputs/metrics/stage5_exp2_pd_vs_lqr.json) |
| Exp-2 标称机动 | 实际力矩平方积分 | PD 1.55289e-06 ，LQR 1.16339e-06 | N²·m²·s | [JSON](outputs/metrics/stage5_exp2_pd_vs_lqr.json) |
| **Exp-7 等价性验证** | 逐轴对齐 PD vs 标称 LQR 调节时间 | **两者均为 28.40** （代数等价，轨迹重合属必然结果） | s | [JSON](outputs/metrics/exp7_fair_tuning.json) |
| Exp-3 整圈地影 | 地影指向 RMSE / 出影恢复 | PD 0.473974 / 11 ，LQR 0.4568 / 12.1 | ° / s | [JSON](outputs/metrics/stage6_exp3_eclipse.json) |
| Exp-4 飞轮饱和 | 场景 A / B 首次触顶 | 4.9 / 570 | s | [JSON](outputs/metrics/stage6_exp4_rw_saturation.json) |
| Exp-4 飞轮饱和 | 场景 A 触顶后指向 RMSE | 有限轮 99.6068 ，理想轮 14.3293 | ° | [JSON](outputs/metrics/stage6_exp4_rw_saturation.json) |
| Exp-4 飞轮饱和 | 场景 B 触顶后指向 RMSE | 有限轮 80.296 ，理想轮 1.05906 | ° | [JSON](outputs/metrics/stage6_exp4_rw_saturation.json) |
| Exp-5 扰动抑制 | 1× / 5× / 10× 稳态指向 RMSE（PD） | 0.178119 / 0.440496 / 0.815305 | ° | [JSON](outputs/metrics/stage6_exp5_disturbance.json) |
| Exp-5 扰动抑制 | 1× / 5× / 10× 稳态指向 RMSE（LQR） | 0.184234 / 0.451116 / 0.835065 | ° | [JSON](outputs/metrics/stage6_exp5_disturbance.json) |
| Exp-6 蒙特卡洛 | 样本统计 / 收敛成功率 | 有效 50 （拒绝 8 ） / PD 100% ，LQR 100% | 组 / % | [JSON](outputs/metrics/stage7_exp6_monte_carlo.json) |
| Exp-6 蒙特卡洛 | 调节时间均值 ± 样本标准差（最大值） | PD 38.307 ± 4.60392（43.55），LQR 31.924 ± 6.29449（48.8） | s | [JSON](outputs/metrics/stage7_exp6_monte_carlo.json) |
| Exp-6 蒙特卡洛 | 最大回升 P95 / 稳态 RMSE P95 | PD 4.41852 / 0.229357 ，LQR 0.686217 / 0.242537 | ° | [JSON](outputs/metrics/stage7_exp6_monte_carlo.json) |

> **口径统一与等价性说明（Exp-7）**：Exp-2、Exp-3、Exp-5 与 Exp-6 均对比「统一整定 PD（三轴同 $\omega_n=0.15$ rad/s、 $\zeta=0.707$ ）」与「逐轴整定 LQR（对角权重按惯量自然形成逐轴带宽与阻尼）」。Exp-7 对对角惯量与对角 $Q$ 、 $R$ 做了**代数等价性验证**：此时 LQR 反馈增益与逐轴整定 PD 代数相等（ $K_p=2K_\theta$ 、 $K_d=K_\omega$ ），闭环轨迹在浮点精度内重合属必然结果（浮点舍入残差不再作为实验发现强调）。因此，上述各组中出现的调节时间与回升差异应归结为**统一整定 vs 逐轴整定**的区别，而非控制律结构本身；在 Exp-6 惯量扰动下，逐轴整定（LQR）虽然平均调节时间更短（31.924 s vs 38.307 s）、最大回升更小，但其调节时间最大值（48.8 s）与样本标准差（6.29449 s）均大于统一整定（PD，43.55 s、4.60392 s），尾部风险更高。

> **实验前提诚实标注**：
> 1. Exp-1 的 `0.14433°`（约 `0.144°`）是在**滤波器噪声参数与仿真配置一致、参考磁场无模型误差的理想条件**下测得的；
> 2. Exp-6 蒙特卡洛**仅扰动惯量张量**（配对内 PD/LQR 共用同一样本随机种子，样本间另重新抽取传感器随机种子以更换噪声实现），**未扰动初始姿态、目标姿态与传感器噪声统计参数**。

## 复现方法

要求 Python 3.9+（Windows 默认中文字体为 Microsoft YaHei，Linux / macOS 可在 `configs/nominal_3u.yaml` 调整字体）。

```powershell
# 安装依赖与测试工具
python -m pip install -e ".[test]"

# 默认快测（排除 slow 标记，GitHub Actions CI 同款）
python -m pytest -v

# 慢测（默认不覆盖已提交的 outputs/ 产物）
python -m pytest -m slow -v

# 全部测试
python -m pytest -o addopts=-ra -v

# 一键复现 Exp-1 ~ Exp-6 并刷新汇总表
python scripts/run_all.py
python scripts/run_all.py --force

# 单独运行 Exp-7 等价性验证与参数权衡扫描
python scripts/exp7_fair_tuning.py
```

慢测 `test_monte_carlo.py::test_complete_experiment` 会真重算完整 50 组 Exp-6 并写入临时目录 `tmp_path`，再与已提交的 JSON 基线按容差逐项比对（其余慢测仅写入 `.simulation_cache/`），默认不修改 `outputs/`。

## 实验列表

### 专项对比实验（Exp-1 ~ Exp-7）

| 编号 | 主题 | 运行脚本 | 图表与数据 | 原理说明 |
|---|---|---|---|---|
| Exp-1 | 姿态估计对比（MEKF vs 纯陀螺 vs TRIAD） | `scripts/stage4_exp1_estimation.py` | [图](outputs/figures/stage4_exp1_estimation.png) · [JSON](outputs/metrics/stage4_exp1_estimation.json) | [文档](docs/stage4_mekf_principles.md) |
| Exp-2 | 大角度机动（统一 PD vs 标称 LQR） | `scripts/stage5_exp2_pd_vs_lqr.py` | [图](outputs/figures/stage5_exp2_pd_vs_lqr.png) · [JSON](outputs/metrics/stage5_exp2_pd_vs_lqr.json) | [文档](docs/stage5_control_principles.md) |
| Exp-3 | 整圈地影闭环指向与恢复 | `scripts/stage6_exp3_eclipse.py` | [图](outputs/figures/stage6_exp3_eclipse.png) · [JSON](outputs/metrics/stage6_exp3_eclipse.json) | [文档](docs/stage6_special_experiments_principles.md) |
| Exp-4 | 反作用轮饱和双场景（消旋 / 常值外扰） | `scripts/stage6_exp4_rw_saturation.py` | [图](outputs/figures/stage6_exp4_rw_saturation.png) · [JSON](outputs/metrics/stage6_exp4_rw_saturation.json) | [文档](docs/stage6_special_experiments_principles.md) |
| Exp-5 | 外扰倍率（1× / 5× / 10×）与动量斜率 | `scripts/stage6_exp5_disturbance.py` | [图](outputs/figures/stage6_exp5_disturbance.png) · [JSON](outputs/metrics/stage6_exp5_disturbance.json) | [文档](docs/stage6_special_experiments_principles.md) |
| Exp-6 | 满惯量张量配对蒙特卡洛（50 组有效） | `scripts/stage7_exp6_monte_carlo.py` | [包络](outputs/exp6_monte_carlo_envelope.png) · [分布](outputs/exp6_metrics_distribution.png) · [JSON](outputs/metrics/stage7_exp6_monte_carlo.json) | [报告](docs/final_report.md) |
| Exp-7 | 等价性验证（逐轴对齐 PD vs LQR）与 5×5 参数权衡扫描 | `scripts/exp7_fair_tuning.py` | [图](outputs/exp7_fair_tuning_frontier.png) · [JSON](outputs/metrics/exp7_fair_tuning.json) | [文档](docs/exp7_fair_tuning_principles.md) |

### 基础验证脚本

- RK4 四阶收敛阶：`scripts/stage1_rk4_convergence.py` · [图](outputs/figures/stage1_rk4_convergence.png) · [JSON](outputs/metrics/stage1_rk4_convergence.json) · [文档](docs/stage1_math_principles.md)
- 刚体动力学与反作用轮守恒：`scripts/stage2_dynamics_validation.py` · [图](outputs/figures/stage2_free_tumble_conservation.png) · [JSON](outputs/metrics/stage2_dynamics_validation.json) · [文档](docs/stage2_dynamics_principles.md)
- 轨道环境、传感器与 TRIAD：`scripts/stage3_env_sensors_triad.py` · [图](outputs/figures/stage3_orbit_environment.png) · [JSON](outputs/metrics/stage3_env_sensors_triad.json) · [文档](docs/stage3_env_sensors_triad_principles.md)

### 精选实验图表

**Exp-1 姿态估计对比（MEKF vs 纯陀螺 vs TRIAD）**

![Exp-1 姿态估计对比](outputs/figures/stage4_exp1_estimation.png)

**Exp-7 参数权衡扫描与等价性验证**

![Exp-7 参数权衡扫描与等价性验证](outputs/exp7_fair_tuning_frontier.png)

**Exp-6 蒙特卡洛姿态误差分位包络**

![Exp-6 蒙特卡洛误差分位包络](outputs/exp6_monte_carlo_envelope.png)

## 局限

1. **矢量观测噪声与估计假设**：太阳与磁场单位矢量更新使用各向同性噪声协方差 $N=\sigma^2 I_3$ （避免三维创新协方差径向奇异），而真实单位矢量受单位模约束、切平面噪声协方差秩为 2；Exp-1 与闭环仿真均假定滤波器噪声参数与仿真配置一致、参考磁场无模型误差。
2. **简化环境与外扰模型**：采用圆轨道、圆柱地影与低阶倾斜偶极子地磁；除重力梯度与剩磁外，其余非保守外扰仅以轨频等效周期项近似，无独立的气动与太阳光压物理模型。
3. **目标姿态与执行器模型**：目标姿态为惯性系常值四元数，无轨道系对地（LVLH）指向跟踪，也无磁力矩器卸载闭环；未建模电机功耗、热约束与结构柔性模态；Exp-5 卸载周期仅作局部线性外推；Exp-4 理想轮仅用于对照所需角动量容量。
4. **控制与蒙特卡洛边界**：Exp-7 的代数等价性限于对角惯量与对角 $Q$ 、 $R$ （未覆盖强交叉耦合增益）；Exp-6 仅扰动惯量张量（样本间另重抽传感器随机种子），未扰动初始姿态、目标姿态与传感器噪声统计参数，且软件仿真不可替代飞行鉴定。

## 开源许可与参考边界

- 本仓库代码采用 [MIT License](LICENSE)（Copyright (c) 2026 2243961240a-ops）。
- 架构分层思路参考 Niclas Scheuer 的 [Generalized_ADCS](https://github.com/nscheuer/Generalized_ADCS)（[MIT License](https://github.com/nscheuer/Generalized_ADCS/blob/main/LICENSE)，Copyright (c) 2026 Niclas Scheuer），未引入其源码。
- 本项目未引用、复制或改写 rumble20/ADCS-Cubesat-simulation（GPL-3.0）的任何代码；与之在工程和实验设计上的四点主要差异为：
  1. 独立实现模块化 Python 包、YAML 工况管理与多速率自动化测试，静态与运行期双重强制真值隔离；
  2. 同时对比 MEKF、纯陀螺与逐拍 TRIAD，并在同峰值协议及逐轴等价性验证与参数权衡扫描（Exp-7）下区分控制律与整定差异；
  3. 建模飞轮一阶滞后、动量门控与跨步冲量修正，以双触发场景及多倍率外扰区分容量边界与控制刚度；
  4. 在含非对角惯量积的张量扰动下执行同样本配对蒙特卡洛，记录物理有效性拒绝次数与分位包络。
