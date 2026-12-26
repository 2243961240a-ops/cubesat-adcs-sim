# 3U CubeSat 姿态确定与控制仿真

本项目用 Python 复现一颗三轴反作用轮卫星从传感器测量、姿态估计到指向控制的完整链路。六组对照实验考察姿态估计是否可靠、控制器如何权衡调节时间与指向误差、真实惯量失配和执行器饱和如何改变结论。

[最终技术报告](docs/final_report.md) · [实验汇总](outputs/metrics/summary_all_experiments.md) · [可追溯 JSON](outputs/metrics/summary_all_experiments.json)

## 安装、测试与复现

在工程根目录使用 Python 3.9 或兼容版本执行。首次安装需要 NumPy、SciPy、Matplotlib、PyYAML 和 pytest。Windows 默认使用 Microsoft YaHei，其他系统请在标称配置中选择可用中文字体。

~~~powershell
python -m pip install -e ".[test]"
python -m pytest
python -m pytest -m slow
python -m pytest -m ""
python scripts/run_all.py
python scripts/run_all.py --force
~~~

默认测试跳过慢测。第二条 pytest 命令只跑慢测，空标记表达式运行全部用例。若旧版 PowerShell 丢弃空参数，使用 `python -m pytest -o addopts=-ra`。默认复现按 Exp-1 至 Exp-6 的顺序检查源码、配置、依赖版本及产物内容，缺失或失效时重算。强制模式忽略已有实验及轨迹缓存，重新生成全部结果。两种模式都会从六份 JSON 生成 Markdown 和带原始字段路径的 JSON 汇总表。

缓存位于 `.simulation_cache/`，不纳入版本控制。首次在新环境运行需要生成缓存，长时测试与实验可共享相同工况的轨迹。快测用于日常开发，正式验收还需执行全量测试。所有图表、统计数值与文档均基于随附配置。修改参数后应以重新生成的汇总表为准。

### 分步运行

保留各阶段独立入口。前三项是数学、动力学与传感器验证，后续脚本对应六组实验。

~~~powershell
python scripts/stage1_rk4_convergence.py
python scripts/stage2_dynamics_validation.py
python scripts/stage3_env_sensors_triad.py
python scripts/stage4_exp1_estimation.py
python scripts/stage5_exp2_pd_vs_lqr.py
python scripts/stage6_exp3_eclipse.py
python scripts/stage6_exp4_rw_saturation.py
python scripts/stage6_exp5_disturbance.py
python scripts/stage7_exp6_monte_carlo.py
~~~

## 六组实验实测汇总

| 实验与来源 | 指标 | 实测结果 | 单位 |
|---|---|---|---|
| [Exp-1](outputs/metrics/stage4_exp1_estimation.json) | 共同有效时刻估计 RMSE | MEKF 0.14433，纯陀螺 23.0646，TRIAD 2.75982 | ° |
| [Exp-2](outputs/metrics/stage5_exp2_pd_vs_lqr.json) | 2% 调节时间 | PD 38.4，LQR 28.4 | s |
| [Exp-2](outputs/metrics/stage5_exp2_pd_vs_lqr.json) | 最大回升 | PD 2.64044，LQR 0.505578 | ° |
| [Exp-2](outputs/metrics/stage5_exp2_pd_vs_lqr.json) | 实际力矩平方积分 | PD 1.55289e-06，LQR 1.16339e-06 | N²·m²·s |
| [Exp-3](outputs/metrics/stage6_exp3_eclipse.json) | 地影指向 RMSE | PD 0.473974，LQR 0.4568 | ° |
| [Exp-3](outputs/metrics/stage6_exp3_eclipse.json) | 出影恢复时间 | PD 11，LQR 12.1 | s |
| [Exp-4](outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 A 首次触顶 | 有限轮 4.9 | s |
| [Exp-4](outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 A 触顶后指向 RMSE | 有限轮 99.6068，理想轮 14.3293 | ° |
| [Exp-4](outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 B 首次触顶 | 有限轮 570 | s |
| [Exp-4](outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 B 触顶后指向 RMSE | 有限轮 80.296，理想轮 1.05906 | ° |
| [Exp-5](outputs/metrics/stage6_exp5_disturbance.json) | 1× 稳态指向 RMSE | PD 0.178119，LQR 0.184234 | ° |
| [Exp-5](outputs/metrics/stage6_exp5_disturbance.json) | 5× 稳态指向 RMSE | PD 0.440496，LQR 0.451116 | ° |
| [Exp-5](outputs/metrics/stage6_exp5_disturbance.json) | 10× 稳态指向 RMSE | PD 0.815305，LQR 0.835065 | ° |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 惯量采样 | 有效 50，拒绝 8 | 组 |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 调节时间均值 | PD 38.307，LQR 31.924 | s |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 调节时间样本标准差 | PD 4.60392，LQR 6.29449 | s |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 调节时间最大值 | PD 43.55，LQR 48.8 | s |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 最大回升 P95 | PD 4.41852，LQR 0.686217 | ° |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 稳态指向 RMSE 的 P95 | PD 0.229357，LQR 0.242537 | ° |
| [Exp-6](outputs/metrics/stage7_exp6_monte_carlo.json) | 收敛成功率 | PD 100，LQR 100 | % |

## 第七阶段 · 满惯量配对蒙特卡洛

每个样本独立生成对角项及三个对称惯量积。按完整矩阵的特征值检查正定性与严格三角不等式。只有真实刚体及重力梯度使用实测工况的扰动惯量，PD 和 LQR 增益始终由标称惯量计算。每对共用同一惯量与三组传感器种子，MEKF 使用同一配置。成功判据要求进入初始角误差的 2% 带并保持至结束，且末 30 s 全部在带内。分位带是各时间点的样本分位数。

[Exp-6 原始数据](outputs/metrics/stage7_exp6_monte_carlo.json) · [配对箱线图](outputs/exp6_metrics_distribution.png)

![完整机动与后段分位带](outputs/exp6_monte_carlo_envelope.png)

## 与已有项目的区别和开源边界

以下四点概括本工程与 rumble20/ADCS-Cubesat-simulation（GPL-3.0）在实现和实验设计上的差异。本工程未引用、复制或改写其代码。

1. 独立实现模块化 Python 包，以 YAML 管理工况，以多速率调度和自动化测试验证系统。控制器仅接收估计状态，静态和运行期均检查真值隔离。
2. 同时比较 MEKF、纯陀螺、逐拍 TRIAD，并在匹配实际力矩峰值的协议下比较 PD 与 LQR。
3. 纳入飞轮一阶滞后、动量门控和跨步冲量修正，用两种触顶场景及多倍率外扰实验区分执行器容量与控制刚度。
4. 固定大角度机动任务，在含惯量积的张量扰动下做同样本配对，记录物理有效性拒绝次数、逐时分位带和稳态尾部误差。

## 分阶段原理说明

第一阶段提供 [Hamilton 四元数和经典 RK4](docs/stage1_math_principles.md)。第二阶段实现[刚体动力学与三轴反作用轮](docs/stage2_dynamics_principles.md)。第三阶段提供[轨道环境、传感器和 TRIAD 静态定姿](docs/stage3_env_sensors_triad_principles.md)。第四阶段完成 [MEKF 与双基线的单圈估计对比](docs/stage4_mekf_principles.md)。第五阶段实现[仅用估计反馈的 PD 与 LQR 闭环](docs/stage5_control_principles.md)。[实验规划](configs/experiments.yaml)还包含后续工作。

## 坐标与惯量

质心为本体系 $B$ 原点，右手主轴 $x_B,y_B,z_B$ 的边长依次为 $a=0.10$ m 、 $b=0.10$ m 、 $c=0.34$ m，**长轴为 $z_B$**。质量 $m=3.6$ kg。均匀长方体绕某轴的转动惯量由另两边决定，以下单位均为 $\mathrm{kg\,m^2}$。

$$
\begin{aligned}
I_x&=\frac{m}{12}(b^2+c^2)=\frac{3.6}{12}(0.10^2+0.34^2)=0.03768,\\
I_y&=\frac{m}{12}(a^2+c^2)=\frac{3.6}{12}(0.10^2+0.34^2)=0.03768,\\
I_z&=\frac{m}{12}(a^2+b^2)=\frac{3.6}{12}(0.10^2+0.10^2)=0.00600.
\end{aligned}
$$

以上仅作均匀基准。**第二阶段传播采用标称惯量** $J=\mathrm{diag}(0.0380,0.0365,0.0065)\ \mathrm{kg\,m^2}$。三个主惯量须为有限正数，任意两项之和严格大于第三项，且各轴相对基准的偏差严格小于 10%。

姿态采用标量在前的 Hamilton 单位四元数 $q_{IB}=[q_w,q_x,q_y,q_z]$，满足 $v_I=R_{IB}v_B$ 和 $R(q_1\otimes q_2)=R(q_1)R(q_2)$。内部计算使用弧度，配置与图表按标注换算。选定右乘误差 $q_{\rm true}=\hat q\otimes\delta q$，零偏误差 $\delta b=b_{\rm true}-\hat b$。

## 第六阶段 · 地影、飞轮饱和与扰动抑制

[专项实验原理与统计口径](docs/stage6_special_experiments_principles.md)说明各项对照及适用边界。三个脚本分别读取标称配置的 stage6 节，沿用冻结控制增益和传感器种子。Exp-3 还会读取第四阶段 Exp-1 的 JSON，首次复现请按上方顺序运行。专项测试校验完整闭环轨迹，缺少缓存时会重新仿真。

| 工况 | 本机结果 | 产物 |
|---|---|---|
| Exp-3 整圈地影 | 地影指向 RMSE 为 PD 0.4740°、LQR 0.4568° | [图](outputs/figures/stage6_exp3_eclipse.png) · [数据](outputs/metrics/stage6_exp3_eclipse.json) |
| Exp-4 飞轮饱和 | 消旋时 x、y 轴分别在 4.90 s 和 5.05 s 触顶，常值外扰下 x 轴在 570.00 s 触顶 | [图](outputs/figures/stage6_exp4_rw_saturation.png) · [数据](outputs/metrics/stage6_exp4_rw_saturation.json) |
| Exp-5 扰动抑制 | 六组均未饱和，1×、5×、10× 下两种控制器的稳态误差均递增 | [图](outputs/figures/stage6_exp5_disturbance.png) · [数据](outputs/metrics/stage6_exp5_disturbance.json) |

Exp-4 场景 A 的 120 s 主实验与 240 s 理想轮延长核查分别记录。原窗口末 20 s 指向 RMSE 为 2.037°，延长核查在 138.75 s 后持续满足 2° 标准。Exp-5 卸载周期为局部线性外推，未模拟实际卸载。

## 第五阶段 Exp-2

初始姿态按 ZYX 顺序合成，滚转 45°、俯仰 −30°、偏航 60°。从静止开始，目标为惯性系恒定单位姿态。200 s 仿真中动力学和飞轮运行于 20 Hz，陀螺、MEKF 预测和控制运行于 10 Hz，磁强计与太阳敏感器运行于 2 Hz。控制器只接收 MEKF 返回的 EstimatorState 和目标四元数。

脚本先打印极点并运行同峰值实际星体力矩预检，偏差超过 5% 时停止。正式实验使用冻结权重和相同传感器种子。PD 与 LQR 的 2% 调节时间分别为 38.4 s 和 28.4 s，最后 30 s 指向 RMSE 分别为 0.1284° 和 0.1294°。图中小窗显示首次进带后的回升。[查看权重、增益、极点及实测数据](outputs/metrics/stage5_exp2_pd_vs_lqr.json)。

![第五阶段大角度机动对比](outputs/figures/stage5_exp2_pd_vs_lqr.png)

### Exp-7　逐轴整定复验

**Exp-2 中 LQR 的优势实质主要来自按惯量分配的逐轴整定，而非控制律结构本身。** 原统一 PD 和标称 LQR 已匹配实际力矩峰值，但三个轴的阻尼与带宽不同。将 PD 的比例增益设为 LQR 姿态增益的两倍，微分增益取其角速度增益后，两者对同一四元数反馈变量给出相同指令。这一等价性依赖于反馈增益块对角解耦。

本轮统一 PD 的调节时间为 38.40 s，逐轴 PD 与标称 LQR 均为 28.40 s，后两者全程指令最大差为 5.29×10⁻¹⁹ N·m。独立扫描中，五个统一 PD 点有四个能找到同时更快、实际力矩平方积分更低的 LQR 点。最慢的统一 PD 点积分最低。扫描允许峰值变化，连线仅表示已测趋势。

单独运行 `python scripts/exp7_fair_tuning.py` 可复现本实验。[推导与完整对照](docs/exp7_fair_tuning_principles.md) · [前沿与时域图](outputs/exp7_fair_tuning_frontier.png) · [实测 JSON](outputs/metrics/exp7_fair_tuning.json)

## 第四阶段 Exp-1

使用 SciPy 矩阵指数进行 Van Loan 离散化。先运行 `python -m pytest tests/test_mekf_consistency.py -v -s`，确认合成数据及符号负测试全部通过，再运行第四阶段脚本。参数以标称配置的 `mekf`、`stage4`、`sensors` 等节为准。

同一条 5677 s 无控真值轨迹和同一组测量同时供三种方法使用。全圈 MEKF 与纯陀螺姿态 RMSE 分别为 0.1831° 和 23.4714°。TRIAD 在地影期无输出，公平比较请查看[实测 JSON](outputs/metrics/stage4_exp1_estimation.json) 中三种方法的 `rmse_deg.common`。灰色区间为地影，左列采用对称对数纵轴，右列小图显示最初 60 s。

![第四阶段估计对比](outputs/figures/stage4_exp1_estimation.png)

## 第三阶段单圈实验

500 km 圆轨道按物理参数计算完整周期。环境采样步长 0.05 s，陀螺 10 Hz，磁强计与太阳敏感器各 2 Hz。第二阶段守恒测试仍使用 0.02 s。各传感器使用独立的固定种子。单圈实验固定真实姿态，外扰仅计算并展示，未反馈至动力学。

图中灰蓝色区域为地影。地影时太敏返回 `None`。TRIAD 以太阳方向为主矢量，任一坐标系下的双矢量夹角小于 5° 或大于 175° 时也返回 `None`。误差统计只计入有效姿态，光照期仍可能因近共线出现误差峰值。[完整统计与配置快照](outputs/metrics/stage3_env_sensors_triad.json)分别列出地影缺测和光照退化次数。

![单圈轨道环境与静态定姿](outputs/figures/stage3_orbit_environment.png)

## 第二阶段守恒验证

三轴轮端力矩上限为 2.0 mN·m，动量上限为 5.7 mN·m·s，对应 6000 RPM，滞后时间常数为 0.15 s。调用 `propagate` 时输入期望星体力矩，返回真值与执行器状态。下一步将执行器的 `tau_w_raw` 传给 `raw`，以保留滞后记忆。

左列展示自由翻滚与飞轮触限，右列展示相应的惯性系守恒误差。飞轮实验在 4 s 时将指令反向。虚线标出动量上下限，竖点线标出指令反向时刻。两组实验都按全程最大漂移验收，阈值为 $10^{-8}$。[查看实验配置快照与实测指标](outputs/metrics/stage2_dynamics_validation.json)。

![第二阶段动力学守恒验证](outputs/figures/stage2_free_tumble_conservation.png)

## 第一阶段收敛验证

[原始数据](outputs/metrics/stage1_rk4_convergence.json)包含实验配置、各步长的步数、终点误差、全程最大误差、拟合斜率与自然对数截距。四元数另记录逐步模长偏差的最大值。三组实验分别拟合，斜率接近 4 表示步长减半后误差约缩小到原来的 1/16。不同物理量的误差绝对值不宜横向比较。

![RK4 双对数收敛图](outputs/figures/stage1_rk4_convergence.png)

## 架构参考与许可

仅参考 Niclas Scheuer 的 [Generalized_ADCS](https://github.com/nscheuer/Generalized_ADCS) 的模块分层和职责隔离思路。原仓库采用 [MIT License](https://github.com/nscheuer/Generalized_ADCS/blob/main/LICENSE)，Copyright (c) 2026 Niclas Scheuer。未引入其代码，以上声明仅说明参考来源。本阶段未引用、复制或改写 rumble20/ADCS-Cubesat-simulation（GPL-3.0）的代码。
