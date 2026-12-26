# 3U CubeSat 姿态确定与控制仿真技术报告

## 摘要

在相同大角度机动下，统一整定（PD）与逐轴整定（LQR）的 50 组惯量扰动配对试验全部收敛（各 50/50）。逐轴整定（LQR）平均调节时间更短，但其调节时间最大值（48.8 s）和样本标准差（6.2945 s）大于统一整定（PD，43.55 s、4.6039 s），尾部风险更高，且 PD 的稳态指向误差高分位数较低。结合 Exp-7 的代数等价性验证，上述差别反映的是统一整定与逐轴整定的区别，而非控制律结构优劣。该结果只适用于本报告的惯量分布、初态和成功判据。[Exp-6 实测记录](../outputs/metrics/stage7_exp6_monte_carlo.json)

报告分开评价真实指向误差、估计误差和执行器余量。所有实验指标按 JSON 中的原始数值显示或四舍五入。[汇总字段索引](../outputs/metrics/summary_all_experiments.json)提供实验文件名及可逐级读取的字段路径。

## 1. 任务、物理模型与软件边界

本体系原点取卫星质心，$z_B$ 为长轴。采用标量在前的 Hamilton 单位四元数，$v_I=R_{IB}v_B$。标称主惯量由[标称工况](../outputs/metrics/stage5_exp2_pd_vs_lqr.json)给出，为 $\mathrm{diag}(0.038,0.0365,0.0065)$ kg·m²。以 $\omega$ 表示本体系角速率，飞轮相对自旋角动量为 $h_w$。由惯性系角动量定理和旋转坐标系运输公式得到

$$
\dot q=\tfrac12q\otimes(0,\omega),\qquad
J\dot\omega=-\omega\times(J\omega+h_w)-\tau_w+\tau_d,\qquad
\dot h_w=\tau_w.
$$

轮端力矩为正时，星体承担等大反向力矩。执行器包含反向、指令限幅、一阶滞后和动量门控。超过角动量上限时，令 $h^+$ 为裁剪后的轮动量，校正 $\omega^+=\omega^*+J^{-1}(h^*-h^+)$，从而保持 $J\omega+h_w$ 不变。满惯量情形通过线性方程求解，未显式计算逆矩阵。

环境采用圆轨道、圆柱地影、随地球自转的倾斜偶极子磁场。重力梯度力矩为 $3\mu\,[n_B\times(Jn_B)]/r^3$，剩磁力矩为 $m_{\rm res}\times B_B$，此外无独立气动与光压物理模型，仅叠加轨频等效周期外扰项。姿态和飞轮由 RK4 联合推进，每个完整步归一化四元数。陀螺区间中点采样，预测与控制在区间末执行，控制指令零阶保持。[动力学推导](stage2_dynamics_principles.md) · [环境与测量模型](stage3_env_sensors_triad_principles.md)

控制器只接收估计状态和目标姿态。真实状态用于物理传播、合成测量和评分。接口注解、AST 静态检查、运行时类型拒绝以及固定估计快照的闭环重放，共同验证真值隔离。

## 2. 姿态确定

### 2.1 TRIAD 与无滤波基线

太阳为主方向，磁场为辅助方向。两个坐标系分别用 $s$、归一化的 $s\times b$ 和前两轴的叉积构造右手正交基 $M$，得到 $R_{IB}=M_I M_B^T$。若观测缺失或两方向接近共线，静态解返回空值，不保持上一拍。纯陀螺以首拍 TRIAD 初始化，之后只对原始陀螺积分。这样可分别观察缺测和偏置累积的影响。

### 2.2 右乘 MEKF

以 $\delta x=[\delta\theta^T,\delta b^T]^T$ 表示局部误差，$q=\hat q\otimes\delta q,\ \delta b=b-\hat b$。名义四元数保留单位模约束，局部旋转只有三个自由度。令 $\hat\omega=\omega_m-\hat b$，有

$$
F=\begin{bmatrix}-[\hat\omega]_\times&-I\\0&0\end{bmatrix},\quad
G=\mathrm{diag}(-I,I),\qquad
H=\begin{bmatrix}[\hat z]_\times&0\end{bmatrix}.
$$

正号来自 $z-\hat z\simeq-\delta\theta\times\hat z$。每个预测区间使用 Van Loan 离散化。光照期顺序处理太阳和磁场，地影期只处理磁场。方向观测更新采用各向同性 $N=\sigma^2 I_3$ 近似以避免三维创新协方差径向奇异，而真实单位矢量受单位模约束、切平面噪声协方差秩为 2。采用 Joseph 更新，右乘注入后以右雅可比变换协方差。单矢量沿自身方向的瞬时零空间解释了地影中估计包络的膨胀。[推导及门禁记录](stage4_mekf_principles.md)

## 3. 姿态控制与统计口径

固定惯性目标，令 $q_e=q_d^*\otimes\hat q=(w,v)$ ， $u=\mathrm{sgn}(w)v$ 。符号选择抑制四元数双覆盖引起的退绕，恰好半周按正号处理。

- PD 采用 $\tau_c=-K_pu-K_d\hat\omega$。因 $u\simeq\theta/2$，匹配二阶系统得到 $K_p=2J_0\omega_n^2$ 和 $K_d=2J_0\zeta\omega_n$。
- LQR 在静止平衡点按 $\dot\theta=\omega,\ J_0\dot\omega=\tau$ 线性化。通过连续代数 Riccati 方程求得 $K$，以 $[2u^T,\hat\omega^T]^T$ 反馈。局部设计不能保证大角度全局最优，故需闭环验证。所有惯量样本都保持标称 $J_0$ 的控制增益。

主误差角定义为 $e=2\mathrm{atan2}(\|v_e\|,|w_e|)$ 。指向误差用目标和真值计算，估计误差用估计和真值计算。调节时间为进入初始角误差 2% 带并持续至结束的最早时刻。总角非负，超调以首次进带后相对此前最小误差的最大回升表示。实际力矩平方积分是控制代价代理量，单位为 N²·m²·s，不能直接换算为电能。[控制与公平协议](stage5_control_principles.md)

## 4. 六组实验结果

| 实验与来源 | 指标 | 实测结果 | 单位 |
|---|---|---|---|
| [Exp-1](../outputs/metrics/stage4_exp1_estimation.json) | 共同有效时刻估计 RMSE | MEKF 0.14433，纯陀螺 23.0646，TRIAD 2.75982 | ° |
| [Exp-2](../outputs/metrics/stage5_exp2_pd_vs_lqr.json) | 2% 调节时间 | PD 38.4，LQR 28.4 | s |
| [Exp-2](../outputs/metrics/stage5_exp2_pd_vs_lqr.json) | 最大回升 | PD 2.64044，LQR 0.505578 | ° |
| [Exp-2](../outputs/metrics/stage5_exp2_pd_vs_lqr.json) | 实际力矩平方积分 | PD 1.55289e-06，LQR 1.16339e-06 | N²·m²·s |
| [Exp-3](../outputs/metrics/stage6_exp3_eclipse.json) | 地影指向 RMSE | PD 0.473974，LQR 0.4568 | ° |
| [Exp-3](../outputs/metrics/stage6_exp3_eclipse.json) | 出影恢复时间 | PD 11，LQR 12.1 | s |
| [Exp-4](../outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 A 首次触顶 | 有限轮 4.9 | s |
| [Exp-4](../outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 A 触顶后指向 RMSE | 有限轮 99.6068，理想轮 14.3293 | ° |
| [Exp-4](../outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 B 首次触顶 | 有限轮 570 | s |
| [Exp-4](../outputs/metrics/stage6_exp4_rw_saturation.json) | 场景 B 触顶后指向 RMSE | 有限轮 80.296，理想轮 1.05906 | ° |
| [Exp-5](../outputs/metrics/stage6_exp5_disturbance.json) | 1× 稳态指向 RMSE | PD 0.178119，LQR 0.184234 | ° |
| [Exp-5](../outputs/metrics/stage6_exp5_disturbance.json) | 5× 稳态指向 RMSE | PD 0.440496，LQR 0.451116 | ° |
| [Exp-5](../outputs/metrics/stage6_exp5_disturbance.json) | 10× 稳态指向 RMSE | PD 0.815305，LQR 0.835065 | ° |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 惯量采样 | 有效 50，拒绝 8 | 组 |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 调节时间均值 | PD 38.307，LQR 31.924 | s |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 调节时间样本标准差 | PD 4.60392，LQR 6.29449 | s |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 调节时间最大值 | PD 43.55，LQR 48.8 | s |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 最大回升 P95 | PD 4.41852，LQR 0.686217 | ° |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 稳态指向 RMSE 的 P95 | PD 0.229357，LQR 0.242537 | ° |
| [Exp-6](../outputs/metrics/stage7_exp6_monte_carlo.json) | 收敛成功率 | PD 100，LQR 100 | % |

### Exp-1　缺测时怎样评价估计器

MEKF 全圈估计 RMSE 为 0.1831°，纯陀螺为 23.4714°。TRIAD 在地影时没有解，比较三种方法应限定在 6859 个共同有效时刻。汇总表按该交集评分，未使用零值填补缺测。**注意：Exp-1 是在滤波器噪声参数与仿真真值配置一致、参考磁场与仿真磁场无模型误差的理想条件下测得的。**[原始记录](../outputs/metrics/stage4_exp1_estimation.json)

![估计对比](../outputs/figures/stage4_exp1_estimation.png)

### Exp-2　标称机动的速度与回升

实际力矩峰值偏差为 0.01778%。本组对比统一整定 PD 与逐轴整定 LQR：统一整定 PD 在 22.1 s 首次进带后回升越界，逐轴整定 LQR 首次进带后保持在带内。末段指向 RMSE 分别为 0.1284° 和 0.1294°。结合 Exp-7 等价性验证，这里的响应差异来自逐轴整定而非控制律结构差异。两个控制器的峰值匹配只在标称任务下标定一次，Exp-6 保持增益不变。[原始记录](../outputs/metrics/stage5_exp2_pd_vs_lqr.json)

![大角度机动](../outputs/figures/stage5_exp2_pd_vs_lqr.png)

### Exp-7　代数等价性验证与参数权衡扫描

**Exp-7 是代数等价性验证，而非控制律优劣实验**：在对角惯量与对角 $Q$ / $R$ 下，LQR 反馈增益与逐轴整定 PD（ $K_p=2K_\theta$ 、 $K_d=K_\omega$ ）代数相等，同一四元数反馈变量给出完全相同的控制指令，因此闭环轨迹在浮点精度内重合是必然结果，不将浮点舍入量级的微小数值残差当作实验发现强调。本等价性依赖于反馈增益块对角解耦。

统一整定 PD（三轴同参数）调节时间为 38.40 s，逐轴对齐 PD 与标称 LQR 均为 28.40 s，表明 Exp-2/3/5/6 中观察到的差异实质反映的是**统一整定 vs 逐轴整定**。独立参数权衡扫描中，五个统一 PD 点有四个能找到同时更快、实际力矩平方积分更低的逐轴整定（LQR）点；最慢的统一 PD 点积分最低。扫描允许峰值变化，连线仅表示已测趋势。

单独运行 `python scripts/exp7_fair_tuning.py` 可复现本实验。[推导与完整对照](exp7_fair_tuning_principles.md) · [参数权衡扫描与等价性验证图](../outputs/exp7_fair_tuning_frontier.png) · [实测 JSON](../outputs/metrics/exp7_fair_tuning.json)

### Exp-3　地影估计退化与真实脱靶

从同一静止对准姿态出发，无控指向全圈 RMSE 为 135.3405°，闭环统一整定 PD 和逐轴整定 LQR 分别为 0.3736°、0.3416°（两者的差异反映逐轴整定与统一整定的区别，详见 Exp-7 等价性验证）。地影中仅有磁方向更新，估计误差相当于闭环目标偏移。Exp-1 初态不同，只用于比较估计器，不能充当同初态物理指向基线。[原始记录](../outputs/metrics/stage6_exp3_eclipse.json)

### Exp-4　飞轮为何失去控制能力

场景 A 的初始角动量超过轮容量，x、y 轴分别在 4.90 s 与 5.05 s 触顶。理想轮保留相同滞后，只取消限幅。其主窗口末段 RMSE 为 2.0372°，未满足 2° 标准，延长核查至 240 s 后确认持续进带时间为 138.75 s。场景 B 的理论累积触顶时间为 570 s，实测见表。理想轮越过额定转速只说明所需容量，不能作为硬件建议。[原始记录](../outputs/metrics/stage6_exp4_rw_saturation.json)

### Exp-5　外扰刚度与动量趋势

全部倍率均在未饱和区间内评价。小角度准静态下有 $\theta_{ss}\simeq K_\theta^{-1}\tau_d$ 。本组对比统一整定 PD（x/y 轴局部刚度较高）与逐轴整定 LQR（z 轴较高），稳态误差差异反映的是逐轴刚度分配而非控制律结构本身（详见 Exp-7 等价性验证）。最大倍率下 PD 与 LQR 的 y 轴拟合斜率分别为 -0.45788 和 -0.45495 mN·m·s/min。外推假定斜率不变，忽略地磁反转抵消。项目未执行实际磁卸载。[原始记录](../outputs/metrics/stage6_exp5_disturbance.json) · [三组专项实验推导](stage6_special_experiments_principles.md)

### Exp-6　实际惯量偏离设计值时的鲁棒性

以标称对角元为中心独立均匀扰动 ±15%，再独立抽取三个非对角项并作对称填充，幅值上限为 $0.05\sqrt{J_{ii}J_{jj}}$。含惯量积时本体系对角元与实际主惯量不同。将特征值升序记为 $I_1,I_2,I_3$，仅接受 $I_1>0$ 且 $I_1+I_2>I_3$ 的样本。因此最终样本服从经过物理约束筛选的条件分布。

种子 606 共提出 58 组候选，拒绝 8 组，保留 50 组。惯量和传感器种子使用独立随机流，样本内 PD、LQR 配对，样本间重新抽取传感器种子。成功要求末 30 s 全部在调节带内。未进带的调节时间与回升记为空，分布统计只使用有定义的样本，同时报告成功率。下表标准差使用样本标准差。

| 量 | 控制器 | 均值 | 标准差 | 中位数 | P95 | 最大值 |
|---|---|---:|---:|---:|---:|---:|
| 调节时间（s） | PD | 38.3070 | 4.6039 | 39.5750 | 42.4725 | 43.5500 |
| 调节时间（s） | LQR | 31.9240 | 6.2945 | 28.7500 | 43.9150 | 48.8000 |
| 进带后最大回升（°） | PD | 2.9379 | 0.9877 | 2.9564 | 4.4185 | 5.1222 |
| 进带后最大回升（°） | LQR | 0.3149 | 0.1843 | 0.2444 | 0.6862 | 0.9241 |
| 稳态指向 RMSE（°） | PD | 0.1311 | 0.0505 | 0.1232 | 0.2294 | 0.2657 |
| 稳态指向 RMSE（°） | LQR | 0.1412 | 0.0535 | 0.1272 | 0.2425 | 0.2660 |

![误差分位包络](../outputs/exp6_monte_carlo_envelope.png)

![指标分布](../outputs/exp6_metrics_distribution.png)

逐时刻分位带反映同一时刻各轨迹的离散程度，不能解释为单条轨迹全程落在带内的概率。本组仍对比统一整定 PD 与逐轴整定 LQR（差异来自整定方式，详见 Exp-7 等价性验证）：逐轴整定（LQR）平均调节更快、回升更小，但其调节时间最大值达 48.8 s、样本标准差（6.2945 s）大于统一整定 PD（43.55 s、4.6039 s），尾部风险更高；若考察本批次的最慢机动或稳态误差尾部，统一整定 PD 数据更有利。两组均未出现收敛失败，仍无法据此保证任意扰动下都收敛。[逐样本完整结果](../outputs/metrics/stage7_exp6_monte_carlo.json)

## 5. 局限、复现与下一步

- **矢量观测噪声模型**：太阳与磁场单位矢量更新使用各向同性噪声协方差 $N=\sigma^2 I_3$ （避免三维创新协方差径向奇异），而真实单位矢量受单位模约束、切平面噪声协方差秩为 2；Exp-1 与闭环仿真均假定滤波器噪声参数与仿真配置一致、参考磁场无模型误差。
- **环境与外扰模型**：采用圆轨道、圆柱地影与低阶倾斜偶极子地磁；除重力梯度与剩磁外，其余非保守外扰仅用轨频等效周期项近似，无独立的气动与太阳光压物理模型。可引入高阶地磁、独立气动/光压模型和实际轨道数据检验敏感性。
- **目标姿态与执行器**：目标为惯性系常值四元数，无轨道系对地（LVLH）指向跟踪，也无磁力矩器卸载闭环；理想轮没有速度边界，控制代价没有电机效率与热约束。后续可结合实测轮特性、功耗和磁卸载进行硬件在环验证。
- **控制与蒙特卡洛边界**：只在标称机动下匹配实际峰值，鲁棒性样本不逐次重新整定；Exp-7 等价性限于对角惯量与对角权重。Exp-6 仅扰动惯量张量（样本间另重新抽取传感器随机种子以更换噪声实现），未扰动初始姿态、目标姿态与传感器噪声统计参数。可独立做固定噪声的纯惯量敏感性分析。
- 软件仿真结果不能替代飞行鉴定。复现命令见 [README](../README.md)。复现后应核对[可追溯汇总](../outputs/metrics/summary_all_experiments.md)与实验设置。
