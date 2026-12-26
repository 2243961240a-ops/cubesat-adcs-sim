# 第四阶段 · 右乘 MEKF 与 Exp-1 单圈估计对比

本阶段只估计姿态和陀螺零偏。真值由外扰驱动的刚体运动独立生成。估计结果不会改变真值，滤波器也不读取真实姿态、真实角速度或真实零偏。坐标与符号沿用[第一阶段第 4 节](stage1_math_principles.md)。

## 1. 六维误差如何表示七个名义分量

标量在前的 Hamilton 单位四元数 $q_{IB}$ 满足 $v_I=R_{IB}v_B$。四个分量受单位模约束，且 $q,-q$ 表示同一旋转。由 $q^Tq=1$ 得 $q^Tdq=0$，允许的微扰只占三维切空间。四个四元数分量本身既有冗余，也不能单独表示三轴零偏。直接为四元数和零偏建立七维加性误差会引入沿四元数径向的非物理自由度。

名义状态保存四元数和三轴零偏共七个数。滤波器只为三个局部旋转分量和三个零偏分量维护 $6\times6$ 协方差。角速度由测量减去估计零偏得到，作为输出量。定义

$$
q=\hat q\otimes\mathcal Q(\delta\theta),\quad
D=\hat R^TR=\exp([\delta\theta]_\times),\quad
\delta b=b-\hat b,\quad
\delta x=(\delta\theta^T,\delta b^T)^T.
$$

$\mathcal Q$ 表示旋转向量到单位四元数的指数映射。扰动在右侧，因此 $\delta\theta$ 在名义本体系表示。局部近似为 $R\simeq\hat R(I+[\delta\theta]_\times)$。程序计算误差时取 $\hat q^{-1}\otimes q$，统一到标量非负的半球，再用主旋转向量表示分量。

## 2. 陀螺预测与精确噪声离散化

陀螺满足 $\omega_m=\omega+b+n_v,\ \dot b=n_u$。区间内冻结 $\hat b$ 和 $\hat\omega=\omega_m-\hat b$，用 0.1 s 的指数增量右乘名义姿态并归一化，

$$
\hat q^-_{k+1}=\operatorname{normalize}\left(\hat q^+_k\otimes
\mathcal Q(\hat\omega\Delta t)\right).
$$

对 $D$ 求导，利用 $\dot R=R[\omega]_\times$ 得
$\dot D=-[\hat\omega]_\times D+D[\omega]_\times$。
代入 $\omega=\hat\omega-\delta b-n_v$，略去二阶小量，利用叉乘矩阵交换子得到

$$
\dot{\delta\theta}=-[\hat\omega]_\times\delta\theta-\delta b-n_v,\qquad
\dot{\delta b}=n_u.
$$

因此 $\dot{\delta x}=F\delta x+Gw$，其中

$$
F=\begin{bmatrix}-[\hat\omega]_\times&-I_3\\0&0\end{bmatrix},\qquad
G=\operatorname{diag}(-I_3,I_3),\qquad
Q_c=\operatorname{diag}(\sigma_v^2 I_3,\sigma_u^2 I_3).
$$

$\sigma_v=0.34\pi/(180\sqrt{3600})$，$\sigma_u=10^{-6}$，使用连续时间噪声强度。陀螺采样时的白噪声标准差为 $\sigma_v/\sqrt{\Delta t}$，不能再次代入连续噪声谱密度。

令 $L=GQ_cG^T$。对冻结的线性系统用 SciPy 的 expm 计算 Van Loan 分块指数，

$$
\exp\left(\Delta t\begin{bmatrix}F&L\\0&-F^T\end{bmatrix}\right)
=\begin{bmatrix}\Phi&B\\0&\Phi^{-T}\end{bmatrix},\quad
Q_d=B\Phi^T=\int_0^{\Delta t}e^{Fu}Le^{F^Tu}\,du.
$$

取 $P^-=\Phi P^+\Phi^T+Q_d$，用 $(P^-+(P^-)^T)/2$ 消除舍入导致的不对称。零角速率时可直接积分核对

$$
Q_d=\begin{bmatrix}
(\sigma_v^2\Delta t+\sigma_u^2\Delta t^3/3)I_3&-\sigma_u^2\Delta t^2 I_3/2\\
-\sigma_u^2\Delta t^2 I_3/2&\sigma_u^2\Delta t I_3
\end{bmatrix}.
$$

负交叉项源自零偏误差以负号进入角误差导数。单元测试独立比较整个离散矩阵及状态转移矩阵。

## 3. 观测正号与顺序更新

惯性参考单位矢量为 $r_I$，本体系预测为 $\hat z=\hat R^Tr_I$。测量减预测的残差满足

$$
e=z_B-\hat z=(D^T-I)\hat z+v
\simeq-[\delta\theta]_\times\hat z+v
=[\hat z]_\times\delta\theta+v.
$$

交换叉乘顺序产生第二个负号，故 $H=([\hat z]_\times,\ 0)$。如果仅改变 $H$ 的符号，增益会把名义姿态向错误方向修正。每 0.5 s 先处理有效太阳矢量，再根据已经修正的姿态重新计算磁场预测及雅可比。太敏返回 None 时只做磁场更新。

使用 $N=\sigma^2 I_3$，$\sigma$ 为第三阶段单切向角标准差的弧度值。真实方向噪声在切平面内。由于 $H^T\hat z=0$，沿预测矢量的分量不参与一阶姿态校正，使用各向同性正定矩阵可避免三维创新协方差的径向奇异。用线性方程求解增益，

$$
S=HP^-H^T+N,\quad K=P^-H^TS^{-1},\quad
\begin{bmatrix}a\\d\end{bmatrix}=Ke.
$$

## 4. Joseph 形式、注入和切空间重置

观测噪声与先验误差独立时，校正后的误差为 $(I-KH)\delta x^- -Kv$。取协方差得

$$
P_c=(I-KH)P^-(I-KH)^T+KNK^T.
$$

Joseph 形式保留两个半正定项，避免直接相减造成的数值抵消。再注入

$$
\hat q^+=\operatorname{normalize}(\hat q^-\otimes\mathcal Q(a)),\qquad
\hat b^+=\hat b^-+d.
$$

真姿态未变，新的右误差为 $\mathcal Q(a)^{-1}\otimes\delta q^-$。设旧误差为 $a+\epsilon$，新误差一阶为 $J_r(a)\epsilon$。记 $\alpha=\|a\|,\ A=[a]_\times$，

$$
J_r(a)=I_3-\frac{1-\cos\alpha}{\alpha^2}A+
\frac{\alpha-\sin\alpha}{\alpha^3}A^2,\quad
\Gamma=\operatorname{diag}(J_r(a),I_3),\qquad P^+=\Gamma P_c\Gamma^T.
$$

小角度时取 $I_3-A/2+A^2/6$。每次局部修正只使用一次，下次更新的误差先验均值为零。剩余不确定性和姿态与零偏的相关性仍然存在，若将协方差清零，后续观测将无法正常修正状态。每次重置后重新对称化。

## 5. 可观性与地影

单矢量的叉乘矩阵秩为 2，沿该方向的旋转处于瞬时零空间。两条不共线参考矢量的零空间交集为零，姿态获得三维瞬时约束。近共线时某方向的信息很弱。零偏没有直接观测项，需通过传播中的 $-I_3$ 耦合及交叉协方差逐渐估计。

地影中没有太敏，逐拍 TRIAD 无法构造正交基。MEKF 仍可利用陀螺传播与磁方向更新。随轨道和星体运动变化的磁场方向可在一段时间内提供互补约束，因此误差可能扩大，也可能回落。长时间只用原始陀螺积分会积累偏置误差，主误差角未必单调增长。

## 6. 合成数据门禁与反例

先运行 [合成测试](../tests/test_mekf_consistency.py)。真姿态为 $\mathcal Q(\omega t)$，常角速度为 $[1,-0.6,0.8]$ °/s，固定偏置为 $[0.05,-0.04,0.06]$ °/s。初始失配为 15°。测量由第三阶段三类传感器独立产生，使用种子 301、302、303，真值零偏随机游走关闭，滤波器仍保留配置的过程噪声。正负测试重用同一个 300 s 样本序列。

- 从第 10 s 至结束，正确模型最大姿态误差为 0.73579°，门限为 1°。
- 最后 60 s 按 10 Hz 检查每一拍。三轴零偏误差峰值分别为 0.000396、0.000721、0.001204 °/s，均低于 0.003 °/s。六分量最大标准化误差为 1.808，均在三倍标准差内。
- 初始化、每次预测、每个单矢量更新后都检查有限性、对称性和 Cholesky 分解。额外用中心差分检查观测与重置雅可比。
- 负测试只在测试作用域将观测雅可比反号，稳态姿态误差中位数为 179.882°。这组反例展示单独反转符号的后果。

**首轮测试记录。** 开发初版用单个种子 101 的生成器交替生成三类噪声，稳态 y 轴峰值为 3.00655σ，逐样本判据失败。随后改用第三阶段真实传感器接口和独立种子，噪声样本随之改变。滤波参数、门限和时间窗口均未改变。通过结论限于正式门禁数据，初版序列的越界不能据此消除。高斯误差有非零尾部概率，单次全覆盖不等价于统计一致性证明。

## 7. Exp-1 复现实验与指标口径

[实验脚本](../scripts/stage4_exp1_estimation.py)取 5677 s，按 20 Hz 用第二阶段传播器和第三阶段外扰生成 113540 步无控真值。无飞轮控制。每步以步首姿态和环境求力矩，步内保持常值。陀螺 10 Hz，取区间中点真角速度近似平均速率，用区间起点的当前偏置生成测量，再推进随机游走。区间末端比较相同时刻的真实与估计偏置。

两个方向传感器在 2 Hz 时刻同步读取。首拍 TRIAD 为 MEKF 和纯陀螺的共同初姿态，MEKF 不重复使用首拍方向更新。初始协方差来自标称配置，是独立对角先验近似。15° 初始姿态失配只用于合成门禁。纯陀螺基线此后只积分原始读数。静态 TRIAD 每拍独立求解，拒止处不插值。

对主误差角 $\theta_k$，$\mathrm{RMSE}=\sqrt{\sum\theta_k^2/N}$。MEKF 与纯陀螺含初值共 56771 个时刻。TRIAD 共 11355 个方向观测时刻，剔除地影和近共线后共 6859 个有效时刻。全圈和光照按各自有效样本统计，另列三者共同有效时刻。地影区间以 10 Hz 网格判定，左闭右开。

| 方法 | 全圈有效 RMSE | 光照 RMSE | 地影 RMSE | 共同有效 RMSE |
|---|---:|---:|---:|---:|
| MEKF | 0.1831° | 0.1457° | 0.2318° | 0.1443° |
| 纯陀螺 | 23.4714° | 22.8643° | 24.4380° | 23.0646° |
| 逐拍 TRIAD | 2.7598° | 2.7598° | 无观测 | 2.7598° |

地影峰值取区间内最大主误差角，增长量取峰值减入影首拍误差。出影后首次低于或等于 1° 且连续保持 10 s 的起始时刻与出影时刻之差定义为重收敛时间。MEKF 为 0 s 表示出影当时已经达标。纯陀螺在剩余观测窗内未达到条件。TRIAD 只报告首次恢复有效输出的等待时间。未达到或不适用的字段保存为 null。

稳态零偏误差取最后 300 s 的真值减估计值，分别报告均值与均方根。全圈逐轴覆盖率统计 $|e_i|\le3\sqrt{P_{ii}}$ 的时间样本比例，角误差按右乘旋转向量计算。图中左列使用对称对数纵轴以容纳初始大包络，右列小图放大最初 60 s。固定种子结果只描述本次试验。

[查看原始指标及配置快照](../outputs/metrics/stage4_exp1_estimation.json)

![单圈估计对比](../outputs/figures/stage4_exp1_estimation.png)
