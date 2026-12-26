# 第三阶段 · 轨道环境、传感器与 TRIAD 静态定姿

本阶段研究一圈内何时能取得两条独立的方向观测，以及几何条件如何影响静态定姿。沿用 $v_I=R_{IB}v_B$，令 $R=R_{IB}$。惯性系已知矢量的真实本体系分量为 $R^Tv_I$。内部长度用米，时间用秒，角度用弧度，磁感应强度用特斯拉。

## 1. 圆轨道与地影

设地球半径 $R_E=6378100$ m，高度 $h=500000$ m，$R_0=R_E+h$。令向心加速度等于引力加速度，有

$$
n^2 R_0=\frac{\mu}{R_0^2},\qquad n=\sqrt{\frac{\mu}{R_0^3}},\qquad T=\frac{2\pi}{n}.
$$

$\mu=3.986004418\times10^{14}$ m³/s²。设倾角 $i=97.4^\circ$，升交点赤经 $\Omega$，轨道相位 $u=u_0+nt$。将轨道平面内的圆先绕 $x$ 轴旋转 $i$，再绕 $z$ 轴旋转 $\Omega$，得到

$$
r_I=R_0\left[
\begin{pmatrix}\cos\Omega\\\sin\Omega\\0\end{pmatrix}\cos u+
\begin{pmatrix}-\sin\Omega\cos i\\\cos\Omega\cos i\\\sin i\end{pmatrix}\sin u
\right].
$$

标称 $\Omega=u_0=0$，太阳单位矢量 $s_I=(1,0,0)^T$ 在一圈内固定。平行光近似下，令 $d=r_I^Ts_I$，则 $r_I-ds_I$ 是位置矢量在垂直光线平面上的投影。仅当

$$
d<0\quad\text{且}\quad\|r_I-ds_I\|<R_E
$$

同时成立时进入本影，太阳不可见。边界切点仍算可见。模型忽略半影和大气折射。

标称太阳方向位于轨道面内，地影以 $u=\pi$ 为中心。写 $u=\pi+\delta$，到影轴距离为 $R_0|\sin\delta|$，影区半角为 $\delta_e=\arcsin(R_E/R_0)$。因角速度恒定，

$$
f_e=\frac{2\delta_e}{2\pi}=\frac{\arcsin(R_E/R_0)}{\pi},\qquad t_e=T f_e.
$$

若改变升交点或太阳方向，设轨道面法向为 $\hat k$，太阳在轨道面内的投影长度为 $p=\|\hat k\times s_I\|$。在背阳中心两侧，$d=-R_0p\cos\delta$。将其代入 $R_0^2-d^2<R_E^2$，得 $p\cos\delta>\sqrt{1-(R_E/R_0)^2}$。若无解则无地影，否则用反余弦求半角。脚本按此通式复核，并独立累加每个左端点处于地影的采样区间长度，最后一步只计至精确周期。

## 2. 倾斜偶极子与极性

在惯性系中，令 $\lambda=\lambda_0+\omega_Et$，$\lambda_0=0$，$\omega_E=7.292115\times10^{-5}$ rad/s，倾角 $\alpha_m=11.5^\circ$。磁矩的轴向分量指向负 $z_I$，赤道面分量随地球自转。

$$
u_m(t)=\begin{bmatrix}
\sin\alpha_m\cos\lambda\\
\sin\alpha_m\sin\lambda\\
-\cos\alpha_m
\end{bmatrix},\qquad
m_E(t)=(7.94\times10^{22}\ \mathrm{A\,m^2})u_m(t).
$$

取 $\hat r=r_I/\|r_I\|$，偶极子外部磁标势与 $(m_E^Tr_I)/\|r_I\|^3$ 成正比。对位置取负梯度，用 $\nabla r^{-3}=-3r_I/r^5$，得到

$$
B_I=\frac{\mu_0}{4\pi R_0^3}
\left[3(m_E^T\hat r)\hat r-m_E\right].
$$

模型采用 $\mu_0/(4\pi)=10^{-7}$。令 $B_0=10^{-7}\|m_E\|/R_0^3$，$\cos\theta=u_m^T\hat r$，展开平方可得 $\|B_I\|=B_0\sqrt{1+3\cos^2\theta}$。

- 磁赤道处 $B_I=-B_0u_m$，方向与磁矩相反。
- 两磁极处 $\hat r=\pm u_m$，均有 $B_I=2B_0u_m$。磁矩正端沿径向向外，负端沿径向向内。
- 500 km 高度下理论范围约为 24.40 至 48.80 μT。轨道未必穿过瞬时磁极，因此一圈峰值可略低于理论上界。

## 3. 本体系外扰力矩

三个主轴的惯量沿用第二阶段标称值。令 $n_B=-R^T\hat r$ 为指向地心的单位方向，$B_B=R^TB_I$。所有输出均为本体系 N·m。

**重力梯度。** 对质心附近的质量元位置 $\rho$ 作引力场一阶展开，差分加速度为 $\mu(3n_Bn_B^T-I_3)\rho/R_0^3$。均匀加速度项对质心合力矩为零，$\rho\times\rho=0$。由 $J=\int(\|\rho\|^2I_3-\rho\rho^T)dm$，积分得到

$$
\tau_g=\frac{3\mu}{R_0^3}\int(\rho^T n_B)(\rho\times n_B)dm
=\frac{3\mu}{R_0^3}n_B\times(Jn_B).
$$

当径向与主轴平行时该力矩为零。对两个 $n_B$ 同时反号不改变结果。

**剩磁。** 设星体固定剩磁偶极矩 $m_{\mathrm{res},B}=[0.03,-0.02,0.02]^T$ A·m²，取 $\tau_m=m_{\mathrm{res},B}\times B_B$。交换叉乘顺序会导致符号相反。

**等效气动与光压。** 方案只给出合成量级和轨频特征。本阶段取 $\tau_p=A[\cos(nt+\phi),\sin(nt+\phi),0]^T$，$A=2\times10^{-7}$ N·m。该等效项的方向周期变化、模长恒定，未单独分解光压和气动，也未对合成项做地影截断。倍率 $k$ 对三项统一生效，$\tau_d=k(\tau_g+\tau_m+\tau_p)$。单圈验证只计算外扰，不传播姿态。

## 4. 采样、随机过程与测量

环境网格为 0.05 s，陀螺每 2 个网格采样，太敏和磁强计每 10 个网格采样。各传感器独立持有由 np.random.default_rng(seed) 创建的生成器。每次运行从配置种子初始化，采样过程中不重复设种。大样本标定单独初始化，避免影响单圈序列。

### 4.1 陀螺白噪声与零偏游走

角度随机游走系数从度每根号小时换为弧度每根号秒，

$$
\sigma_v=0.34\frac{\pi}{180}\frac{1}{\sqrt{3600}}
\ \mathrm{rad}/\sqrt{\mathrm{s}}.
$$

时间窗 $\Delta t$ 内白噪声角增量的方差为 $\sigma_v^2\Delta t$，除以 $\Delta t$ 得平均角速率，故其方差是 $\sigma_v^2/\Delta t$。零偏驱动强度 $\sigma_u=10^{-6}$ rad/s$^{3/2}$，积分后零偏增量方差为 $\sigma_u^2\Delta t$。对相互独立的三维标准正态向量 $v_k,w_k$，

$$
\omega_{m,k}=\omega_k+b_k+\frac{\sigma_v}{\sqrt{\Delta t}}v_k,\qquad
b_{k+1}=b_k+\sigma_u\sqrt{\Delta t}\,w_k.
$$

初值 $b_0=[0.05,-0.04,0.06]^T$ °/s 在读入时转换为弧度制。先用当前偏置产生读数，再更新偏置。$\Delta t=0.1$ s 时，白噪声标准差约 $3.12756\times10^{-4}$ rad/s，零偏增量方差为 $10^{-13}$ rad²/s²。统计白噪声前先扣除真实角速度及每一拍使用的偏置。

### 4.2 磁强计与太阳敏感器

对真实本体系单位方向 $u$，令 $\xi\sim\mathcal N(0,I_3)$，则

$$
P=I_3-uu^T,\qquad \eta=\sigma P\xi,\qquad
\tilde u=\frac{u+\eta}{\|u+\eta\|}.
$$

$Pu=0$ 且 $P^2=P$，故 $\eta$ 只含切向扰动。任一正交切平面基中的两个独立分量标准差均为 $\sigma$。磁强计取 1.0°，太敏取 0.2°，采样间隔均为 0.5 s。小角度下合成夹角均方根约为 $\sqrt{2}\sigma$。验证时令真方向沿 $z$ 轴，分别用两个横向分量与纵向分量的 atan2 统计投影角。

磁强计返回 $\|B_B\|\tilde u$ 和 $\tilde u$，只模拟角噪声，保留真实场强。太敏在地影中返回 None，不生成伪观测。

## 5. TRIAD 旋转方向、四元数和退化保护

分别对惯性参考矢量与本体系测量矢量构造正交基。太阳方向为主矢量 $s$，磁场方向为辅助矢量 $b$，两者先归一化。令

$$
t_1=s,\quad t_2=\frac{s\times b}{\|s\times b\|},\quad
t_3=t_1\times t_2,\qquad M=[t_1\ t_2\ t_3].
$$

右手旋转保持叉积，故每列均满足 $t_{j,I}=R_{IB}t_{j,B}$。由 $M_I=R_{IB}M_B$ 和 $M_B^{-1}=M_B^T$ 得

$$
\boxed{R_{IB}=M_I M_B^T}.
$$

对标量在前的 Hamilton 四元数，令 $a=(R_{32}-R_{23},R_{13}-R_{31},R_{21}-R_{12})^T$。展开第一阶段旋转矩阵可得

$$
4qq^T=\begin{bmatrix}
1+\operatorname{tr}R&a^T\\
a&R+R^T+(1-\operatorname{tr}R)I_3
\end{bmatrix}.
$$

选择最大对角元对应的列并归一化，即得到与 $q$ 等价的单位四元数，再取标量非负代表元。即使旋转接近半周也无需除以接近零的标量部。

若太敏缺测、任一输入为零或非有限向量，直接返回 None。对两组矢量都检查 $\|s\times b\|=|\sin\theta|$，低于 $\sin 5^\circ$ 时拒绝求解，覆盖近同向和近反向。归一化叉积会把横向误差放大约 $1/|\sin\theta|$ 倍。阈值只剔除近共线样本，不能保证所有有效解均有较小误差。

## 6. 实验复核

[单圈脚本](../scripts/stage3_env_sensors_triad.py)使用固定旋转向量 $[0.4,-0.7,0.2]^T$ rad 生成真姿态，逐个共同采样时刻独立定姿。陀螺仅用于噪声与零偏验证。图中阴影覆盖所有子图，定姿缺测处不插值。统计量见[实测 JSON](../outputs/metrics/stage3_env_sensors_triad.json)。

标称种子下，11354 次共同采样中，4291 次为地影，194 次光照观测退化，6869 次有效。有效解的误差角中位数为 1.033°，第 95 百分位数为 5.301°。681.5 s 处出现 31.908° 峰值，对应参考与测量双矢量到共线方向的最小夹角分别为 6.475° 和 7.704°，均略高于门限。独立的 132 组无噪声姿态验证中，最大误差角为 $4.996\times10^{-16}$ rad。以上为指定配置的一次可复现实验，改变种子或几何条件后应重新生成指标。

![单圈轨道环境与静态定姿](../outputs/figures/stage3_orbit_environment.png)
