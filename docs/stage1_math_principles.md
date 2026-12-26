# 第一阶段数学原理与验证

## 1. 坐标系与质心惯量

$I$ 表示惯性系，$B$ 表示右手本体系。下标 $IB$ 表示从 $B$ 到 $I$ 的分量变换。向量均为列向量，$I_3$ 为三阶单位阵。定义

$$
[u]_\times=\begin{bmatrix}0&-u_z&u_y\\u_z&0&-u_x\\-u_y&u_x&0\end{bmatrix},
\quad [u]_\times v=u\times v,\quad [u]_\times^T=-[u]_\times.
$$

本体以质心为原点，沿 $x_B,y_B,z_B$ 的边长 $(a,b,c)=(0.10,0.10,0.34)$ m。质量 $m=3.6$ kg，均匀密度 $\rho=m/(abc)$。惯量张量定义为

$$
J=\int_V \rho\left((r^Tr)I_3-rr^T\right)dV.
$$

关于三个中面对称，$xy,xz,yz$ 的积分均为零。以 $y$ 分量为例，

$$
\int_V \rho y^2 dV=\rho ac\int_{-b/2}^{b/2}y^2dy
=\rho ac\,b^3/12=mb^2/12.
$$

将两个垂直于转轴的坐标平方积分相加，得到

$$
\begin{aligned}
I_x&=m(b^2+c^2)/12=3.6(0.10^2+0.34^2)/12=0.03768,\\
I_y&=m(a^2+c^2)/12=0.03768,\\
I_z&=m(a^2+b^2)/12=3.6(0.10^2+0.10^2)/12=0.00600.
\end{aligned}
$$

单位为 $\mathrm{kg\,m^2}$。绕长轴 $z_B$ 的质量分布离轴最近，故 $I_z$ 最小。这是均匀长方体的标称值，实际装配后的惯量需要另行测定。

## 2. 四元数与姿态

### 2.1 Hamilton 积与旋转方向

写 $q_{IB}=[w,u^T]^T=[q_w,q_x,q_y,q_z]^T$，$w^2+u^Tu=1$。下文用有序对表示标量和向量部。

$$
(w,u)\otimes(s,v)=(ws-u^Tv,\;wv+su+u\times v).
$$

共轭 $q^*=(w,-u)$，故 $q\otimes q^*=(\|q\|^2,0)$，非零四元数的逆为 $q^*/\|q\|^2$。单位四元数的逆等于共轭。零四元数无法表示姿态。一般乘积保留模长，尤其不能对角速度纯四元数强制归一化。

将 $v_B$ 嵌入纯四元数并展开两次乘法，利用 $u\times(u\times v)=u(u^Tv)-\|u\|^2v$ 得

$$
(0,v_I)=q\otimes(0,v_B)\otimes q^*,\qquad
v_I=R_{IB}v_B,\quad R_{IB}=I_3+2w[u]_\times+2[u]_\times^2.
$$

共轭作用保向量模长，故 $R^TR=I_3$。单位四元数空间连通，行列式连续且只能为 $\pm1$，从恒等姿态知其恒为 $+1$。由乘法结合律及 $(q_1\otimes q_2)^*=q_2^*\otimes q_1^*$，嵌套两次旋转即得 $R(q_1\otimes q_2)=R(q_1)R(q_2)$。先施加右侧旋转。叉积反对称使乘法通常不可交换。

### 2.2 指数映射、误差角与欧拉角

对旋转向量 $\phi$，令 $\alpha=\|\phi\|$，定义

$$
\mathcal Q(\phi)=\left(\cos(\alpha/2),\frac{\sin(\alpha/2)}{\alpha}\phi\right),
\quad R(\mathcal Q(\phi))=\exp([\phi]_\times).
$$

后式由代入旋转矩阵并用倍角公式得到。零角处系数取极限 $1/2$。由于 $q$ 与 $-q$ 对应同一旋转，计算 $\delta q=\hat q^{-1}\otimes q_{\rm true}$ 后选取标量非负的代表元。主误差角

$$
\theta_e=2\operatorname{atan2}(\|\delta q_v\|,|\delta q_w|)\in[0,\pi]
$$

在小角时仍利用向量部的一阶信息，避免仅对接近 1 的标量取反余弦。恰好半周时两种轴向等价。

欧拉角输入顺序为滚转、俯仰、偏航 $(r,p,y)$，均为弧度，合成为 $R_z(y)R_y(p)R_x(r)$。按从 1 开始的矩阵下标，取

$$
p=\operatorname{atan2}(-R_{31},\sqrt{R_{11}^2+R_{21}^2}),\quad
r=\operatorname{atan2}(R_{32},R_{33}),\quad
y=\operatorname{atan2}(R_{21},R_{11}).
$$

在 $p=\pm\pi/2$ 时滚转与偏航耦合，约定 $r=0$，$y=\operatorname{atan2}(-R_{12},R_{22})$。此时往返测试比较旋转矩阵。

## 3. 经典四阶 Runge–Kutta 法

对 $\dot x=f(t,x)$，以 $h$ 为步长，

$$
\begin{aligned}
k_1&=f(t,x),& k_2&=f(t+h/2,x+hk_1/2),\\
k_3&=f(t+h/2,x+hk_2/2),& k_4&=f(t+h,x+hk_3),\\
x_{n+1}&=x_n+h(k_1+2k_2+2k_3+k_4)/6.
\end{aligned}
$$

对线性常系数系统，单步递推多项式为 $1+z+z^2/2+z^3/6+z^4/24$，其中 $z=hA$，常数项理解为单位阵。与矩阵指数相比首个缺项为五次项。固定终点下约有 $T/h$ 步，在稳定且光滑的条件下局部 $O(h^5)$ 误差累积为全局 $O(h^4)$。四元数只在完整步结束后归一化。单位球面附近投影光滑并保持精确解，因此不降低局部精度。

### 三个独立解析基准

1. 指数衰减 $\dot x=-\lambda x$，精确解 $x_0 e^{-\lambda t}$。取绝对误差。
2. 简谐振子 $\dot x=v,\ \dot v=-\nu^2 x$。由初值 $(A,0)$ 得 $(A\cos\nu t,-A\nu\sin\nu t)$。按配置的数值单位取两分量误差的欧氏范数。
3. 设 $\omega$ 为本体相对惯性系的角速度，以本体系分量表示。由 $R(t+dt)=R(t)\exp([\omega]_\times dt)$ 和乘法同态，得 $\dot q=q\otimes(0,\omega)/2$。常值时 $q(t)=q_0\otimes\mathcal Q(\omega t)$。以非恒等初姿态检验乘法方向，取主误差角为误差，另逐步检查 $|\|q\|-1|$。

在同一终点 $T$ 计算 $E_i$，令 $X_i=\ln h_i,\ Y_i=\ln E_i$。对 $E\approx Ch^p$ 作最小二乘拟合，

$$
p=\frac{\sum_i(X_i-\bar X)(Y_i-\bar Y)}{\sum_i(X_i-\bar X)^2},
\qquad \ln C=\bar Y-p\bar X.
$$

以 $3.8\le p\le4.2$ 验收。过大的步长可能尚未进入渐近区，过小的步长可能受舍入误差主导。脚本保留全部配置步长，图和[数据文件](../outputs/metrics/stage1_rk4_convergence.json)来自同一次计算。

## 4. 后续 MEKF 的右乘误差推导

本节仅约定后续乘法扩展卡尔曼滤波器的数学模型，不包含滤波器实现或滤波性能验证。下文 $R=R_{\rm true}$，帽号表示名义估计，$\mathrm{Exp}(a)=\exp([a]_\times)$，$\mathrm{Log}$ 为其局部逆映射到旋转向量。

### 4.1 误差定义、连续传播与噪声输入

$$
q_{\rm true}=\hat q\otimes\delta q,\quad
\delta q=\mathcal Q(\delta\theta)\simeq(1,\delta\theta/2),\quad
D=\hat R^TR=\mathrm{Exp}(\delta\theta),\quad
R\simeq\hat R(I_3+[\delta\theta]_\times).
$$

因此 $\delta\theta$ 在名义本体系切空间表示。设 $\delta b=b_{\rm true}-\hat b$，状态与噪声的排列固定为

$$
\delta x=\begin{bmatrix}\delta\theta\\\delta b\end{bmatrix},
\qquad w=\begin{bmatrix}n_g\\n_b\end{bmatrix}.
$$

取 $\omega_m=\omega+b_{\rm true}+n_g$，$\dot b_{\rm true}=n_b$。两次更新间 $\dot{\hat b}=0$，$\hat\omega=\omega_m-\hat b$，于是 $\omega=\hat\omega-\delta b-n_g$。由 $\dot R=R[\omega]_\times$ 及其名义形式得

$$
\dot D=-[\hat\omega]_\times D+D[\omega]_\times.
$$

代入 $D\simeq I_3+[\delta\theta]_\times$，忽略误差与噪声或其他误差的乘积，得到

$$
[\dot{\delta\theta}]_\times=
[\delta\theta]_\times[\hat\omega]_\times-
[\hat\omega]_\times[\delta\theta]_\times-[\delta b+n_g]_\times.
$$

利用叉乘矩阵的交换子恒等式 $[a]_\times[b]_\times-[b]_\times[a]_\times=[a\times b]_\times$，可得

$$
\dot{\delta\theta}=-[\hat\omega]_\times\delta\theta-\delta b-n_g,\quad
\dot{\delta b}=n_b,\qquad
\dot{\delta x}=F\delta x+Gw,
$$

$$
F=\begin{bmatrix}-[\hat\omega]_\times&-I_3\\0&0\end{bmatrix},
\qquad
G=\begin{bmatrix}-I_3&0\\0&I_3\end{bmatrix}.
$$

两个矩阵均为 $6\times6$。陀螺白噪声项为负，源于从测量值反求真角速度。零偏驱动噪声直接进入真零偏导数，故为正。

### 4.2 状态转移与离散过程噪声

设两类噪声相互独立、均值为零，满足
$\mathbb E[w(t)w(s)^T]=Q_c\delta(t-s)$，$Q_c=\operatorname{diag}(S_g,S_b)$。其中 $\delta(t-s)$ 是狄拉克函数，$S_g,S_b$ 是连续时间噪声强度矩阵，不能直接用离散样本方差替换。

在长度 $\Delta$ 的区间冻结 $F,G,Q_c$。令 $\Phi(u)=e^{Fu}$，用常数变易法得

$$
\delta x_{k+1}=\Phi(\Delta)\delta x_k+
\int_0^\Delta\Phi(\Delta-s)G w(t_k+s)\,ds.
$$

积分项与初态独立。将该项乘以自身转置并取期望，白噪声的狄拉克函数将二重积分化为单重积分。换元 $u=\Delta-s$ 后，

$$
Q_d=\int_0^\Delta\Phi(u)GQ_cG^T\Phi(u)^Tdu,\quad
P_{k+1}^-=\Phi(\Delta)P_k^+\Phi(\Delta)^T+Q_d.
$$

令 $U(u)=\exp(-[\hat\omega]_\times u)$，$V(u)=\int_0^u U(s)ds$。由 $\dot\Phi=F\Phi,\ \Phi(0)=I_6$ 得

$$
\Phi(u)=\begin{bmatrix}U(u)&-V(u)\\0&I_3\end{bmatrix},\quad
Q_d=\int_0^\Delta
\begin{bmatrix}
US_gU^T+VS_bV^T&-VS_b\\
-S_bV^T&S_b
\end{bmatrix}du.
$$

一般常角速度下，可用分块矩阵指数求精确离散值。设 $L=GQ_cG^T$，

$$
\exp\left(\Delta\begin{bmatrix}F&L\\0&-F^T\end{bmatrix}\right)
=\begin{bmatrix}\Phi(\Delta)&B\\0&\Phi(\Delta)^{-T}\end{bmatrix}.
$$

右上块满足 $\dot B=FB+Le^{-F^T t}, B(0)=0$。将其积分解右乘 $\Phi(\Delta)^T$，即得 $Q_d=B\Phi(\Delta)^T$。若区间内角速度变化明显，应改用时变状态转移或细分区间。

当 $\hat\omega=0$，$U=I_3,\ V=uI_3$，逐项积分得到精确极限

$$
Q_d=\begin{bmatrix}
S_g\Delta+S_b\Delta^3/3&-S_b\Delta^2/2\\
-S_b\Delta^2/2&S_b\Delta
\end{bmatrix}.
$$

负交叉项来自零偏误差对角误差的负向积分。只保留 $L\Delta$ 会丢失该耦合。

### 4.3 方向观测与残差符号

已知惯性参考向量 $r_I$，设本体系测量 $z_B=R^Tr_I+v$，名义预测 $\hat z=\hat R^Tr_I$。固定残差为测量减预测，

$$
\begin{aligned}
z_B&=D^T\hat z+v\simeq(I_3-[\delta\theta]_\times)\hat z+v,\\
z_B-\hat z&=-\delta\theta\times\hat z+v
=[\hat z]_\times\delta\theta+v,\\
H&=\begin{bmatrix}[\hat z]_\times&0_{3\times3}\end{bmatrix}.
\end{aligned}
$$

此处为正号。单个方向的叉乘矩阵秩为 2，绕该方向的微小旋转不可见。多个方向可按行堆叠。若采用归一化观测，可用单位预测方向的切平面正交基 $T$ 将残差及 $H$ 左乘 $T^T$，相应噪声协方差也需投影。

### 4.4 右乘注入与协方差重置

令 $N$ 为观测噪声协方差，$e=z_B-\hat z$，误差先验均值为零。定义

$$
K=P^-H^T(HP^-H^T+N)^{-1},\quad
\begin{bmatrix}a\\d\end{bmatrix}=Ke,\quad
P_c=(I_6-KH)P^-(I_6-KH)^T+KNK^T.
$$

$P_c$ 在旧误差坐标下描述更新后的不确定性。将估计的误差注入名义状态，

$$
\hat q^+=\operatorname{normalize}(\hat q^-\otimes\mathcal Q(a)),\quad
\hat b^+=\hat b^-+d.
$$

真实姿态保持不变，所以 $\delta q^+=\mathcal Q(a)^{-1}\otimes\delta q^-$，$\delta b^+=\delta b^--d$。写 $\delta\theta^-=a+\epsilon$，则

$$
\delta\theta^+=\mathrm{Log}\left(\mathrm{Exp}(-a)\mathrm{Exp}(a+\epsilon)\right)
=J_r(a)\epsilon+O(\|\epsilon\|^2).
$$

由矩阵指数的一阶变分，左乘 $\mathrm{Exp}(-a)$ 后得
$[J_r(a)\epsilon]_\times=\int_0^1\mathrm{Exp}(-sa)[\epsilon]_\times\mathrm{Exp}(sa)\,ds$。
利用旋转对叉乘的保形性，$J_r(a)=\int_0^1\mathrm{Exp}(-sa)\,ds$。令 $A=[a]_\times,\ \alpha=\|a\|$，将 Rodrigues 公式逐项积分，

$$
J_r(a)=I_3-\frac{1-\cos\alpha}{\alpha^2}A+
\frac{\alpha-\sin\alpha}{\alpha^3}A^2
\simeq I_3-\tfrac12 A.
$$

零角取连续极限 $I_3$。零偏按加法更新，重置导数为单位阵，故

$$
\Gamma=\operatorname{diag}(J_r(a),I_3),\quad
P^+=\Gamma P_c\Gamma^T,\qquad
\widehat{\delta x}^{\, +}=0.
$$

重置清零的是误差估计均值，协方差仍需保留并转换到新切空间。右乘注入、观测正号和重置的一阶负号均由同一个误差定义导出。
