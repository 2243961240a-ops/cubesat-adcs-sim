# 六组实验实测汇总

| 实验与来源 | 指标 | 实测结果 | 单位 |
|---|---|---|---|
| [Exp-1](stage4_exp1_estimation.json) | 共同有效时刻估计 RMSE | MEKF 0.14433，纯陀螺 23.0646，TRIAD 2.75982 | ° |
| [Exp-2](stage5_exp2_pd_vs_lqr.json) | 2% 调节时间 | PD 38.4，LQR 28.4 | s |
| [Exp-2](stage5_exp2_pd_vs_lqr.json) | 最大回升 | PD 2.64044，LQR 0.505578 | ° |
| [Exp-2](stage5_exp2_pd_vs_lqr.json) | 实际力矩平方积分 | PD 1.55289e-06，LQR 1.16339e-06 | N²·m²·s |
| [Exp-3](stage6_exp3_eclipse.json) | 地影指向 RMSE | PD 0.473974，LQR 0.4568 | ° |
| [Exp-3](stage6_exp3_eclipse.json) | 出影恢复时间 | PD 11，LQR 12.1 | s |
| [Exp-4](stage6_exp4_rw_saturation.json) | 场景 A 首次触顶 | 有限轮 4.9 | s |
| [Exp-4](stage6_exp4_rw_saturation.json) | 场景 A 触顶后指向 RMSE | 有限轮 99.6068，理想轮 14.3293 | ° |
| [Exp-4](stage6_exp4_rw_saturation.json) | 场景 B 首次触顶 | 有限轮 570 | s |
| [Exp-4](stage6_exp4_rw_saturation.json) | 场景 B 触顶后指向 RMSE | 有限轮 80.296，理想轮 1.05906 | ° |
| [Exp-5](stage6_exp5_disturbance.json) | 1× 稳态指向 RMSE | PD 0.178119，LQR 0.184234 | ° |
| [Exp-5](stage6_exp5_disturbance.json) | 5× 稳态指向 RMSE | PD 0.440496，LQR 0.451116 | ° |
| [Exp-5](stage6_exp5_disturbance.json) | 10× 稳态指向 RMSE | PD 0.815305，LQR 0.835065 | ° |
| [Exp-6](stage7_exp6_monte_carlo.json) | 惯量采样 | 有效 50，拒绝 8 | 组 |
| [Exp-6](stage7_exp6_monte_carlo.json) | 调节时间均值 | PD 38.307，LQR 31.924 | s |
| [Exp-6](stage7_exp6_monte_carlo.json) | 调节时间样本标准差 | PD 4.60392，LQR 6.29449 | s |
| [Exp-6](stage7_exp6_monte_carlo.json) | 调节时间最大值 | PD 43.55，LQR 48.8 | s |
| [Exp-6](stage7_exp6_monte_carlo.json) | 最大回升 P95 | PD 4.41852，LQR 0.686217 | ° |
| [Exp-6](stage7_exp6_monte_carlo.json) | 稳态指向 RMSE 的 P95 | PD 0.229357，LQR 0.242537 | ° |
| [Exp-6](stage7_exp6_monte_carlo.json) | 收敛成功率 | PD 100，LQR 100 | % |
