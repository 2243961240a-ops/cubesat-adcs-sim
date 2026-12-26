from __future__ import annotations

import numpy as np


class Gyro:
    """每次读数使用当前零偏，随后更新零偏。批量与逐拍读取共享抽样顺序。"""

    def __init__(self, config):
        self.rng = np.random.default_rng(config["seed"])
        self.bias = np.deg2rad(config["initial_bias_deg_s"])
        self.white_std = np.deg2rad(config["arw_deg_sqrt_hr"]) / (60*np.sqrt(config["dt_s"]))
        self.walk_std = config["rrw_rad_s_3_2"] * np.sqrt(config["dt_s"])

    def sample(self, omega_b):
        """输入形状为 (3,) 或 (N,3)，返回读数和本次使用的零偏真值，单位 rad/s。"""
        omega = np.asarray(omega_b, dtype=float)
        if omega.ndim not in (1, 2) or omega.shape[-1] != 3:
            raise ValueError("角速度须为三维向量或三列数组")
        noise = self.rng.standard_normal((omega.size // 3, 2, 3))
        increments = self.walk_std * noise[:, 1]
        history = np.cumsum(np.vstack((self.bias, increments)), axis=0)
        self.bias = history[-1].copy()
        used = history[:-1].reshape(omega.shape)
        return omega + used + self.white_std * noise[:, 0].reshape(omega.shape), used
