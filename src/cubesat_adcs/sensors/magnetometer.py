from __future__ import annotations

import numpy as np

from .sun_sensor import noisy_direction


class Magnetometer:
    def __init__(self, config):
        self.rng = np.random.default_rng(config["seed"])
        self.sigma = np.deg2rad(config["sigma_deg"])

    def sample(self, field_b):
        """仅建模方向误差，返回保留原幅值的磁场测量（T）与单位方向。"""
        direction = noisy_direction(field_b, self.sigma, self.rng)
        return np.linalg.norm(field_b, axis=-1, keepdims=True) * direction, direction
