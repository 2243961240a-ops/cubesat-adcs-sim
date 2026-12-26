from __future__ import annotations

import numpy as np


def noisy_direction(vector_b, sigma_rad, rng):
    """将各向同性高斯噪声投影到切平面，再归一化。"""
    v = np.asarray(vector_b, dtype=float)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(length == 0) or not np.all(np.isfinite(length)):
        raise ValueError("测量方向须为有限非零向量")
    u = v / length
    noise = rng.standard_normal(u.shape) * sigma_rad
    perturbed = u + (noise - np.sum(noise*u, axis=-1, keepdims=True)*u)
    return perturbed / np.linalg.norm(perturbed, axis=-1, keepdims=True)


class SunSensor:
    def __init__(self, config):
        self.rng = np.random.default_rng(config["seed"])
        self.sigma = np.deg2rad(config["sigma_deg"])

    def sample(self, sun_b, sun_valid: bool):
        """地影时不产生测量，也不消耗随机样本。"""
        if not sun_valid:
            return None
        return noisy_direction(sun_b, self.sigma, self.rng)
