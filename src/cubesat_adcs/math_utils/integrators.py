from __future__ import annotations

from typing import Callable

import numpy as np


def rk4_step(rhs: Callable, t: float, state, h: float,
             project: Callable | None = None) -> np.ndarray:
    """经典四阶单步法。仅在完整步结束后调用可选的状态投影。"""
    y = np.asarray(state, dtype=float)
    k1 = np.asarray(rhs(t, y))
    k2 = np.asarray(rhs(t + h / 2, y + h * k1 / 2))
    k3 = np.asarray(rhs(t + h / 2, y + h * k2 / 2))
    k4 = np.asarray(rhs(t + h, y + h * k3))
    result = y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return result if project is None else project(result)
