from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.estimators.baselines import GyroOnly, static_triad
from cubesat_adcs.math_utils.quaternion import exp_map, multiply, error_angle


def test_raw_integration():
    start = exp_map([0.2, 0., 0.])
    g = GyroOnly(start, 0.1)
    for _ in range(10):
        q = g.predict([0., 0.1, 0.])
    assert error_angle(q, multiply(start, exp_map([0., 0.1, 0.]))) < 1e-14
    with pytest.raises(ValueError):
        GyroOnly(None, 0.1)


def test_static_missing_not_held():
    x, y, z = np.eye(3)
    assert static_triad(x, x, y, y, 5.) is not None
    assert static_triad(x, None, y, y, 5.) is None
    assert static_triad(x, x, y, x, 5.) is None
    assert static_triad(x, x, y, z, 5.) is not None
