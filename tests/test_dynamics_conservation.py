from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from scripts.stage2_dynamics_validation import ROOT, trajectory, axis_errors


@pytest.fixture(scope="module")
def cfg():
    return load_config(ROOT / "configs/nominal_3u.yaml")


@pytest.mark.parametrize("exchange", [False, True])
def test_inertial_conservation(cfg, exchange):
    stats, arrays = trajectory(cfg, exchange)
    limit = cfg["stage2"]["drift_limit"]
    scale = np.linalg.norm(stats["initial_H_I_n_m_s"])
    assert max(stats["max_abs_component_drift_n_m_s"]) < scale * limit
    assert stats["max_relative_norm_drift"] < limit
    assert stats["max_relative_vector_drift"] < limit
    assert stats["max_quaternion_norm_error"] < cfg["convergence"]["tolerance"]
    assert np.all(np.ptp(arrays["omega"], axis=0) > 0)
    if not exchange:
        assert stats["max_relative_energy_drift"] < limit
        assert not arrays["wheel"].any()
    else:
        h = arrays["wheel"]
        bound = cfg["reaction_wheel"]["max_momentum_n_m_s"]
        assert np.max(abs(h)) <= bound
        assert np.any(h[:, 0] == -bound) and np.any(h[:, 1] == bound)
        assert h[-1, 0] > 0 and h[-1, 1] < 0
        assert min(stats["blocked_samples_per_axis"][:2]) > 0


def test_constant_external_torque_on_each_axis(cfg):
    assert max(axis_errors(cfg)) < cfg["stage2"]["rate_tolerance_rad_s"]
