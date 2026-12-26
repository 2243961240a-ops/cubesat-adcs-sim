from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.math_utils.quaternion import exp_map, multiply
from cubesat_adcs.types import EstimatorState

ROOT = Path(__file__).resolve().parents[1]
CFG = load_config(ROOT/"configs/nominal_3u.yaml")


def estimate(q):
    return EstimatorState(0., q, np.zeros(3), np.zeros(3), np.eye(6))


@pytest.mark.parametrize("cls", [PDController, LQRController])
def test_short_arc_and_nonidentity_target(cls):
    ctrl = cls(CFG)
    target = exp_map([0., 0.3, -0.2])
    q = multiply(target, exp_map([0.2, 0., 0.]))
    tau = ctrl.compute(estimate(q), target)
    assert tau[0] < 0
    np.testing.assert_allclose(tau[1:], 0., atol=1e-16)
    np.testing.assert_allclose(tau, ctrl.compute(estimate(-q), target))
    np.testing.assert_allclose(tau, ctrl.compute(estimate(q), -target))
    np.testing.assert_allclose(ctrl.compute(estimate(target), target), 0., atol=1e-16)


def test_pd_coefficients_and_half_turn():
    ctrl = PDController(CFG)
    j = np.array(CFG["spacecraft"]["inertia_diag_kg_m2"])
    np.testing.assert_allclose(ctrl.kp, 2*j*0.15**2)
    np.testing.assert_allclose(ctrl.kd, 2*j*0.707*0.15)
    np.testing.assert_allclose(ctrl.compute(estimate([0., 1., 0., 0.]), [1., 0., 0., 0.]),
                               [-ctrl.kp[0], 0., 0.])


def test_poles_and_bandwidth_guard():
    ctrl = LQRController(CFG)
    poles = np.linalg.eigvals(ctrl.closed)
    assert np.all(poles.real < 0)
    assert max(abs(poles)) < 1.
    assert max(ctrl.natural) < 1.
    bandwidth = 1/CFG["reaction_wheel"]["first_order_time_const_s"]
    assert max(abs(ctrl.pairs[2])) < bandwidth/6
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    c = cfg["stage5"]["lqr"]
    c["r_diag"] = c["initial_r_diag"]
    with pytest.raises(ValueError, match="带宽"):
        LQRController(cfg)
