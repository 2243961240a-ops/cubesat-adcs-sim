from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController, equivalent_tuning
from cubesat_adcs.math_utils.quaternion import error_angle, exp_map
from cubesat_adcs.sim.simulator import Simulator
from cubesat_adcs.types import EstimatorState, TrueState
from scripts.exp7_fair_tuning import COST, max_attitude_angle_deg, nondominated


@pytest.fixture
def cfg():
    return load_config(Path(__file__).resolve().parents[1]/"configs/nominal_3u.yaml")


def test_scalar_and_axes(cfg):
    scalar = PDController(cfg)
    c = cfg["stage5"]["pd"]
    for key in ("wn_rad_s", "zeta"):
        c[key] = [c[key]]*3
        axes = PDController(cfg)
        np.testing.assert_array_equal(axes.kp, scalar.kp)
        np.testing.assert_array_equal(axes.kd, scalar.kd)


@pytest.mark.parametrize("key", ["wn_rad_s", "zeta"])
@pytest.mark.parametrize("bad", [0, [-1, 1, 1], [1, 2], [[1], [2], [3]], np.nan, [1, 2, np.inf]])
def test_invalid_axes(cfg, key, bad):
    cfg["stage5"]["pd"][key] = bad
    with pytest.raises(ValueError):
        PDController(cfg)


def test_equivalent_feedback(cfg):
    lqr = LQRController(cfg)
    j = np.array(cfg["spacecraft"]["inertia_diag_kg_m2"])
    wn, zeta = equivalent_tuning(j, lqr.k)
    cfg["stage5"]["pd"].update(wn_rad_s=wn, zeta=zeta)
    pd = PDController(cfg)
    np.testing.assert_allclose(np.diag(pd.kp), 2*lqr.k[:, :3], atol=1e-17, rtol=1e-15)
    np.testing.assert_allclose(np.diag(pd.kd), lqr.k[:, 3:], atol=1e-17, rtol=1e-15)
    rng = np.random.default_rng(7)
    for _ in range(32):
        q, target = rng.normal(size=(2, 4))
        rate = rng.normal(size=3)
        state = EstimatorState(0., q, rate, np.zeros(3), np.eye(6))
        expected = lqr.compute(state, target)
        for state.q_ib_hat in (q, -q):
            np.testing.assert_allclose(pd.compute(state, target), expected, atol=1e-17, rtol=1e-15)
    with pytest.raises(TypeError):
        pd.compute(TrueState(0., q, rate, np.zeros(3)), target)
    coupled = lqr.k.copy()
    coupled[0, 1] = coupled[0, 0]
    with pytest.raises(ValueError):
        equivalent_tuning(j, coupled)


def test_true_quaternion_log(cfg):
    target = exp_map([0.1, -0.3, 0.2])
    dt = cfg["simulation"]["dt_sim_s"]
    case = dict(duration_s=10*dt, target_q_ib=target)
    trace = Simulator(cfg, PDController(cfg), case).run()
    q = trace["q_ib"]
    assert q.shape == (11, 4)
    assert not q.flags.writeable
    np.testing.assert_allclose(np.linalg.norm(q, axis=1), 1., rtol=0, atol=1e-14)
    np.testing.assert_allclose([error_angle(v, target) for v in q], trace["angle"], atol=1e-14)


def test_quaternion_gap():
    x, y = exp_map([np.pi/2, 0., 0.]), exp_map([0., np.pi/2, 0.])
    assert max_attitude_angle_deg([x, y], [-x, -y]) == pytest.approx(0., abs=1e-12)
    # 绕两条正交轴各转 90°，相对转角为 120°。
    assert max_attitude_angle_deg([x, x], [x, -y]) == pytest.approx(120.)
    with pytest.raises(ValueError):
        max_attitude_angle_deg([x], [x, y])


def test_sample_nondominance():
    # 同时间取低代价，同代价取更快，两个目标均相同则保留所有并列参数。
    pairs = [(3, 1), (1, 4), (1, 3), (2, 2), (3, 2), (2, 2), (4, 5), (None, 0)]
    rows = [{"index": i, "settling_time_s": t, COST: c} for i, (t, c) in enumerate(pairs)]
    assert nondominated([]) == []
    assert nondominated(rows[:1]) == rows[:1]
    assert [v["index"] for v in nondominated(rows)] == [2, 3, 5, 0]
