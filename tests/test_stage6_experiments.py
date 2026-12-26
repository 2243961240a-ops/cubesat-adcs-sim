from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.sim.simulator import Simulator
from scripts.experiment_cache import cached_trace


CFG = load_config(Path(__file__).resolve().parents[1]/"configs/nominal_3u.yaml")
STAGE = CFG["stage6"]
LIMIT = CFG["reaction_wheel"]["max_momentum_n_m_s"]


def simulate(cls, params):
    return cached_trace(CFG, cls(CFG), {**STAGE["common"], **params})


@pytest.mark.parametrize("cls", [PDController, LQRController])
@pytest.mark.slow
def test_whole_eclipse_bounded(cls):
    c = STAGE["exp3"]
    d = simulate(cls, c)
    shadow = ~d["sun_valid"]
    assert np.count_nonzero(np.diff(shadow)) == 2
    assert d["t"][-1] == c["duration_s"]
    assert np.max(np.rad2deg(d["angle"][shadow])) < c["eclipse_peak_limit_deg"]
    assert d["sigma"].shape == d["estimation_xyz"].shape
    assert (d["sigma"] > 0).all()
    np.testing.assert_allclose(np.linalg.norm(d["estimation_xyz"], axis=1), d["estimation"])


@pytest.mark.parametrize("name,axes", [("scene_a", [0, 1]), ("scene_b", [0])])
@pytest.mark.slow
def test_saturation_and_ideal_control(name, axes):
    c = STAGE["exp4"]
    case = c[name]
    real = simulate(PDController, dict(case, ideal_wheel=False))
    ideal = simulate(PDController, dict(case, ideal_wheel=True))
    assert np.all(abs(real["h_w"]) <= LIMIT)
    assert np.all(np.max(abs(real["h_w"][:, axes]), axis=0) == LIMIT)
    assert real["gate"][:, axes].any(axis=0).all()
    assert not ideal["gate"].any()
    assert np.all(abs(ideal["h_w"][:, axes]).max(axis=0) > LIMIT)
    tail = ideal["t"] >= ideal["t"][-1]-c["steady_window_s"]
    rms = np.sqrt(np.mean(np.rad2deg(ideal["angle"][tail])**2))
    assert rms < np.sqrt(np.mean(np.rad2deg(real["angle"][tail])**2))
    if name == "scene_a":
        # 消旋和指向的时间尺度不同，主窗口按末段角速率验证消旋。
        rate = np.linalg.norm(ideal["omega"], axis=1)
        assert rate[tail].max() < c["detumble_rate_fraction"]*rate[0]
        extended = simulate(PDController, dict(case, ideal_wheel=True, duration_s=c["ideal_a_check_s"]))
        np.testing.assert_array_equal(extended["angle"][:len(ideal["t"])], ideal["angle"])
        assert not extended["gate"].any()
        final = extended["t"] >= extended["t"][-1]-c["steady_window_s"]
        assert np.rad2deg(extended["angle"][final]).max() < c["ideal_limit_deg"]
    else:
        assert rms < c["ideal_limit_deg"]
    np.testing.assert_allclose(ideal["rpm"], ideal["h_w"]*CFG["reaction_wheel"]["max_speed_rpm"]/LIMIT)


@pytest.mark.parametrize("cls", [PDController, LQRController])
@pytest.mark.slow
def test_unsaturated_monotonicity(cls):
    c = STAGE["exp5"]
    means, rms = [], []
    assert c["disturbance_multipliers"] == [1., 5., 10.]
    for factor in c["disturbance_multipliers"]:
        d = simulate(cls, dict(duration_s=c["duration_s"], disturbance_scale=factor))
        assert abs(d["h_w"]).max() < LIMIT
        assert not d["gate"].any()
        e = d["angle"][d["t"] >= c["steady_start_s"]]
        means.append(e.mean())
        rms.append(np.sqrt(np.mean(e**2)))
    assert np.all(np.diff(means) > 0)
    assert np.all(np.diff(rms) > 0)


def test_optional_scenario_does_not_change_defaults():
    cfg = load_config(Path(__file__).resolve().parents[1]/"configs/nominal_3u.yaml")
    cfg["stage5"]["duration_s"] = 1.
    a = Simulator(cfg, PDController(cfg)).run()
    b = Simulator(cfg, PDController(cfg), dict(ideal_wheel=True)).run()
    assert not a["gate"].any()
    for key in ("angle", "command", "actual", "rpm", "h_w"):
        np.testing.assert_allclose(a[key], b[key], atol=1e-14)
    assert "ideal_wheel" not in cfg["stage5"]
