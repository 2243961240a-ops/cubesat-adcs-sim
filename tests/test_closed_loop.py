from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.estimators.mekf import MEKF
from cubesat_adcs.sim.simulator import Simulator
from scripts.stage5_exp2_pd_vs_lqr import fairness, summarize
from scripts.experiment_cache import cached_trace

ROOT = Path(__file__).resolve().parents[1]


def test_multirate_and_first_epoch(monkeypatch):
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    cfg["stage5"]["duration_s"] = 1.
    calls = []
    original = MEKF.update

    def record(filter_, *obs):
        calls.append(filter_.ticks)
        original(filter_, *obs)

    monkeypatch.setattr(MEKF, "update", record)
    data = Simulator(cfg, PDController(cfg)).run()
    assert calls == [5, 10]
    assert len(data["estimation"]) == 11 and len(data["t"]) == 21
    u = data["command"][:-1]
    np.testing.assert_array_equal(u[::2], u[1::2])
    assert not np.allclose(u[0], u[2])
    assert np.dot(u[0], data["actual"][1]) > 0


@pytest.mark.parametrize("cls", [PDController, LQRController])
@pytest.mark.slow
def test_closed_loop_settles(cls):
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    data = cached_trace(cfg, cls(cfg), {})
    c = cfg["stage5"]
    steady = data["t"] >= c["duration_s"] - c["steady_window_s"]
    assert np.max(data["angle"][steady]) < c["settling_fraction"]*data["angle"][0]
    assert np.max(abs(data["rpm"])) <= cfg["reaction_wheel"]["max_speed_rpm"]
    assert np.max(abs(data["actual"])) <= cfg["reaction_wheel"]["max_torque_n_m"]


def test_reentry_and_peak_fairness():
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    dt = cfg["simulation"]["dt_sim_s"]
    a = np.deg2rad([90., 1., 0.5, 3., 1., 0.8])
    u = np.zeros((len(a), 3))
    u[1] = [3e-4, 4e-4, 0.]
    tr = dict(t=np.arange(len(a))*dt, angle=a, actual=u, command=u,
              gate=np.zeros_like(u, dtype=bool), rpm=np.zeros_like(u), estimation=a[::2])
    m = summarize(cfg, tr)
    assert m["first_entry_s"] == pytest.approx(dt)
    assert m["settling_time_s"] == pytest.approx(4*dt)
    assert m["overshoot_deg"] == pytest.approx(2.5)
    assert m["peak_actual_n_m"] == pytest.approx(5e-4)
    assert fairness(cfg, {"pd": tr, "lqr": tr})["relative_gap"] == 0
    with pytest.raises(ValueError, match="超限"):
        fairness(cfg, {"pd": tr, "lqr": dict(tr, actual=2*u)})
