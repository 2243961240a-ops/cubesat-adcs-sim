from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.math_utils.integrators import rk4_step
from scripts.stage1_rk4_convergence import ROOT, experiment


@pytest.fixture(scope="module")
def results():
    return experiment(load_config(ROOT / "configs/nominal_3u.yaml")["convergence"])


@pytest.mark.parametrize("name", ["decay", "oscillator", "quaternion"])
def test_convergence(results, name):
    c = results["settings"]
    rows = results["cases"][name]["samples"]
    h = np.array([r["step_s"] for r in rows])
    e = np.array([r["final_error"] for r in rows])
    assert np.all(np.diff(e[np.argsort(h)]) > 0)
    assert all(0 < r["final_error"] <= r["max_error"] for r in rows)
    x = np.log(h)
    p = (x - x.mean()) @ np.log(e) / np.sum((x - x.mean())**2)
    assert p == pytest.approx(results["cases"][name]["order"])
    low, high = c["order_range"]
    assert low <= p <= high


def test_every_quaternion_step(results):
    for row in results["cases"]["quaternion"]["samples"]:
        assert row["max_norm_error"] <= results["settings"]["tolerance"]
        assert row["max_error"] <= row["final_error"] + results["settings"]["tolerance"]


def test_time_dependent_rhs():
    # 三次多项式的积分可由经典四阶法精确给出。
    assert rk4_step(lambda t, y: t**3, 1., 0., 1.) == pytest.approx(15/4)
