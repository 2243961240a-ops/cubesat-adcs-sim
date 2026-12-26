from __future__ import annotations

import ast
import inspect
from pathlib import Path
from typing import get_type_hints

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.estimators.mekf import MEKF
from cubesat_adcs.sim.simulator import Simulator
from cubesat_adcs.types import EstimatorState, TrueState

ROOT = Path(__file__).resolve().parents[1]
CONTROLLERS = (PDController, LQRController)


def test_no_truth_reference_in_controllers():
    for path in (ROOT/"src/cubesat_adcs/controllers").rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                assert all(alias.name != "*" for alias in node.names)
            for _, field in ast.iter_fields(node):
                if isinstance(field, str):
                    assert "TrueState" not in field, path


@pytest.mark.parametrize("cls", CONTROLLERS)
def test_signature_and_rejection(cls):
    sig = inspect.signature(cls.compute)
    assert list(sig.parameters) == ["self", "est_state", "target_q_ib"]
    assert get_type_hints(cls.compute)["est_state"] is EstimatorState
    q = np.array([1., 0., 0., 0.])
    state = TrueState(0., q, np.zeros(3), np.zeros(3))
    with pytest.raises(TypeError):
        cls(load_config(ROOT/"configs/nominal_3u.yaml")).compute(state, q)


@pytest.mark.parametrize("cls", CONTROLLERS)
def test_spy_estimator_identity_and_truth_isolation(cls, monkeypatch):
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    c = cfg["stage5"]
    c["duration_s"] = 1.
    original = MEKF.state
    snapshots, commands = [], []

    def record(filter_):
        state = original(filter_)
        snapshots.append(state)
        return state

    class Spy:
        def compute(self, est_state, target_q_ib):
            assert isinstance(est_state, EstimatorState)
            assert est_state is snapshots[-1]
            result = controller.compute(est_state, target_q_ib)
            commands.append(result.copy())
            return result

    controller = cls(cfg)
    monkeypatch.setattr(MEKF, "state", record)
    first = Simulator(cfg, Spy()).run()
    assert len(commands) == round(c["duration_s"]/c["control_dt_s"])
    assert len(snapshots) == len(commands)+1
    expected = np.array(commands)
    saved = iter(snapshots.copy())
    commands.clear()
    snapshots.clear()

    def replay(filter_):
        state = next(saved)
        assert filter_.ticks == len(snapshots)
        snapshots.append(state)
        return state

    monkeypatch.setattr(MEKF, "state", replay)
    c["initial_euler_deg"] = [10., 20., -15.]
    c["initial_omega_deg_s"] = [1., -2., 3.]
    other = Simulator(cfg, Spy()).run()
    assert not np.allclose(first["angle"], other["angle"])
    np.testing.assert_array_equal(expected, commands)
    np.testing.assert_array_equal(first["command"], other["command"])
