from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.actuators.reaction_wheel import ReactionWheel
from cubesat_adcs.config import load_config
from cubesat_adcs.dynamics.rigid_body import propagate
from cubesat_adcs.types import TrueState
from scripts.stage2_dynamics_validation import ROOT, step_response

CFG = load_config(ROOT / "configs/nominal_3u.yaml")
WHEEL = ReactionWheel(**CFG["reaction_wheel"])
MAX_H = WHEEL.max_momentum_n_m_s
MAX_T = WHEEL.max_torque_n_m


def test_reverse_and_clip():
    target = WHEEL.target(MAX_T * np.array([2., -3., 0.5]))
    np.testing.assert_allclose(target, MAX_T * np.array([-1., 1., -0.5]))


def test_step_response():
    assert step_response(CFG) / MAX_T < CFG["stage2"]["response_tolerance_fraction"]


def test_gate_both_signs_and_speed():
    h = MAX_H * np.array([1., -1., 0.5])
    raw = MAX_T * np.array([1., -1., 1.])
    out = WHEEL.output(h, raw)
    np.testing.assert_array_equal(out.saturated, [True, True, False])
    np.testing.assert_allclose(out.tau_w_actual, [0, 0, MAX_T])
    np.testing.assert_allclose(out.omega_w_rad_s * 30 / np.pi,
                               WHEEL.max_speed_rpm * h / MAX_H)
    np.testing.assert_allclose(WHEEL.output(h, -raw).tau_w_actual, -raw)
    with pytest.raises(ValueError):
        WHEEL.output(2*h, raw)


@pytest.mark.parametrize("sign", [-1., 1.])
def test_cross_limit_and_unload(sign):
    j = np.array(CFG["spacecraft"]["inertia_diag_kg_m2"])
    dt = CFG["stage2"]["step_s"]
    axis = np.array([sign, 0., 0.])
    h0 = (MAX_H - MAX_T * dt / 4) * axis
    state = TrueState(0., np.array([1., 0., 0., 0.]), np.zeros(3), h0)
    raw = MAX_T * axis
    state, out = propagate(state, dt, j, wheel=WHEEL, raw=raw, body_command=-raw)
    np.testing.assert_array_equal(state.h_w, MAX_H * axis)
    assert out.saturated[0] and out.tau_w_actual[0] == 0
    assert state.omega_b[0] * sign < 0
    state, out = propagate(state, dt, j, wheel=WHEEL, raw=out.tau_w_raw, body_command=raw)
    assert out.saturated[0]
    while state.t < 2 * WHEEL.first_order_time_const_s:
        state, out = propagate(state, dt, j, wheel=WHEEL, raw=out.tau_w_raw, body_command=raw)
        np.testing.assert_allclose(j * state.omega_b + state.h_w, h0, rtol=1e-13)
    assert out.tau_w_actual[0] * sign < 0
    assert abs(state.h_w[0]) < MAX_H
