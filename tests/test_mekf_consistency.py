from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.estimators import mekf
from cubesat_adcs.math_utils.quaternion import exp_map, to_matrix, error_angle
from cubesat_adcs.sensors.gyro import Gyro
from cubesat_adcs.sensors.magnetometer import Magnetometer
from cubesat_adcs.sensors.sun_sensor import SunSensor
from cubesat_adcs.types import EstimatorState

CFG = load_config(Path(__file__).resolve().parents[1] / "configs/nominal_3u.yaml")
C = CFG["stage4"]["synthetic"]
S = CFG["sensors"]
DT = S["gyro"]["dt_s"]
BIAS = np.deg2rad(C["fixed_bias_deg_s"])
SUN = np.array(CFG["orbit"]["sun_i"])
MAG = mekf.unit(C["magnetic_i"])


def test_discrete_noise_and_cross_sign():
    v = np.deg2rad(S["gyro"]["arw_deg_sqrt_hr"])/60
    u = S["gyro"]["rrw_rad_s_3_2"]
    phi, qd = mekf.discretize(np.zeros(3), DT, v, u)
    expected = [[v*v*DT + u*u*DT**3/3, -u*u*DT**2/2],
                [-u*u*DT**2/2, u*u*DT]]
    np.testing.assert_allclose(qd, np.kron(expected, np.eye(3)), rtol=1e-12, atol=0)
    np.testing.assert_allclose(phi, np.kron([[1., -DT], [0., 1.]], np.eye(3)))


def test_observation_and_reset_differentials():
    a = np.deg2rad(C["initial_error_deg"]) * mekf.unit(C["error_axis"])
    h = np.cbrt(np.finfo(float).eps)
    for e in np.eye(3):
        obs = (to_matrix(exp_map(h*e)).T - to_matrix(exp_map(-h*e)).T) @ MAG / (2*h)
        np.testing.assert_allclose(obs, mekf.observation_jacobian(MAG)[:, :3] @ e, atol=1e-10)
        plus = mekf.attitude_error(exp_map(a+h*e), exp_map(a))
        minus = mekf.attitude_error(exp_map(a-h*e), exp_map(a))
        np.testing.assert_allclose((plus-minus)/(2*h), mekf.right_jacobian(a) @ e, atol=1e-10)


@pytest.fixture(scope="module")
def stream():
    # 解析常角速率和固定零偏，不调用动力学或飞轮。
    # 沿用第三阶段各自独立的测量流，只关闭真值零偏游走。
    sensor = Gyro(dict(S["gyro"], rrw_rad_s_3_2=0., initial_bias_deg_s=C["fixed_bias_deg_s"]))
    solar = SunSensor(S["sun_sensor"])
    magnetic = Magnetometer(S["magnetometer"])
    rate = np.deg2rad(C["omega_deg_s"])
    stride = round(S["sun_sensor"]["dt_s"]/DT)
    rows = []
    for i in range(1, round(C["duration_s"]/DT)+1):
        q = exp_map(rate * (i*DT))
        gyro, _ = sensor.sample(rate)
        vectors = None
        if i % stride == 0:
            r = to_matrix(q)
            sun = solar.sample(r.T@SUN, True)
            _, mag = magnetic.sample(r.T@MAG)
            vectors = (SUN, sun, MAG, mag)
        rows.append((q, gyro, vectors))
    return rows


def check_covariance(p):
    np.testing.assert_array_equal(p, p.T)
    assert np.all(np.isfinite(p))
    np.linalg.cholesky(p)


def replay(stream):
    initial = exp_map(np.deg2rad(C["initial_error_deg"])*mekf.unit(C["error_axis"]))
    f = mekf.MEKF(initial, CFG)
    assert np.rad2deg(error_angle(exp_map(np.zeros(3)), f.q)) == pytest.approx(15.)
    check_covariance(f.p)
    errors, std = [], []
    for truth, gyro, vectors in stream:
        f.predict(gyro)
        check_covariance(f.p)
        if vectors:
            for ref, z, sigma in ((SUN, vectors[1], f.sun_std), (MAG, vectors[3], f.mag_std)):
                f.update_vector(ref, z, sigma)
                check_covariance(f.p)
        state = f.state()
        assert isinstance(state, EstimatorState)
        assert abs(np.linalg.norm(state.q_ib_hat)-1) < 1e-14
        errors.append(np.r_[mekf.attitude_error(truth, state.q_ib_hat), BIAS-state.bias_g_hat])
        std.append(np.sqrt(np.diag(state.cov)))
    return np.rad2deg(errors), np.rad2deg(std)


def test_synthetic_convergence_and_envelope(stream):
    errors, std = replay(stream)
    angle = np.linalg.norm(errors[:, :3], axis=1)
    start = round(C["convergence_deadline_s"]/DT)-1
    n = round(C["steady_window_s"]/DT)
    peak = abs(errors[-n:]).max(axis=0)
    ratio = np.max(abs(errors[-n:])/std[-n:], axis=0)
    print("截止后最大角误差、稳态各轴峰值与最大标准化误差", max(angle[start:]), peak, ratio)
    assert max(angle[start:]) < C["attitude_limit_deg"]
    assert max(peak[3:]) < C["bias_limit_deg_s"]
    assert np.all(ratio <= 3)


def test_negative_observation_sign_fails(stream, monkeypatch):
    correct = mekf.observation_jacobian
    monkeypatch.setattr(mekf, "observation_jacobian", lambda z: -correct(z))
    errors, _ = replay(stream)
    n = round(C["steady_window_s"]/DT)
    median = np.median(np.linalg.norm(errors[-n:, :3], axis=1))
    print("反号稳态角误差中位数", median)
    assert median > C["initial_error_deg"]


@pytest.mark.parametrize("visible", [True, False])
def test_sequential_update_and_missing_sun(visible):
    start = exp_map(np.array([0.03, 0.04, -0.02]))
    a, b = mekf.MEKF(start, CFG), mekf.MEKF(start, CFG)
    rate = np.deg2rad(C["omega_deg_s"]) + BIAS
    a.predict(rate)
    b.predict(rate)
    a.update(SUN, SUN if visible else None, MAG, MAG)
    if visible:
        b.update_vector(SUN, SUN, b.sun_std)
    b.update_vector(MAG, MAG, b.mag_std)
    np.testing.assert_array_equal(a.q, b.q)
    np.testing.assert_array_equal(a.p, b.p)
    np.testing.assert_array_equal(a.state().omega_b_hat, rate-b.bias)
    assert a.state().t == DT
    check_covariance(a.p)
