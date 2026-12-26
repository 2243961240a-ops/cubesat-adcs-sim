from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.sensors.gyro import Gyro
from cubesat_adcs.sensors.magnetometer import Magnetometer
from cubesat_adcs.sensors.sun_sensor import SunSensor
from scripts.stage3_env_sensors_triad import ROOT

CFG = load_config(ROOT / "configs/nominal_3u.yaml")
S = CFG["sensors"]
N = CFG["stage3"]["statistics_samples"]


def test_gyro_statistics():
    c = S["gyro"]
    omega = np.broadcast_to([0.1, -0.2, 0.3], (N, 3))
    sensor = Gyro(c)
    y, b = sensor.sample(omega)
    np.testing.assert_allclose(b[0], np.deg2rad([0.05, -0.04, 0.06]))
    white = y - omega - b
    sigma = np.deg2rad(0.34)/np.sqrt(3600*c["dt_s"])
    assert np.all(abs(white.mean(axis=0)) < 5*sigma/np.sqrt(N))
    np.testing.assert_allclose(white.std(axis=0, ddof=1), sigma, rtol=0.02)
    diff = np.diff(np.vstack((b, sensor.bias)), axis=0)
    np.testing.assert_allclose(diff.var(axis=0, ddof=1), 1e-12*c["dt_s"], rtol=0.03, atol=0)


def test_gyro_seed_and_streaming():
    x = np.eye(3)
    one = Gyro(S["gyro"])
    batch = Gyro(S["gyro"]).sample(x)
    stream = list(zip(*(one.sample(v) for v in x)))
    np.testing.assert_array_equal(batch, stream)


def test_eclipse_no_measurement():
    sun = SunSensor(S["sun_sensor"])
    assert sun.sample(None, False) is None
    v = [0., 1., 0.]
    np.testing.assert_array_equal(sun.sample(v, True), SunSensor(S["sun_sensor"]).sample(v, True))


@pytest.mark.parametrize("kind,sigma", [("sun_sensor", 0.2), ("magnetometer", 1.)])
def test_direction_noise(kind, sigma):
    v = np.broadcast_to([0., 0., 1.], (N, 3))
    if kind == "sun_sensor":
        u = SunSensor(S[kind]).sample(v, True)
    else:
        field, u = Magnetometer(S[kind]).sample(v*35e-6)
        np.testing.assert_allclose(field, 35e-6*u)
        np.testing.assert_array_equal(u, Magnetometer(S[kind]).sample(v*35e-6)[1])
    np.testing.assert_allclose(np.linalg.norm(u, axis=1), 1., rtol=1e-14)
    tangent = np.rad2deg(np.arctan2(u[:, :2], u[:, 2:]))
    assert np.all(abs(tangent.mean(axis=0)) < 5*sigma/np.sqrt(N))
    np.testing.assert_allclose(tangent.std(axis=0, ddof=1), sigma, rtol=0.02)


def test_rates():
    assert CFG["stage2"]["step_s"] == 0.02
    assert CFG["simulation"]["dt_sim_s"] == 0.05
    assert [S[k]["dt_s"] for k in ("gyro", "magnetometer", "sun_sensor")] == [0.1, 0.5, 0.5]
