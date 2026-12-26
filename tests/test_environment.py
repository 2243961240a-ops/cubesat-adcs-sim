from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.environment.orbit import position_i, sun_valid, period_s
from cubesat_adcs.environment.magnetic import dipole_axis, field_i
from cubesat_adcs.environment.disturbances import torques_b
from cubesat_adcs.math_utils.quaternion import to_matrix, exp_map
from cubesat_adcs.config import load_config
from scripts.stage3_env_sensors_triad import ROOT

CFG = load_config(ROOT / "configs/nominal_3u.yaml")
O, M = CFG["orbit"], CFG["magnetic"]
R = O["earth_radius_m"] + O["altitude_m"]
T = period_s(O)


def test_orbit_and_eclipse():
    dt = CFG["simulation"]["dt_sim_s"]
    t = np.r_[np.arange(0., T, dt), T]
    r = position_i(t, O)
    assert T == pytest.approx(5677, abs=0.5)
    np.testing.assert_allclose(np.linalg.norm(r, axis=1), R, rtol=1e-14)
    np.testing.assert_allclose(r[-1], r[0], atol=1e-7)
    q = position_i(T/4, O)
    assert np.rad2deg(np.arctan2(q[2], q[1])) == pytest.approx(97.4)
    shadow = ~sun_valid(r, O)
    expected = np.arcsin(O["earth_radius_m"]/R)/np.pi
    assert abs(np.diff(t)[shadow[:-1]].sum() - T*expected) < dt


def test_cylinder_boundaries():
    assert sun_valid([R, 0, 0], O)
    assert not sun_valid([-R, 0, 0], O)
    assert sun_valid([-R, O["earth_radius_m"], 0], O)


def test_field_range_and_polarity():
    t = np.arange(0., T, CFG["sensors"]["magnetometer"]["dt_s"])
    strength = np.linalg.norm(field_i(t, position_i(t, O), M), axis=1)*1e6
    assert 24 < strength.min() < 25 and 48 < strength.max() < 49
    a = np.deg2rad(11.5)
    axis = np.array([np.sin(a), 0., -np.cos(a)])
    np.testing.assert_allclose(dipole_axis(0., M), axis)
    np.testing.assert_allclose(dipole_axis(np.pi/(2*M["earth_rate_rad_s"]), M),
                               [0., np.sin(a), -np.cos(a)], atol=1e-15)
    base = M["mu0_over_4pi"] * M["moment_a_m2"] / R**3
    for direction in [axis, -axis]:
        np.testing.assert_allclose(field_i(0., R*direction, M), 2*base*axis, atol=1e-19)
    np.testing.assert_allclose(field_i(0., [0., R, 0.], M), -base*axis, atol=1e-19)


def test_disturbances():
    rot = to_matrix(exp_map(CFG["stage3"]["fixed_rotvec_rad"]))
    r = position_i(0., O)
    b = field_i(0., r, M)
    d = CFG["disturbances"]
    values = torques_b(0., r, b, rot, CFG)
    n = rot.T @ r/R
    j = np.diag(CFG["spacecraft"]["inertia_diag_kg_m2"])
    np.testing.assert_allclose(values["gravity"], 3*O["mu_m3_s2"]/R**3*np.cross(n, j@n))
    np.testing.assert_allclose(values["residual"], np.cross(d["residual_a_m2"], rot.T@b))
    assert np.linalg.norm(values["periodic"]) == pytest.approx(d["periodic_amplitude_n_m"])
    np.testing.assert_allclose(torques_b(T/2, r, b, rot, CFG)["periodic"],
                               -values["periodic"], atol=1e-20)
    expected = values["gravity"] + values["residual"] + values["periodic"]
    for factor in (0., 5., 10.):
        np.testing.assert_allclose(torques_b(0., r, b, rot, CFG, factor)["total"],
                                   factor*expected)
