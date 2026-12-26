from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.config import load_config
from cubesat_adcs.estimators.triad import triad
from cubesat_adcs.math_utils import quaternion as q
from scripts.stage3_env_sensors_triad import ROOT

CFG = load_config(ROOT / "configs/nominal_3u.yaml")
LIMIT = CFG["triad"]["min_angle_deg"]
SUN = np.array(CFG["orbit"]["sun_i"])
MAG = np.array([1., 2., -3.])*1e-5


def test_arbitrary_attitudes():
    rng = np.random.default_rng(CFG["sensors"]["sun_sensor"]["seed"])
    for truth in np.vstack((np.eye(4), rng.normal(size=(128, 4)))):
        r = q.to_matrix(truth)
        recovered = triad(SUN, MAG, r.T@SUN, r.T@MAG, LIMIT)
        assert q.error_angle(truth, recovered) < 32*np.finfo(float).eps
        assert np.linalg.norm(recovered) == pytest.approx(1.)
        np.testing.assert_allclose(q.to_matrix(recovered), r, atol=2e-15)


@pytest.mark.parametrize("bad", [None, [0, 0, 0], [np.nan, 1, 0]])
def test_invalid_vectors(bad):
    for i in range(4):
        args = [SUN, MAG, SUN, MAG]
        args[i] = bad
        assert triad(*args, LIMIT) is None


@pytest.mark.parametrize("angle", [0., 4.9, 175.1, 180.])
def test_collinear(angle):
    a = np.deg2rad(angle)
    v = [np.cos(a), np.sin(a), 0.]
    assert triad(SUN, v, SUN, MAG, LIMIT) is None
    assert triad(SUN, MAG, SUN, v, LIMIT) is None


def test_primary_direction_and_near_limit():
    a = np.deg2rad(LIMIT + 0.1)
    v = [np.cos(a), np.sin(a), 0.]
    result = triad(SUN, v, SUN, MAG, LIMIT)
    np.testing.assert_allclose(q.to_matrix(result)@SUN, SUN, atol=1e-15)
    with pytest.raises(ValueError):
        q.from_matrix(np.diag([-1, 1, 1]))
