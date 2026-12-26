from __future__ import annotations

import numpy as np
import pytest

from cubesat_adcs.math_utils import quaternion as q

A = np.array([1., 2., -3., 4.])
B = np.array([2., -1., 4., 3.])
C = np.array([-3., 1., 1., 2.])
ONE = np.array([1., 0., 0., 0.])


def close(a, b):
    np.testing.assert_allclose(a, b, atol=64*np.finfo(float).eps, rtol=0)


def test_normalize():
    close(q.normalize(A), A / np.linalg.norm(A))
    close(q.normalize(A * 1e250), q.normalize(A))
    with pytest.raises(ValueError):
        q.normalize(np.zeros(4))
    with pytest.raises(ValueError):
        q.inverse(np.zeros(4))


def test_hamilton_product():
    mul = q.multiply
    close(mul(A, mul(B, C)), mul(mul(A, B), C))
    assert not np.allclose(mul(A, B), mul(B, A))
    i, j, k = np.eye(4)[1:]
    close(mul(i, j), k)
    close(mul(j, i), -k)


def test_conjugate_inverse():
    close(q.conjugate(A), [1., -2., 3., -4.])
    close(q.multiply(A, q.inverse(A)), ONE)
    close(q.multiply(q.inverse(A), A), ONE)
    u = q.normalize(A)
    close(q.inverse(u), q.conjugate(u))


@pytest.mark.parametrize("a", [A, B, C, ONE])
def test_rotation(a):
    r = q.to_matrix(a)
    close(r.T @ r, np.eye(3))
    close(np.linalg.det(r), 1)
    close(q.to_matrix(q.multiply(a, B)), r @ q.to_matrix(B))
    close(q.to_matrix(-a), r)


def test_exp_and_direction():
    close(q.exp_map(np.zeros(3)), ONE)
    z = q.exp_map([0, 0, np.pi/2])
    close(z, np.array([1, 0, 0, 1])/np.sqrt(2))
    close(q.to_matrix(z) @ [1, 0, 0], [0, 1, 0])


@pytest.mark.parametrize("angle", [0., 1e-10, 0.5, np.pi])
def test_right_error(angle):
    dq = q.exp_map([angle, 0, 0])
    hat = q.normalize(A)
    true = q.multiply(hat, dq)
    close(q.error_angle(-true, hat), angle)
    close(q.to_matrix(q.right_error(true, hat)), q.to_matrix(dq))


@pytest.mark.parametrize("pitch", [-np.pi/2, -0.6, 0., 0.8, np.pi/2])
def test_euler(pitch):
    angles = [0.3, pitch, -1.2]
    u = q.from_euler(*angles)
    recovered = q.to_euler(u)
    if abs(pitch) < np.pi/2:
        close(recovered, angles)
    close(q.to_matrix(q.from_euler(*recovered)), q.to_matrix(u))
