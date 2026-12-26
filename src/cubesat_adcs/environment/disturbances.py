from __future__ import annotations

import numpy as np

from .orbit import period_s


def torques_b(t, r_i, field_i, r_ib, cfg, scale=None, *, inertia=None):
    """按行存放向量，返回本体系各项与合力矩，单位为 N·m。"""
    d = cfg["disturbances"]
    factor = d["scale"] if scale is None else scale
    radius = np.linalg.norm(r_i, axis=-1, keepdims=True)
    n = np.einsum("...ji,...j->...i", r_ib, -np.asarray(r_i)/radius)
    b = np.einsum("...ji,...j->...i", r_ib, field_i)
    j = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"] if inertia is None else inertia)
    jn = j*n if j.ndim == 1 else np.einsum("ij,...j->...i", j, n)
    gravity = 3 * cfg["orbit"]["mu_m3_s2"] / radius**3 * np.cross(n, jn)
    residual = np.cross(d["residual_a_m2"], b)
    phase = 2*np.pi*np.asarray(t)/period_s(cfg["orbit"]) + np.deg2rad(d["phase_deg"])
    periodic = d["periodic_amplitude_n_m"] * np.stack(
        (np.cos(phase), np.sin(phase), np.zeros_like(phase)), axis=-1)
    return {"gravity": factor*gravity, "residual": factor*residual,
            "periodic": factor*periodic, "total": factor*(gravity + residual + periodic)}
