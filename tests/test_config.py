from __future__ import annotations

import pytest

from cubesat_adcs.config import validate_inertia
from scripts.stage2_dynamics_validation import ROOT, load_config


@pytest.mark.parametrize("moments, reason", [
    ([0., 0.0365, 0.0065], "有限正数"),
    ([float("nan"), 0.0365, 0.0065], "有限正数"),
    ([0.04, 0.034, 0.006], "三角"),
    ([0.034, 0.04, 0.006], "三角"),
    ([0.038, 0.0365, 0.08], "三角"),
    ([0.038, 0.0365, 0.0066], "10%"),
    ([0.038, 0.0365, 0.0054], "10%"),
    ([0.038, 0.0365, 0.0067], "10%"),
])
def test_rejected_inertia(moments, reason):
    body = load_config(ROOT / "configs/nominal_3u.yaml")["spacecraft"]
    with pytest.raises(ValueError, match=reason):
        validate_inertia(dict(body, inertia_diag_kg_m2=moments))


def test_inertia_inside_boundary():
    body = load_config(ROOT / "configs/nominal_3u.yaml")["spacecraft"]
    assert body["inertia_diag_kg_m2"] == [0.038, 0.0365, 0.0065]
    for z in (0.00540001, 0.00659999):
        validate_inertia(dict(body, inertia_diag_kg_m2=[0.038, 0.0365, z]))
