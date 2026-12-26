from __future__ import annotations

from copy import deepcopy
import json

import numpy as np
import pytest

from cubesat_adcs.actuators.reaction_wheel import ReactionWheel
from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.dynamics.rigid_body import propagate
from cubesat_adcs.environment.disturbances import torques_b
from cubesat_adcs.math_utils.quaternion import exp_map, to_matrix
from cubesat_adcs.sim import monte_carlo as mc
from cubesat_adcs.types import TrueState
from scripts.experiment_cache import ROOT
from scripts.run_all import summarize, format_table

CFG = load_config(ROOT/"configs/nominal_3u.yaml")


def test_sampling_physics_and_rejections():
    rows, rejected = mc.sample_inertias(CFG)
    assert len(rows) == 50 and rejected > 0
    assert (rows, rejected) == mc.sample_inertias(CFG)
    assert not mc.admissible(np.diag([1., 1., 2.]))
    assert not mc.admissible(np.diag([-1., 1., 1.]))
    j0 = np.array(CFG["spacecraft"]["inertia_diag_kg_m2"])
    rng = np.random.default_rng(np.random.SeedSequence(CFG["stage7"]["seed"]).spawn(2)[0])
    i, k = np.triu_indices(3, 1)
    accepted = 0
    for _ in range(len(rows)+rejected):
        diag = j0*(1+rng.uniform(-0.15, 0.15, 3))
        j = np.diag(diag)
        j[i,k] = j[k,i] = rng.uniform(-0.05, 0.05, 3)*np.sqrt(diag[i]*diag[k])
        x, y, z = np.linalg.eigvalsh(j)
        if x > 0 and x+y > z:
            np.testing.assert_array_equal(j, rows[accepted]["inertia_kg_m2"])
            np.testing.assert_allclose([x,y,z], rows[accepted]["eigenvalues_kg_m2"])
            accepted += 1
    assert accepted == len(rows)


def test_full_tensor_conservation_and_clipping():
    j = np.array(mc.sample_inertias(CFG, 1)[0][0]["inertia_kg_m2"])
    wheel = ReactionWheel(**CFG["reaction_wheel"])
    h = np.array([wheel.max_momentum_n_m_s-1e-6, 0., 0.])
    state = TrueState(0., exp_map([0.1, 0., -0.3]), np.array([0.08, 0.05, -0.1]), h)
    raw = np.array([wheel.max_torque_n_m, 0., 0.])
    start = to_matrix(state.q_ib) @ (j @ state.omega_b + state.h_w)
    gated = False
    for _ in range(100):
        state, out = propagate(state, 0.01, j, wheel=wheel, raw=raw, body_command=-raw)
        raw = out.tau_w_raw
        gated |= bool(out.saturated[0])
        momentum = to_matrix(state.q_ib) @ (j @ state.omega_b + state.h_w)
        assert np.linalg.norm(momentum-start)/np.linalg.norm(start) < 1e-8
    assert gated


def test_gravity_full_tensor():
    j = np.array(mc.sample_inertias(CFG, 1)[0][0]["inertia_kg_m2"])
    radius = CFG["orbit"]["earth_radius_m"] + CFG["orbit"]["altitude_m"]
    n = np.eye(3)
    d = torques_b(np.zeros(3), -radius*n, n, np.eye(3), CFG, inertia=j)
    expected = [3*CFG["orbit"]["mu_m3_s2"]/radius**3 * np.cross(v, j@v) for v in n]
    np.testing.assert_allclose(d["gravity"], expected, atol=1e-22)


def test_two_pairs_and_frozen_gains(monkeypatch):
    before = deepcopy(CFG)
    rows, _ = mc.sample_inertias(CFG, 2)
    calls = []
    original = mc.Simulator.run

    def spy(sim):
        controller = sim.controller
        if isinstance(controller, PDController):
            np.testing.assert_array_equal(controller.kp, PDController(before).kp)
            np.testing.assert_array_equal(controller.kd, PDController(before).kd)
        else:
            np.testing.assert_allclose(controller.k, LQRController(before).k)
        calls.append((sim.scenario["true_inertia_kg_m2"],
                      {k: v["seed"] for k, v in sim.cfg["sensors"].items()}))
        return original(sim)

    monkeypatch.setattr(mc.Simulator, "run", spy)
    for row in rows:
        pair = mc.paired_run(CFG, row, CFG["stage7"]["smoke_duration_s"])
        assert calls[-1] == calls[-2] == (row["inertia_kg_m2"], row["seeds"])
        assert pair["pd"][0] == pair["lqr"][0]
        assert np.isfinite(list(pair.values())).all()
    assert len(calls) == 4 and calls[0] != calls[2] and CFG == before


def test_nonconvergence_accounting():
    t = np.arange(201)
    angles = np.full(t.shape, 10.)
    angles[-2:] = 0.
    row = mc.score(t, angles, CFG["stage5"])
    assert row["settling_s"] == 199 and not row["success"]
    assert mc.stats([dict(settling_s=None)], "settling_s")["mean"] is None


def test_summary_source_fields():
    # 仅对汇总字段解析使用隔离的测试值，不写入交付目录。
    from collections import defaultdict
    def tree():
        return defaultdict(tree)
    records = [tree() for _ in range(6)]
    records[4]["settings"]["disturbance_multipliers"] = [1, 5, 10]
    records[1]["methods"]["pd"]["settling_time_s"] = 12.345
    rows = summarize(records)
    assert {r["experiment"] for r in rows} == {f"Exp-{i}" for i in range(1, 7)}
    assert rows[1]["values"][0]["value"] == 12.345
    assert rows[1]["values"][0]["field"] == "methods.pd.settling_time_s"
    rows[1]["values"][1]["value"] = None
    assert "12.345" in format_table([rows[1]])
    with pytest.raises(ValueError):
        summarize(records[:-1])


@pytest.mark.slow
def test_complete_experiment(tmp_path):
    # 始终真重算完整 Exp-6 并写入临时目录，绝不修改 outputs/，也不只读已提交文件自证。
    raw, _ = mc.experiment(CFG)
    for row in raw["samples"]:
        for key in ("pd", "lqr"):
            row[key]["success"] = bool(row[key]["success"])
    for values in raw["methods"].values():
        values["success_count"] = int(values["success_count"])
        values["success_percent"] = float(values["success_percent"])
    out = tmp_path / "stage7_exp6_monte_carlo.json"
    out.write_text(json.dumps(raw, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    result = json.loads(out.read_text(encoding="utf-8"))

    samples = result["samples"]
    assert result["accepted"] == len(samples) == CFG["stage7"]["n_runs"]
    assert result["attempts"] == len(samples)+result["rejected"]
    assert result["time_s"][-1] == CFG["stage5"]["duration_s"]
    for key, method in result["methods"].items():
        e = method["envelope_deg"]
        assert len(e["p50"]) == len(result["time_s"])
        assert np.all(np.diff([e["p05"], e["p50"], e["p95"]], axis=0) >= 0)
        assert method["success_count"] == sum(x[key]["success"] for x in samples)
        for metric in ("settling_s", "overshoot_deg", "steady_rmse_deg"):
            assert method[metric] == mc.stats([x[key] for x in samples], metric)

    # 与已提交基线 JSON 按容差逐项比对。
    submitted_path = ROOT / "outputs/metrics/stage7_exp6_monte_carlo.json"
    assert submitted_path.is_file()
    submitted = json.loads(submitted_path.read_text(encoding="utf-8"))
    for field in ("accepted", "rejected", "attempts"):
        assert result[field] == submitted[field]
    np.testing.assert_allclose(result["time_s"], submitted["time_s"], rtol=1e-6, atol=1e-8)
    assert len(result["samples"]) == len(submitted["samples"])
    for got, exp in zip(result["samples"], submitted["samples"]):
        assert got["index"] == exp["index"]
        assert got["seeds"] == exp["seeds"]
        np.testing.assert_allclose(got["inertia_kg_m2"], exp["inertia_kg_m2"], rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(got["eigenvalues_kg_m2"], exp["eigenvalues_kg_m2"], rtol=1e-6, atol=1e-8)
        for key in ("pd", "lqr"):
            assert got[key]["success"] == exp[key]["success"]
            for metric in ("settling_s", "overshoot_deg", "steady_rmse_deg"):
                gv, ev = got[key][metric], exp[key][metric]
                if ev is None:
                    assert gv is None
                else:
                    assert gv is not None
                    np.testing.assert_allclose(gv, ev, rtol=1e-6, atol=1e-8)
    for key in ("pd", "lqr"):
        gm, em = result["methods"][key], submitted["methods"][key]
        assert gm["success_count"] == em["success_count"]
        for pct in ("p05", "p50", "p95"):
            np.testing.assert_allclose(gm["envelope_deg"][pct], em["envelope_deg"][pct], rtol=1e-6, atol=1e-8)
        for metric in ("settling_s", "overshoot_deg", "steady_rmse_deg"):
            for stat_key in ("mean", "std", "median", "p95", "maximum"):
                gv, ev = gm[metric][stat_key], em[metric][stat_key]
                if ev is None:
                    assert gv is None
                else:
                    assert gv is not None
                    np.testing.assert_allclose(gv, ev, rtol=1e-6, atol=1e-8)
