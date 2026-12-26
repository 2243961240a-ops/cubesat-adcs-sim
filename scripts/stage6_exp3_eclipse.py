from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))
    sys.path.insert(0, str(ROOT))

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.dynamics.rigid_body import propagate
from cubesat_adcs.environment.disturbances import torques_b
from cubesat_adcs.environment.orbit import position_i
from cubesat_adcs.environment.magnetic import field_i
from cubesat_adcs.math_utils.quaternion import from_euler, to_matrix, error_angle
from scripts.experiment_cache import cached_trace
from cubesat_adcs.types import TrueState


def passive_reference(cfg, case, t):
    """同初态、同环境模型，无电机力矩，仅用于离线物理指向对照。"""
    pos = position_i(t, cfg["orbit"])
    fields = field_i(t, pos, cfg["magnetic"])
    state = TrueState(0., from_euler(*np.deg2rad(case["initial_euler_deg"])),
                      np.deg2rad(case["initial_omega_deg_s"]), np.array(case["initial_momentum_n_m_s"]))
    j = cfg["spacecraft"]["inertia_diag_kg_m2"]
    errors = np.empty(len(t))
    for i, time in enumerate(t):
        errors[i] = error_angle(state.q_ib, case["target_q_ib"])
        if i+1 < len(t):
            tau = torques_b(time, pos[i], fields[i], to_matrix(state.q_ib), cfg,
                            case["disturbance_scale"])["total"]
            state, _ = propagate(state, t[1], j, tau_d=tau)
    return np.rad2deg(errors)


def distribution(angle, light):
    result = {}
    for name, mask in (("full", np.ones_like(light)), ("sunlight", light), ("eclipse", ~light)):
        a = angle[mask]
        result[name] = dict(rmse_deg=float(np.sqrt(np.mean(a*a))), peak_deg=float(a.max()))
    return result


def summarize(d, c, baseline):
    t, lit, te = d["t"], d["sun_valid"], d["estimate_t"]
    angle = np.rad2deg(d["angle"])
    start, last = np.flatnonzero(~lit)[[0, -1]]
    end = last+1
    before = np.searchsorted(te, t[start])-1
    shadow = (te >= t[start]) & (te < t[end])
    envelope = np.rad2deg(3*d["sigma"])
    norm = np.linalg.norm(envelope, axis=1)
    hold = int(np.ceil(c["recovery_hold_s"]/t[1]))+1
    good = angle[end:] <= c["recovery_threshold_deg"]
    hits = np.flatnonzero(np.convolve(good.astype(int), np.ones(hold, int), "valid") == hold)
    pointing = distribution(angle, lit)
    estimation = distribution(np.rad2deg(d["estimation"]), ~shadow)
    return dict(pointing=pointing, estimation=estimation,
                delta_estimation_rmse_vs_exp1_deg={k: v["rmse_deg"]-baseline[k]
                                                     for k, v in estimation.items()},
                entry_deg=float(angle[start]), last_dark_deg=float(angle[last]),
                growth_deg=float(max(angle[start:end])-angle[start]),
                recovery_s=float(t[end+hits[0]]-t[end]) if len(hits) else None,
                pre_eclipse_3sigma_deg=envelope[before].tolist(),
                eclipse_peak_3sigma_deg=envelope[shadow].max(axis=0).tolist(),
                inflation_per_axis=(envelope[shadow].max(axis=0)/envelope[before]).tolist(),
                inflation_norm=float(norm[shadow].max()/norm[before]),
                peak_abs_h_n_m_s=abs(d["h_w"]).max(axis=0).tolist(),
                gated_s=float(d["gate"][:-1].any(axis=1).sum()*t[1]))


def draw(cfg, traces, metrics, path):
    from matplotlib import rc_context
    from matplotlib.figure import Figure

    with rc_context({"font.family": cfg["figure"]["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold"}):
        fig = Figure(figsize=cfg["stage6"]["exp3"]["figure_size_inches"], layout="constrained")
        axes = fig.subplots(4, 2)
        for ax in axes.flat:
            ax.axvspan(*metrics["eclipse_interval_s"], color="#dee2e6", zorder=-3)
            ax.grid(alpha=0.25)
            ax.set_xlim(0, cfg["stage6"]["exp3"]["duration_s"])
            ax.set_xlabel("时间（s）")
        for name, color, ls in (("PD", "#145987", "-"), ("LQR", "#c34d1a", "--")):
            d = traces[name]
            t, te = d["t"], d["estimate_t"]
            axes[0, 0].plot(t, np.rad2deg(d["angle"]), color=color, ls=ls, label=name, lw=1)
            axes[0, 1].plot(te, np.rad2deg(d["estimation"]), color=color, ls=ls, label=name, lw=1)
            for i, axis in enumerate("xyz"):
                a, b = axes[i+1]
                bound = np.rad2deg(3*d["sigma"][:, i])
                a.plot(te, np.rad2deg(d["estimation_xyz"][:, i]), color=color, ls=ls, lw=0.8)
                for sign in (-1, 1):
                    a.plot(te, sign*bound, color=color, lw=0.9, ls=":", alpha=0.85)
                a.set(title=f"{axis} 轴估计误差与 ±3σ（点线）", ylabel="角误差（°）")
                b.plot(t, d["h_w"][:, i]*1000, color=color, ls=ls, lw=1.1)
                b.set(title=f"{axis} 轴飞轮角动量", ylabel="轮动量（mN·m·s）")
        axes[0, 0].set(title="真实指向误差   |   灰色区间为地影", ylabel="误差角（°）")
        axes[0, 1].set(title="闭环 MEKF 姿态估计误差", ylabel="误差角（°）")
        for a in axes[0]:
            a.legend(ncol=2, loc="upper right")
        for ax in axes[1:, 0]:
            ax.set_yscale("symlog", linthresh=1.)
            ax.set_yticks([-10, -1, 0, 1, 10], labels=["−10", "−1", "0", "1", "10"])
        fig.savefig(path, dpi=cfg["figure"]["dpi"])


def main():
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    stage = cfg["stage6"]
    case = {**stage["common"], **stage["exp3"]}
    base = ROOT/"outputs"
    source = "metrics/stage4_exp1_estimation.json"
    ref = json.loads((base/source).read_text(encoding="utf-8"))["methods"]["mekf"]["rmse_deg"]
    traces, methods = {}, {}
    for name, cls in (("PD", PDController), ("LQR", LQRController)):
        d = cached_trace(cfg, cls(cfg), case)
        traces[name] = d
        methods[name] = summarize(d, case, ref)
        print(name, methods[name], flush=True)
    t, lit = d["t"], d["sun_valid"]
    dark = np.flatnonzero(~lit)
    passive = passive_reference(cfg, case, t)
    result = dict(settings=case, sensors=cfg["sensors"], simulation=cfg["simulation"],
                  control=cfg["stage5"], exp1_file=source, exp1_mekf_rmse_deg=ref,
                  eclipse_interval_s=[float(t[dark[0]]), float(t[dark[-1]+1])],
                  passive_pointing=distribution(passive, lit), methods=methods)
    print(result["passive_pointing"], flush=True)
    (base/"figures").mkdir(parents=True, exist_ok=True)
    (base/"metrics/stage6_exp3_eclipse.json").write_text(json.dumps(result, indent=2, allow_nan=False),
                                                        encoding="utf-8")
    draw(cfg, traces, result, base/"figures/stage6_exp3_eclipse.png")


if __name__ == "__main__":
    main()
