from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from cubesat_adcs.config import load_config
from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController, equivalent_tuning
from cubesat_adcs.sim.simulator import Simulator
from scripts.stage5_exp2_pd_vs_lqr import fairness, pairs_json, summarize


def experiment(cfg):
    c, scan = cfg["stage5"], cfg["exp7"]
    j = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"])
    nominal = LQRController(cfg)
    wn, zeta = equivalent_tuning(j, nominal.k)
    r0 = c["lqr"]["r_diag"][0]
    w0 = c["pd"]["wn_rad_s"]
    if (c["lqr"]["r_diag"] != [r0]*3 or scan["pd_zeta"] != c["pd"]["zeta"]
            or r0 not in scan["lqr_r"] or w0 not in scan["pd_wn_rad_s"]):
        raise ValueError("扫描必须覆盖两组标称设计")
    traces = {}

    def evaluate(kind, value):
        case = deepcopy(cfg)
        if kind == "lqr":
            case["stage5"]["lqr"]["r_diag"] = [value]*3
            ctrl = LQRController(case)
            design = dict(r=value, gain=ctrl.k.tolist(), poles_re_im=pairs_json(ctrl.pairs),
                          max_pole_rad_s=float(max(abs(ctrl.poles))))
        else:
            w, z = (wn, zeta) if kind == "aligned" else (value, scan["pd_zeta"])
            case["stage5"]["pd"].update(wn_rad_s=w, zeta=z)
            ctrl = PDController(case)
            design = dict(wn_rad_s=np.asarray(w).tolist(), zeta=np.asarray(z).tolist(),
                          kp=ctrl.kp.tolist(), kd=ctrl.kd.tolist())
        trace = Simulator(case, ctrl).run()
        if kind == "aligned" or (kind == "pd" and value == w0) or (kind == "lqr" and value == r0):
            traces[kind] = trace
        metrics = summarize(case, trace)
        print(kind, value, metrics["settling_time_s"], metrics["actual_torque_squared_integral_n2_m2_s"],
              flush=True)
        return dict(design=design, **metrics)

    pd = [evaluate("pd", v) for v in scan["pd_wn_rad_s"]]
    lqr = [evaluate("lqr", v) for v in scan["lqr_r"]]
    aligned = evaluate("aligned", None)
    checks = {k: fairness(cfg, dict(pd=traces[k], lqr=traces["lqr"])) for k in ("pd", "aligned")}
    # 向量差取逐时刻二范数的全程最大值。
    def gap(key):
        diff = traces["aligned"][key] - traces["lqr"][key]
        return float(np.max(np.linalg.norm(diff, axis=1) if diff.ndim == 2 else abs(diff)))

    differences = dict(angle_deg=float(np.rad2deg(gap("angle"))), omega_rad_s=gap("omega"),
                       command_n_m=gap("command"), actual_n_m=gap("actual"), h_w_n_m_s=gap("h_w"))
    result = dict(stage5=c, simulation=cfg["simulation"], exp7=scan,
                  seeds={k: v["seed"] for k, v in cfg["sensors"].items()},
                  inertia_kg_m2=j.tolist(), wheel_bandwidth_rad_s=1/cfg["reaction_wheel"]["first_order_time_const_s"],
                  equivalent=dict(gain=nominal.k.tolist(), wn_rad_s=wn.tolist(), zeta=zeta.tolist(),
                                  derivation=["J*s^2 + K_omega*s + K_theta = 0",
                                              "K_theta = sqrt(q_theta/r)",
                                              "K_omega = sqrt(q_omega/r + 2*J*K_theta)",
                                              "wn = sqrt(K_theta/J)", "zeta = K_omega/(2*J*wn)",
                                              "Kp = 2*K_theta", "Kd = K_omega"]),
                  pd=pd, lqr=lqr, aligned_pd=aligned, fairness=checks, max_difference=differences)
    return result, traces


def render(cfg, result, traces, path):
    from matplotlib import rc_context
    from matplotlib.figure import Figure

    style = cfg["figure"]
    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "font.size": 11}):
        fig = Figure(figsize=cfg["exp7"]["figure_size_inches"], layout="constrained")
        grid = fig.add_gridspec(2, 2, width_ratios=[1.4, 1])
        front, full, zoom = fig.add_subplot(grid[:, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 1])
        fig.suptitle("Exp-7    逐轴整定对机动时间与力矩代价的影响", fontsize=17, weight="bold")
        cost = "actual_torque_squared_integral_n2_m2_s"
        for key, color, marker, label in [("pd", "#1964a0", "o", "统一 PD（$ω_n$，rad/s）"),
                                         ("lqr", "#c95224", "s", "LQR（r / $10^6$）")]:
            rows = result[key]
            x = [v["settling_time_s"] for v in rows]
            y = [v[cost]*1e6 for v in rows]
            front.plot(x, y, marker=marker, color=color, lw=2, ms=7, label=label)
            for a, b, row in zip(x, y, rows):
                val = row["design"]["wn_rad_s"] if key == "pd" else row["design"]["r"]/1e6
                front.annotate(f"{val:g}", (a, b), xytext=(7, 7) if key == "pd" else (-9, -13),
                               ha="left" if key == "pd" else "right",
                               textcoords="offset points", color=color, weight="bold")
        aligned = result["aligned_pd"]
        front.scatter(aligned["settling_time_s"], aligned[cost]*1e6, s=230, facecolors="none",
                      edgecolors="#00806d", linewidths=2, label="逐轴对齐 PD", zorder=5)
        front.set(xlabel="2% 调节时间（s）", ylabel="实际力矩平方积分（$10^{-6}$ N²·m²·s）",
                  title="参数扫描   |   左下方对应更快、更低代价")
        front.margins(.13, .15)
        front.legend(frameon=False)
        for ax in (full, zoom):
            for key, color, line, label in [("pd", "#1964a0", "-", "统一 PD"),
                                            ("lqr", "#c95224", "-", "标称 LQR"),
                                            ("aligned", "#00806d", "--", "逐轴对齐 PD")]:
                ax.plot(traces[key]["t"], np.rad2deg(traces[key]["angle"]), line,
                        color=color, lw=2 if key != "lqr" else 3, label=label)
            ax.set(ylabel="总姿态误差（°）", xlabel="时间（s）")
        full.set_title("标称机动   |   全时段")
        full.legend(frameon=False)
        zoom.set_title("进带与回升   |   局部放大")
        zoom.set(xlim=cfg["stage5"]["detail_window_s"],
                 ylim=(0, aligned["band_deg"]*cfg["stage5"]["detail_band_multiple"]))
        zoom.axhline(aligned["band_deg"], ls=":", color="#555555", label="2% 误差带上界")
        zoom.legend(handles=[zoom.lines[-1]], frameon=False)
        for ax in (front, full, zoom):
            ax.grid(alpha=.2)
        fig.savefig(path, dpi=style["dpi"])


def main():
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    result, traces = experiment(cfg)
    out = ROOT/"outputs"
    (out/"metrics").mkdir(parents=True, exist_ok=True)
    (out/"metrics/exp7_fair_tuning.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf8")
    render(cfg, result, traces, out/"exp7_fair_tuning_frontier.png")


if __name__ == "__main__":
    main()
