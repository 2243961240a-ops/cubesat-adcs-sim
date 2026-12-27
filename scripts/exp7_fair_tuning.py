from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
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
from cubesat_adcs.math_utils.quaternion import error_angle
from cubesat_adcs.sim.monte_carlo import sample_inertias
from cubesat_adcs.sim.simulator import Simulator
from scripts.stage5_exp2_pd_vs_lqr import fairness, pairs_json, summarize


COST = "actual_torque_squared_integral_n2_m2_s"
SCORES = ("first_entry_s", "settling_time_s", "overshoot_deg", "itae_deg_s",
          "steady_rmse_deg", "peak_actual_n_m", COST)


def extra_metrics(trace, metrics):
    """补充对阈值不敏感的 ITAE 以及进带后峰值距 2% 误差带上界的真实余量。"""
    t = np.asarray(trace["t"], dtype=float)
    angle_deg = np.rad2deg(np.asarray(trace["angle"], dtype=float))
    integrand = t * angle_deg
    itae = float(np.sum(0.5 * (integrand[:-1] + integrand[1:]) * np.diff(t)))
    first = metrics["first_entry_s"]
    if first is None:
        peak, margin = None, None
    else:
        tail = angle_deg[t >= first - 1e-12]
        peak = float(np.max(tail))
        margin = float(metrics["band_deg"] - peak)
    return dict(metrics, post_entry_peak_deg=peak, band_margin_deg=margin, itae_deg_s=itae)


def max_attitude_angle_deg(first, second):
    """比较每个时刻的真实姿态，四元数变号不影响主旋转角。"""
    a, b = np.asarray(first), np.asarray(second)
    if a.ndim != 2 or a.shape[1] != 4 or not len(a) or a.shape != b.shape:
        raise ValueError("需要等长且非空的四元数序列")
    return float(np.rad2deg(max(error_angle(q, p) for q, p in zip(a, b))))


def nondominated(rows):
    """两个指标都越小越好。完整并列保留，未收敛点只保留在原始记录中。"""
    valid = [r for r in rows if r["settling_time_s"] is not None]

    def dominates(a, b):
        t1, t2 = a["settling_time_s"], b["settling_time_s"]
        return t1 <= t2 and a[COST] <= b[COST] and (t1 < t2 or a[COST] < b[COST])

    selected = [b for b in valid if not any(dominates(a, b) for a in valid)]
    return sorted(selected, key=lambda row: row["settling_time_s"])


def peak_check(pd, lqr, rules):
    """沿用 Exp-2 以 PD 峰值为分母的协议，超限点也如实记录。"""
    peak_pd, peak_lqr = pd["peak_actual_n_m"], lqr["peak_actual_n_m"]
    gap = abs(peak_lqr - peak_pd) / peak_pd
    return dict(**rules, pd_peak_n_m=peak_pd, lqr_peak_n_m=peak_lqr,
                relative_gap=gap, passed=gap <= rules["max_relative_gap"])


def paired_scores(rows, left, right):
    """统计各项较小值所在组，缺测单独计数。"""
    scores = {}
    for key in SCORES:
        counts = {left: 0, right: 0, "ties": 0, "missing": 0}
        for row in rows:
            a, b = row[left][key], row[right][key]
            if a is None or b is None:
                counts["missing"] += 1
            elif a == b:
                counts["ties"] += 1
            else:
                counts[left if a < b else right] += 1
        scores[key] = counts
    return scores


def multiseed(cfg):
    settings = cfg["exp7"]["multiseed"]
    samples, _ = sample_inertias(cfg, settings["exp6_seed_count"])
    rows = []
    for sample in samples:
        # 只取传感器种子。每次重新创建仿真器，真实惯量始终取标称值。
        case = deepcopy(cfg)
        for key, seed in sample["seeds"].items():
            case["sensors"][key]["seed"] = seed
        row = dict(index=sample["index"], seeds=sample["seeds"])
        for name in ("pd", "retuned_pd", "lqr"):
            case["stage5"]["pd"]["zeta"] = (settings["retuned_zeta"] if name == "retuned_pd"
                                             else cfg["stage5"]["pd"]["zeta"])
            ctrl = LQRController(case) if name == "lqr" else PDController(case)
            trace = Simulator(case, ctrl).run()
            row[name] = extra_metrics(trace, summarize(case, trace))
        row["fairness"] = {k: peak_check(row[k], row["lqr"], cfg["stage5"]["fairness"])
                           for k in ("pd", "retuned_pd")}
        rows.append(row)
        print("已完成传感器种子配对", sample["index"], flush=True)
    pairs = (("pd", "lqr"), ("retuned_pd", "lqr"), ("pd", "retuned_pd"))
    wins = {f"{a}_vs_{b}": paired_scores(rows, a, b) for a, b in pairs}
    return dict(settings=settings, samples=rows, wins=wins,
                rule="逐对统计各指标较小者，峰值只比较大小，公平性按相对偏差判断")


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

    retuned = scan["multiseed"]["retuned_zeta"]
    if retuned not in scan["pd_damping_sweep"]:
        raise ValueError("阻尼比对照须包含重调参数")

    # 单次运行内复用扫描交点，保留各实验完整的参数顺序。
    @lru_cache(maxsize=None)
    def evaluate(kind, value, damping=None):
        case = deepcopy(cfg)
        if kind == "lqr":
            case["stage5"]["lqr"]["r_diag"] = [value]*3
            ctrl = LQRController(case)
            design = dict(r=value, gain=ctrl.k.tolist(), poles_re_im=pairs_json(ctrl.pairs),
                          max_pole_rad_s=float(max(abs(ctrl.poles))))
        else:
            w, z = (wn, zeta) if kind == "aligned" else (value, damping)
            case["stage5"]["pd"].update(wn_rad_s=w, zeta=z)
            ctrl = PDController(case)
            design = dict(wn_rad_s=np.asarray(w).tolist(), zeta=np.asarray(z).tolist(),
                          kp=ctrl.kp.tolist(), kd=ctrl.kd.tolist())
        trace = Simulator(case, ctrl).run()
        if kind == "aligned" or (kind == "lqr" and value == r0):
            traces[kind] = trace
        if kind == "pd" and value == w0:
            if damping == scan["pd_zeta"]:
                traces["pd"] = trace
            if damping == retuned:
                traces["retuned_pd"] = trace
        metrics = extra_metrics(trace, summarize(case, trace))
        print(kind, value, damping, metrics["settling_time_s"], metrics[COST],
              flush=True)
        return dict(design=design, **metrics)

    pd = [evaluate("pd", v, scan["pd_zeta"]) for v in scan["pd_wn_rad_s"]]
    lqr = [evaluate("lqr", v) for v in scan["lqr_r"]]
    aligned = evaluate("aligned", None)
    checks = {k: fairness(cfg, dict(pd=traces[k], lqr=traces["lqr"])) for k in ("pd", "aligned")}
    reference = lqr[scan["lqr_r"].index(r0)]
    sweep = []
    for z in scan["pd_damping_sweep"]:
        row = evaluate("pd", w0, z)
        sweep.append(dict(row, fairness=peak_check(row, reference, c["fairness"])))
    grid = [evaluate("pd", w, z) for w in scan["pd_grid_wn_rad_s"] for z in scan["pd_grid_zeta"]]
    # 向量差取逐时刻二范数的全程最大值。
    def gap(key):
        diff = traces["aligned"][key] - traces["lqr"][key]
        return float(np.max(np.linalg.norm(diff, axis=1) if diff.ndim == 2 else abs(diff)))

    differences = dict(angle_deg=float(np.rad2deg(gap("angle"))), omega_rad_s=gap("omega"),
                       command_n_m=gap("command"), actual_n_m=gap("actual"), h_w_n_m_s=gap("h_w"))
    differences["attitude_quaternion_angle_deg"] = max_attitude_angle_deg(
        traces["aligned"]["q_ib"], traces["lqr"]["q_ib"])
    combined = ([dict(row, controller="pd_grid") for row in grid]
                + [dict(row, controller="lqr") for row in lqr])
    joint_nd = nondominated(combined)
    result = dict(damping_sweep=sweep, pd_grid=grid, multiseed=multiseed(cfg),
                  nondominated=dict(
                      pd_grid=nondominated(grid),
                      lqr=nondominated(lqr),
                      joint=joint_nd,
                      note="pd_grid 与 lqr 为各自组内筛选；joint 为 25 个 PD 网格点与 5 个 LQR 扫描点合并（共 30 点）后的联合样本非支配集",
                  ),
                  stage5=c, simulation=cfg["simulation"], exp7=scan,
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

    from matplotlib.ticker import ScalarFormatter

    style, scan = cfg["figure"], cfg["exp7"]
    blue, orange, green, purple = "#225991", "#c94718", "#007967", "#773e98"
    w0 = cfg["stage5"]["pd"]["wn_rad_s"]
    z0, z1 = scan["pd_zeta"], scan["multiseed"]["retuned_zeta"]
    adjusted = result["damping_sweep"][scan["pd_damping_sweep"].index(z1)]
    aligned = result["aligned_pd"]

    def points(rows):
        return ([r["settling_time_s"] for r in rows], [r[COST]*1e6 for r in rows])

    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "font.size": 11,
                     "axes.titlepad": 12, "axes.titleweight": "bold", "axes.labelpad": 7}):
        fig = Figure(figsize=scan["figure_size_inches"], layout="constrained")
        grid = fig.add_gridspec(2, 2, width_ratios=[1.18, 1], wspace=.04, hspace=.06)
        front = fig.add_subplot(grid[:, 0])
        full = fig.add_subplot(grid[0, 1])
        zoom = fig.add_subplot(grid[1, 1])
        fig.suptitle("Exp-7    统一 PD 整定与 LQR 的机动性能对照", fontsize=17, weight="bold")
        front.scatter(*points(result["pd_grid"]), color="#8693a5", s=36, label="统一 PD 二维网格")
        front.plot(*points(result["pd"]), "o-", color=blue, lw=1.6, ms=6,
                   label=f"统一 PD   ζ = {z0:g}")
        front.plot(*points(result["lqr"]), "s-", color=orange, lw=1.8, ms=6, label="LQR 权重扫描")
        joint_pd = [r for r in result["nondominated"]["joint"] if r["controller"] == "pd_grid"]
        joint_lqr = [r for r in result["nondominated"]["joint"] if r["controller"] == "lqr"]
        for rows, color, marker, title in ((joint_pd, green, "o", f"联合非支配点（PD，{len(joint_pd)}）"),
                                           (joint_lqr, orange, "s", f"联合非支配点（LQR，{len(joint_lqr)}）")):
            front.scatter(*points(rows), s=135, facecolors="none",
                          edgecolors=color, marker=marker, linewidths=1.5,
                          label=title, zorder=4)
        front.scatter(*points([adjusted]), s=235, marker="*", color=green, edgecolors="white",
                      label=f"重调 PD   $ω_n$ = {w0:g}，ζ = {z1:.2f}", zorder=6)
        front.scatter(*points([aligned]), s=290, marker="o", facecolors="none", edgecolors=purple,
                      linewidths=1.7, label="逐轴对齐 PD / 标称 LQR", zorder=5)
        front.set_yscale("log")
        front.set_yticks([.3, .5, .8, 1, 1.5, 2, 3, 4, 5])
        front.yaxis.set_major_formatter(ScalarFormatter())
        front.minorticks_off()
        front.set(xlabel="2% 调节时间（s）", ylabel="实际力矩平方积分（$10^{-6}$ N²·m²·s，对数刻度）")
        front.set_title("参数权衡扫描    ·    两项指标均以小为优", loc="left")
        front.margins(.09, .09)
        front.legend(loc="upper right", frameon=False, fontsize=10, labelspacing=.8)
        curves = [("pd", blue, "-", f"原 PD   ζ = {z0:g}"),
                  ("retuned_pd", green, "-", f"重调 PD   ζ = {z1:.2f}"),
                  ("lqr", orange, "-", "标称 LQR"), ("aligned", purple, "--", "逐轴对齐 PD")]
        for ax in (full, zoom):
            for key, color, line, label in curves:
                ax.plot(traces[key]["t"], np.rad2deg(traces[key]["angle"]), line,
                        color=color, lw=3 if key == "lqr" else 1.8, label=label)
            ax.set(ylabel="总姿态误差（°）", xlabel="时间（s）")
        full.set_title("标称种子    ·    大角度机动", loc="left")
        full.legend(loc="upper right", frameon=False)
        full.set_xlim(0, cfg["stage5"]["duration_s"])
        zoom.set_title("进带与回升    ·    逐轴对齐 PD 与 LQR 重合", loc="left")
        zoom.set(xlim=cfg["stage5"]["detail_window_s"],
                 ylim=(0, aligned["band_deg"]*cfg["stage5"]["detail_band_multiple"]))
        band = zoom.axhline(aligned["band_deg"], ls=":", color="#555555", label="2% 误差带上界")
        zoom.legend(handles=[band], loc="upper right", frameon=False)
        for ax in (front, full, zoom):
            ax.set_axisbelow(True)
            ax.grid(alpha=.22)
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
