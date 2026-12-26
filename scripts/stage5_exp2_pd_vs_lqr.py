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
from cubesat_adcs.controllers.lqr import LQRController, design
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.sim.simulator import Simulator
from scripts.experiment_cache import cached_trace


def pairs_json(pairs):
    return [[[float(z.real), float(z.imag)] for z in axis] for axis in pairs]


def design_report(cfg, pd, lqr):
    c = cfg["stage5"]
    w = c["lqr"]
    j = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"])
    bandwidth = 1/cfg["reaction_wheel"]["first_order_time_const_s"]
    pd_pairs = [np.roots([inertia, kd, kp/2]) for inertia, kp, kd in zip(j, pd.kp, pd.kd)]
    result = dict(wheel_bandwidth_rad_s=bandwidth, pd=dict(kp_diag=pd.kp.tolist(),
                  kd_diag=pd.kd.tolist(), poles_re_im=pairs_json(pd_pairs)))
    for name, r in (("lqr_initial", w["initial_r_diag"]), ("lqr_final", w["r_diag"])):
        k, closed, poles, pairs, wn = design(j, w["q_diag"], r)
        if name == "lqr_final":
            np.testing.assert_allclose(k, lqr.k)
        result[name] = dict(q_diag=w["q_diag"], r_diag=r, gain=k.tolist(),
                            closed_matrix=closed.tolist(), poles_re_im=pairs_json(pairs),
                            natural_rad_s=wn.tolist(), max_pole_rad_s=float(max(abs(poles))),
                            peak_to_bandwidth=float(max(abs(poles))/bandwidth),
                            stable=bool(np.all(poles.real < 0)),
                            below_limit=bool(max(abs(poles)) < w["pole_limit_rad_s"]
                                             and max(wn) < w["pole_limit_rad_s"]))
    return result


def peak(values):
    return float(np.linalg.norm(values, axis=1).max())


def fairness(cfg, runs):
    rules = cfg["stage5"]["fairness"]
    if rules["protocol"] != "peak_actual_body_torque_l2":
        raise ValueError("Exp-2 固定采用同峰值实际星体力矩协议")
    pd, lqr = (peak(runs[name]["actual"]) for name in ("pd", "lqr"))
    if pd <= 0:
        raise ValueError("PD 峰值须为正数")
    gap = abs(lqr-pd)/pd
    print(f"实际星体力矩峰值 PD {pd*1000:.7f}、LQR {lqr*1000:.7f} mN·m，偏差 {gap:.5%}",
          flush=True)
    if not gap <= rules["max_relative_gap"]:
        raise ValueError("峰值偏差超限，停止发布对比指标")
    return dict(**rules, pd_peak_n_m=pd, lqr_peak_n_m=lqr, relative_gap=gap, passed=True)


def summarize(cfg, data):
    t, angle = data["t"], np.rad2deg(data["angle"])
    c = cfg["stage5"]
    dt = cfg["simulation"]["dt_sim_s"]
    wheel = cfg["reaction_wheel"]
    threshold = c["settling_fraction"]*angle[0]
    outside = np.flatnonzero(angle > threshold)
    last = int(outside[-1]+1) if len(outside) else 0
    inside = np.flatnonzero(angle <= threshold)
    # 非负角无法用负峰判过冲。首次进带后，取相对先前最小值的最大回升。
    overshoot = None
    if len(inside):
        tail = angle[inside[0]:]
        overshoot = float(np.max(tail - np.minimum.accumulate(tail)))
    steady = angle[t >= t[-1]-c["steady_window_s"]]
    command, actual = data["command"], data["actual"]
    rpm = np.max(abs(data["rpm"]), axis=0)
    clip = abs(command[:-1]) > wheel["max_torque_n_m"]
    gate = data["gate"][:-1]

    def duration(mask):
        return dict(any_axis_s=float(mask.any(axis=1).sum()*dt),
                    per_axis_s=(mask.sum(axis=0)*dt).tolist())

    # 实际输出按梯形法积分，零阶保持指令按左矩形法积分。
    power = np.sum(actual**2, axis=1)
    cost = dt*(power[1:].sum()+power[:-1].sum())/2
    return dict(initial_angle_deg=float(angle[0]), band_deg=float(threshold),
                first_entry_s=float(t[inside[0]]) if len(inside) else None,
                settling_time_s=float(t[last]) if last < len(t) else None,
                overshoot_deg=overshoot,
                overshoot_percent=float(100*overshoot/angle[0]) if angle[0] and overshoot is not None else None,
                steady_mean_deg=float(steady.mean()), steady_rmse_deg=float(np.sqrt(np.mean(steady**2))),
                peak_command_n_m=peak(command), peak_actual_n_m=peak(actual),
                peak_actual_time_s=float(t[np.argmax(np.linalg.norm(actual, axis=1))]),
                actual_torque_squared_integral_n2_m2_s=float(cost),
                command_squared_integral_n2_m2_s=float(dt*np.sum(command[:-1]**2)),
                peak_rpm_per_axis=rpm.tolist(), peak_rpm=float(max(rpm)),
                full_speed_fraction_per_axis=(rpm/wheel["max_speed_rpm"]).tolist(),
                full_speed_fraction=float(max(rpm)/wheel["max_speed_rpm"]),
                torque_clipping=duration(clip), momentum_gating=duration(gate),
                saturation_union=duration(clip | gate),
                estimation_rmse_deg=float(np.rad2deg(np.sqrt(np.mean(data["estimation"]**2)))))


def render(cfg, runs, path):
    from matplotlib.figure import Figure
    from matplotlib import rc_context
    from matplotlib.ticker import MaxNLocator

    style, c = cfg["figure"], cfg["stage5"]
    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlepad": 8}):
        fig = Figure(figsize=c["figure_size_inches"], layout="constrained")
        grid = fig.add_gridspec(4, 3, height_ratios=[1.3, 1, 1, 1])
        total = fig.add_subplot(grid[0, :2])
        zoom = fig.add_subplot(grid[0, 2])
        panels = [[fig.add_subplot(grid[i+1, j]) for j in range(3)] for i in range(3)]
        for name, color, ls in (("pd", "#155889", "-"), ("lqr", "#c04d1b", "--")):
            d = runs[name]
            t, angle = d["t"], np.rad2deg(d["angle"])
            line = dict(color=color, ls=ls, lw=1.6, label=name.upper())
            total.plot(t, angle, **line)
            zoom.plot(t, angle, **line)
            for i, row in enumerate(panels):
                row[0].plot(t, np.rad2deg(d["omega"][:, i]), **line)
                row[1].plot(t, d["actual"][:, i]*1000, **line)
                row[2].plot(t, d["rpm"][:, i], **line)
        total.set(title="大角度机动   |   估计反馈闭环的总姿态误差", ylabel="误差角（°）")
        total.set_ylim(bottom=0)
        total.axhline(c["settling_fraction"]*angle[0], color="#697780", ls=":", label="2% 调节带上界")
        total.legend(ncol=3, frameon=False, loc="upper right")
        # 放大首次进带到最终稳定的区间，保留全时段主图。
        band = c["settling_fraction"]*angle[0]
        detail = total.inset_axes([0.36, 0.25, 0.58, 0.48])
        for name, color, ls in (("pd", "#155889", "-"), ("lqr", "#c04d1b", "--")):
            detail.plot(t, np.rad2deg(runs[name]["angle"]), color=color, ls=ls)
        detail.axhline(band, color="#697780", ls=":")
        detail.set(xlim=c["detail_window_s"], ylim=(0, band*c["detail_band_multiple"]),
                   ylabel="误差角（°）", xlabel="时间（s）")
        detail.grid(alpha=0.25)
        zoom.set(title="稳态指向误差", ylabel="误差角（°）")
        start = t[-1]-c["steady_window_s"]
        zoom.set_xlim(start, t[-1])
        zoom.set_ylim(0, 1.15*max(np.rad2deg(v["angle"][t >= start]).max() for v in runs.values()))
        for i, row in enumerate(panels):
            for ax, title, unit in zip(row, ("本体角速度", "实际星体控制力矩", "飞轮转速"),
                                       ("°/s", "mN·m", "RPM")):
                ax.set(title=f'{"xyz"[i]} 轴{title}', ylabel=unit)
        for ax in fig.axes:
            ax.set_xlabel("时间（s）")
            ax.grid(alpha=0.45, color="#bccbd4", linewidth=0.7)
            ax.set_axisbelow(True)
            ax.xaxis.set_major_locator(MaxNLocator(6))
            if ax is not zoom:
                ax.set_xlim(0, t[-1])
        fig.savefig(path, dpi=style["dpi"])


def main():
    cfg = load_config(ROOT / "configs/nominal_3u.yaml")
    pd, lqr = PDController(cfg), LQRController(cfg)
    report = design_report(cfg, pd, lqr)
    for key in ("pd", "lqr_initial", "lqr_final"):
        print(key, "三轴极点（实部、虚部）", report[key]["poles_re_im"], flush=True)

    def run_pair():
        return {"pd": Simulator(cfg, pd).run(), "lqr": Simulator(cfg, lqr).run()}

    print("冻结参数预检", flush=True)
    check = fairness(cfg, run_pair())
    print("正式实验", flush=True)
    runs = {"pd": cached_trace(cfg, pd, {}), "lqr": cached_trace(cfg, lqr, {})}
    final = fairness(cfg, runs)
    scores = {name: summarize(cfg, data) for name, data in runs.items()}
    metrics = dict(settings={key: cfg[key] for key in ("stage5", "simulation", "spacecraft",
                   "reaction_wheel", "mekf", "sensors", "triad", "orbit", "magnetic", "disturbances")},
                   design=report, preflight=check, fairness=final, methods=scores)
    png = ROOT / "outputs/figures/stage5_exp2_pd_vs_lqr.png"
    output = ROOT / "outputs/metrics/stage5_exp2_pd_vs_lqr.json"
    for path in (png, output):
        path.parent.mkdir(parents=True, exist_ok=True)
    render(cfg, runs, png)
    output.write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(scores, indent=2))


if __name__ == "__main__":
    main()
