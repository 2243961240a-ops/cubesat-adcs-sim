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
from scripts.experiment_cache import cached_trace


def analyze(d, cfg):
    c = cfg["stage6"]["exp5"]
    limit = cfg["reaction_wheel"]["max_momentum_n_m_s"]
    peak = abs(d["h_w"]).max(axis=0)
    if not np.all(peak < limit) or d["gate"].any():
        raise ValueError("窗口内轮动量触限，不能用于未饱和刚度分析")
    mask = d["t"] >= c["steady_start_s"]
    angle = np.rad2deg(d["angle"][mask])
    t = d["t"][mask]/60
    h = d["h_w"][mask]*1000
    slope, intercept = np.polyfit(t, h, 1)
    fitted = t[:, None]*slope + intercept
    residual = np.sum((fitted-h)**2, axis=0)
    total = np.sum((h-h.mean(axis=0))**2, axis=0)
    r2 = [float(1-a/b) if b else None for a, b in zip(residual, total)]
    # 从末拍实测动量沿局部拟合斜率，向对应符号的边界外推。
    eta = [float((np.sign(v)*limit*1000-x)/v) if v else None for x, v in zip(h[-1], slope)]
    candidates = [(value, i) for i, value in enumerate(eta) if value is not None]
    if not candidates:
        raise ValueError("三轴动量斜率均为零，无法推算触顶时间")
    remaining, i = min(candidates)
    return dict(steady_mean_deg=float(angle.mean()), steady_rmse_deg=float(np.sqrt(np.mean(angle**2))),
                peak_h_n_m_s=peak.tolist(), peak_fraction=float(peak.max()/limit),
                slope_mn_m_s_per_min=slope.tolist(), intercept_mn_m_s=intercept.tolist(),
                r_squared=r2, final_h_mn_m_s=h[-1].tolist(), remaining_min_per_axis=eta,
                limiting_axis="xyz"[i], extrapolated_first_hit_min=float(t[-1]+remaining),
                zero_to_limit_cycle_min=float(limit*1000/abs(slope).max()))


def draw(cfg, traces, results, path):
    from matplotlib.figure import Figure
    from matplotlib import rc_context

    c = cfg["stage6"]["exp5"]
    factors = c["disturbance_multipliers"]
    with rc_context({"font.family": cfg["figure"]["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold"}):
        fig = Figure(figsize=c["figure_size_inches"], layout="constrained")
        (err, cycle), fits = fig.subplots(2, 2)
        idx = np.arange(len(factors))
        for j, (name, color) in enumerate((("PD", "#145987"), ("LQR", "#c4511c"))):
            rows = results[name]
            for ax, key, fmt in ((err, "steady_rmse_deg", "%.3f"), (cycle, "zero_to_limit_cycle_min", "%.1f")):
                bars = ax.bar(idx+(j-0.5)*0.36, [m[key] for m in rows], width=0.36,
                              color=color, label=name)
                ax.bar_label(bars, fmt=fmt, padding=3)
            a = fits[j]
            for d, m, factor, line in zip(traces[name], rows, factors, ("#166391", "#008474", "#be481b")):
                i = "xyz".index(m["limiting_axis"])
                t = d["t"]/60
                use = d["t"] >= c["steady_start_s"]
                label = f'{factor:g}×  {"xyz"[i]} 轴   k = {m["slope_mn_m_s_per_min"][i]:+.4f}'
                a.plot(t, d["h_w"][:, i]*1000, color=line, lw=1.5, label=label)
                a.plot(t[use], t[use]*m["slope_mn_m_s_per_min"][i]+m["intercept_mn_m_s"][i],
                       color="#252b37", lw=1, ls="--")
            a.set(title=f"{name}  预计最先触限轴的动量与线性拟合（虚线）",
                  xlabel="时间（min）", ylabel="轮动量（mN·m·s）")
            a.legend(frameon=True, fontsize=9)
        err.set(title="稳态指向误差", ylabel="RMSE（°）")
        cycle.set(title="从零动量至满量程的线性外推周期", ylabel="估算周期（min）")
        for ax in (err, cycle):
            ax.set_xticks(idx, labels=[f"{x:g}×" for x in factors])
            ax.set_xlabel("标称环境外扰倍率")
            ax.margins(y=0.18)
            ax.legend(ncol=2)
        for ax in fig.axes:
            ax.grid(axis="y", alpha=0.27)
            ax.set_axisbelow(True)
        fig.supxlabel("斜率 k 的单位为 mN·m·s/min   |   外推忽略轨道周期内磁场反转造成的抵消", fontsize=11)
        fig.savefig(path, dpi=cfg["figure"]["dpi"])


def main():
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    stage = cfg["stage6"]
    c = stage["exp5"]
    results, traces = {}, {}
    for name, cls in (("PD", PDController), ("LQR", LQRController)):
        results[name], traces[name] = [], []
        for factor in c["disturbance_multipliers"]:
            case = dict(stage["common"], duration_s=c["duration_s"], disturbance_scale=factor)
            d = cached_trace(cfg, cls(cfg), case)
            row = analyze(d, cfg)
            traces[name].append(d)
            results[name].append(dict(multiplier=factor, **row))
            print(name, factor, row["steady_rmse_deg"], row["peak_fraction"],
                  row["slope_mn_m_s_per_min"], row["extrapolated_first_hit_min"], flush=True)
    metrics = dict(settings=c, common=stage["common"], sensors=cfg["sensors"],
                   disturbances=cfg["disturbances"], wheel=cfg["reaction_wheel"],
                   controllers={key: cfg["stage5"][key] for key in ("pd", "lqr")},
                   note="局部线性外推估计，忽略轨道周期磁场反转抵消效应，未执行实际卸载。", methods=results)
    base = ROOT/"outputs"
    for folder in ("figures", "metrics"):
        (base/folder).mkdir(parents=True, exist_ok=True)
    (base/"metrics/stage6_exp5_disturbance.json").write_text(
        json.dumps(metrics, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    draw(cfg, traces, results, base/"figures/stage6_exp5_disturbance.png")


if __name__ == "__main__":
    main()
