from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))

from cubesat_adcs.config import load_config
from cubesat_adcs.sim.monte_carlo import experiment


def plot(cfg, result, curves, base):
    from matplotlib import rc_context
    from matplotlib.figure import Figure

    t = np.array(result["time_s"])
    style = cfg["figure"]
    size = cfg["stage7"]["figure_size_inches"]
    names = ("pd", "lqr")
    colors = ("#135a90", "#ba4718")
    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlepad": 9}):
        fig = Figure(figsize=size, layout="constrained")
        axes = fig.subplots(2, 2)
        for col, (name, color) in enumerate(zip(names, colors)):
            envelope = result["methods"][name]["envelope_deg"]
            for row in range(2):
                ax = axes[row, col]
                ax.plot(t, curves[name].T, color="#8b969f", lw=0.55, alpha=0.48)
                ax.fill_between(t, envelope["p05"], envelope["p95"], color=color,
                                alpha=0.21, label="5%–95% 分位带")
                ax.plot(t, envelope["p50"], lw=1.7, color=color, label="中位数")
                ax.set_xlabel("时间（s）")
                ax.set_ylabel("真实指向误差角（°）")
                ax.grid(alpha=0.2)
                if row:
                    start = cfg["stage5"]["detail_window_s"][0]
                    ax.set_xlim(start, t[-1])
                    ax.set_ylim(bottom=0, top=1.05*curves[name][:, t >= start].max())
                    ax.axhline(cfg["stage5"]["settling_fraction"]*curves[name][0, 0],
                               color="#58534e", ls=":", label="2% 调节带上界")
                    ax.set_title(name.upper()+"  机动后段与稳态")
                else:
                    ax.set(xlim=(0, t[-1]), ylim=(0, None), title=name.upper()+"  完整机动")
                ax.legend(frameon=False, loc="upper right")
        fig.suptitle(f"满惯量失配下的真实指向误差  |  灰线为 {result['accepted']} 组配对轨迹",
                     fontsize=16, fontweight="bold")
        fig.savefig(base/"exp6_monte_carlo_envelope.png", dpi=style["dpi"])

        fig = Figure(figsize=size, layout="constrained")
        titles = ("2% 调节时间（s）", "进带后最大回升（°）", "稳态指向 RMSE（°）")
        for ax, key, title in zip(fig.subplots(1, 3),
                                  ("settling_s", "overshoot_deg", "steady_rmse_deg"), titles):
            data = [[row[n][key] for row in result["samples"] if row[n][key] is not None] for n in names]
            boxes = ax.boxplot(data, patch_artist=True, widths=0.5, showfliers=False,
                               medianprops=dict(color="#142735", linewidth=2))
            for i, (box, color, values) in enumerate(zip(boxes["boxes"], colors, data), 1):
                box.set(facecolor=color, alpha=0.22, edgecolor=color)
                x = i + 0.13*np.sin(np.arange(len(values))*2.4)
                ax.scatter(x, values, color=color, alpha=0.7, s=14)
            ax.set_xticks([1, 2], labels=["PD", "LQR"])
            ax.set_title(title)
            ax.grid(axis="y", alpha=0.25)
        fig.suptitle("配对蒙特卡洛性能分布  |  散点表示各次有效测量，横线为中位数",
                     fontsize=16, fontweight="bold")
        fig.savefig(base/"exp6_metrics_distribution.png", dpi=style["dpi"])


def main():
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    result, curves = experiment(cfg)
    base = ROOT/"outputs"
    (base/"metrics").mkdir(parents=True, exist_ok=True)
    # 将 NumPy 比较产生的布尔值和累计计数转换为标准 JSON 标量。
    for row in result["samples"]:
        for key in ("pd", "lqr"):
            row[key]["success"] = bool(row[key]["success"])
    for values in result["methods"].values():
        values["success_count"] = int(values["success_count"])
        values["success_percent"] = float(values["success_percent"])
    encoded = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
    plot(cfg, result, curves, base)
    (base/"metrics/stage7_exp6_monte_carlo.json").write_text(
        encoded, encoding="utf-8")
    for name, m in result["methods"].items():
        print(name, {k: v for k, v in m.items() if k != "envelope_deg"})


if __name__ == "__main__":
    main()
