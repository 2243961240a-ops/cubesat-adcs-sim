from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))

from cubesat_adcs.config import load_config
from cubesat_adcs.math_utils import quaternion as quat
from cubesat_adcs.math_utils.integrators import rk4_step


def experiment(c: dict) -> dict:
    """比较相同终点的全局误差，另记录全轨迹的最大误差。"""
    end = c["duration_s"]
    rate, amp = c["decay_rate_per_s"], c["decay_initial"]
    freq, a = c["oscillator_rad_s"], c["oscillator_amplitude"]
    omega = np.array(c["body_rate_rad_s"])
    pure = np.r_[0., omega]
    q0 = quat.exp_map(c["initial_rotvec_rad"])
    axis = omega / np.linalg.norm(omega)

    def exact_attitude(t):
        half = np.linalg.norm(omega) * t / 2
        return quat.multiply(q0, np.r_[np.cos(half), axis * np.sin(half)])

    def distance(x, y):
        return float(np.linalg.norm(x - y))

    cases = {
        "decay": (lambda t, y: -rate * y,
                  lambda t: np.array([amp * np.exp(-rate * t)]), None, distance),
        "oscillator": (lambda t, y: np.array([y[1], -freq**2 * y[0]]),
                       lambda t: a * np.array([np.cos(freq*t), -freq*np.sin(freq*t)]),
                       None, distance),
        "quaternion": (lambda t, q: quat.multiply(q, pure) / 2,
                       exact_attitude, quat.normalize, quat.error_angle),
    }
    result = {"settings": c, "cases": {}}
    for name, (rhs, exact, project, metric) in cases.items():
        rows = []
        for h in c["steps_s"]:
            n = round(end / h)
            if n < 1 or not np.isclose(n*h, end, rtol=0, atol=c["tolerance"]):
                raise ValueError("每个步长都必须整分实验时长")
            state = exact(0)
            errors, norms = [], []
            for i in range(n):
                state = rk4_step(rhs, i*h, state, h, project)
                errors.append(metric(state, exact((i+1)*h)))
                if project:
                    norms.append(float(abs(np.linalg.norm(state) - 1)))
            row = dict(step_s=h, steps=n, final_error=errors[-1], max_error=max(errors))
            if norms:
                row["max_norm_error"] = max(norms)
            rows.append(row)
        values = np.array([r["final_error"] for r in rows])
        if not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("双对数拟合需要有限正误差")
        p, intercept = np.polyfit(np.log(c["steps_s"]), np.log(values), 1)
        result["cases"][name] = dict(order=float(p), log_intercept=float(intercept),
                                      samples=rows)
    return result


def plot(data, style, path):
    from matplotlib.figure import Figure
    from matplotlib import rc_context, font_manager

    fonts = [style["font"], "Noto Sans CJK SC", "SimHei", "DejaVu Sans"]
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in fonts if f in available)
    with rc_context({"font.family": font, "axes.unicode_minus": False}):
        fig = Figure(figsize=style["size_inches"], layout="constrained")
        ax = fig.subplots()
        h = np.array(data["settings"]["steps_s"])
        labels = ["指数衰减", "简谐振子", "四元数姿态角（rad）"]
        for case, label, marker, color in zip(data["cases"].values(), labels,
                                              "os^", ["#1565ad", "#c4501f", "#008376"]):
            y = [row["final_error"] for row in case["samples"]]
            fit = np.exp(case["log_intercept"]) * h**case["order"]
            ax.loglog(h, fit, color=color, linewidth=1.6)
            ax.scatter(h, y, marker=marker, color=color, zorder=3,
                       label=f"{label}    p = {case['order']:.4f}")
        ax.set_xticks(h, labels=[f"{v:g}" for v in h])
        ax.minorticks_off()
        ax.grid(color="#dce3ea")
        ax.set_axisbelow(True)
        ax.set_xlabel("积分步长 h（s）")
        ax.set_ylabel("终点绝对误差")
        ax.set_title("RK4 全局误差收敛阶   |   散点为实测值，直线为双对数拟合", pad=14)
        ax.legend(loc="upper left", frameon=False)
        fig.savefig(path, dpi=style["dpi"])


def main():
    cfg = load_config(ROOT / "configs/nominal_3u.yaml")
    data = experiment(cfg["convergence"])
    base = ROOT / "outputs"
    png = base / "figures/stage1_rk4_convergence.png"
    metrics = base / "metrics/stage1_rk4_convergence.json"
    for path in (png, metrics):
        path.parent.mkdir(parents=True, exist_ok=True)
    plot(data, cfg["figure"], png)
    metrics.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    for name, result in data["cases"].items():
        print(name, result["order"])


if __name__ == "__main__":
    main()
