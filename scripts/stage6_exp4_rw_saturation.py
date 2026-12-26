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
from scripts.experiment_cache import cached_trace


def analytic(cfg):
    c = cfg["stage6"]["exp4"]
    j = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"])
    wheel = cfg["reaction_wheel"]
    h = wheel["max_momentum_n_m_s"]
    initial = j*np.deg2rad(c["scene_a"]["initial_omega_deg_s"])
    external = np.asarray(c["scene_b"]["constant_disturbance_b_n_m"])
    ratios = abs(initial)/h
    lower = h/wheel["max_torque_n_m"]
    times = [float(h/abs(v)) if v else None for v in external]
    result = dict(critical_rate_deg_s=np.rad2deg(h/j).tolist(),
                  initial_a_mn_m_s=(initial*1000).tolist(), ratios_a=ratios.tolist(),
                  minimum_s=lower, scene_a_lower_bound_s=[lower if v > 1 else None for v in ratios],
                  scene_b_ideal_balance_s=times)
    print("解析边界自检（仿真前）", flush=True)
    print("临界角速度（°/s）", result["critical_rate_deg_s"], flush=True)
    print("A 初始角动量（mN·m·s）及超限倍率", result["initial_a_mn_m_s"], ratios, flush=True)
    print("最快触顶下界（s）", lower, "B 各轴理论累积时间（s）", times, flush=True)
    if not (np.all(ratios[:2] > 1) and ratios[2] < 1 and times[0] is not None
            and times[0] < c["scene_b"]["duration_s"]):
        raise ValueError("配置未覆盖预期的消旋与累积饱和边界")
    return result


def stats(d, wheel, first, window, ideal):
    t = d["t"]
    hmax = wheel["max_momentum_n_m_s"]
    torque = wheel["max_torque_n_m"]
    e = np.rad2deg(d["angle"])
    exceed = abs(d["command"][:-1]) > torque
    clip = np.zeros_like(exceed) if ideal else exceed
    gate = d["gate"][:-1]

    def duration(mask):
        return dict(per_axis_s=(mask.sum(axis=0)*t[1]).tolist(),
                    any_axis_s=float(mask.any(axis=1).sum()*t[1]))

    def errors(mask):
        a = e[mask]
        if len(a) == 0:
            return None
        return dict(rmse_deg=float(np.sqrt(np.mean(a*a))), mean_deg=float(a.mean()),
                    peak_deg=float(a.max()))

    peak = np.max(abs(d["rpm"]), axis=0)
    hits = []
    for h in d["h_w"].T:
        idx = np.flatnonzero(abs(h) >= hmax)
        hits.append(float(t[idx[0]]) if idx.size else None)
    return dict(first_cap_s=[None]*3 if ideal else hits, first_nominal_crossing_s=hits,
                peak_rpm=peak.tolist(), peak_abs_h_n_m_s=abs(d["h_w"]).max(axis=0).tolist(),
                torque_clip=duration(clip), momentum_gate=duration(gate),
                saturation_union=duration(clip | gate), above_rated_command=duration(exceed),
                before=errors(t < first), after=errors(t >= first),
                tail=errors(t >= t[-1]-window), final_angle_deg=float(e[-1]),
                final_rate_deg_s=float(np.rad2deg(np.linalg.norm(d["omega"][-1]))))


def draw(cfg, traces, result, path):
    from matplotlib.figure import Figure
    from matplotlib import rc_context

    c = cfg["stage6"]["exp4"]
    with rc_context({"font.family": cfg["figure"]["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold"}):
        fig = Figure(figsize=c["figure_size_inches"], layout="constrained")
        axes = fig.subplots(4, 2)
        for col, (key, label) in enumerate((("scene_a", "A  消旋"), ("scene_b", "B  常值外扰累积"))):
            real, ideal = traces[key]
            t = real["t"]
            first = result[key]["first_real_cap_s"]
            momentum, rpm, torque, error = axes[:, col]
            for ax in axes[:, col]:
                ax.axvspan(first, t[-1], color="#f8eee6", zorder=-3)
                ax.axvline(first, color="#775335", ls=":", lw=1.2)
                ax.set_xlim(0, t[-1])
                ax.grid(alpha=0.24)
                ax.set_xlabel("时间（s）")
            for i, color in enumerate(("#165e90", "#bd4919", "#00806a")):
                momentum.plot(t, real["h_w"][:, i]*1000, color=color, lw=1.2, label="xyz"[i]+" 轴")
                rpm.plot(t, real["rpm"][:, i], color=color, lw=1.1)
                rpm.plot(t, ideal["rpm"][:, i], color=color, lw=1, ls="--")
            for sign in (-1, 1):
                momentum.axhline(sign*cfg["reaction_wheel"]["max_momentum_n_m_s"]*1000,
                                 color="#555555", lw=0.8, ls="--")
                rpm.axhline(sign*cfg["reaction_wheel"]["max_speed_rpm"], color="#555555", lw=0.8, ls=":")
            momentum.set(title=f"{label}   |   有限幅轮动量，首次触顶 {first:.2f} s",
                         ylabel="轮动量（mN·m·s）")
            momentum.legend(loc="lower left", ncol=3, fontsize=9)
            rpm.set(title="转速对比  ·  实线有限幅，虚线理想", ylabel="转速（RPM）")
            torque.plot(t, real["command"][:, 0]*1000, color="#ad410e", label="指令", lw=1.1)
            torque.plot(t, real["actual"][:, 0]*1000, color="#12588a", label="实际", lw=1)
            torque.set(title="有限幅组 x 轴星体控制力矩", ylabel="力矩（mN·m）")
            torque.legend(ncol=2, fontsize=9)
            for d, color, name in ((real, "#ad410e", "有限幅"), (ideal, "#12588a", "理想")):
                error.plot(t, np.rad2deg(d["angle"]), color=color, label=name, lw=1.3)
            error.set(title="真实指向误差  ·  着色表示首次触顶后", ylabel="误差角（°）")
            error.legend(ncol=2, fontsize=9)
        fig.savefig(path, dpi=cfg["figure"]["dpi"])


def main():
    cfg = load_config(ROOT/"configs/nominal_3u.yaml")
    c = cfg["stage6"]["exp4"]
    wheel = cfg["reaction_wheel"]
    bounds = analytic(cfg)
    result = dict(analytic=bounds, settings=c, common=cfg["stage6"]["common"],
                  wheel=wheel, pd=cfg["stage5"]["pd"], sensors=cfg["sensors"])
    traces = {}
    for name in ("scene_a", "scene_b"):
        case = {**cfg["stage6"]["common"], **c[name]}
        real, ideal = [cached_trace(cfg, PDController(cfg), dict(case, ideal_wheel=flag))
                       for flag in (False, True)]
        traces[name] = real, ideal
        idx = np.flatnonzero((abs(real["h_w"]) >= wheel["max_momentum_n_m_s"]).any(axis=1))
        if not idx.size:
            raise ValueError("有限幅飞轮未触顶")
        first = float(real["t"][idx[0]])
        actual = stats(real, wheel, first, c["steady_window_s"], False)
        unlimited = stats(ideal, wheel, first, c["steady_window_s"], True)
        expected = bounds["scene_a_lower_bound_s" if name == "scene_a" else "scene_b_ideal_balance_s"]
        delta = [a-b if a is not None and b is not None else None
                 for a, b in zip(actual["first_cap_s"], expected)]
        result[name] = dict(first_real_cap_s=first, measured_minus_reference_s=delta,
                            real=actual, ideal=unlimited)
        if name == "scene_a":
            extra = cached_trace(cfg, PDController(cfg), dict(case, ideal_wheel=True,
                                 duration_s=c["ideal_a_check_s"]))
            np.testing.assert_array_equal(extra["angle"][:len(ideal["t"])], ideal["angle"])
            detail = stats(extra, wheel, first, c["steady_window_s"], True)
            outside = np.flatnonzero(np.rad2deg(extra["angle"]) > c["ideal_limit_deg"])
            settled = outside[-1]+1 if outside.size else 0
            result[name]["ideal_extended_check"] = dict(duration_s=c["ideal_a_check_s"],
                last_window=detail["tail"], main_window_passed=unlimited["tail"]["rmse_deg"] < c["ideal_limit_deg"],
                settled_s=float(extra["t"][settled]) if settled < len(extra["t"]) else None)
        print(name, actual["first_cap_s"], actual["tail"], unlimited["tail"], flush=True)
    base = ROOT/"outputs"
    for folder in ("figures", "metrics"):
        (base/folder).mkdir(parents=True, exist_ok=True)
    (base/"metrics/stage6_exp4_rw_saturation.json").write_text(
        json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    draw(cfg, traces, result, base/"figures/stage6_exp4_rw_saturation.png")


if __name__ == "__main__":
    main()
