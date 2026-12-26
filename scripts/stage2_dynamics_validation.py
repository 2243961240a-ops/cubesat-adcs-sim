from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))

from cubesat_adcs.actuators.reaction_wheel import ReactionWheel
from cubesat_adcs.config import load_config
from cubesat_adcs.dynamics.rigid_body import propagate
from cubesat_adcs.math_utils.quaternion import exp_map, to_matrix
from cubesat_adcs.types import TrueState


def grid(duration, step):
    n = round(duration / step)
    if n < 1 or not np.isclose(n * step, duration, rtol=0, atol=np.spacing(duration)):
        raise ValueError("时长须为正步长的整数倍")
    return np.arange(n + 1) * step


def trajectory(cfg, exchange=False):
    c = cfg["stage2"]
    j = np.array(cfg["spacecraft"]["inertia_diag_kg_m2"])
    state = TrueState(0., exp_map(c["initial_rotvec_rad"]),
                      np.deg2rad(c["initial_rate_deg_s"]), np.zeros(3))
    wheel = ReactionWheel(**cfg["reaction_wheel"]) if exchange else None
    duration = c["exchange_duration_s"] if exchange else c["free_duration_s"]
    t = grid(duration, c["step_s"])
    command = np.array(c["body_command_n_m"])
    raw = np.zeros(3)
    rates, momenta, wheels, norms, blocked = [], [], [], [], []
    for i, time in enumerate(t):
        if i:
            args = {}
            if exchange:
                cmd = command if t[i-1] < c["reverse_at_s"] else -command
                args = dict(wheel=wheel, body_command=cmd, raw=raw)
            state, out = propagate(state, c["step_s"], j, **args)
            if exchange:
                raw = out.tau_w_raw
                blocked.append(out.saturated)
        rates.append(state.omega_b)
        wheels.append(state.h_w)
        momenta.append(to_matrix(state.q_ib) @ (j * state.omega_b + state.h_w))
        norms.append(abs(np.linalg.norm(state.q_ib) - 1))
    omega, h_i, h_w = map(np.asarray, (rates, momenta, wheels))
    scale = np.linalg.norm(h_i[0])
    delta = h_i - h_i[0]
    vector = np.linalg.norm(delta, axis=1) / scale
    magnitude = (np.linalg.norm(h_i, axis=1) - scale) / scale
    stats = dict(initial_H_I_n_m_s=h_i[0].tolist(),
                 max_abs_component_drift_n_m_s=np.max(abs(delta), axis=0).tolist(),
                 max_relative_vector_drift=float(max(vector)),
                 max_relative_norm_drift=float(max(abs(magnitude))),
                 max_quaternion_norm_error=float(max(norms)), steps=len(t)-1)
    arrays = dict(t=t, omega=omega, vector=vector, magnitude=magnitude, wheel=h_w)
    if exchange:
        stats.update(blocked_samples_per_axis=np.sum(blocked, axis=0).tolist(),
                     peak_abs_momentum_n_m_s=np.max(abs(h_w), axis=0).tolist())
    else:
        energy = 0.5 * np.sum(j * omega**2, axis=1)
        arrays["energy"] = (energy - energy[0]) / energy[0]
        stats.update(initial_energy_j=float(energy[0]),
                     max_relative_energy_drift=float(max(abs(arrays["energy"]))))
    return stats, arrays


def axis_errors(cfg):
    c = cfg["stage2"]
    j = np.array(cfg["spacecraft"]["inertia_diag_kg_m2"])
    times = grid(c["axis_duration_s"], c["step_s"])
    errors = []
    for axis in np.eye(3):
        torque = c["axis_torque_n_m"] * axis
        initial = axis * np.deg2rad(c["initial_rate_deg_s"])
        state = TrueState(0., exp_map(np.zeros(3)), initial, np.zeros(3))
        peak = 0.
        for t in times[1:]:
            state, _ = propagate(state, c["step_s"], j, tau_d=torque)
            peak = max(peak, np.linalg.norm(state.omega_b - (initial + torque*t/j)))
        errors.append(float(peak))
    return errors


def step_response(cfg):
    c = cfg["stage2"]
    j = np.array(cfg["spacecraft"]["inertia_diag_kg_m2"])
    wheel = ReactionWheel(**cfg["reaction_wheel"])
    command = np.array(c["body_command_n_m"])
    state = TrueState(0., exp_map(np.zeros(3)), np.zeros(3), np.zeros(3))
    times = grid(c["response_duration_s"], c["response_step_s"])
    raw = np.zeros(3)
    peak = 0.
    for t in times[1:]:
        state, out = propagate(state, c["response_step_s"], j, wheel=wheel,
                               body_command=command, raw=raw)
        raw = out.tau_w_raw
        expected = wheel.target(command) * (1 - np.exp(-t/wheel.first_order_time_const_s))
        peak = max(peak, np.max(abs(out.tau_w_actual - expected)))
    return float(peak)


def plot(cfg, free, exchange, path):
    from matplotlib.figure import Figure
    from matplotlib import rc_context
    from matplotlib.ticker import ScalarFormatter

    style = cfg["figure"]
    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlepad": 12}):
        fig = Figure(figsize=cfg["stage2"]["figure_size_inches"], layout="constrained")
        (rates, drift), (wheel, total) = fig.subplots(2, 2)
        colors = ["#15588c", "#c14f1f", "#008373"]
        for i, color in enumerate(colors):
            rates.plot(free["t"], np.rad2deg(free["omega"][:, i]), color=color,
                       label=["x 轴", "y 轴", "z 轴"][i])
            wheel.plot(exchange["t"], exchange["wheel"][:, i]*1000, color=color)
        rates.set(title="（a）自由翻滚时的本体系角速度", ylabel="角速度（°/s）")
        rates.legend(ncol=3, frameon=False, loc="lower center")
        rates.margins(y=0.17)
        limit = cfg["reaction_wheel"]["max_momentum_n_m_s"] * 1000
        for y in (-limit, limit):
            wheel.axhline(y, ls="--", color="#718194", lw=1)
        wheel.axvline(cfg["stage2"]["reverse_at_s"], ls=":", color="#333333")
        wheel.set(title="（c）轮动量触限与反向卸载", ylabel="轮动量（mN·m·s）")
        for ax, series in [(drift, free), (total, exchange)]:
            ax.plot(series["t"], series["vector"], color=colors[0], label="角动量矢量")
            ax.plot(series["t"], abs(series["magnitude"]), color=colors[1],
                    ls="--", label="角动量模长")
            fmt = ScalarFormatter(useMathText=True)
            fmt.set_powerlimits((0, 0))
            ax.yaxis.set_major_formatter(fmt)
            ax.set_ylabel("相对漂移绝对值")
        drift.plot(free["t"], abs(free["energy"]), color=colors[2], ls=":", label="动能")
        drift.set_title("（b）自由翻滚守恒误差")
        total.set_title("（d）星体与飞轮总角动量守恒误差")
        for ax in (drift, total):
            ax.set_ylim(top=ax.get_ylim()[1] * 1.18)
            ax.legend(frameon=False, loc="upper center", ncol=3)
        for ax in (rates, drift, wheel, total):
            ax.set_xlabel("时间（s）")
            ax.grid(color="#dee6ea", linewidth=0.7)
            ax.set_axisbelow(True)
            ax.margins(x=0)
        fig.savefig(path, dpi=style["dpi"])


def main():
    cfg = load_config(ROOT / "configs/nominal_3u.yaml")
    free_stats, free = trajectory(cfg)
    exchange_stats, exchange = trajectory(cfg, True)
    error = step_response(cfg)
    data = dict(settings={k: cfg[k] for k in ("spacecraft", "reaction_wheel", "stage2")},
                free_tumble=free_stats, wheel_exchange=exchange_stats,
                max_axis_rate_error_rad_s=axis_errors(cfg),
                max_step_error_n_m=error,
                max_step_error_fraction=error/cfg["reaction_wheel"]["max_torque_n_m"])
    png = ROOT / "outputs/figures/stage2_free_tumble_conservation.png"
    metrics = ROOT / "outputs/metrics/stage2_dynamics_validation.json"
    for path in (png, metrics):
        path.parent.mkdir(parents=True, exist_ok=True)
    plot(cfg, free, exchange, png)
    metrics.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    print(metrics.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
