from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))

from cubesat_adcs.config import load_config
from cubesat_adcs.dynamics.rigid_body import propagate
from cubesat_adcs.environment.disturbances import torques_b
from cubesat_adcs.environment.magnetic import field_i
from cubesat_adcs.environment.orbit import position_i, sun_valid
from cubesat_adcs.estimators.baselines import GyroOnly, static_triad
from cubesat_adcs.estimators.mekf import MEKF, attitude_error
from cubesat_adcs.math_utils.quaternion import from_euler, to_matrix, error_angle
from cubesat_adcs.sensors.gyro import Gyro
from cubesat_adcs.sensors.magnetometer import Magnetometer
from cubesat_adcs.sensors.sun_sensor import SunSensor
from cubesat_adcs.types import TrueState


def simulate(cfg):
    c, s = cfg["stage4"], cfg["sensors"]
    dt = cfg["simulation"]["dt_sim_s"]
    gdt = s["gyro"]["dt_s"]
    stride = round(gdt/dt)
    slow = round(s["magnetometer"]["dt_s"]/gdt)
    steps = round(c["duration_s"]/dt)
    if (stride != 2 or steps % stride or not np.isclose(steps*dt, c["duration_s"])
            or not np.isclose(slow*gdt, s["magnetometer"]["dt_s"])
            or s["sun_sensor"]["dt_s"] != s["magnetometer"]["dt_s"]):
        raise ValueError("本实验要求每个陀螺区间含两步真值，双矢量同时采样且落在陀螺时刻")
    grid = np.arange(steps+1)*dt
    pos = position_i(grid, cfg["orbit"])
    field = field_i(grid, pos, cfg["magnetic"])
    visible = sun_valid(pos, cfg["orbit"])
    sun_i = np.asarray(cfg["orbit"]["sun_i"])
    j = np.array(cfg["spacecraft"]["inertia_diag_kg_m2"])
    truth = TrueState(0., from_euler(*np.deg2rad(c["initial_euler_deg"])),
                      np.deg2rad(c["initial_omega_deg_s"]), np.zeros(3))
    t = grid[::stride]
    quats = np.empty((len(t), 4))
    rates = np.empty((len(t)-1, 3))
    quats[0] = truth.q_ib
    for i in range(steps):
        torque = torques_b(grid[i], pos[i], field[i], to_matrix(truth.q_ib), cfg)["total"]
        truth, _ = propagate(truth, dt, j, tau_d=torque)
        # 陀螺区间平均角速率使用中点近似，完整区间末端才形成预测。
        if i % stride == 0:
            rates[i//stride] = truth.omega_b
        else:
            quats[(i+1)//stride] = truth.q_ib

    gyro = Gyro(s["gyro"])
    readings, biases = gyro.sample(rates)
    biases = np.vstack((biases, gyro.bias))
    magnet = Magnetometer(s["magnetometer"])
    solar = SunSensor(s["sun_sensor"])
    observations = {}
    for k in range(0, len(t), slow):
        i = k*stride
        r = to_matrix(quats[k])
        _, mag_b = magnet.sample(r.T @ field[i])
        sun_b = solar.sample(r.T @ sun_i, bool(visible[i]))
        observations[k] = (sun_i, sun_b, field[i], mag_b)

    limit = cfg["triad"]["min_angle_deg"]
    q0 = static_triad(*observations[0], limit)
    raw = GyroOnly(q0, gdt)
    estimator = MEKF(q0, cfg)
    angles = np.full((len(t), 3), np.nan)
    errors = np.empty((len(t), 6))
    sigma = np.empty_like(errors)
    for k, q in enumerate(quats):
        if k:
            estimator.predict(readings[k-1])
            raw.predict(readings[k-1])
        if k in observations:
            obs = observations[k]
            if k:
                estimator.update(*obs)
            static = static_triad(*obs, limit) if k else q0
            if static is not None:
                angles[k, 2] = error_angle(q, static)
        est = estimator.state()
        errors[k, :3] = attitude_error(q, est.q_ib_hat)
        errors[k, 3:] = biases[k] - est.bias_g_hat
        sigma[k] = np.sqrt(np.diag(est.cov))
        angles[k, :2] = np.linalg.norm(errors[k, :3]), error_angle(q, raw.q)
    return dict(t=t, lit=visible[::stride], angles=np.rad2deg(angles),
                errors=np.rad2deg(errors), sigma=np.rad2deg(sigma),
                bias=np.rad2deg(biases), obs_stride=slow, truth_steps=steps)


def recovery(t, angle, exit_index, cfg):
    """首次达到门限且连续保持指定时长，以首个合格时刻计时。"""
    count = int(np.ceil(cfg["recovery_hold_s"]/(t[1]-t[0]))) + 1
    ok = angle[exit_index:] <= cfg["recovery_threshold_deg"]
    if len(ok) < count:
        return None
    hits = np.flatnonzero(np.convolve(ok.astype(int), np.ones(count, int), "valid") == count)
    return float(t[exit_index+hits[0]] - t[exit_index]) if len(hits) else None


def summarize(data, cfg):
    t, lit, angles = data["t"], data["lit"], data["angles"]
    errors, sigma = data["errors"], data["sigma"]
    c = cfg["stage4"]
    steady = t >= t[-1]-c["steady_window_s"]
    dark = np.flatnonzero(~lit)
    start, end = dark[0], dark[-1]+1
    common = np.isfinite(angles).all(axis=1)
    stride = data["obs_stride"]
    result = dict(settings={k: cfg[k] for k in ("stage4", "mekf", "sensors", "simulation",
                                                "spacecraft", "disturbances", "triad",
                                                "orbit", "magnetic")},
                  truth_steps=data["truth_steps"], gyro_samples=len(t)-1,
                  vector_epochs=len(t[::stride]), sun_missing=int((~lit[::stride]).sum()),
                  daylight_triad_rejected=int(lit[::stride].sum()-common.sum()),
                  eclipse_s=[float(t[start]), float(t[end])],
                  eclipse_duration_s=float(t[end]-t[start]),
                  common_samples=int(common.sum()), methods={})
    for i, name in enumerate(("mekf", "gyro_only", "triad")):
        a = angles[:, i]
        scores, counts = {}, {}
        for label, mask in (("full", np.ones_like(lit)), ("sunlight", lit),
                            ("eclipse", ~lit), ("common", common)):
            values = a[mask & np.isfinite(a)]
            counts[label] = len(values)
            scores[label] = float(np.sqrt(np.mean(values**2))) if len(values) else None
        metrics = dict(samples=counts, rmse_deg=scores, eclipse_peak_deg=None,
                       eclipse_growth_deg=None, recovery_s=None, first_valid_after_exit_s=None,
                       steady_bias_mean_deg_s=None, steady_bias_rmse_deg_s=None,
                       attitude_3sigma_fraction=None, bias_3sigma_fraction=None)
        if i < 2:
            peak = float(a[start:end].max())
            metrics.update(eclipse_peak_deg=peak,
                           eclipse_growth_deg=max(0., peak-float(a[start])),
                           recovery_s=recovery(t, a, end, c))
        else:
            hits = np.flatnonzero(np.isfinite(a[end:]))
            if len(hits):
                metrics["first_valid_after_exit_s"] = float(t[end+hits[0]]-t[end])
        result["methods"][name] = metrics
    b = errors[steady, 3:]
    coverage = (abs(errors) <= 3*sigma).mean(axis=0)
    result["methods"]["mekf"].update(
        steady_bias_mean_deg_s=b.mean(axis=0).tolist(),
        steady_bias_rmse_deg_s=np.sqrt((b*b).mean(axis=0)).tolist(),
        attitude_3sigma_fraction=coverage[:3].tolist(), bias_3sigma_fraction=coverage[3:].tolist())
    return result


def plot(data, metrics, cfg, path):
    from matplotlib import rc_context
    from matplotlib.figure import Figure

    t, angles = data["t"], data["angles"]
    errors, sigma, bias = data["errors"], data["sigma"], data["bias"]
    style = cfg["figure"]
    blue, red, green = "#125788", "#b5471c", "#087964"
    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlepad": 8}):
        fig = Figure(figsize=cfg["stage4"]["figure_size_inches"], layout="constrained")
        grid = fig.add_gridspec(4, 2, height_ratios=[1.4, 1, 1, 1])
        top = fig.add_subplot(grid[0, :])
        left = [fig.add_subplot(grid[j, 0]) for j in range(1, 4)]
        right = [fig.add_subplot(grid[j, 1]) for j in range(1, 4)]
        for ax in [top] + left + right:
            ax.axvspan(*metrics["eclipse_s"], color="#dce0e4", zorder=-3)
            ax.set_xlim(0, t[-1])
            ax.grid(alpha=0.35, color="#a6b7c4")
            ax.set_axisbelow(True)
        top.plot(t, angles[:, 0], color=blue, lw=1, label="MEKF", zorder=3)
        top.plot(t, angles[:, 1], color=red, lw=1.5, label="纯陀螺积分")
        top.scatter(t, angles[:, 2], s=3, color=green, alpha=0.55, label="逐拍 TRIAD")
        top.set(yscale="log", ylabel="姿态误差角（°，对数刻度）",
                title="单圈无控翻滚下的姿态估计误差   |   灰色区域为地影")
        top.legend(loc="lower center", ncol=3, framealpha=0.95)
        top.set_ylim(bottom=np.nanmin(angles[angles > 0])/3)
        for i, (a, b) in enumerate(zip(left, right)):
            axis = "xyz"[i]
            bound = 3*sigma[:, i]
            a.fill_between(t, -bound, bound, color="#88bde5", alpha=0.42)
            a.plot(t, bound, lw=0.8, color=blue, ls="--")
            a.plot(t, -bound, lw=0.8, color=blue, ls="--")
            a.plot(t, errors[:, i], color=blue, lw=0.8)
            a.set_yscale("symlog", linthresh=np.median(bound))
            a.set_yticks([-10., -1., 0., 1., 10.], labels=["−10", "−1", "0", "1", "10"])
            a.set(title=f"{axis} 轴右乘姿态误差与 ±3σ 包络", ylabel="角误差（°，对称对数）")
            b.plot(t, bias[:, i], color=red, lw=1.1, label="真值")
            b.plot(t, bias[:, i]-errors[:, i+3], color=blue, lw=0.9, label="估计")
            b.set(title=f"{axis} 轴陀螺零偏收敛", ylabel="零偏（°/s）")
            b.legend(loc="upper left", ncol=2, framealpha=0.9)
            zoom = cfg["stage4"]["bias_zoom_s"]
            mask = t <= zoom
            inset = b.inset_axes([0.62, 0.65 if i != 2 else 0.12, 0.35, 0.28])
            inset.plot(t[mask], bias[mask, i], color=red, lw=1)
            inset.plot(t[mask], bias[mask, i]-errors[mask, i+3], color=blue, lw=0.9)
            inset.set_xticks([0., zoom], labels=["0", f"{zoom:g} s"])
            inset.tick_params(labelsize=8, pad=1)
        for ax in [top, left[-1], right[-1]]:
            ax.set_xlabel("时间（s）")
        fig.savefig(path, dpi=style["dpi"])


def main():
    cfg = load_config(ROOT / "configs/nominal_3u.yaml")
    data = simulate(cfg)
    metrics = summarize(data, cfg)
    png = ROOT / "outputs/figures/stage4_exp1_estimation.png"
    output = ROOT / "outputs/metrics/stage4_exp1_estimation.json"
    for path in (png, output):
        path.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(metrics["methods"], indent=2), flush=True)
    plot(data, metrics, cfg, png)


if __name__ == "__main__":
    main()
