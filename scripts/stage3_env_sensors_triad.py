from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))

from cubesat_adcs.config import load_config
from cubesat_adcs.environment.disturbances import torques_b
from cubesat_adcs.environment.magnetic import field_i
from cubesat_adcs.environment.orbit import period_s, position_i, sun_valid
from cubesat_adcs.estimators.triad import triad
from cubesat_adcs.math_utils.quaternion import exp_map, to_matrix, error_angle, normalize
from cubesat_adcs.sensors.gyro import Gyro
from cubesat_adcs.sensors.magnetometer import Magnetometer
from cubesat_adcs.sensors.sun_sensor import SunSensor


def statistics(cfg):
    """使用独立重置的传感器做静态大样本标定，避免改变轨道实验抽样。"""
    s = cfg["sensors"]
    n = cfg["stage3"]["statistics_samples"]
    gyro = Gyro(s["gyro"])
    readings, bias = gyro.sample(np.zeros((n, 3)))
    white = readings - bias
    increments = np.diff(np.vstack((bias, gyro.bias)), axis=0)
    stats = dict(samples=n, white_mean_rad_s=white.mean(axis=0).tolist(),
                 white_std_rad_s=white.std(axis=0, ddof=1).tolist(),
                 expected_white_std_rad_s=float(gyro.white_std),
                 bias_increment_var_rad2_s2=increments.var(axis=0, ddof=1).tolist(),
                 expected_bias_increment_var_rad2_s2=float(gyro.walk_std**2))
    reference = np.broadcast_to([0., 0., 1.], (n, 3))
    sun = SunSensor(s["sun_sensor"]).sample(reference, True)
    _, mag = Magnetometer(s["magnetometer"]).sample(reference)
    for name, v in (("sun", sun), ("mag", mag)):
        components = np.rad2deg(np.arctan2(v[:, :2], v[:, 2:]))
        angle = np.rad2deg(np.arctan2(np.linalg.norm(v[:, :2], axis=1), v[:, 2]))
        stats[name + "_tangent_std_deg"] = components.std(axis=0, ddof=1).tolist()
        stats[name + "_angle_rms_deg"] = float(np.sqrt(np.mean(angle**2)))
    return stats


def noiseless_check(cfg, field):
    """用四个基四元数和随机姿态单独核查旋转方向与半周分支。"""
    sun = np.asarray(cfg["orbit"]["sun_i"])
    reference = field[np.argmin(abs(field @ sun)/np.linalg.norm(field, axis=1))]
    stage = cfg["stage3"]
    rng = np.random.default_rng(stage["attitude_seed"])
    errors = []
    for sample in np.vstack((np.eye(4), rng.normal(size=(stage["random_attitudes"], 4)))):
        truth = normalize(sample)
        r = to_matrix(truth)
        q = triad(sun, reference, r.T @ sun, r.T @ reference, cfg["triad"]["min_angle_deg"])
        if q is None:
            raise ValueError("无噪声验证缺少几何条件良好的参考矢量")
        errors.append(error_angle(q, truth))
    return dict(count=len(errors), max_error_rad=max(errors))


def run(cfg):
    orbit, s = cfg["orbit"], cfg["sensors"]
    period = period_s(orbit)
    dt = cfg["simulation"]["dt_sim_s"]
    # 环境曲线补上精确终点。传感器只在各自采样时刻读取，不额外补采。
    t = np.r_[np.arange(0., period, dt), period]
    r = position_i(t, orbit)
    lit = sun_valid(r, orbit)
    field = field_i(t, r, cfg["magnetic"])
    magnitude = np.linalg.norm(field, axis=1) * 1e6
    truth = exp_map(cfg["stage3"]["fixed_rotvec_rad"])
    rotation = to_matrix(truth)
    torques = torques_b(t, r, field, rotation, cfg)
    norms = {k: np.linalg.norm(v, axis=1) for k, v in torques.items()}
    shadow = float(np.diff(t)[~lit[:-1]].sum())
    transitions = np.diff(np.r_[False, ~lit, False].astype(int))
    intervals = [[float(t[a]), float(t[min(b, len(t)-1)])]
                 for a, b in zip(np.flatnonzero(transitions == 1),
                                 np.flatnonzero(transitions == -1))]
    normal = np.cross(r[0], position_i(period/4, orbit))
    normal /= np.linalg.norm(normal)
    sun_i = np.array(orbit["sun_i"])
    ratio = orbit["earth_radius_m"] / (orbit["earth_radius_m"] + orbit["altitude_m"])
    # 非零太阳高度角时，圆柱与轨道可能完全不相交。
    projection = np.linalg.norm(np.cross(normal, sun_i))
    fraction = (np.arccos(np.sqrt(1-ratio**2)/projection)/np.pi
                if projection > np.sqrt(1-ratio**2) else 0.)

    def indices(name):
        return np.arange(0, len(t)-1, round(s[name]["dt_s"]/dt))

    gi = indices("gyro")
    _, bias = Gyro(s["gyro"]).sample(np.zeros((len(gi), 3)))
    mi, si = indices("magnetometer"), indices("sun_sensor")
    _, mag = Magnetometer(s["magnetometer"]).sample(field[mi] @ rotation)
    sun = SunSensor(s["sun_sensor"])
    sun_b = rotation.T @ sun_i
    observations = [sun.sample(sun_b, bool(lit[i])) for i in si]
    common, im, iss = np.intersect1d(mi, si, return_indices=True)
    errors = np.full(len(common), np.nan)
    limit = cfg["triad"]["min_angle_deg"]
    for k, i in enumerate(common):
        q = triad(sun_i, field[i], observations[iss[k]], mag[im[k]], limit)
        if q is not None:
            errors[k] = np.rad2deg(error_angle(q, truth))
    valid = np.isfinite(errors)
    e = errors[valid]
    if not len(e):
        raise ValueError("本圈没有可用的双矢量观测")
    worst = int(np.nanargmax(errors))
    i = common[worst]
    separation = np.abs(field[i] @ sun_i) / np.linalg.norm(field[i])
    measured = abs(mag[im[worst]] @ observations[iss[worst]])
    metrics = {
        "settings": {k: cfg[k] for k in ("spacecraft", "simulation", "orbit", "magnetic",
                                        "disturbances", "sensors", "triad", "stage3")},
        "orbit": dict(period_s=float(period), closure_m=float(np.linalg.norm(r[-1]-r[0])),
                      eclipse_intervals_s=intervals, eclipse_s=shadow,
                      eclipse_fraction=shadow/period, theoretical_fraction=float(fraction)),
        "field_range_uT": [float(magnitude.min()), float(magnitude.max())],
        "peak_torque_n_m": {k: float(v.max()) for k, v in norms.items()},
        "sensor_statistics": statistics(cfg),
        "noiseless_triad": noiseless_check(cfg, field),
        "samples": dict(gyro=len(gi), magnetometer=len(mi), sun=len(si),
                        sun_none=sum(v is None for v in observations)),
        "triad": dict(common=len(common), valid=len(e), eclipse=int(sum(~lit[common])),
                      daylight_rejected=int(sum(lit[common] & ~valid)),
                      rms_deg=float(np.sqrt(np.mean(e**2))), median_deg=float(np.median(e)),
                      p95_deg=float(np.percentile(e, 95)), max_deg=float(e.max()),
                      worst_time_s=float(t[i]),
                      worst_reference_acute_deg=float(np.rad2deg(np.arccos(min(1., separation)))),
                      worst_measured_acute_deg=float(np.rad2deg(np.arccos(min(1., measured)))))}
    arrays = (t, lit, field*1e6, magnitude, t[gi], np.rad2deg(bias),
              norms, t[common], errors)
    return metrics, arrays


def plot(metrics, arrays, cfg, path):
    from matplotlib.figure import Figure
    from matplotlib import rc_context

    t, lit, field, magnitude, tg, bias, norms, te, errors = arrays
    style = cfg["figure"]
    colors = ["#125e95", "#b9481c", "#008471"]
    with rc_context({"font.family": style["font"], "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlepad": 10}):
        fig = Figure(figsize=cfg["stage3"]["figure_size_inches"], layout="constrained")
        axes = fig.subplots(3, 2)
        light, strength, components, walk, torque, attitude = axes.flat
        for ax in axes.flat:
            for start, end in metrics["orbit"]["eclipse_intervals_s"]:
                ax.axvspan(start, end, color="#dce4ef", zorder=-2)
            ax.set_xlim(0, t[-1])
            ax.grid(color="#b9c7d1", alpha=0.4)
            ax.set_axisbelow(True)
            ax.set_xlabel("时间（s）")
        light.step(t, lit.astype(int), where="post", color=colors[0], lw=2)
        light.set_yticks([0, 1], ["地影", "光照"])
        light.set(ylim=(-0.2, 1.2), title="（a）太阳可见性与圆柱地影")
        light.text(0.5, 0.48, f'地影占比 {metrics["orbit"]["eclipse_fraction"]:.2%}',
                   ha="center", transform=light.transAxes)
        strength.plot(t, magnitude, color=colors[0])
        strength.set(title="（b）地磁场幅值", ylabel="磁感应强度（μT）")
        for i, c in enumerate(colors):
            components.plot(t, field[:, i], color=c, label="xyz"[i]+" 轴")
            walk.plot(tg, bias[:, i], color=c, lw=0.7, label="xyz"[i]+" 轴")
        components.set(title="（c）惯性系地磁场分量", ylabel="磁感应强度（μT）")
        walk.set(title="（d）陀螺零偏随机游走", ylabel="零偏（°/s）")
        for ax in (components, walk):
            ax.margins(y=0.23)
            ax.legend(ncol=3, frameon=False, loc="upper center")
        for key, label, color in zip(("gravity", "residual", "periodic", "total"),
                                     ("重力梯度", "剩磁", "气动与光压", "合力矩"),
                                     colors + ["#553987"]):
            torque.plot(t, norms[key]*1e6, label=label, color=color)
        torque.set(title="（e）固定姿态下的外扰力矩", ylabel="力矩模长（μN·m）")
        torque.set_ylim(0, max(norms["total"].max(), norms["residual"].max())*1.3e6)
        torque.legend(ncol=4, frameon=False, loc="upper center", columnspacing=1)
        attitude.scatter(te, errors, color=colors[0], s=2, alpha=0.55)
        attitude.set(title="（f）光照期 TRIAD 静态定姿误差", ylabel="姿态误差角（°）")
        attitude.set_ylim(bottom=0)
        fig.savefig(path, dpi=style["dpi"])


def main():
    cfg = load_config(ROOT / "configs/nominal_3u.yaml")
    metrics, arrays = run(cfg)
    png = ROOT / "outputs/figures/stage3_orbit_environment.png"
    output = ROOT / "outputs/metrics/stage3_env_sensors_triad.json"
    for path in (png, output):
        path.parent.mkdir(parents=True, exist_ok=True)
    plot(metrics, arrays, cfg, png)
    output.write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in metrics.items() if k != "settings"}, indent=2))


if __name__ == "__main__":
    main()
