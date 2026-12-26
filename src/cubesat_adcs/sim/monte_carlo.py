from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy

import numpy as np

from cubesat_adcs.controllers.lqr import LQRController
from cubesat_adcs.controllers.pd import PDController
from cubesat_adcs.sim.simulator import Simulator


def admissible(j):
    a = np.asarray(j)
    if a.shape != (3, 3) or not np.isfinite(a).all() or not np.array_equal(a, a.T):
        return False
    x, y, z = np.linalg.eigvalsh(a)
    return bool(x > 0 and x+y > z)


def sample_inertias(cfg, count=None):
    c = cfg["stage7"]
    n = c["n_runs"] if count is None else count
    base = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"])
    p, q = c["principal_inertia_rel_range"], c["off_diagonal_rel_range"]
    if n < 1 or not (0 <= p < 1 and 0 <= q < 1):
        raise ValueError("样本数或扰动范围无效")
    # 将候选惯量流与传感器种子流分离，拒绝采样不移动传感器序列。
    draw, seeds = map(np.random.default_rng, np.random.SeedSequence(c["seed"]).spawn(2))
    rows, rejected = [], 0
    i, k = np.triu_indices(3, 1)
    while len(rows) < n:
        diag = base*(1+draw.uniform(-p, p, 3))
        j = np.diag(diag)
        j[i, k] = j[k, i] = draw.uniform(-q, q, 3)*np.sqrt(diag[i]*diag[k])
        if not admissible(j):
            rejected += 1
            if rejected > 10000*n:
                raise ValueError("未能采到物理可实现的惯量")
            continue
        rows.append(dict(index=len(rows)+1, inertia_kg_m2=j.tolist(),
                         eigenvalues_kg_m2=np.linalg.eigvalsh(j).tolist(),
                         seeds={name: int(seeds.integers(2**32)) for name in sorted(cfg["sensors"])}))
    return rows, rejected


def paired_run(cfg, row, duration=None):
    local = deepcopy(cfg)
    for key, seed in row["seeds"].items():
        local["sensors"][key]["seed"] = seed
    case = dict(true_inertia_kg_m2=row["inertia_kg_m2"])
    if duration is not None:
        case["duration_s"] = duration
    result = {}
    for name, cls in (("pd", PDController), ("lqr", LQRController)):
        # 真实惯量仅作为仿真工况，控制器只能看到标称配置。
        controller = cls(local)
        trace = Simulator(local, controller, case).run()
        result[name] = np.rad2deg(trace["angle"])
    return result


def score(t, angles, spec):
    band = spec["settling_fraction"]*angles[0]
    start = t[-1]-spec["steady_window_s"]
    outside = np.flatnonzero(angles > band)
    last = int(outside[-1]+1) if len(outside) else 0
    settled = float(t[last]) if last < len(t) else None
    inside = np.flatnonzero(angles <= band)
    tail = angles[inside[0]:] if inside.size else None
    return dict(settling_s=settled, success=settled is not None and settled <= start,
                overshoot_deg=float(np.max(tail-np.minimum.accumulate(tail))) if tail is not None else None,
                steady_rmse_deg=float(np.sqrt(np.mean(angles[t >= start]**2))))


def stats(rows, key):
    a = np.array([r[key] for r in rows if r[key] is not None])
    if not a.size:
        return dict(n=0, mean=None, std=None, median=None, p95=None, maximum=None)
    return dict(n=len(a), mean=float(a.mean()), std=float(a.std(ddof=1)) if len(a)>1 else None,
                median=float(np.median(a)), p95=float(np.percentile(a, 95)), maximum=float(a.max()))


def experiment(cfg):
    c, spec = cfg["stage7"], cfg["stage5"]
    samples, rejected = sample_inertias(cfg)
    n = len(samples)
    print(f"有效惯量 {n} 组，拒绝 {rejected} 次", flush=True)
    with ProcessPoolExecutor(max_workers=min(n, c["workers"])) as pool:
        jobs = [pool.submit(paired_run, cfg, sample) for sample in samples]
        results = []
        for i, job in enumerate(jobs, 1):
            results.append(job.result())
            if i % 5 == 0 or i == n:
                print(f"已完成 {i}/{n} 组配对", flush=True)
    t = np.arange(len(results[0]["pd"]))*cfg["simulation"]["dt_sim_s"]
    if not np.isclose(t[-1], spec["duration_s"]) or t[-1] < spec["steady_window_s"]:
        raise ValueError("工况时长与稳态窗口不匹配")
    methods, curves = {}, {}
    for name in ("pd", "lqr"):
        a = np.stack([result[name] for result in results])
        if not np.isfinite(a).all():
            raise ValueError("姿态轨迹存在非有限值")
        curves[name] = a
        scores = [score(t, angles, spec) for angles in a]
        for sample, value in zip(samples, scores):
            sample[name] = value
        count = sum(r["success"] for r in scores)
        methods[name] = dict(success_count=count, success_percent=100*count/n,
                             settling_s=stats(scores, "settling_s"),
                             overshoot_deg=stats(scores, "overshoot_deg"),
                             steady_rmse_deg=stats(scores, "steady_rmse_deg"),
                             envelope_deg=dict(zip(("p05", "p50", "p95"),
                                                   np.percentile(a, [5, 50, 95], axis=0).tolist())))
    pd = PDController(cfg)
    return dict(settings={key: cfg[key] for key in ("stage7", "stage5", "simulation", "spacecraft",
                "reaction_wheel", "orbit", "magnetic", "disturbances", "sensors", "mekf", "triad")},
                gains=dict(kp=pd.kp.tolist(), kd=pd.kd.tolist(), lqr=LQRController(cfg).k.tolist()),
                criterion="进入初始总误差角的 2% 带并保持至结束，且末 30 s 全部在带内",
                accepted=n, rejected=rejected, attempts=n+rejected, samples=samples,
                time_s=t.tolist(), methods=methods), curves
