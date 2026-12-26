from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.experiment_cache import METRICS, NAMES, ensure


def summarize(records):
    """每个数值保留原始文件和字段路径；字段缺失时中止，避免静默填零。"""
    if len(records) != len(NAMES):
        raise ValueError("需要完整的六份实验结果")
    rows = []

    def add(n, label, unit, fields):
        record = records[n-1]
        cells = []
        for name, path in fields:
            value = record
            for part in path.split("."):
                value = value[int(part)] if isinstance(value, list) else value[part]
            cells.append(dict(name=name, value=value, field=path))
        rows.append(dict(experiment=f"Exp-{n}", source=NAMES[n-1]+".json",
                         metric=label, unit=unit, values=cells))

    def pair(n, label, key, unit="°"):
        add(n, label, unit, [(k.upper(), f"methods.{k}.{key}") for k in
                            (("PD", "LQR") if n in (3, 5) else ("pd", "lqr"))])

    add(1, "共同有效时刻估计 RMSE", "°",
        [(a, f"methods.{b}.rmse_deg.common") for a, b in
         (("MEKF", "mekf"), ("纯陀螺", "gyro_only"), ("TRIAD", "triad"))])
    pair(2, "2% 调节时间", "settling_time_s", "s")
    pair(2, "最大回升", "overshoot_deg")
    pair(2, "实际力矩平方积分", "actual_torque_squared_integral_n2_m2_s", "N²·m²·s")
    pair(3, "地影指向 RMSE", "pointing.eclipse.rmse_deg")
    pair(3, "出影恢复时间", "recovery_s", "s")
    for case in ("a", "b"):
        add(4, f"场景 {case.upper()} 首次触顶", "s", [("有限轮", f"scene_{case}.first_real_cap_s")])
        add(4, f"场景 {case.upper()} 触顶后指向 RMSE", "°",
            [(label, f"scene_{case}.{key}.after.rmse_deg") for label, key in
             (("有限轮", "real"), ("理想轮", "ideal"))])
    for i, factor in enumerate(records[4]["settings"]["disturbance_multipliers"]):
        pair(5, f"{factor:g}× 稳态指向 RMSE", f"{i}.steady_rmse_deg")
    add(6, "惯量采样", "组", [("有效", "accepted"), ("拒绝", "rejected")])
    for key, label, unit in (("settling_s.mean", "调节时间均值", "s"),
                             ("settling_s.std", "调节时间样本标准差", "s"),
                             ("settling_s.maximum", "调节时间最大值", "s"),
                             ("overshoot_deg.p95", "最大回升 P95", "°"),
                             ("steady_rmse_deg.p95", "稳态指向 RMSE 的 P95", "°"),
                             ("success_percent", "收敛成功率", "%")):
        pair(6, label, key, unit)
    return rows


def format_table(rows, prefix=""):
    lines = ["| 实验与来源 | 指标 | 实测结果 | 单位 |", "|---|---|---|---|"]
    for row in rows:
        cells = []
        for cell in row["values"]:
            v = cell["value"]
            text = "无有效值" if v is None else f"{v:.6g}"
            cells.append(f"{cell['name']} {text}")
        link = f"[{row['experiment']}]({prefix}{row['source']})"
        lines.append(f"| {link} | {row['metric']} | {'，'.join(cells)} | {row['unit']} |")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="按顺序核验并复现六组实验，生成带来源的汇总")
    parser.add_argument("--force", action="store_true", help="忽略结果和轨迹缓存，完整重跑六组实验")
    args = parser.parse_args()
    paths = [ensure(i, args.force) for i in range(1, len(NAMES)+1)]
    rows = summarize([json.loads(p.read_text(encoding="utf-8")) for p in paths])
    (METRICS/"summary_all_experiments.json").write_text(
        json.dumps(rows, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    (METRICS/"summary_all_experiments.md").write_text(
        "# 六组实验实测汇总\n\n"+format_table(rows)+"\n", encoding="utf-8")
    print("六组实验已核验，汇总位于", METRICS)


if __name__ == "__main__":
    main()
