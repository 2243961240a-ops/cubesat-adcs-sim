from __future__ import annotations

from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
METRICS = OUT / "metrics"
CACHE = ROOT / ".simulation_cache"
NAMES = ("stage4_exp1_estimation", "stage5_exp2_pd_vs_lqr", "stage6_exp3_eclipse",
         "stage6_exp4_rw_saturation", "stage6_exp5_disturbance", "stage7_exp6_monte_carlo")
FIGURES = (["figures/"+name+".png" for name in NAMES[:-1]] +
           ["exp6_monte_carlo_envelope.png", "exp6_metrics_distribution.png"])


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def fingerprint(extra):
    files = sorted((ROOT/"src/cubesat_adcs").rglob("*.py"))
    files += [ROOT/"configs/nominal_3u.yaml", ROOT/"configs/experiments.yaml",
              ROOT/"pyproject.toml", Path(__file__).resolve()] + list(extra)
    source = [(p.relative_to(ROOT).as_posix(), digest(p)) for p in files]
    return sha256(json.dumps([source, sys.version, np.__version__, scipy.__version__]).encode()).hexdigest()


def artifacts(number):
    images = FIGURES[number-1:number] if number < 6 else FIGURES[-2:]
    return [METRICS/(NAMES[number-1]+".json")] + [OUT/p for p in images]


def ensure(number, force=False):
    """只有源码、配置、依赖环境及输出内容均吻合才复用。"""
    script = ROOT/"scripts"/(NAMES[number-1]+".py")
    files = artifacts(number)
    if number == 3 and not artifacts(1)[0].exists():
        ensure(1)
    token = fingerprint([script]+([artifacts(1)[0]] if number == 3 else []))
    stamp = CACHE/f"exp{number}.json"
    if not force and stamp.is_file() and all(p.is_file() for p in files):
        try:
            meta = json.loads(stamp.read_text(encoding="utf-8"))
            if meta == dict(token=token, hashes=[digest(p) for p in files]):
                print(f"Exp-{number} 复用已核验的结果", flush=True)
                return files[0]
        except (ValueError, OSError):
            pass
    print(f"Exp-{number} 开始运行", flush=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               ADCS_REFRESH="1" if force else "0")
    subprocess.run([sys.executable, str(script)], cwd=ROOT, env=env, check=True)
    json.loads(files[0].read_text(encoding="utf-8"))
    CACHE.mkdir(exist_ok=True)
    stamp.write_text(json.dumps(dict(token=token, hashes=[digest(p) for p in files])), encoding="utf-8")
    return files[0]


@lru_cache(maxsize=1)
def trace_version():
    return fingerprint([])


def cached_trace(cfg, controller, scenario):
    """供长时测试与实验共用，禁止反序列化 Python 对象。"""
    from cubesat_adcs.sim.simulator import Simulator

    key = json.dumps([trace_version(), type(controller).__name__, cfg, scenario], sort_keys=True)
    path = CACHE/(sha256(key.encode()).hexdigest()+".npz")
    if os.environ.get("ADCS_REFRESH") != "1" and path.is_file():
        try:
            with np.load(path, allow_pickle=False) as data:
                return {k: data[k] for k in data.files}
        except (OSError, ValueError, EOFError):
            pass
    trace = Simulator(cfg, controller, scenario).run()
    CACHE.mkdir(exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **trace)
    tmp.replace(path)
    return trace
