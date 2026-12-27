from __future__ import annotations

import numpy as np

from cubesat_adcs.actuators.reaction_wheel import ReactionWheel
from cubesat_adcs.dynamics.rigid_body import propagate
from cubesat_adcs.environment.disturbances import torques_b
from cubesat_adcs.environment.magnetic import field_i
from cubesat_adcs.environment.orbit import position_i, sun_valid
from cubesat_adcs.estimators.mekf import MEKF, attitude_error
from cubesat_adcs.estimators.triad import triad
from cubesat_adcs.math_utils.quaternion import from_euler, to_matrix, error_angle
from cubesat_adcs.sensors.gyro import Gyro
from cubesat_adcs.sensors.magnetometer import Magnetometer
from cubesat_adcs.sensors.sun_sensor import SunSensor
from cubesat_adcs.types import TrueState, ActuatorState


class _UnlimitedWheel(ReactionWheel):
    """保留轮惯量与滞后，取消限幅、跨步裁剪及门控。"""

    def __init__(self, parameters):
        super().__init__(np.inf, np.inf, parameters["max_speed_rpm"],
                         parameters["first_order_time_const_s"])
        self.speed_per_momentum = self.max_speed_rpm*np.pi/30 / parameters["max_momentum_n_m_s"]

    def output(self, momentum, raw):
        torque = np.asarray(raw, dtype=float)
        return ActuatorState(torque, torque, momentum*self.speed_per_momentum,
                             np.zeros(3, dtype=bool))


class Simulator:
    """真值用于产生观测、传播和离线评分。控制器只收到滤波器快照。"""

    def __init__(self, cfg, controller, scenario=None):
        self.cfg = cfg
        self.controller = controller
        self.scenario = dict(scenario or {})

    def run(self):
        cfg = self.cfg
        c, s = {**cfg["stage5"], **self.scenario}, cfg["sensors"]
        scale = c.get("disturbance_scale", cfg["disturbances"]["scale"])
        constant = np.asarray(c.get("constant_disturbance_b_n_m", np.zeros(3)), dtype=float)
        if constant.shape != (3,) or not np.isfinite(constant).all() or not np.isfinite(scale):
            raise ValueError("外扰倍率和三轴常值外扰须为有限值")
        dt = cfg["simulation"]["dt_sim_s"]
        step = c["control_dt_s"]
        stride = round(step/dt)
        slow = round(s["magnetometer"]["dt_s"]/dt)
        n = round(c["duration_s"]/dt)
        if (stride != 2 or not np.isclose(stride*dt, step) or step != s["gyro"]["dt_s"]
                or s["sun_sensor"]["dt_s"] != s["magnetometer"]["dt_s"]
                or slow % stride or n % stride or n <= 0 or not np.isclose(n*dt, c["duration_s"])):
            raise ValueError("需双矢量同步、陀螺与控制同步、每个控制周期两步且时长整分")
        t = np.arange(n+1)*dt
        orbit = cfg["orbit"]
        pos = position_i(t, orbit)
        field = field_i(t, pos, cfg["magnetic"])
        lit = sun_valid(pos, orbit)
        sun = np.asarray(orbit["sun_i"])
        gyro = Gyro(s["gyro"])
        magnet = Magnetometer(s["magnetometer"])
        solar = SunSensor(s["sun_sensor"])
        wheel = (_UnlimitedWheel(cfg["reaction_wheel"]) if c.get("ideal_wheel", False)
                 else ReactionWheel(**cfg["reaction_wheel"]))
        j = np.asarray(c.get("true_inertia_kg_m2", cfg["spacecraft"]["inertia_diag_kg_m2"]), dtype=float)
        tensor = np.diag(j) if j.shape == (3,) else j
        if (tensor.shape != (3, 3) or not np.isfinite(tensor).all()
                or not np.array_equal(tensor, tensor.T) or np.linalg.eigvalsh(tensor)[0] <= 0):
            raise ValueError("真实惯量必须为三个正主惯量或完整对称正定矩阵")
        target = np.asarray(c["target_q_ib"])
        truth = TrueState(0., from_euler(*np.deg2rad(c["initial_euler_deg"])),
                          np.deg2rad(c["initial_omega_deg_s"]),
                          np.asarray(c["initial_momentum_n_m_s"]))
        actuator = wheel.output(truth.h_w, c["initial_raw_n_m"])
        trace = {key: np.empty((n+1, 3)) for key in ("omega", "actual", "rpm", "command")}
        trace["q_ib"] = np.empty((n+1, 4))
        trace.update(t=t, sun_valid=lit, estimate_t=t[::stride], h_w=np.empty((n+1, 3)),
                     estimation_xyz=np.empty((n//stride+1, 3)), sigma=np.empty((n//stride+1, 3)),
                     angle=np.empty(n+1), gate=np.empty((n+1, 3), dtype=bool),
                     estimation=np.empty(n//stride+1))
        for i in range(n+1):
            r = to_matrix(truth.q_ib)
            if i % stride == 1:
                # 中点采样近似区间平均，等到完整区间结束时再用于预测。
                measured, _ = gyro.sample(truth.omega_b)
            if i % stride == 0:
                if i:
                    mekf.predict(measured)
                if i % slow == 0:
                    sun_b = solar.sample(r.T @ sun, bool(lit[i]))
                    _, mag_b = magnet.sample(r.T @ field[i])
                    if i == 0:
                        initial = triad(sun, field[i], sun_b, mag_b, cfg["triad"]["min_angle_deg"])
                        if initial is None:
                            raise ValueError("首拍 TRIAD 无效，无法初始化估计闭环")
                        mekf = MEKF(initial, cfg)
                    else:
                        mekf.update(sun, sun_b, field[i], mag_b)
                estimate = mekf.state()
                err = attitude_error(truth.q_ib, estimate.q_ib_hat)
                trace["estimation_xyz"][i//stride] = err
                trace["sigma"][i//stride] = np.sqrt(np.diag(estimate.cov)[:3])
                trace["estimation"][i//stride] = np.linalg.norm(err)
                if i < n:
                    command = self.controller.compute(estimate, target)
            trace["angle"][i] = error_angle(truth.q_ib, target)
            trace["q_ib"][i] = truth.q_ib
            trace["omega"][i] = truth.omega_b
            trace["h_w"][i] = truth.h_w
            trace["actual"][i] = -actuator.tau_w_actual
            trace["rpm"][i] = actuator.omega_w_rad_s * 30/np.pi
            trace["gate"][i] = actuator.saturated
            trace["command"][i] = command
            if i < n:
                external = torques_b(t[i], pos[i], field[i], r, cfg, scale, inertia=j)["total"] + constant
                truth, actuator = propagate(truth, dt, j, tau_d=external, wheel=wheel,
                                            body_command=command, raw=actuator.tau_w_raw)
        trace["q_ib"].setflags(write=False)
        return trace
