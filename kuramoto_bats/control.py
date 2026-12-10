"""
Identificacion del modelo y control predictivo (MPC).

Flujo (seccion 4, 6.7 y 11.7 del borrador):
  1. Se identifica un modelo ARX(1) que relaciona el control u(t) con el indice
     de sincronizacion r(t):
         r[k+1] = a * r[k] + b * u[k] + c
  2. Se disena un MPC que minimiza, sobre un horizonte Np:
         J = sum_{i=1..Np} Q (r_ref - r_pred[k+i])^2 + R (u[k+i-1])^2
     sujeto a la restriccion de amplitud u in [u_min, u_max].

Parametros del reporte: Np = 25, Q = 80, R = 0.01, u in [-2, 2].

El modelo ARX es una linealizacion data-driven; el MPC se resuelve como un
problema de minimos cuadrados con restriccion de caja, usando scipy.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, Tuple

import numpy as np
from scipy.optimize import lsq_linear

from .params import SimConfig
from .model import simulate
from . import metrics


# ---------------------------------------------------------------------------
# Identificacion ARX(1)
# ---------------------------------------------------------------------------

@dataclass
class ARXModel:
    """Modelo ARX de primer orden: r[k+1] = a r[k] + b u[k] + c."""

    a: float
    b: float
    c: float
    r2: float = float("nan")   # bondad de ajuste (coeficiente de determinacion)

    def predict_next(self, r_k: float, u_k: float) -> float:
        return self.a * r_k + self.b * u_k + self.c


def identify_arx(r: np.ndarray, u: np.ndarray) -> ARXModel:
    """Ajusta r[k+1] = a r[k] + b u[k] + c por minimos cuadrados.

    Parameters
    ----------
    r : np.ndarray (T,)  trayectoria del indice de sincronizacion.
    u : np.ndarray (T,)  senal de excitacion aplicada en cada paso.
    """
    r = np.asarray(r, dtype=float)
    u = np.asarray(u, dtype=float)
    r_k = r[:-1]
    u_k = u[:-1]
    r_next = r[1:]

    # Matriz de regresion [r_k, u_k, 1].
    phi = np.column_stack([r_k, u_k, np.ones_like(r_k)])
    coef, *_ = np.linalg.lstsq(phi, r_next, rcond=None)
    a, b, c = coef

    pred = phi @ coef
    ss_res = np.sum((r_next - pred) ** 2)
    ss_tot = np.sum((r_next - np.mean(r_next)) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    return ARXModel(a=float(a), b=float(b), c=float(c), r2=float(r2))


def collect_identification_data(
    config: SimConfig,
    u_amplitude: float = 1.5,
    seed: int = 123,
) -> Tuple[np.ndarray, np.ndarray]:
    """Excita el sistema con una senal PRBS-like y registra (r, u).

    Se usa una senal aleatoria acotada para identificar el ARX. Devuelve las
    trayectorias r(t) y u(t) muestreadas en los pasos de simulacion.
    """
    rng = np.random.default_rng(seed)
    n_steps = config.n_steps

    # Senal de excitacion: escalones aleatorios (mantener valor varios pasos).
    hold = max(1, n_steps // 50)
    u_levels = rng.uniform(-u_amplitude, u_amplitude, size=n_steps // hold + 2)

    def control_fn(step, t, theta):
        return u_levels[step // hold]

    res = simulate(config, control_fn=control_fn)
    r = metrics.order_parameter(res.theta)
    u = res.u
    return r, u


# ---------------------------------------------------------------------------
# Controlador MPC
# ---------------------------------------------------------------------------

@dataclass
class MPCParams:
    """Parametros del MPC (valores del reporte)."""

    np_horizon: int = 25
    q: float = 80.0
    r_weight: float = 0.01
    u_min: float = -2.0
    u_max: float = 2.0
    r_ref: float = 0.9


class MPCController:
    """MPC lineal sobre el modelo ARX(1).

    En cada paso resuelve un problema de minimos cuadrados con restriccion de
    caja para la secuencia de controles futuros, y aplica el primero (horizonte
    deslizante).
    """

    def __init__(self, arx: ARXModel, params: MPCParams):
        self.arx = arx
        self.p = params
        self._last_u = 0.0

    def _build_prediction_matrices(self, r0: float):
        """Construye r_pred = G u + f (prediccion lineal sobre el horizonte).

        Para el ARX r[k+1] = a r[k] + b u[k] + c, la respuesta forzada sobre
        Np pasos es lineal en la secuencia u = [u_0, ..., u_{Np-1}].
        """
        a, b, c = self.arx.a, self.arx.b, self.arx.c
        Np = self.p.np_horizon

        G = np.zeros((Np, Np))
        f = np.zeros(Np)

        # r[i] (i=1..Np) en funcion de r0 y de u_0..u_{i-1}.
        # r[i] = a^i r0 + c sum_{m=0}^{i-1} a^m + b sum_{m=0}^{i-1} a^m u_{i-1-m}
        a_pow = np.array([a ** m for m in range(Np + 1)])
        for i in range(1, Np + 1):
            # termino libre
            f[i - 1] = a_pow[i] * r0 + c * np.sum(a_pow[:i])
            # termino forzado
            for j in range(i):
                # coeficiente de u_j en r[i]: b * a^(i-1-j)
                G[i - 1, j] = b * a_pow[i - 1 - j]
        return G, f

    def control(self, r0: float) -> float:
        """Calcula el control optimo para el estado actual r0."""
        p = self.p
        G, f = self._build_prediction_matrices(r0)

        # J = Q || r_ref - (G u + f) ||^2 + R || u ||^2
        # Formular como minimos cuadrados apilados:
        #   min || [ sqrt(Q) G ; sqrt(R) I ] u - [ sqrt(Q)(r_ref - f) ; 0 ] ||^2
        Np = p.np_horizon
        sq = np.sqrt(p.q)
        sr = np.sqrt(p.r_weight)

        A = np.vstack([sq * G, sr * np.eye(Np)])
        y = np.concatenate([sq * (p.r_ref - f), np.zeros(Np)])

        sol = lsq_linear(A, y, bounds=(p.u_min, p.u_max), method="bvls")
        u_seq = sol.x
        self._last_u = float(u_seq[0])
        return self._last_u

    def as_control_fn(
        self, r_estimator: Callable[[np.ndarray], float]
    ) -> Callable[[int, float, np.ndarray], float]:
        """Devuelve una funcion de control usable por model.simulate.

        r_estimator(theta) -> r actual (por lo general el parametro de orden).
        """
        def fn(step, t, theta):
            r0 = r_estimator(theta)
            return self.control(r0)
        return fn


# ---------------------------------------------------------------------------
# Lazo cerrado completo: identificar + controlar
# ---------------------------------------------------------------------------

@dataclass
class ClosedLoopResult:
    arx: ARXModel
    sim: object           # SimResult del lazo cerrado
    metrics: dict
    rmse: float
    effort: float


def run_closed_loop(
    config: SimConfig,
    mpc_params: Optional[MPCParams] = None,
    id_amplitude: float = 1.5,
    id_seed: int = 123,
) -> ClosedLoopResult:
    """Identifica el ARX, construye el MPC y corre el lazo cerrado."""
    if mpc_params is None:
        mpc_params = MPCParams()

    # 1. Identificacion.
    r_id, u_id = collect_identification_data(config, u_amplitude=id_amplitude,
                                             seed=id_seed)
    arx = identify_arx(r_id, u_id)

    # 2. MPC en lazo cerrado.
    controller = MPCController(arx, mpc_params)

    def r_estimator(theta):
        z = np.mean(np.exp(1j * theta))
        return float(np.abs(z))

    control_fn = controller.as_control_fn(r_estimator)
    sim = simulate(config, control_fn=control_fn)

    # 3. Metricas.
    m = metrics.compute_all(sim)
    rmse = metrics.tracking_rmse(m["r"], mpc_params.r_ref, sim.t)
    effort = metrics.control_effort(sim.u, config.dt)

    return ClosedLoopResult(arx=arx, sim=sim, metrics=m, rmse=rmse, effort=effort)
