"""
Dinamica del modelo de Kuramoto e integrador.

Modelo heterogeneo de dos subpoblaciones (seccion 4 del borrador):

  Para i en A:
    dtheta_i/dt = omega_i
                + (K_AA/N_A) sum_{j in A} sin(theta_j - theta_i)
                + (K_AB/N_B) sum_{j in B} sin(theta_j - theta_i)
                + u(t)
  Para i en B:
    dtheta_i/dt = omega_i
                + (K_BB/N_B) sum_{j in B} sin(theta_j - theta_i)
                + (K_BA/N_A) sum_{j in A} sin(theta_j - theta_i)
                + u(t)

El caso homogeneo es N_B = 0 con K_AA = K (acoplamiento global unico).

La suma de acoplamiento se evalua de forma vectorizada usando el campo medio
complejo por subpoblacion:
  (K/N) sum_j sin(theta_j - theta_i) = K * Im( z * exp(-i theta_i) )
donde z = (1/N) sum_j exp(i theta_j) = r * exp(i psi).
Esto evita el bucle O(N^2) y mantiene la simulacion rapida.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np

from .params import SimConfig


@dataclass
class SimResult:
    """Resultado de una simulacion."""

    t: np.ndarray                 # (T,) vector de tiempos
    theta: np.ndarray             # (T, N) fases de todos los osciladores
    omega: np.ndarray             # (N,) frecuencias naturales
    idx_a: np.ndarray             # indices de la subpoblacion A
    idx_b: np.ndarray             # indices de la subpoblacion B (vacio si homogeneo)
    u: np.ndarray                 # (T,) senal de control aplicada
    config: SimConfig


def _mean_field(theta: np.ndarray) -> complex:
    """Campo medio complejo z = (1/N) sum exp(i theta). Devuelve 0 si N=0."""
    if theta.size == 0:
        return 0.0 + 0.0j
    return np.mean(np.exp(1j * theta))


def phase_velocity(
    theta: np.ndarray,
    omega: np.ndarray,
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    k_aa: float,
    k_bb: float,
    k_ab: float,
    k_ba: float,
    k2_aa: float = 0.0,
    k2_bb: float = 0.0,
    u_t: float = 0.0,
    forcing_F: float = 0.0,
    forcing_Omega: float = 0.0,
    t: float = 0.0,
    control_mode: str = "coupling",
) -> np.ndarray:
    """Velocidad de fase dtheta/dt para todos los osciladores (vectorizado).

    control_mode define como actua el control u(t):
      "coupling" : u modula la fuerza de acoplamiento intra-especie,
                   K_eff = K + u. Es el canal que SI afecta al indice r
                   (un estimulo que sube/baja la cohesion de la colonia).
      "additive" : u se suma a todas las velocidades de fase. Nota: un
                   corrimiento comun NO altera las diferencias de fase, asi
                   que no cambia r (sistema no controlable por esta via).
                   Se incluye por completitud y para ilustrar ese hecho.
    """
    dtheta = omega.copy().astype(float)

    # Acoplamiento efectivo: en modo "coupling" el control suma a los K intra.
    if control_mode == "coupling":
        k_aa_eff = k_aa + u_t
        k_bb_eff = k_bb + u_t
    else:
        k_aa_eff = k_aa
        k_bb_eff = k_bb
    k_ab_eff = k_ab
    k_ba_eff = k_ba

    theta_a = theta[idx_a]
    theta_b = theta[idx_b]

    # Campos medios por subpoblacion.
    z_a = _mean_field(theta_a)
    z_b = _mean_field(theta_b)

    # Acoplamiento de a pares (dos cuerpos):
    #   (K/N) sum_j sin(theta_j - theta_i) = K * Im(z * exp(-i theta_i))
    # Acoplamiento de orden superior (tres cuerpos), forma (1,1,-2):
    #   (K2/N^2) sum_{k,l} sin(theta_k + theta_l - 2 theta_i)
    #     = K2 * Im( z^2 * exp(-2i theta_i) )
    # Esta identidad es exacta para una subpoblacion global y coincide con la
    # Eq. (C2) de Muolo, Nakao y Coraggio (Chaos 2026).
    if idx_a.size > 0:
        intra_a = k_aa_eff * np.imag(z_a * np.exp(-1j * theta[idx_a]))
        inter_a = k_ab_eff * np.imag(z_b * np.exp(-1j * theta[idx_a]))
        dtheta[idx_a] += intra_a + inter_a
        if k2_aa != 0.0:
            ho_a = k2_aa * np.imag(z_a ** 2 * np.exp(-2j * theta[idx_a]))
            dtheta[idx_a] += ho_a
    if idx_b.size > 0:
        intra_b = k_bb_eff * np.imag(z_b * np.exp(-1j * theta[idx_b]))
        inter_b = k_ba_eff * np.imag(z_a * np.exp(-1j * theta[idx_b]))
        dtheta[idx_b] += intra_b + inter_b
        if k2_bb != 0.0:
            ho_b = k2_bb * np.imag(z_b ** 2 * np.exp(-2j * theta[idx_b]))
            dtheta[idx_b] += ho_b

    # Control aditivo comun (solo si se pide explicitamente).
    if control_mode == "additive" and u_t != 0.0:
        dtheta += u_t

    # Forzamiento externo dependiente de fase: F sin(Omega t - theta_i).
    if forcing_F != 0.0:
        dtheta += forcing_F * np.sin(forcing_Omega * t - theta)

    return dtheta


def simulate(
    config: SimConfig,
    control_fn: Optional[Callable[[int, float, np.ndarray], float]] = None,
    theta0: Optional[np.ndarray] = None,
    omega: Optional[np.ndarray] = None,
    control_mode: str = "coupling",
) -> SimResult:
    """Integra el modelo de Kuramoto con RK4 y paso fijo.

    Parameters
    ----------
    config : SimConfig
        Configuracion completa de la simulacion.
    control_fn : callable, opcional
        Funcion u = control_fn(step, t, theta) que devuelve el control escalar
        aplicado en ese paso. Si es None, u(t) = 0 salvo forzamiento.
    theta0 : np.ndarray, opcional
        Condiciones iniciales de fase. Si None, se muestrean U[0, 2pi).
    omega : np.ndarray, opcional
        Frecuencias naturales. Si None, se muestrean de las subpoblaciones.
    control_mode : {"coupling", "additive"}
        Como actua u(t). "coupling" (por defecto) modula K y SI afecta r;
        "additive" suma a las velocidades y no cambia r (no controlable).

    Returns
    -------
    SimResult
    """
    rng = np.random.default_rng(config.seed)

    # Construir indices de subpoblaciones y frecuencias naturales.
    n_a = config.subpop_a.n if config.subpop_a else 0
    n_b = config.subpop_b.n if config.subpop_b else 0
    n = n_a + n_b
    if n == 0:
        raise ValueError("La configuracion no tiene osciladores.")

    idx_a = np.arange(0, n_a)
    idx_b = np.arange(n_a, n_a + n_b)

    if omega is None:
        parts = []
        if config.subpop_a:
            parts.append(config.subpop_a.sample_omegas(rng))
        if config.subpop_b:
            parts.append(config.subpop_b.sample_omegas(rng))
        omega = np.concatenate(parts)
    omega = np.asarray(omega, dtype=float)

    if theta0 is None:
        theta0 = rng.uniform(0.0, 2.0 * np.pi, n)
    theta = np.asarray(theta0, dtype=float).copy()

    cp = config.coupling
    k_aa, k_bb, k_ab, k_ba = cp.k_aa, cp.k_bb, cp.k_ab, cp.k_ba
    k2_aa = getattr(cp, "k2_aa", 0.0)
    k2_bb = getattr(cp, "k2_bb", 0.0)

    fp = config.forcing
    F = fp.F if fp.enabled else 0.0
    Omega = fp.omega_forcing if fp.enabled else 0.0

    dt = config.dt
    n_steps = config.n_steps
    t_arr = np.arange(n_steps + 1) * dt

    theta_hist = np.empty((n_steps + 1, n), dtype=float)
    u_hist = np.zeros(n_steps + 1, dtype=float)
    theta_hist[0] = theta

    def deriv(th, u_t, tt):
        return phase_velocity(th, omega, idx_a, idx_b, k_aa, k_bb, k_ab, k_ba,
                              k2_aa=k2_aa, k2_bb=k2_bb,
                              u_t=u_t, forcing_F=F, forcing_Omega=Omega, t=tt,
                              control_mode=control_mode)

    for step in range(n_steps):
        t = step * dt
        u_t = 0.0
        if control_fn is not None:
            u_t = float(control_fn(step, t, theta))
        u_hist[step] = u_t

        # Runge-Kutta 4.
        k1 = deriv(theta, u_t, t)
        k2 = deriv(theta + 0.5 * dt * k1, u_t, t + 0.5 * dt)
        k3 = deriv(theta + 0.5 * dt * k2, u_t, t + 0.5 * dt)
        k4 = deriv(theta + dt * k3, u_t, t + dt)
        theta = theta + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

        theta_hist[step + 1] = theta

    return SimResult(
        t=t_arr,
        theta=theta_hist,
        omega=omega,
        idx_a=idx_a,
        idx_b=idx_b,
        u=u_hist,
        config=config,
    )
