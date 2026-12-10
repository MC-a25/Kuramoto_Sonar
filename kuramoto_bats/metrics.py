"""
Indices de sincronizacion y metricas (seccion 4 y 6 del borrador).

  r   e^{i psi}   = (1/N)   sum_{todos} e^{i theta_j}
  r_A e^{i psi_A} = (1/N_A) sum_{j in A} e^{i theta_j}
  r_B e^{i psi_B} = (1/N_B) sum_{j in B} e^{i theta_j}

Coherencia entre especies:
  C_AB = | <exp(i (theta_A - theta_B))> |
donde theta_A y theta_B son las fases medias (psi_A, psi_B) de cada especie.

Tambien se calculan metricas de desempeno para el control: RMSE de seguimiento
y esfuerzo de control integral(u^2) dt.
"""

from __future__ import annotations

import numpy as np

from .model import SimResult


def order_parameter(theta_subset: np.ndarray) -> np.ndarray:
    """Parametro de orden r(t) para un subconjunto de osciladores.

    Parameters
    ----------
    theta_subset : np.ndarray
        Fases de forma (T, M). Si M = 0, devuelve ceros.

    Returns
    -------
    r : np.ndarray (T,)
    """
    if theta_subset.ndim == 1:
        theta_subset = theta_subset[:, None]
    if theta_subset.shape[1] == 0:
        return np.zeros(theta_subset.shape[0])
    z = np.mean(np.exp(1j * theta_subset), axis=1)
    return np.abs(z)


def order_parameter_complex(theta_subset: np.ndarray) -> np.ndarray:
    """Campo medio complejo z(t) = r(t) e^{i psi(t)} para un subconjunto."""
    if theta_subset.ndim == 1:
        theta_subset = theta_subset[:, None]
    if theta_subset.shape[1] == 0:
        return np.zeros(theta_subset.shape[0], dtype=complex)
    return np.mean(np.exp(1j * theta_subset), axis=1)


def daido_order_parameter(theta_subset: np.ndarray) -> np.ndarray:
    """Parametro de orden de Kuramoto-Daido R2(t) = |<exp(2 i theta)>|.

    Sirve para detectar estados de DOS CLUSTERES: si el sistema se separa en
    dos grupos de fase opuestos, R (primer armonico) es bajo pero R2 (segundo
    armonico) es alto. Es la metrica que usan Muolo et al. (Chaos 2026) para
    distinguir incoherencia genuina de agrupamiento en dos clusteres.
    """
    if theta_subset.ndim == 1:
        theta_subset = theta_subset[:, None]
    if theta_subset.shape[1] == 0:
        return np.zeros(theta_subset.shape[0])
    return np.abs(np.mean(np.exp(2j * theta_subset), axis=1))


def compute_all(result: SimResult) -> dict:
    """Calcula r, r_A, r_B, psi_A, psi_B y coherencia entre especies.

    Returns
    -------
    dict con llaves: t, r, r_a, r_b, psi_a, psi_b, coherence_ab
    """
    theta = result.theta
    idx_a = result.idx_a
    idx_b = result.idx_b

    r = order_parameter(theta)
    z_a = order_parameter_complex(theta[:, idx_a]) if idx_a.size else None
    z_b = order_parameter_complex(theta[:, idx_b]) if idx_b.size else None

    out = {"t": result.t, "r": r}

    if z_a is not None:
        out["r_a"] = np.abs(z_a)
        out["psi_a"] = np.angle(z_a)
    if z_b is not None:
        out["r_b"] = np.abs(z_b)
        out["psi_b"] = np.angle(z_b)

    # Coherencia entre especies (promedio temporal del vector unitario de la
    # diferencia de fases medias). Es un escalar.
    if z_a is not None and z_b is not None and idx_b.size:
        psi_a = np.angle(z_a)
        psi_b = np.angle(z_b)
        out["coherence_ab"] = float(np.abs(np.mean(np.exp(1j * (psi_a - psi_b)))))
    else:
        out["coherence_ab"] = float("nan")

    return out


def steady_state_value(r: np.ndarray, frac: float = 0.2) -> float:
    """Valor estacionario de r: media del ultimo tramo (por defecto 20%)."""
    n = len(r)
    k = max(1, int(round(frac * n)))
    return float(np.mean(r[-k:]))


def time_to_steady_state(
    r: np.ndarray, t: np.ndarray, tol: float = 0.02, frac: float = 0.2
) -> float:
    """Tiempo hasta alcanzar el regimen estacionario.

    Se define como el primer instante a partir del cual r(t) se mantiene dentro
    de +/- tol del valor estacionario hasta el final.
    """
    r_ss = steady_state_value(r, frac=frac)
    within = np.abs(r - r_ss) <= tol
    # Buscar el ultimo punto donde SALE de la banda; el estacionario empieza
    # justo despues.
    outside = np.where(~within)[0]
    if outside.size == 0:
        return float(t[0])
    last_out = outside[-1]
    if last_out + 1 >= len(t):
        return float(t[-1])
    return float(t[last_out + 1])


def tracking_rmse(r: np.ndarray, r_ref: float, t: np.ndarray,
                  t_start: float = 0.0) -> float:
    """RMSE de seguimiento de r(t) respecto a una referencia r_ref."""
    mask = t >= t_start
    err = r[mask] - r_ref
    return float(np.sqrt(np.mean(err ** 2)))


def control_effort(u: np.ndarray, dt: float) -> float:
    """Esfuerzo de control integral(u^2) dt (regla del trapecio)."""
    return float(np.trapezoid(u ** 2, dx=dt))


def kuramoto_critical_coupling(sigma: float) -> float:
    """Umbral teorico K_c para g(omega) ~ N(0, sigma^2) (seccion 11.1).

    K_c = 2 / (pi g(0)) = 2 sigma sqrt(2/pi) ~ 1.596 sigma
    """
    return 2.0 * sigma * np.sqrt(2.0 / np.pi)
