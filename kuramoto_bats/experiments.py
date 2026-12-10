"""
Experimentos de alto nivel (seccion 6 y 11 del borrador).

- sweep_r_vs_k       : barrido de K y curva r(K) para el Modelo A (verifica K_c).
- replicate          : varias corridas con fases iniciales aleatorias; media e IC.
- scenario_comparison: compara r, r_A, r_B y coherencia en S0-S3.
- sensitivity_kab    : sensibilidad del sistema a K_AB (acoplamiento entre especies).
- sensitivity_n      : sensibilidad al tamano N (efecto de tamano finito).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Dict, Iterable, List, Optional

import numpy as np

from .params import (
    SimConfig,
    CouplingParams,
    SubpopulationParams,
    homogeneous_config,
    heterogeneous_config,
)
from .model import simulate
from . import metrics, scenarios


# ---------------------------------------------------------------------------
# Modelo A: barrido r(K)
# ---------------------------------------------------------------------------

def sweep_r_vs_k(
    k_values: Iterable[float],
    n: int = 200,
    sigma: float = 1.0,
    dt: float = 0.01,
    t_end: float = 30.0,
    n_replicates: int = 5,
    base_seed: int = 0,
    ss_frac: float = 0.3,
) -> dict:
    """Barre K y calcula r estacionario para el Kuramoto homogeneo.

    Devuelve dict con k, r_mean, r_std y K_c teorico.
    """
    k_values = np.asarray(list(k_values), dtype=float)
    r_mean = np.zeros_like(k_values)
    r_std = np.zeros_like(k_values)

    for i, k in enumerate(k_values):
        r_ss = []
        for rep in range(n_replicates):
            cfg = homogeneous_config(n=n, k=float(k), sigma=sigma, dt=dt,
                                     t_end=t_end, seed=base_seed + rep)
            res = simulate(cfg)
            r = metrics.order_parameter(res.theta)
            r_ss.append(metrics.steady_state_value(r, frac=ss_frac))
        r_mean[i] = np.mean(r_ss)
        r_std[i] = np.std(r_ss)

    return {
        "k": k_values,
        "r_mean": r_mean,
        "r_std": r_std,
        "k_c_theory": metrics.kuramoto_critical_coupling(sigma),
        "sigma": sigma,
        "n": n,
    }


# ---------------------------------------------------------------------------
# Replicas con intervalo de confianza
# ---------------------------------------------------------------------------

def replicate(
    config: SimConfig,
    n_replicates: int = 100,
    base_seed: int = 0,
    ci: float = 0.95,
) -> dict:
    """Corre n_replicates simulaciones con fases iniciales aleatorias.

    Devuelve las trayectorias medias de r, r_A, r_B con bandas de confianza
    (percentiles) y estadisticos resumen.
    """
    rng_master = np.random.default_rng(base_seed)
    seeds = rng_master.integers(0, 2 ** 31 - 1, size=n_replicates)

    r_all: List[np.ndarray] = []
    ra_all: List[np.ndarray] = []
    rb_all: List[np.ndarray] = []
    coh_all: List[float] = []
    t_ref: Optional[np.ndarray] = None

    for s in seeds:
        cfg = replace(config, seed=int(s))
        res = simulate(cfg)
        m = metrics.compute_all(res)
        if t_ref is None:
            t_ref = m["t"]
        r_all.append(m["r"])
        if "r_a" in m:
            ra_all.append(m["r_a"])
        if "r_b" in m:
            rb_all.append(m["r_b"])
        coh_all.append(m["coherence_ab"])

    def stack_stats(arrs):
        if not arrs:
            return None
        M = np.vstack(arrs)
        lo = (1.0 - ci) / 2.0 * 100.0
        hi = (1.0 + ci) / 2.0 * 100.0
        return {
            "mean": M.mean(axis=0),
            "lo": np.percentile(M, lo, axis=0),
            "hi": np.percentile(M, hi, axis=0),
            "ss_mean": float(np.mean([metrics.steady_state_value(x) for x in arrs])),
            "ss_std": float(np.std([metrics.steady_state_value(x) for x in arrs])),
        }

    return {
        "t": t_ref,
        "r": stack_stats(r_all),
        "r_a": stack_stats(ra_all),
        "r_b": stack_stats(rb_all),
        "coherence_ab_mean": float(np.nanmean(coh_all)),
        "coherence_ab_std": float(np.nanstd(coh_all)),
        "n_replicates": n_replicates,
    }


# ---------------------------------------------------------------------------
# Comparacion de escenarios S0-S3
# ---------------------------------------------------------------------------

def scenario_comparison(
    n_a: int = 30,
    n_b: int = 30,
    base: float = 4.0,
    inter_ratio: float = 0.25,
    n_replicates: int = 30,
    dt: float = 0.001,
    t_end: float = 5.0,
    base_seed: int = 0,
    sigma_a: float = 6.0,
    sigma_b: float = 6.0,
) -> Dict[str, dict]:
    """Compara r, r_A, r_B y coherencia en los escenarios S0-S3."""
    scen = scenarios.all_scenarios(base=base, inter_ratio=inter_ratio)
    out: Dict[str, dict] = {}
    for name, coupling in scen.items():
        cfg = heterogeneous_config(
            n_a=n_a, n_b=n_b, coupling=coupling,
            sigma_a=sigma_a, sigma_b=sigma_b, dt=dt, t_end=t_end, seed=base_seed,
        )
        rep = replicate(cfg, n_replicates=n_replicates, base_seed=base_seed)
        rep["coupling"] = coupling
        out[name] = rep
    return out


# ---------------------------------------------------------------------------
# Sensibilidad a K_AB (acoplamiento entre especies)
# ---------------------------------------------------------------------------

def sensitivity_kab(
    kab_values: Iterable[float],
    k_intra: float = 4.0,
    sign_intra: float = +1.0,
    n_a: int = 30,
    n_b: int = 30,
    n_replicates: int = 20,
    dt: float = 0.001,
    t_end: float = 5.0,
    base_seed: int = 0,
    sigma_a: float = 6.0,
    sigma_b: float = 6.0,
) -> dict:
    """Barre K_AB = K_BA y mide r_A, r_B y la coherencia entre especies.

    k_intra, sign_intra fijan K_AA = K_BB = sign_intra * k_intra.
    """
    kab_values = np.asarray(list(kab_values), dtype=float)
    r_a_ss = np.zeros_like(kab_values)
    r_b_ss = np.zeros_like(kab_values)
    coh = np.zeros_like(kab_values)
    k_intra_signed = sign_intra * k_intra

    for i, kab in enumerate(kab_values):
        coupling = CouplingParams(
            k_aa=k_intra_signed, k_bb=k_intra_signed,
            k_ab=float(kab), k_ba=float(kab),
            label=f"K_AB={kab:+.2f}",
        )
        cfg = heterogeneous_config(
            n_a=n_a, n_b=n_b, coupling=coupling,
            sigma_a=sigma_a, sigma_b=sigma_b, dt=dt, t_end=t_end, seed=base_seed,
        )
        rep = replicate(cfg, n_replicates=n_replicates, base_seed=base_seed)
        r_a_ss[i] = rep["r_a"]["ss_mean"]
        r_b_ss[i] = rep["r_b"]["ss_mean"]
        coh[i] = rep["coherence_ab_mean"]

    return {
        "kab": kab_values,
        "r_a_ss": r_a_ss,
        "r_b_ss": r_b_ss,
        "coherence_ab": coh,
        "k_intra": k_intra_signed,
    }


# ---------------------------------------------------------------------------
# Sensibilidad al tamano N (efecto de tamano finito, caso Saccopteryx)
# ---------------------------------------------------------------------------

def sensitivity_n(
    n_values: Iterable[int],
    coupling: Optional[CouplingParams] = None,
    n_replicates: int = 50,
    dt: float = 0.001,
    t_end: float = 5.0,
    base_seed: int = 0,
    sigma_a: float = 6.0,
    sigma_b: float = 6.0,
) -> dict:
    """Barre N por subpoblacion (N_A = N_B = N) y mide r y su dispersion.

    Con N pequeno (caso Saccopteryx) las fluctuaciones de tamano finito dominan
    r(t): se espera mayor ss_std (hipotesis H3).
    """
    n_values = list(n_values)
    r_ss_mean = np.zeros(len(n_values))
    r_ss_std = np.zeros(len(n_values))

    for i, nn in enumerate(n_values):
        cfg = heterogeneous_config(
            n_a=nn, n_b=nn, coupling=coupling,
            sigma_a=sigma_a, sigma_b=sigma_b, dt=dt, t_end=t_end, seed=base_seed,
        )
        rep = replicate(cfg, n_replicates=n_replicates, base_seed=base_seed)
        r_ss_mean[i] = rep["r"]["ss_mean"]
        r_ss_std[i] = rep["r"]["ss_std"]

    return {
        "n": np.array(n_values),
        "r_ss_mean": r_ss_mean,
        "r_ss_std": r_ss_std,
    }
