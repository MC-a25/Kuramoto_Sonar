"""
Figuras de salida (seccion 6 y 11 del borrador).

Usa un backend no interactivo (Agg) para poder guardar figuras en el sandbox
sin servidor grafico. Configura MPLCONFIGDIR hacia un directorio escribible.
"""

from __future__ import annotations

import os

# Asegurar un directorio de cache escribible antes de importar pyplot.
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), ".mplcache"))
os.makedirs(os.environ["MPLCONFIGDIR"], exist_ok=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


_COL_A = "#1f77b4"
_COL_B = "#d62728"
_COL_TOT = "#2ca02c"


def plot_r_vs_k(sweep: dict, path: str):
    """Curva r(K) del Modelo A con K_c teorico marcado."""
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.errorbar(sweep["k"], sweep["r_mean"], yerr=sweep["r_std"],
                fmt="o-", color=_COL_TOT, capsize=3, label="r simulado")
    kc = sweep["k_c_theory"]
    ax.axvline(kc, color="k", ls="--", lw=1.2,
               label=f"$K_c$ teorico = {kc:.3f}")
    ax.set_xlabel("Acoplamiento K")
    ax.set_ylabel("r estacionario")
    ax.set_title(f"Transicion de sincronizacion  (N={sweep['n']}, "
                 f"$\\sigma$={sweep['sigma']})")
    ax.set_ylim(-0.02, 1.02)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def plot_r_timeseries(rep: dict, path: str, title: str = "Evolucion de r(t)"):
    """r(t), r_A(t), r_B(t) con bandas de confianza (desde replicate())."""
    fig, ax = plt.subplots(figsize=(8, 4.5))
    t = rep["t"]

    def band(stats, color, label):
        if stats is None:
            return
        ax.plot(t, stats["mean"], color=color, lw=1.8, label=label)
        ax.fill_between(t, stats["lo"], stats["hi"], color=color, alpha=0.18)

    band(rep["r"], _COL_TOT, "r (total)")
    band(rep["r_a"], _COL_A, "$r_A$ (Carollia)")
    band(rep["r_b"], _COL_B, "$r_B$ (Glossophaga)")

    ax.set_xlabel("tiempo [s]")
    ax.set_ylabel("indice de sincronizacion")
    ax.set_title(f"{title}  ({rep['n_replicates']} replicas, IC 95%)")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="upper right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def plot_scenario_comparison(comp: dict, path: str):
    """Barras de r, r_A, r_B estacionarios y coherencia para S0-S3."""
    names = list(comp.keys())
    r_ss = [comp[n]["r"]["ss_mean"] for n in names]
    ra_ss = [comp[n]["r_a"]["ss_mean"] for n in names]
    rb_ss = [comp[n]["r_b"]["ss_mean"] for n in names]
    coh = [comp[n]["coherence_ab_mean"] for n in names]

    x = np.arange(len(names))
    w = 0.2

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(x - 1.5 * w, ra_ss, w, label="$r_A$", color=_COL_A)
    ax.bar(x - 0.5 * w, rb_ss, w, label="$r_B$", color=_COL_B)
    ax.bar(x + 0.5 * w, r_ss, w, label="r total", color=_COL_TOT)
    ax.bar(x + 1.5 * w, coh, w, label="coherencia A-B", color="#9467bd")

    labels = [f"{n}\n{comp[n]['coupling'].label.split(':')[1].strip()}"
              if ':' in comp[n]['coupling'].label else n for n in names]
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("valor estacionario")
    ax.set_title("Comparacion de escenarios de acoplamiento S0-S3")
    ax.set_ylim(0, 1.05)
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_sensitivity_kab(sens: dict, path: str):
    """r_A, r_B y coherencia frente a K_AB."""
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.plot(sens["kab"], sens["r_a_ss"], "o-", color=_COL_A, label="$r_A$")
    ax.plot(sens["kab"], sens["r_b_ss"], "s-", color=_COL_B, label="$r_B$")
    ax.plot(sens["kab"], sens["coherence_ab"], "^-", color="#9467bd",
            label="coherencia A-B")
    ax.axvline(0.0, color="k", ls=":", lw=1)
    ax.set_xlabel("$K_{AB} = K_{BA}$")
    ax.set_ylabel("valor estacionario")
    ax.set_title(f"Sensibilidad a $K_{{AB}}$  ($K_{{AA}}=K_{{BB}}="
                 f"{sens['k_intra']:+.1f}$)")
    ax.set_ylim(-0.02, 1.02)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def plot_sensitivity_n(sens: dict, path: str):
    """r estacionario y su dispersion frente a N (efecto de tamano finito)."""
    fig, ax1 = plt.subplots(figsize=(7.5, 4.5))
    ax1.errorbar(sens["n"], sens["r_ss_mean"], yerr=sens["r_ss_std"],
                 fmt="o-", color=_COL_TOT, capsize=4, label="r estacionario")
    ax1.set_xlabel("N por subpoblacion")
    ax1.set_ylabel("r estacionario (media +/- std)", color=_COL_TOT)
    ax1.tick_params(axis="y", labelcolor=_COL_TOT)

    ax2 = ax1.twinx()
    ax2.plot(sens["n"], sens["r_ss_std"], "s--", color=_COL_B,
             label="dispersion (std entre replicas)")
    ax2.set_ylabel("std de r entre replicas", color=_COL_B)
    ax2.tick_params(axis="y", labelcolor=_COL_B)

    ax1.set_title("Efecto de tamano finito (H3): N pequeno -> mayor dispersion")
    ax1.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def plot_closed_loop(cl, r_ref: float, path: str):
    """Lazo cerrado MPC: r(t) siguiendo la referencia y senal de control u(t)."""
    sim = cl.sim
    t = sim.t
    r = cl.metrics["r"]
    u = sim.u

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    ax1.plot(t, r, color=_COL_TOT, lw=1.8, label="r(t)")
    ax1.axhline(r_ref, color="k", ls="--", lw=1.2, label=f"referencia = {r_ref}")
    ax1.set_ylabel("r(t)")
    ax1.set_ylim(-0.02, 1.02)
    ax1.set_title(f"MPC: seguimiento  (ARX a={cl.arx.a:.3f}, b={cl.arx.b:.3f}, "
                  f"R2={cl.arx.r2:.3f}; RMSE={cl.rmse:.3f})")
    ax1.legend()
    ax1.grid(alpha=0.3)

    ax2.plot(t, u, color="#ff7f0e", lw=1.2)
    ax2.set_xlabel("tiempo [s]")
    ax2.set_ylabel("control u(t)")
    ax2.set_title(f"Esfuerzo de control $\\int u^2 dt$ = {cl.effort:.3f}")
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def plot_phase_snapshot(result, step_idx: int, path: str):
    """Instantanea de las fases en el circulo unitario (A y B separadas)."""
    theta = result.theta[step_idx]
    fig, ax = plt.subplots(figsize=(5.5, 5.5), subplot_kw={"aspect": "equal"})
    circ = plt.Circle((0, 0), 1.0, fill=False, color="gray", lw=1)
    ax.add_patch(circ)

    ta = theta[result.idx_a]
    ax.scatter(np.cos(ta), np.sin(ta), color=_COL_A, s=40, label="A (Carollia)",
               zorder=3)
    if result.idx_b.size:
        tb = theta[result.idx_b]
        ax.scatter(np.cos(tb), np.sin(tb), color=_COL_B, s=40,
                   label="B (Glossophaga)", zorder=3)

    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.2, 1.2)
    ax.axhline(0, color="gray", lw=0.5)
    ax.axvline(0, color="gray", lw=0.5)
    ax.set_title(f"Fases en t = {result.t[step_idx]:.2f} s")
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path
