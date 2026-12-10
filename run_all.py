"""
Pipeline completo del proyecto Kuramoto heterogeneo de murcielagos.

Ejecuta, en orden:
  1. Modelo A  : barrido r(K) y verificacion de K_c teorico vs simulado.
  2. Modelo B  : comparacion de escenarios de acoplamiento S0-S3.
  3. Series    : r(t), r_A(t), r_B(t) del caso base con intervalos de confianza.
  4. Sensib.   : K_AB (entre especies) y N (efecto de tamano finito, H3).
  5. Control   : identificacion ARX(1) + MPC en lazo cerrado.

Guarda todas las figuras en figures/ y un resumen en figures/summary.txt.

Uso:
    .venv/bin/python run_all.py              # corrida completa
    .venv/bin/python run_all.py --quick      # version rapida para probar
"""

from __future__ import annotations

import argparse
import os
import time

import numpy as np

# Cache de matplotlib escribible en el sandbox.
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), ".mplcache"))

from kuramoto_bats import (  # noqa: E402
    params, experiments, scenarios, control, plotting, metrics,
)
from kuramoto_bats.model import simulate  # noqa: E402


FIG_DIR = "figures"


def banner(msg: str):
    print("\n" + "=" * 70)
    print(msg)
    print("=" * 70)


def main(quick: bool = False):
    os.makedirs(FIG_DIR, exist_ok=True)
    summary_lines = []
    t_start = time.time()

    # Parametros reducidos en modo --quick para prueba rapida.
    n_rep = 10 if quick else 50
    n_rep_scen = 8 if quick else 30
    t_end_het = 3.0 if quick else 5.0

    # -------------------------------------------------------------------
    # 1. Modelo A: barrido r(K)
    # -------------------------------------------------------------------
    banner("1. MODELO A - Barrido r(K) y umbral de sincronizacion")
    sigma = 1.0
    k_vals = np.linspace(0.0, 4.0, 11 if quick else 21)
    sweep = experiments.sweep_r_vs_k(
        k_vals, n=100 if quick else 200, sigma=sigma,
        t_end=15.0 if quick else 30.0,
        n_replicates=3 if quick else 5,
    )
    plotting.plot_r_vs_k(sweep, os.path.join(FIG_DIR, "01_r_vs_k.png"))
    kc_th = sweep["k_c_theory"]
    # K_c simulado: primer K donde r supera 0.3 (umbral practico).
    above = sweep["k"][sweep["r_mean"] > 0.3]
    kc_sim = float(above[0]) if above.size else float("nan")
    msg = (f"K_c teorico = {kc_th:.3f} (= 1.596*sigma, sigma={sigma})\n"
           f"K_c simulado (r>0.3) ~ {kc_sim:.3f}")
    print(msg)
    summary_lines.append("1. MODELO A\n" + msg)

    # -------------------------------------------------------------------
    # 2. Modelo B: comparacion de escenarios S0-S3
    # -------------------------------------------------------------------
    banner("2. MODELO B - Escenarios de acoplamiento S0-S3")
    # La fuerza de acoplamiento se escala con el umbral K_c de cada especie
    # (K_c = 1.596*sigma). Con sigma=6 rad/s, K_c ~ 9.6: para que la atraccion
    # (S1) sincronice claramente dentro de especie usamos base ~ 1.8*K_c.
    sigma_het = 6.0
    kc_het = metrics.kuramoto_critical_coupling(sigma_het)
    base_het = 1.8 * kc_het
    comp = experiments.scenario_comparison(
        n_a=30, n_b=30, base=base_het, inter_ratio=0.25,
        sigma_a=sigma_het, sigma_b=sigma_het,
        n_replicates=n_rep_scen, t_end=t_end_het,
    )
    plotting.plot_scenario_comparison(comp, os.path.join(FIG_DIR, "02_escenarios.png"))
    lines = ["2. ESCENARIOS S0-S3 (valores estacionarios)"]
    for name, rep in comp.items():
        lines.append(
            f"  {name:3s} [{rep['coupling'].label}]: "
            f"r={rep['r']['ss_mean']:.3f}  "
            f"r_A={rep['r_a']['ss_mean']:.3f}  "
            f"r_B={rep['r_b']['ss_mean']:.3f}  "
            f"coh_AB={rep['coherence_ab_mean']:.3f}"
        )
    msg = "\n".join(lines)
    print(msg)
    summary_lines.append(msg)

    # -------------------------------------------------------------------
    # 3. Series temporales del caso base (S2: evitacion)
    # -------------------------------------------------------------------
    banner("3. SERIES TEMPORALES - Caso base S2 (evitacion)")
    s2 = scenarios.make_scenario("S2", base=base_het, inter_ratio=0.25)
    cfg_base = params.heterogeneous_config(
        n_a=30, n_b=30, coupling=s2, sigma_a=sigma_het, sigma_b=sigma_het,
        t_end=t_end_het,
    )
    rep_base = experiments.replicate(cfg_base, n_replicates=n_rep)
    plotting.plot_r_timeseries(
        rep_base, os.path.join(FIG_DIR, "03_series_S2.png"),
        title="Caso base S2 (evitacion)")
    msg = (f"3. CASO BASE S2\n  r_A ss = {rep_base['r_a']['ss_mean']:.3f} "
           f"+/- {rep_base['r_a']['ss_std']:.3f}\n"
           f"  r_B ss = {rep_base['r_b']['ss_mean']:.3f} "
           f"+/- {rep_base['r_b']['ss_std']:.3f}")
    print(msg)
    summary_lines.append(msg)

    # Instantanea de fases al final.
    res_snap = simulate(cfg_base)
    plotting.plot_phase_snapshot(
        res_snap, -1, os.path.join(FIG_DIR, "03b_fases_final.png"))

    # -------------------------------------------------------------------
    # 4. Sensibilidad
    # -------------------------------------------------------------------
    banner("4. SENSIBILIDAD - K_AB y tamano N")
    # 4a. K_AB con intra atractivo (para ver cuando A y B se sincronizan entre si).
    kab_vals = np.linspace(-base_het, base_het, 9 if quick else 17)
    sens_kab = experiments.sensitivity_kab(
        kab_vals, k_intra=base_het, sign_intra=+1.0,
        sigma_a=sigma_het, sigma_b=sigma_het,
        n_replicates=5 if quick else 20, t_end=t_end_het,
    )
    plotting.plot_sensitivity_kab(sens_kab, os.path.join(FIG_DIR, "04a_sens_kab.png"))

    # 4b. N (efecto de tamano finito, H3).
    n_vals = [5, 10, 25, 50]
    sens_n = experiments.sensitivity_n(
        n_vals, coupling=s2, sigma_a=sigma_het, sigma_b=sigma_het,
        n_replicates=10 if quick else 50, t_end=t_end_het,
    )
    plotting.plot_sensitivity_n(sens_n, os.path.join(FIG_DIR, "04b_sens_n.png"))
    lines = ["4. SENSIBILIDAD A N (H3: N pequeno -> mas dispersion)"]
    for nn, m, s in zip(sens_n["n"], sens_n["r_ss_mean"], sens_n["r_ss_std"]):
        lines.append(f"  N={nn:3d}:  r_ss={m:.3f}  std={s:.3f}")
    msg = "\n".join(lines)
    print(msg)
    summary_lines.append(msg)

    # -------------------------------------------------------------------
    # 5. Control MPC en lazo cerrado
    # -------------------------------------------------------------------
    banner("5. CONTROL MPC - Identificacion ARX(1) + lazo cerrado")
    # Para el control se usa el caso homogeneo N=60 del reporte (comparable).
    cfg_ctrl = params.homogeneous_config(
        n=60, k=1.0, sigma=1.0, dt=0.01, t_end=20.0, seed=0)
    mpc_params = control.MPCParams(
        np_horizon=25, q=80.0, r_weight=0.01, u_min=-2.0, u_max=2.0, r_ref=0.9)
    cl = control.run_closed_loop(cfg_ctrl, mpc_params=mpc_params)
    plotting.plot_closed_loop(
        cl, mpc_params.r_ref, os.path.join(FIG_DIR, "05_control_mpc.png"))
    msg = (f"5. CONTROL MPC (reporte: Np=25, Q=80, R=0.01, u in [-2,2])\n"
           f"  ARX: a={cl.arx.a:.4f}  b={cl.arx.b:.4f}  c={cl.arx.c:.4f}  "
           f"R2={cl.arx.r2:.3f}\n"
           f"  referencia r_ref = {mpc_params.r_ref}\n"
           f"  r final = {metrics.steady_state_value(cl.metrics['r']):.3f}\n"
           f"  RMSE seguimiento = {cl.rmse:.4f}\n"
           f"  esfuerzo de control int(u^2)dt = {cl.effort:.3f}")
    print(msg)
    summary_lines.append(msg)

    # -------------------------------------------------------------------
    # 6. Orden superior: efecto no monotono (Muolo et al., Chaos 2026)
    # -------------------------------------------------------------------
    banner("6. ORDEN SUPERIOR - Efecto no monotono de K2 (tres cuerpos)")
    k2_vals = np.linspace(0.0, 20.0, 6 if quick else 11)
    ho = experiments.sweep_higher_order(
        k2_vals, k1=8.0, n_a=30, n_b=30,
        n_replicates=8 if quick else 15, t_end=t_end_het,
        sigma_a=sigma_het, sigma_b=sigma_het,
    )
    plotting.plot_higher_order(ho, os.path.join(FIG_DIR, "06_orden_superior.png"))
    msg = (f"6. ORDEN SUPERIOR (Muolo, Nakao y Coraggio, Chaos 2026)\n"
           f"  K1 (a pares) fijo = {ho['k1']}\n"
           f"  R(K2=0)      = {ho['r_at_k2_0']:.3f}\n"
           f"  R(K2 optimo) = {ho['r_at_opt']:.3f}  en K2 = {ho['k2_opt']:.2f}\n"
           f"  -> efecto NO MONOTONO: un K2 pequeno-moderado maximiza R\n"
           f"  R2 al final del barrido = {ho['r2_mean'][-1]:.3f} "
           f"(alto => estado de dos clusteres)")
    print(msg)
    summary_lines.append(msg)

    # -------------------------------------------------------------------
    # Resumen
    # -------------------------------------------------------------------
    elapsed = time.time() - t_start
    header = (f"RESUMEN DE RESULTADOS  (modo={'quick' if quick else 'full'}, "
              f"tiempo={elapsed:.1f}s)\n" + "=" * 70)
    summary = header + "\n\n" + "\n\n".join(summary_lines) + "\n"
    with open(os.path.join(FIG_DIR, "summary.txt"), "w") as fh:
        fh.write(summary)

    banner(f"LISTO en {elapsed:.1f}s. Figuras y resumen en ./{FIG_DIR}/")
    for f in sorted(os.listdir(FIG_DIR)):
        print("  ", os.path.join(FIG_DIR, f))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="corrida rapida (menos replicas/puntos) para probar")
    args = ap.parse_args()
    main(quick=args.quick)
