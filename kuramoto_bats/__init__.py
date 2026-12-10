"""
kuramoto_bats
=============

Simulacion del modelo de Kuramoto heterogeneo de dos subpoblaciones para una
colonia mixta de murcielagos (Carollia perspicillata + Glossophaga soricina),
con control predictivo (MPC) del indice de sincronizacion.

Basado en el borrador de trabajo "Kuramoto heterogeneo de dos subpoblaciones
para una colonia mixta de murcielagos en Colombia" (25 de noviembre de 2026).

Modulos
-------
params      : configuracion y parametros biologicos trazables a fuentes.
model       : dinamica de Kuramoto (homogeneo y heterogeneo) + integrador RK4.
metrics     : indices de sincronizacion r, r_A, r_B y coherencia entre especies.
scenarios   : escenarios de acoplamiento S0-S3.
control     : identificacion ARX(1) y controlador MPC.
experiments : experimentos de alto nivel (barrido r(K), replicas, sensibilidad).
plotting    : figuras de salida.
"""

from . import params, model, metrics, scenarios, control, experiments, plotting  # noqa: F401

__all__ = [
    "params",
    "model",
    "metrics",
    "scenarios",
    "control",
    "experiments",
    "plotting",
]

__version__ = "0.1.0"
