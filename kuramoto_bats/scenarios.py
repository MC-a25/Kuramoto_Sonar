"""
Escenarios de acoplamiento (seccion 6 del borrador).

K no esta medido en la literatura, asi que se trata como parametro libre y los
resultados deben presentarse como analisis de sensibilidad.

  S0: independencia       -> todos los K = 0.
  S1: atraccion general   -> todos los K > 0 (hipotesis de sincronia, sin
                             respaldo empirico).
  S2: evitacion (base)    -> K_AA, K_BB < 0 y de mayor magnitud que K_AB, K_BA
                             (especies con llamadas distintas se enmascaran menos).
  S3: mixto               -> atraccion dentro de especie (K_AA, K_BB > 0) y
                             repulsion entre especies (K_AB, K_BA < 0).
"""

from __future__ import annotations

from typing import Dict

from .params import CouplingParams


def make_scenario(name: str, base: float = 4.0, inter_ratio: float = 0.25
                  ) -> CouplingParams:
    """Construye una matriz de acoplamiento para un escenario.

    Parameters
    ----------
    name : {"S0", "S1", "S2", "S3"}
    base : float
        Magnitud base del acoplamiento intra-especie.
    inter_ratio : float
        Razon |K_inter| / |K_intra| (que tan fuerte es entre especies).
    """
    name = name.upper()
    inter = base * inter_ratio

    if name == "S0":
        return CouplingParams(0.0, 0.0, 0.0, 0.0, label="S0: independencia")
    if name == "S1":
        return CouplingParams(+base, +base, +inter, +inter,
                              label="S1: atraccion general")
    if name == "S2":
        # Intra mas negativo que inter.
        return CouplingParams(-base, -base, -inter, -inter,
                              label="S2: evitacion (caso base)")
    if name == "S3":
        # Atraccion intra, repulsion inter.
        return CouplingParams(+base, +base, -inter, -inter,
                              label="S3: mixto (atrae intra, repele inter)")
    raise ValueError(f"escenario desconocido: {name}")


def all_scenarios(base: float = 4.0, inter_ratio: float = 0.25
                  ) -> Dict[str, CouplingParams]:
    """Devuelve las cuatro matrices S0-S3."""
    return {s: make_scenario(s, base=base, inter_ratio=inter_ratio)
            for s in ("S0", "S1", "S2", "S3")}
