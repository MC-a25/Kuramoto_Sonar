"""
Parametros del modelo.

Todos los valores biologicos estan anotados con su origen. Los valores "por
estimar" en el documento se dejan como supuestos razonables y se marcan como
tales: cualquier conclusion que dependa de ellos debe presentarse como analisis
de sensibilidad (seccion 8 y 11.9 del borrador).

Convencion de unidades
----------------------
- Frecuencias angulares omega en rad/s.
- Tiempo en segundos.
- IPI (intervalo entre pulsos) en segundos; omega = 2*pi / IPI.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Optional

import numpy as np


# ---------------------------------------------------------------------------
# Constantes biologicas trazables (Parte II del borrador, seccion 11.5)
# ---------------------------------------------------------------------------

# Ritmo espontaneo de la colonia de Carollia perspicillata: ~11 Hz
# (Kiai et al. 2023, Communications Biology 6:1153). => omega central de A.
CAROLLIA_RATE_HZ: float = 11.0
MU_A_RADS: float = 2.0 * np.pi * CAROLLIA_RATE_HZ  # ~69 rad/s

# Glossophaga soricina: no hay datos multi-individuo. Se usa un valor distinto
# a Carollia para forzar heterogeneidad entre subpoblaciones. SUPUESTO.
# (El documento deja mu_B "por estimar" con bibliotecas de individuos aislados.)
GLOSSOPHAGA_RATE_HZ: float = 8.0          # SUPUESTO para el workshop
MU_B_RADS: float = 2.0 * np.pi * GLOSSOPHAGA_RATE_HZ  # ~50 rad/s

# Concentracion de fase observada ante estimulo real en Carollia: 0.03-0.06.
# Es el "r objetivo realista", muy lejos de 1 (Kiai et al. 2023).
R_OBSERVED_LOW: float = 0.03
R_OBSERVED_HIGH: float = 0.06


# ---------------------------------------------------------------------------
# Configuracion de una subpoblacion
# ---------------------------------------------------------------------------

@dataclass
class SubpopulationParams:
    """Parametros de una subpoblacion (una especie)."""

    name: str
    n: int                      # numero de osciladores (murcielagos)
    mu_omega: float             # media de la frecuencia natural [rad/s]
    sigma_omega: float          # desviacion de la frecuencia natural [rad/s]
    dist: str = "normal"        # "normal" o "lognormal"
    source: str = ""            # procedencia del parametro (trazabilidad)

    def sample_omegas(self, rng: np.random.Generator) -> np.ndarray:
        """Muestrea las frecuencias naturales de los n osciladores."""
        if self.dist == "normal":
            return rng.normal(self.mu_omega, self.sigma_omega, self.n)
        if self.dist == "lognormal":
            # Parametrizar lognormal para que tenga media y var objetivo.
            mu = self.mu_omega
            sigma = self.sigma_omega
            if mu <= 0:
                raise ValueError("lognormal requiere mu_omega > 0")
            var = sigma ** 2
            phi = np.sqrt(var / mu ** 2 + 1.0)
            mu_log = np.log(mu / phi)
            sigma_log = np.sqrt(np.log(phi ** 2))
            return rng.lognormal(mu_log, sigma_log, self.n)
        raise ValueError(f"distribucion no soportada: {self.dist}")


# ---------------------------------------------------------------------------
# Matriz de acoplamiento entre subpoblaciones
# ---------------------------------------------------------------------------

@dataclass
class CouplingParams:
    """Acoplamientos de a pares K_AA, K_BB (intra) y K_AB, K_BA (inter),
    mas acoplamiento de orden superior (tres cuerpos) K2_AA, K2_BB (intra).

    Convencion de signo (seccion 4 del borrador):
      K > 0  -> atraccion (sincronizacion)
      K < 0  -> repulsion (evitacion de solapamiento; lo que reporta la literatura)

    Terminos de orden superior (seccion 6; Muolo, Nakao y Coraggio, Chaos 2026):
      El termino de tres cuerpos tiene la forma sin(theta_k + theta_l - 2 theta_j),
      la interaccion (1,1,-2) que emerge por reduccion de fase (Leon et al. 2024).
      K2_AA, K2_BB son las intensidades de tres cuerpos DENTRO de cada especie.
      Por defecto 0 (modelo puramente de a pares, como en las secciones 1-5).
    """

    k_aa: float
    k_bb: float
    k_ab: float
    k_ba: float
    k2_aa: float = 0.0   # tres cuerpos intra-A (0 = sin orden superior)
    k2_bb: float = 0.0   # tres cuerpos intra-B
    label: str = ""   # p.ej. "S2: evitacion"


# ---------------------------------------------------------------------------
# Forzamiento externo / senal de control
# ---------------------------------------------------------------------------

@dataclass
class ForcingParams:
    """Forzamiento sinusoidal externo F*sin(Omega t - theta) (seccion 11.6).

    Representa el ruido modulado del experimento de Kiai et al. Alternativa
    al control u(t) aditivo: aqui se modela como termino dependiente de fase.
    """

    F: float = 0.0                 # amplitud del forzamiento
    omega_forcing: float = 0.0     # Omega [rad/s], tipicamente 2*pi*(4..16)
    enabled: bool = False


# ---------------------------------------------------------------------------
# Configuracion global de una simulacion
# ---------------------------------------------------------------------------

@dataclass
class SimConfig:
    """Configuracion completa de una corrida de simulacion."""

    # Integracion
    dt: float = 0.001              # paso de tiempo [s]
    t_end: float = 5.0             # tiempo total [s]
    seed: Optional[int] = 0        # semilla RNG (None = aleatoria)

    # Subpoblaciones (si subpop_b es None la simulacion es homogenea)
    subpop_a: Optional[SubpopulationParams] = None
    subpop_b: Optional[SubpopulationParams] = None

    # Acoplamiento
    coupling: Optional[CouplingParams] = None

    # Forzamiento externo opcional
    forcing: ForcingParams = field(default_factory=ForcingParams)

    @property
    def n_steps(self) -> int:
        return int(round(self.t_end / self.dt))

    @property
    def n_total(self) -> int:
        n = self.subpop_a.n if self.subpop_a else 0
        n += self.subpop_b.n if self.subpop_b else 0
        return n

    @property
    def is_heterogeneous(self) -> bool:
        return self.subpop_a is not None and self.subpop_b is not None

    def to_dict(self) -> dict:
        return asdict(self)


# ---------------------------------------------------------------------------
# Fabricas de configuraciones de referencia (los "casos base" del borrador)
# ---------------------------------------------------------------------------

def homogeneous_config(
    n: int = 60,
    k: float = 2.0,
    sigma: float = 1.0,
    dt: float = 0.01,
    t_end: float = 20.0,
    seed: int = 0,
) -> SimConfig:
    """Modelo A: Kuramoto homogeneo con omega ~ N(0, sigma^2) (seccion 11.1).

    Nota: en el Modelo A las unidades son adimensionales/arbitrarias.
    El umbral teorico es K_c = 2*sigma*sqrt(2/pi) ~ 1.596*sigma.
    """
    sub = SubpopulationParams(
        name="homogeneous",
        n=n,
        mu_omega=0.0,
        sigma_omega=sigma,
        dist="normal",
        source="Modelo A (sintetico, seccion 11.1)",
    )
    coupling = CouplingParams(k_aa=k, k_bb=0.0, k_ab=0.0, k_ba=0.0, label="homogeneo")
    return SimConfig(dt=dt, t_end=t_end, seed=seed, subpop_a=sub, subpop_b=None,
                     coupling=coupling)


def heterogeneous_config(
    n_a: int = 30,
    n_b: int = 30,
    coupling: Optional[CouplingParams] = None,
    sigma_a: float = 6.0,
    sigma_b: float = 6.0,
    dt: float = 0.001,
    t_end: float = 5.0,
    seed: int = 0,
) -> SimConfig:
    """Modelo B: dos subpoblaciones Carollia (A) + Glossophaga (B).

    Valores de omega trazables a Kiai et al. 2023 (mu_A ~ 69 rad/s) y un
    supuesto para Glossophaga (mu_B ~ 50 rad/s). sigma por estimar (SUPUESTO).
    Caso comparable con el reporte: n_a = n_b = 30 (N = 60).
    """
    sub_a = SubpopulationParams(
        name="Carollia perspicillata",
        n=n_a,
        mu_omega=MU_A_RADS,
        sigma_omega=sigma_a,
        dist="normal",
        source="Kiai et al. 2023: ritmo ~11 Hz -> mu_A~69 rad/s; sigma SUPUESTO",
    )
    sub_b = SubpopulationParams(
        name="Glossophaga soricina",
        n=n_b,
        mu_omega=MU_B_RADS,
        sigma_omega=sigma_b,
        dist="normal",
        source="SUPUESTO (sin datos multi-individuo); mu_B~50 rad/s, sigma SUPUESTO",
    )
    if coupling is None:
        # Caso base S2: evitacion (intra mas negativo que inter).
        coupling = CouplingParams(k_aa=-4.0, k_bb=-4.0, k_ab=-1.0, k_ba=-1.0,
                                  label="S2: evitacion (caso base)")
    return SimConfig(dt=dt, t_end=t_end, seed=seed, subpop_a=sub_a, subpop_b=sub_b,
                     coupling=coupling)
