# Kuramoto heterogéneo de una colonia mixta de murciélagos

Simulación del modelo de Kuramoto de dos subpoblaciones para una colonia mixta
de murciélagos (*Carollia perspicillata* + *Glossophaga soricina*), con control
predictivo (MPC) del índice de sincronización.

Implementa el borrador de trabajo *"Kuramoto heterogéneo de dos subpoblaciones
para una colonia mixta de murciélagos en Colombia"* (25 de noviembre de 2026).
Material para un workshop de modelado y simulación.

---

## Qué hay aquí

```
kuramoto_bats/          Paquete Python con el modelo
├── params.py           Configuración y parámetros biológicos (trazables a fuentes)
├── model.py            Dinámica de Kuramoto + integrador RK4 (vectorizado)
├── metrics.py          Índices r, r_A, r_B, coherencia A-B, K_c teórico
├── scenarios.py        Escenarios de acoplamiento S0-S3
├── control.py          Identificación ARX(1) + controlador MPC
├── experiments.py      Barrido r(K), réplicas, sensibilidad a K_AB y N
└── plotting.py         Figuras

run_all.py              Pipeline completo -> genera todas las figuras en figures/
workshop_kuramoto_murcielagos.ipynb   Notebook para presentar paso a paso
paper/
├── articulo.md         Documento en formato artículo con todos los resultados
├── articulo.pdf        Versión PDF (figuras embebidas)
└── build_pdf.py        Regenera el PDF desde el Markdown
requirements.txt
```

El **artículo completo** (resumen, modelo, metodología, resultados con figuras,
discusión y limitaciones) está en [`paper/articulo.md`](paper/articulo.md) y en
[`paper/articulo.pdf`](paper/articulo.pdf).

---

## Instalación y uso rápido

El entorno ya está creado en `.venv/`. Si lo rehaces desde cero:

```bash
# crear el entorno (una vez)
python3 -m venv .venv          # o: uv venv .venv --python 3.11
.venv/bin/pip install -r requirements.txt
```

Correr todo el pipeline y generar las figuras:

```bash
# corrida rápida (prueba, ~50 s)
MPLCONFIGDIR=$PWD/.mplcache .venv/bin/python run_all.py --quick

# corrida completa (más réplicas, figuras definitivas)
MPLCONFIGDIR=$PWD/.mplcache .venv/bin/python run_all.py
```

Las figuras y un resumen numérico quedan en `figures/`.

Para el workshop, abrir el notebook:

```bash
.venv/bin/jupyter notebook workshop_kuramoto_murcielagos.ipynb
```

---

## El modelo

Dos subpoblaciones A y B, cada oscilador es un murciélago con fase θᵢ:

```
Para i en A:
  dθᵢ/dt = ωᵢ + (K_AA/N_A) Σ_{j∈A} sin(θⱼ−θᵢ) + (K_AB/N_B) Σ_{j∈B} sin(θⱼ−θᵢ) + u(t)
Para i en B:
  dθᵢ/dt = ωᵢ + (K_BB/N_B) Σ_{j∈B} sin(θⱼ−θᵢ) + (K_BA/N_A) Σ_{j∈A} sin(θⱼ−θᵢ) + u(t)
```

**Índice de sincronización:** `r e^{iψ} = (1/N) Σ e^{iθⱼ}`, con `r∈[0,1]`.

**Signos del acoplamiento:** `K>0` atracción (sincroniza), `K<0` repulsión
(evitación de solapamiento, lo que reporta la literatura).

**Escenarios:**

| | K_AA, K_BB | K_AB, K_BA | Interpretación |
|---|---|---|---|
| S0 | 0 | 0 | independencia |
| S1 | + | + | atracción general |
| S2 | − (fuerte) | − (débil) | evitación (caso base) |
| S3 | + | − | atrae intra, repele inter |

---

## Parámetros y su origen

Trazabilidad completa en `kuramoto_bats/params.py`.

| Parámetro | Valor | Origen |
|---|---|---|
| μ_A (Carollia) | ≈ 69 rad/s (11 Hz) | Kiai et al. 2023, ritmo espontáneo |
| μ_B (Glossophaga) | ≈ 50 rad/s (8 Hz) | **SUPUESTO** (sin datos multi-individuo) |
| σ_A, σ_B | 6 rad/s | **SUPUESTO** (por estimar con IPIs reales) |
| N_A, N_B | {5, 10, 25, 30, 50} | tamaños de grupo del documento; 30+30 = 60 comparable |
| K (todos) | parámetro libre | **no medido** en la literatura |
| r objetivo real | 0.03–0.06 | concentración observada en Carollia (≠ 1) |
| MPC | Np=25, Q=80, R=0.01, u∈[−2,2] | reporte técnico del proyecto |

> **Importante.** `K` no está medido: los resultados que dependen de él se
> presentan como **análisis de sensibilidad**, no como predicción. Llevar `r`
> cerca de 1 con el control es un **límite teórico**, no lo que haría un
> estímulo acústico real.

---

## Resultados (hipótesis del documento)

- **H1** — con evitación (S2) la colonia queda en `r` bajo sin control.
- **H2** — cada especie se sincroniza internamente (r_A, r_B altos en S1/S3)
  pero la coherencia entre especies es baja: sincronizar A y B *entre sí*
  requiere un acoplamiento mucho mayor.
- **H3** — con N pequeño (caso *Saccopteryx*) las fluctuaciones de tamaño finito
  dominan r(t): la dispersión entre réplicas crece al bajar N.

Validación del código: el K_c simulado coincide con el teórico `2σ√(2/π) ≈ 1.596σ`.

---

## Decisiones de modelado (notas honestas)

1. **El control actúa sobre el acoplamiento** (`K_eff = K + u`), no como un
   corrimiento aditivo de fase. Un control aditivo uniforme no cambia las
   diferencias de fase y por tanto no afecta `r` (sistema no controlable por esa
   vía), tal como anticipa la sección 4 del documento.
2. **La escala de K** se expresa relativa al umbral de cada especie
   (`base ≈ 1.8·K_c`) para que los escenarios muestren contraste; no es un valor
   medido.
3. **No se usa audio crudo.** Todo se parametriza con los números ya extraídos
   en el documento. El siguiente paso real sería estimar `g_A, g_B` de IPIs
   medidos y calibrar `K_AA` con los solapamientos observados.

---

## Fuentes de datos (para la etapa con datos reales)

- Kiai et al. 2023, *Communications Biology* 6:1153 (repositorio colonyjam,
  Zenodo 7908545) — Carollia, ritmo ~11 Hz.
- ChiroVox, Sonozotz (Dryad) — IPIs de individuos aislados de ambas especies.
- Revisar licencia y política de coautoría de cada grabación antes de usarla.
