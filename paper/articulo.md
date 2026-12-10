# Control predictivo del índice de sincronización en un modelo de Kuramoto heterogéneo de dos subpoblaciones: aplicación a una colonia mixta de murciélagos

**Workshop de Modelado y Simulación**

*Documento de resultados · diciembre de 2026*

---

## Resumen

Se extiende el modelo de Kuramoto no lineal con control, que describe una colonia
homogénea de murciélagos, a una **colonia heterogénea de dos subpoblaciones** (A y B)
que representa una comunidad mixta de *Carollia perspicillata* y *Glossophaga soricina*.
Cada oscilador modela el ciclo de emisión de pulsos de ecolocalización de un individuo,
y el índice de orden de Kuramoto $r \in [0,1]$ cuantifica el grado de sincronización de
la colonia. Se implementa un integrador Runge–Kutta de cuarto orden, se estudian cuatro
escenarios de acoplamiento (independencia, atracción, evitación y mixto) y se diseña un
controlador predictivo basado en modelo (MPC) a partir de un modelo ARX(1) identificado
sobre datos de simulación.

Los resultados reproducen las tres hipótesis del planteamiento: (H1) bajo acoplamiento
repulsivo la colonia permanece desincronizada sin control; (H2) la sincronización *dentro*
de cada especie es fácil pero la sincronización *entre* especies con frecuencias naturales
distintas requiere un acoplamiento mucho mayor; y (H3) en colonias pequeñas (caso
*Saccopteryx*) las fluctuaciones de tamaño finito dominan la dinámica de $r(t)$. El umbral
crítico de sincronización simulado ($K_c \approx 1.60$) coincide con el valor teórico
($2\sigma\sqrt{2/\pi} \approx 1.596\,\sigma$), validando la implementación. El controlador
MPC lleva $r$ a una referencia de 0.9 con un error de seguimiento (RMSE) de 0.128.

> **Nota de alcance.** El acoplamiento $K$ no está medido en la literatura y se trata como
> parámetro libre; los resultados que dependen de él son un **análisis de sensibilidad**,
> no predicciones biológicas. Llevar $r$ cerca de 1 es un **límite teórico de control**:
> el estímulo acústico real medido en *Carollia* produce una concentración de fase de
> 0.03–0.06, no de 1.

**Palabras clave:** modelo de Kuramoto, sincronización, ecolocalización, control predictivo
(MPC), identificación ARX, murciélagos neotropicales.

---

## 1. Introducción

Los murciélagos que ecolocalizan emiten pulsos acústicos de forma periódica. Cuando varios
individuos comparten un refugio o un espacio de forrajeo, sus emisiones pueden interferir
entre sí (*jamming* acústico). La literatura reporta mayoritariamente **evitación temporal**
—los individuos desplazan o suprimen sus llamadas para no solaparse— más que sincronización
de fase. Modelar esta dinámica como un sistema de **osciladores de fase acoplados** permite
estudiar, con las herramientas del modelo de Kuramoto, bajo qué condiciones una colonia se
sincroniza, se mantiene incoherente, o puede ser llevada a un estado deseado mediante un
estímulo externo.

Este trabajo parte de un modelo homogéneo previo (una sola especie, $N=60$ osciladores) y
lo generaliza a **dos subpoblaciones** con frecuencias naturales y acoplamientos distintos,
siguiendo el Escenario 1 del planteamiento:

- **Subpoblación A** — *Carollia perspicillata*. Frecuencia central tomada del ritmo
  espontáneo de vocalización de la colonia, ~11 Hz, es decir $\mu_A \approx 69$ rad/s
  (Kiai et al. 2023).
- **Subpoblación B** — *Glossophaga soricina*. Sin datos multi-individuo disponibles; se
  usa $\mu_B \approx 50$ rad/s como **supuesto** para forzar heterogeneidad entre especies.

El objetivo es triple: (i) validar la implementación contra la teoría de Kuramoto,
(ii) caracterizar el comportamiento de la colonia bajo distintos regímenes de acoplamiento,
y (iii) demostrar un lazo de control que regule el índice de sincronización.

---

## 2. Modelo

### 2.1 Dinámica de fase

Se consideran dos subpoblaciones con $N_A$ y $N_B$ osciladores. La fase $\theta_i$ de cada
oscilador describe el ciclo de emisión de pulsos. Para $i \in A$:

$$\dot{\theta}_i = \omega_i + \frac{K_{AA}}{N_A}\sum_{j\in A}\sin(\theta_j-\theta_i) + \frac{K_{AB}}{N_B}\sum_{j\in B}\sin(\theta_j-\theta_i) + u(t)$$

y simétricamente para $i \in B$ con $K_{BB}$ y $K_{BA}$. Las frecuencias naturales se
muestrean de $\omega_i \sim g_A(\omega)$ si $i\in A$ y $\omega_i \sim g_B(\omega)$ si
$i\in B$, con $g_A, g_B$ gaussianas.

**Definición de fase a partir de pulsos.** Si $t_k$ son los instantes de emisión de un
individuo, $\theta(t) = 2\pi (t - t_k)/(t_{k+1}-t_k)$ para $t_k \le t < t_{k+1}$, y su
frecuencia natural es $\omega_i = 2\pi / \text{IPI}_i$, donde IPI es el intervalo entre
pulsos.

### 2.2 Índices de sincronización

El parámetro de orden complejo por subpoblación y global:

$$r_A\,e^{i\psi_A} = \frac{1}{N_A}\sum_{j\in A} e^{i\theta_j}, \quad r_B\,e^{i\psi_B} = \frac{1}{N_B}\sum_{j\in B} e^{i\theta_j}, \quad r\,e^{i\psi} = \frac{1}{N}\sum_{\text{todos}} e^{i\theta_j}$$

Con $r \approx 0$ las fases están dispersas (incoherencia) y con $r \approx 1$ todos los
osciladores están en fase (sincronización total). La **coherencia entre especies** se mide
como $C_{AB} = |\langle e^{i(\psi_A - \psi_B)}\rangle|$.

### 2.3 Signo del acoplamiento

Siguiendo la convención del planteamiento: $K>0$ es **atracción** (tendencia a sincronizar)
y $K<0$ es **repulsión** (evitación de solapamiento, consistente con lo observado en la
literatura). Los términos $K_{AA}, K_{BB}$ describen la interacción *dentro* de cada especie
y $K_{AB}, K_{BA}$ la interacción *entre* especies.

### 2.4 Integración

El sistema se integra con **Runge–Kutta de cuarto orden (RK4)** y paso fijo. La suma de
acoplamiento se evalúa de forma vectorizada usando el campo medio complejo por subpoblación,

$$\frac{K}{N}\sum_j \sin(\theta_j-\theta_i) = K\,\mathrm{Im}\!\left(z\, e^{-i\theta_i}\right), \quad z=\frac{1}{N}\sum_j e^{i\theta_j},$$

lo que reduce el costo de $O(N^2)$ a $O(N)$ por paso y mantiene la simulación rápida.

### 2.5 Canal de control

El término de control $u(t)$ **modula la fuerza de acoplamiento intra-especie**,
$K_{\text{eff}} = K + u$. Esta es una decisión de modelado fundamentada: un control que se
sumara por igual a la velocidad de fase de *todos* los osciladores no alteraría las
*diferencias* de fase $\theta_j - \theta_i$ y, por lo tanto, **no afectaría al índice $r$**
(el sistema sería no controlable por esa vía). El planteamiento original ya anticipa este
problema de subactuación. Modular el acoplamiento —que representa cuánto responde la colonia
a la cohesión interna ante un estímulo externo— sí ofrece un canal de control efectivo
sobre $r$.

---

## 3. Metodología

### 3.1 Parámetros y su origen

| Parámetro | Valor | Origen |
|---|---|---|
| $\mu_A$ (*Carollia*) | ≈ 69 rad/s (11 Hz) | Kiai et al. 2023, ritmo espontáneo |
| $\mu_B$ (*Glossophaga*) | ≈ 50 rad/s (8 Hz) | **Supuesto** (sin datos multi-individuo) |
| $\sigma_A, \sigma_B$ | 6 rad/s | **Supuesto** (por estimar con IPIs reales) |
| $N_A, N_B$ | {5, 10, 25, 30, 50} | tamaños de grupo del planteamiento; 30+30 = 60 |
| $K$ (todos) | parámetro libre | **no medido** en la literatura |
| MPC | $N_p=25,\ Q=80,\ R=0.01,\ u\in[-2,2]$ | reporte técnico del proyecto |

La escala del acoplamiento se expresa relativa al umbral crítico de cada especie,
$K_c = 1.596\,\sigma$; con $\sigma = 6$ rad/s, $K_c \approx 9.6$. Se usa una magnitud base
de $\approx 1.8\,K_c$ para que la atracción sea claramente supercrítica dentro de especie.

### 3.2 Escenarios de acoplamiento

| Escenario | $K_{AA}, K_{BB}$ | $K_{AB}, K_{BA}$ | Interpretación |
|---|---|---|---|
| **S0** | 0 | 0 | independencia |
| **S1** | $+$ | $+$ (menor) | atracción general |
| **S2** | $-$ (fuerte) | $-$ (débil) | evitación — **caso base** |
| **S3** | $+$ | $-$ | atrae intra, repele inter |

### 3.3 Protocolo experimental

- **Modelo A (validación):** Kuramoto homogéneo con $\omega \sim \mathcal{N}(0,\sigma^2)$,
  $N=200$. Barrido de $K$ y comparación del umbral simulado con el teórico.
- **Modelo B:** dos subpoblaciones, $N_A=N_B=30$. Para cada escenario se corren réplicas
  con fases iniciales aleatorias (hasta 50) y se reporta la media y el intervalo de
  confianza del 95%.
- **Métricas:** valor estacionario de $r$ (media del último 20% de la serie), tiempo a
  régimen estacionario, coherencia A–B, RMSE de seguimiento y esfuerzo de control
  $\int u^2\,dt$.
- **Control:** se excita el sistema con una señal de escalones aleatorios acotados, se
  identifica un ARX(1) $r[k{+}1] = a\,r[k] + b\,u[k] + c$ por mínimos cuadrados, y se
  resuelve el MPC como un problema de mínimos cuadrados con restricción de caja en cada
  paso (horizonte deslizante).

---

## 4. Resultados

### 4.1 Validación del modelo: transición de sincronización

Para una distribución gaussiana de frecuencias, el umbral crítico teórico es
$K_c = 2\sigma\sqrt{2/\pi} \approx 1.596\,\sigma$. Con $\sigma = 1$, el barrido de $K$
muestra que $r$ permanece cerca de 0 por debajo del umbral y crece de forma marcada por
encima de él.

| Magnitud | Valor |
|---|---|
| $K_c$ teórico | **1.596** |
| $K_c$ simulado (primer $K$ con $r>0.3$) | **1.600** |

![Transición de sincronización r(K)](../figures/01_r_vs_k.png)

**Figura 1.** Parámetro de orden estacionario $r$ frente al acoplamiento $K$ en el modelo
homogéneo ($N=200$, $\sigma=1$). La línea discontinua marca $K_c$ teórico. El acuerdo entre
el umbral teórico y el simulado valida el integrador.

### 4.2 Escenarios de acoplamiento (Modelo B)

| Escenario | $r$ | $r_A$ | $r_B$ | Coherencia A–B |
|---|---|---|---|---|
| **S0** independencia | 0.112 | 0.160 | 0.169 | 0.076 |
| **S1** atracción | 0.588 | **0.908** | **0.909** | 0.209 |
| **S2** evitación (base) | **0.048** | 0.073 | 0.075 | 0.180 |
| **S3** mixto | 0.579 | **0.908** | **0.908** | 0.202 |

![Comparación de escenarios S0-S3](../figures/02_escenarios.png)

**Figura 2.** Valores estacionarios de $r_A$, $r_B$, $r$ total y coherencia A–B para los
cuatro escenarios ($N_A=N_B=30$, 30 réplicas).

**Lectura.** En S1 y S3 cada especie alcanza una sincronización interna alta
($r_A, r_B \approx 0.91$), pero el $r$ total se queda en ~0.58 y la coherencia A–B en ~0.20.
La razón es que $A$ y $B$ se sincronizan *cada una por su cuenta* en torno a fases distintas,
porque sus frecuencias naturales difieren (69 vs 50 rad/s). En S2 (evitación) la repulsión
mantiene todo el sistema desincronizado ($r \approx 0.05$).

### 4.3 Series temporales del caso base (S2)

![Series temporales S2](../figures/03_series_S2.png)

**Figura 3.** Evolución de $r(t)$, $r_A(t)$ y $r_B(t)$ en el caso base S2 (evitación), media
de 50 réplicas con banda de confianza del 95%. Los índices se estabilizan en valores bajos
($r_A = 0.073 \pm 0.019$, $r_B = 0.071 \pm 0.018$), consistente con una colonia que evita
el solapamiento.

![Fases en el círculo unitario](../figures/03b_fases_final.png)

**Figura 4.** Instantánea de las fases en el círculo unitario al final de la simulación. Los
puntos de ambas especies están repartidos por todo el círculo, reflejando la baja
sincronización del régimen de evitación.

### 4.4 Sensibilidad al acoplamiento entre especies

![Sensibilidad a K_AB](../figures/04a_sens_kab.png)

**Figura 5.** Con acoplamiento intra atractivo y fuerte ($K_{AA}=K_{BB}$ fijos), se barre
$K_{AB}=K_{BA}$. $r_A$ y $r_B$ se mantienen altos para todo $K_{AB}$ (cada especie sigue
sincronizada internamente), pero la coherencia A–B describe una **V**: es casi nula en
$K_{AB}=0$ y solo crece cuando $|K_{AB}|$ se vuelve comparable a $K_{AA}$. Esto cuantifica
la hipótesis H2: sincronizar dos especies de frecuencias distintas *entre sí* exige un
acoplamiento mucho mayor que sincronizar cada una por dentro.

### 4.5 Efecto del tamaño de la colonia (tamaño finito)

| $N$ por subpoblación | $r$ estacionario | Dispersión (std entre réplicas) |
|---|---|---|
| 5 | 0.120 | **0.024** |
| 10 | 0.083 | 0.017 |
| 25 | 0.052 | 0.010 |
| 50 | 0.036 | **0.007** |

![Sensibilidad a N](../figures/04b_sens_n.png)

**Figura 6.** A medida que $N$ crece, el $r$ estacionario baja (mayor promediado) y, sobre
todo, la **dispersión entre réplicas** disminuye de forma monótona. En colonias pequeñas
($N=5$, el caso típico de *Saccopteryx*), las fluctuaciones de tamaño finito dominan $r(t)$
(hipótesis H3).

### 4.6 Control predictivo (MPC)

Se identificó un modelo ARX(1) sobre el caso homogéneo $N=60$ (comparable con el reporte
original) y se aplicó el MPC con los parámetros del reporte.

| Magnitud | Valor |
|---|---|
| ARX: $a$ | 0.9962 |
| ARX: $b$ | 0.0013 |
| ARX: $c$ | 0.0010 |
| Ajuste $R^2$ | 1.000 |
| Referencia $r_{\text{ref}}$ | 0.9 |
| $r$ final alcanzado | **0.902** |
| RMSE de seguimiento | 0.128 |
| Esfuerzo de control $\int u^2\,dt$ | 46.30 |

![Control MPC](../figures/05_control_mpc.png)

**Figura 7.** Lazo cerrado con MPC. Panel superior: $r(t)$ sube desde ~0.2 y se estabiliza
en la referencia 0.9. Panel inferior: la señal de control $u(t)$ satura al inicio (la
restricción $u \le 2$ está activa durante la fase de subida) y luego oscila para corregir
las fluctuaciones de tamaño finito. El modelo ARX captura la relación $u \to r$ con un
coeficiente $b$ no nulo, confirmando que el canal de control elegido (modulación del
acoplamiento) sí es controlable.

---

## 5. Discusión

Los resultados son internamente consistentes y reproducen las tres hipótesis planteadas:

- **H1 (evitación → $r$ bajo).** El escenario S2 mantiene la colonia en $r \approx 0.05$ sin
  control, como se espera de una dinámica de evitación de solapamiento.
- **H2 (sincronía entre especies es cara).** En S1/S3 la sincronía intra-especie es casi
  total, pero la coherencia entre especies solo aparece cuando $K_{AB}$ es comparable a
  $K_{AA}$ (Figura 5). Dos poblaciones con frecuencias naturales distintas no se arrastran
  mutuamente a menos que el acoplamiento cruzado sea muy fuerte.
- **H3 (tamaño finito).** La dispersión de $r$ entre réplicas escala inversamente con $N$
  (Figura 6), por lo que el desempeño de cualquier controlador será más variable en colonias
  pequeñas.

La validación cuantitativa del umbral $K_c$ (teórico 1.596 vs simulado 1.600) da confianza
en la implementación numérica.

### 5.1 Limitaciones

1. **$K$ no está medido.** Todos los resultados que dependen de la magnitud o signo del
   acoplamiento son análisis de sensibilidad, no predicciones. Esta es la limitación más
   importante del enfoque.
2. **$r \to 1$ es un límite teórico.** El estímulo acústico real medido en *Carollia*
   produce una concentración de fase de 0.03–0.06, no de 1. El resultado del MPC debe
   interpretarse como "cuánto podría, en el mejor caso, un controlador ideal", no como lo
   que lograría un *playback* físico.
3. **Acoplamiento sinusoidal continuo.** Los murciélagos interactúan mediante pulsos
   discretos con supresión y rebote, no con un acoplamiento sinusoidal continuo. Un modelo
   de osciladores acoplados por pulsos con curva de respuesta de fase sería biológicamente
   más fiel (y es la reorientación recomendada en el planteamiento).
4. **Datos de una sola especie.** Solo $\mu_A$ tiene respaldo empírico directo; $\mu_B$,
   $\sigma_A$, $\sigma_B$ son supuestos. No existen datos de interacción entre especies.
5. **Control vía acoplamiento.** La elección de $u$ como modulador de $K$ es una decisión de
   modelado para obtener controlabilidad; su interpretación física (qué estímulo acústico
   cambia la cohesión de la colonia) queda abierta.

### 5.2 Trabajo futuro

- Estimar $g_A$ y $g_B$ a partir de IPIs reales (repositorio de Kiai et al. en Zenodo,
  ChiroVox, Sonozotz) y calibrar $K_{AA}$ con los solapamientos observados.
- Implementar el modelo alternativo de **osciladores acoplados por pulsos** con curva de
  respuesta de fase, que captura el mecanismo observado (supresión y rebote).
- Reinterpretar el MPC como el diseño de un estímulo de *playback* que desplace las fases de
  emisión, por ejemplo para medir la curva de respuesta de fase de forma experimental.

---

## 6. Reproducibilidad

Todo el código está en el paquete `kuramoto_bats/`. El pipeline completo se regenera con:

```bash
MPLCONFIGDIR=$PWD/.mplcache .venv/bin/python run_all.py          # ~7 min
```

El notebook `workshop_kuramoto_murcielagos.ipynb` reproduce cada figura de este documento
de forma interactiva. Los valores numéricos reportados provienen de la corrida completa
(50 réplicas por punto) registrada en `figures/summary.txt`.

---

## Referencias

- Kiai A, Clemens J, Kössl M, Poeppel D, Hechavarría J. 2023. Flexible control of vocal
  timing in *Carollia perspicillata* bats enables escape from acoustic interference.
  *Communications Biology* 6:1153. doi:10.1038/s42003-023-05507-5.
- Jarvis JP, Jackson W, Smotherman M. 2013. Groups of bats improve sonar efficiency through
  mutual suppression of pulse emissions. *Frontiers in Physiology* 4:140.
- Jarvis J, Bohn KM, Tressler J, Smotherman M. 2010. A mechanism for antiphonal echolocation
  by free-tailed bats. *Animal Behaviour* 79:787–796.
- Beleyur T, Goerlitz HR. 2019. Modeling active sensing reveals echo detection even in large
  groups of bats. *PNAS* 116(52):26662–26668.
- Görföl et al. 2022. ChiroVox: a public library of bat calls. *PeerJ* 10:e12445.
- Kuramoto Y. 1975. Self-entrainment of a population of coupled non-linear oscillators.
  *International Symposium on Mathematical Problems in Theoretical Physics.*

*(Las referencias biológicas provienen del borrador de trabajo del proyecto; verificar
autores y formato antes de una publicación formal.)*
