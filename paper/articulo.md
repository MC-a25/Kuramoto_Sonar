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

Se discute de forma crítica la **idoneidad del modelo de Kuramoto** para colonias de
murciélagos: la evidencia empírica apunta a evitación e inhibición temporal más que a
sincronización de fase, por lo que Kuramoto se presenta como línea base y modelo de juguete,
no como modelo mecanicista. Como extensión se conecta el problema con las **interacciones de
orden superior** sobre hipergrafos (Muolo, Nakao y Coraggio, *Chaos* 36:113106, 2026), cuyo
resultado no monótono —un acoplamiento de grupo débil maximiza la sincronización y uno fuerte
induce estados de dos clústeres— captura el jamming como un fenómeno de grupo, no de a pares,
y ofrece hipótesis contrastables para la colonia.

> **Nota de alcance.** El acoplamiento $K$ no está medido en la literatura y se trata como
> parámetro libre; los resultados que dependen de él son un **análisis de sensibilidad**,
> no predicciones biológicas. Llevar $r$ cerca de 1 es un **límite teórico de control**:
> el estímulo acústico real medido en *Carollia* produce una concentración de fase de
> 0.03–0.06, no de 1.

**Palabras clave:** modelo de Kuramoto, sincronización, jamming acústico, ecolocalización,
control predictivo (MPC), identificación ARX, interacciones de orden superior, hipergrafos,
murciélagos neotropicales.

---

## 1. Introducción

### 1.1 Contexto biológico: ecolocalización en colonias

La mayoría de los murciélagos (orden Chiroptera) percibe su entorno mediante
**ecolocalización**: emiten pulsos acústicos de alta frecuencia y reconstruyen el entorno a
partir de los ecos de retorno. Es un *sistema de sensado activo* —el animal genera la señal
que luego escucha—, a diferencia de la visión, que depende de una fuente de luz externa.
Cada pulso tiene una frecuencia, una duración y un ancho de banda característicos de la
especie, y la tasa de emisión se adapta a la tarea: pulsos espaciados en fase de búsqueda,
cada vez más rápidos en la aproximación a una presa, hasta el *buzz* terminal.

Muchas especies neotropicales viven en **colonias** que comparten cuevas, troncos huecos o
edificaciones, y forrajean en espacios comunes. Esto plantea un problema acústico: si varios
individuos emiten pulsos en frecuencias y tiempos parecidos, las señales de unos pueden
contaminar los ecos que otros intentan escuchar.

### 1.2 Jamming acústico

El **jamming acústico** (interferencia acústica) es la degradación de la capacidad de un
murciélago para detectar e interpretar sus propios ecos a causa de las señales de otros
individuos cercanos. Cuando el pulso de un vecino —o su eco— llega al oído de un murciélago
en una ventana temporal y espectral solapada con su propio eco, puede **enmascararlo** y
hacer que el animal pierda información del entorno.

Frente a este problema, la literatura ha descrito varias **respuestas de evitación de
jamming** (*jamming avoidance response*, JAR), que pueden agruparse en tres mecanismos:

1. **Espectral** — desplazar la frecuencia de las llamadas lejos de la de un vecino o de un
   estímulo interferente (Ulanovsky et al. 2004; Gillam et al. 2007).
2. **Temporal** — desplazar o suprimir los instantes de emisión para no coincidir con las
   llamadas de otros: emisión *antifonal* (Jarvis et al. 2010), supresión mutua de la tasa
   de emisión (Jarvis et al. 2013; Chiu et al. 2008/2017), y desplazamiento de las llamadas
   hacia los "valles" de un ruido modulado (Kiai et al. 2023).
3. **De identidad de llamada** — acentuar las diferencias individuales de las señales para
   resolver el "problema del cóctel" (*cocktail party*), es decir, hacer más distinguibles
   las propias llamadas (Yovel y colaboradores, 2018).

Es importante señalar que la existencia, generalidad y magnitud del JAR son **objeto de
debate**. Varios estudios y modelos recientes concluyen que el jamming es un problema menos
severo de lo que se pensaba, o no encuentran evidencia de JAR espectral en condiciones
naturales (Beleyur y Goerlitz 2019; Mazar y Yovel 2020; estudios sobre pipistrelos en
forrajeo). El patrón mejor sustentado no es la sincronización de fase sino, al contrario, la
**evitación o supresión temporal** y el aumento de las diferencias entre individuos.

### 1.3 El modelo de Kuramoto como marco

El **modelo de Kuramoto** es el marco canónico para estudiar la sincronización de
osciladores de fase acoplados, con aplicaciones que van de redes eléctricas a redes
neuronales. Si interpretamos el ciclo de emisión de pulsos de cada murciélago como un
oscilador de fase, el formalismo de Kuramoto ofrece herramientas atractivas: un **índice de
orden** $r\in[0,1]$ que resume el grado de coordinación de toda la colonia, un **umbral de
sincronización** analítico, y una vía natural para introducir un **control** externo (por
ejemplo, un estímulo acústico de *playback*).

Este trabajo adopta deliberadamente Kuramoto como un **modelo de juguete** y una línea base,
con plena conciencia de sus limitaciones biológicas (que se discuten en la Sección 5). Un
acoplamiento **atractivo** ($K>0$) representaría una tendencia a sincronizar; uno
**repulsivo** ($K<0$) representa la evitación de solapamiento que reporta la literatura.

### 1.4 Objetivos

Se parte de un modelo homogéneo previo (una sola especie, $N=60$ osciladores) y se generaliza
a **dos subpoblaciones** con frecuencias naturales y acoplamientos distintos, siguiendo el
Escenario 1 del planteamiento:

- **Subpoblación A** — *Carollia perspicillata*. Frecuencia central tomada del ritmo
  espontáneo de vocalización de la colonia, ~11 Hz, es decir $\mu_A \approx 69$ rad/s
  (Kiai et al. 2023).
- **Subpoblación B** — *Glossophaga soricina*. Sin datos multi-individuo disponibles; se
  usa $\mu_B \approx 50$ rad/s como **supuesto** para forzar heterogeneidad entre especies.

El objetivo es cuádruple: (i) validar la implementación contra la teoría de Kuramoto,
(ii) caracterizar el comportamiento de la colonia bajo distintos regímenes de acoplamiento,
(iii) demostrar un lazo de control que regule el índice de sincronización, y (iv)
**examinar críticamente si Kuramoto es el modelo adecuado** para colonias de murciélagos y
qué extensiones lo harían más fiel (Secciones 5 y 6).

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

### 4.7 Interacciones de orden superior: reproducción del efecto no monótono

Para conectar nuestro sistema con la literatura de dinámica no lineal, añadimos al modelo un
término de acoplamiento de **tres cuerpos** intra-especie con la forma $(1,1,-2)$,
$\sin(\theta_k+\theta_l-2\theta_j)$, de intensidad $K_2$ (la misma que estudia Muolo et al.;
ver Sección 6). Fijamos el acoplamiento de a pares intra en $K_1=8$, partimos de fases
incoherentes y barremos $K_2$, midiendo tanto el índice de Kuramoto $R$ como el de
Kuramoto–Daido $R_2$.

| $K_2$ | $R$ | $R_2$ |
|---|---|---|
| 0 | 0.27 | 0.15 |
| ~10 (óptimo) | **0.59** | 0.55 |
| 20 (grande) | 0.52 | **0.59** |

![Efecto no monótono del orden superior](../figures/06_orden_superior.png)

**Figura 8.** Índices estacionarios $R$ y $R_2$ frente al acoplamiento de tres cuerpos $K_2$
($K_1=8$, inicio incoherente, $N_A=N_B=30$). $R$ crece, alcanza un máximo en $K_2\approx 10$
y luego **declina** (efecto no monótono); $R_2$ sigue creciendo y supera a $R$ para $K_2$
grande, lo que delata un estado de **dos clústeres**.

**Lectura.** El resultado reproduce, en nuestro sistema de dos subpoblaciones, el hallazgo
central de Muolo et al. (2026): un acoplamiento de orden superior *débil-moderado* **mejora**
la sincronización (de $R=0.27$ a $R=0.59$), mientras que uno fuerte la **perjudica**. El
cruce de $R_2$ por encima de $R$ a $K_2$ grande confirma la aparición de los estados de dos
clústeres que ellos describen. Es la validación cruzada de nuestra implementación contra un
resultado publicado independiente.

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

### 5.1 Validación frente a la literatura

Más allá de la consistencia interna, conviene situar nuestros resultados frente a lo que
reportan otros trabajos, tanto de biología como de dinámica no lineal. Esta triangulación es
la que da credibilidad a un modelo cuyo parámetro de acoplamiento no está medido.

**Frente a la biología de la ecolocalización.**

- Nuestro escenario de evitación (S2) produce $r$ bajo sin control, lo que concuerda con el
  patrón empírico dominante: *supresión* y *desplazamiento temporal* de las emisiones, no
  sincronía de fase (Jarvis et al. 2010, 2013; Kiai et al. 2023). En particular, los
  solapamientos inferiores al 3 % medidos en *Carollia* son coherentes con un régimen de $r$
  bajo, no con uno sincronizado.
- La dependencia del régimen con el tamaño de la colonia (H3, Figura 6) concuerda con que las
  interacciones acústicas se han caracterizado en grupos pequeños o en pares (Chiu et al.
  2008; Jarvis et al. 2010), donde las fluctuaciones de tamaño finito son grandes.
- Que $r\to 1$ sea solo un límite teórico, y no lo que produce un estímulo real, está en
  línea con los modelos de sensado activo que concluyen que el jamming es menos severo de lo
  supuesto y que una respuesta no basta para alcanzar coordinación fuerte (Beleyur y Goerlitz
  2019; Mazar y Yovel 2020).

**Frente a la dinámica no lineal (validación cruzada cuantitativa).**

- El umbral de sincronización simulado ($K_c=1.60$) reproduce el valor analítico clásico
  ($1.596\,\sigma$), un control de calidad estándar del modelo de Kuramoto.
- Más importante: al añadir acoplamiento de orden superior (Sección 4.7), **nuestro sistema
  reproduce de forma independiente el efecto no monótono** de Muolo, Nakao y Coraggio (Chaos
  2026) —un $K_2$ débil-moderado maximiza $R$ y uno fuerte lo degrada— junto con la aparición
  de estados de dos clústeres ($R_2 > R$ a $K_2$ grande). Que un resultado publicado para
  hipergrafos abstractos aparezca también en nuestro modelo biológico de dos subpoblaciones
  es la validación externa más fuerte del trabajo: indica que la implementación es correcta y
  que el fenómeno es genérico, no un artefacto de nuestra parametrización.

### 5.2 ¿Es el modelo de Kuramoto el adecuado para una colonia de murciélagos?

Esta es la pregunta central que un trabajo honesto debe plantearse antes de extraer
conclusiones biológicas. La respuesta corta es: **Kuramoto es una línea base útil pero
biológicamente cuestionable**, y conviene exponer por qué.

**Argumentos en contra (lo que dice la evidencia).**

1. **El fenómeno observado no es sincronización de fase, sino evitación.** La literatura
   sobre interacción acústica entre murciélagos reporta de forma consistente *supresión* y
   *desplazamiento temporal* de las emisiones, no un arrastre hacia una fase común. Grupos de
   murciélagos *suprimen* mutuamente su tasa de emisión (Jarvis et al. 2013); los molósidos
   emiten de forma *antifonal*, alternando para no solaparse (Jarvis et al. 2010); y
   *Carollia perspicillata* desplaza sus llamadas hacia los valles de un ruido modulado, con
   solapamientos inferiores al 3 % —una cifra que, además, el azar ya predice con esas tasas
   de emisión (Kiai et al. 2023). En términos de Kuramoto, esto corresponde a un acoplamiento
   *repulsivo* ($K<0$) y a un régimen de $r$ bajo, no al régimen sincronizado que suele ser
   el objeto de interés del modelo.

2. **La interacción es por pulsos discretos, no sinusoidal continua.** El acoplamiento
   $\sin(\theta_j-\theta_i)$ de Kuramoto supone que cada oscilador siente a los demás de
   forma continua y suave. Pero un murciélago solo "interactúa" con otro cuando *llega* un
   pulso: el efecto es un evento discreto (un reinicio o desplazamiento de fase), con
   supresión a lags cortos y posible rebote después. Un modelo de **osciladores acoplados
   por pulsos con curva de respuesta de fase** captura este mecanismo de forma mucho más
   fiel.

3. **El JAR mismo es discutido.** Modelos de sensado activo sugieren que el jamming es menos
   severo de lo supuesto y que una respuesta espectral no ayuda tanto (Beleyur y Goerlitz
   2019; Mazar y Yovel 2020). Si el problema que el modelo pretende explicar (la necesidad de
   coordinarse para no interferir) es más débil de lo asumido, la motivación para un modelo
   de sincronización se debilita en la misma medida.

4. **Sin identidad individual ni emisiones simultáneas en los datos.** Las bibliotecas
   acústicas (ChiroVox, Sonozotz) contienen individuos aislados, no coros de colonia; y el
   único conjunto multi-individuo disponible (Kiai et al. 2023) no resuelve qué animal emitió
   cada llamada. No existen, hoy, datos de fase entre individuos de una colonia que permitan
   *ajustar* o *falsar* un modelo de Kuramoto de forma directa.

**Argumentos a favor (por qué aun así vale la pena).**

1. **Es la línea base correcta.** Para afirmar que la colonia *evita* sincronizarse hace
   falta un modelo de referencia que describa qué pasaría si se sincronizara. Kuramoto con
   $K<0$ provee justamente esa línea base y un lenguaje cuantitativo ($r$, $K_c$,
   coherencia).

2. **Separa claramente los regímenes.** Nuestros resultados muestran con nitidez la
   diferencia entre sincronía intra-especie (fácil) e inter-especie (cara), un resultado
   robusto que no depende de los detalles del acoplamiento.

3. **Habilita el control.** El formalismo admite de forma natural la identificación de un
   modelo entrada-salida y el diseño de un MPC, que puede reinterpretarse como el diseño de
   un estímulo de *playback*.

**Conclusión.** Kuramoto debe presentarse como **modelo de juguete y línea base**, no como un
modelo mecanicista de la colonia. Las conclusiones biológicas fuertes requieren el modelo de
osciladores acoplados por pulsos (Sección 6) y, idealmente, datos de emisión multi-individuo
con identidad. El valor de este trabajo está en el marco cuantitativo, la validación
numérica y el aparato de control, no en una afirmación de que los murciélagos "son
osciladores de Kuramoto".

### 5.3 Limitaciones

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

### 5.4 Lo que proponemos

A partir de lo anterior, el trabajo propone una agenda concreta, ordenada de lo más inmediato
a lo más ambicioso:

1. **Tratar el orden superior como modelo del jamming de grupo, no como un añadido.** La
   Sección 4.7 muestra que el término de tres cuerpos ya está implementado y que reproduce el
   efecto no monótono publicado. Proponemos adoptarlo como la vía natural para representar que
   el enmascaramiento acústico es un fenómeno colectivo, e investigar si el **estado de dos
   clústeres** (R bajo, $R_2$ alto) tiene correlato en la organización de emisiones de una
   colonia real. Esto implica **medir $R_2$ además de $R$** en los datos.

2. **Reinterpretar el control como diseño de estímulo de *playback*.** En lugar de perseguir
   $r\to 1$ (un límite teórico), proponemos usar el MPC para diseñar un estímulo acústico
   acotado que desplace las fases de emisión de forma controlada, por ejemplo para **medir
   experimentalmente la curva de respuesta de fase** de la especie. Siguiendo el resultado de
   asignación mixta de Muolo et al., una pregunta de diseño abierta es si conviene actuar
   sobre el acoplamiento de a pares, el de grupo, o una mezcla.

3. **Pasar al modelo de osciladores acoplados por pulsos.** Para las conclusiones biológicas
   fuertes, proponemos sustituir el acoplamiento sinusoidal continuo por un modelo de pulsos
   con curva de respuesta de fase (supresión y rebote), que es el mecanismo observado.

4. **Anclar los parámetros en datos.** Estimar $g_A$ y $g_B$ a partir de IPIs reales
   (repositorio de Kiai et al. en Zenodo, ChiroVox, Sonozotz) y calibrar $K_{AA}$ con los
   solapamientos observados, declarando siempre qué parámetros vienen de datos y cuáles son
   supuestos.

---

## 6. Hacia interacciones de orden superior: el jamming como fenómeno de grupo

### 6.1 Motivación

Una de las limitaciones conceptuales del modelo de Kuramoto clásico es que todo el
acoplamiento es **de a pares** (*pairwise*): la influencia que recibe el murciélago $i$ es la
suma de contribuciones independientes de cada vecino $j$. Pero el jamming acústico es, por
naturaleza, un **fenómeno de grupo**. El enmascaramiento que sufre un individuo no depende
solo de cuántos vecinos emiten, sino de *cómo se combinan* sus señales en el tiempo y la
frecuencia: dos pulsos que por separado no interferirían pueden, juntos, saturar la ventana
de escucha. Ese es exactamente el tipo de efecto que las **interacciones de orden superior**
—tríadas, tétradas, grupos— capturan y las de a pares no.

### 6.2 El modelo de Kuramoto de orden superior (Muolo, Nakao y Coraggio, Chaos 2026)

Muolo, Nakao y Coraggio (2026), en *Chaos: An Interdisciplinary Journal of Nonlinear
Science*, estudian el efecto de las interacciones de orden superior sobre la sincronización
en el modelo de Kuramoto definido sobre **hipergrafos** (donde una arista puede conectar a
más de dos nodos: una tríada es una interacción de tres cuerpos). Su modelo, para el
oscilador $j$, es:

$$\dot{\theta}_j = \omega_j + \frac{K_1}{\langle d^{(1)}\rangle}\sum_{k} A^{(1)}_{jk}\sin(\theta_k-\theta_j) + \frac{K_2}{2\langle d^{(2)}\rangle}\sum_{k,l} A^{(2)}_{jkl}\sin(\theta_k+\theta_l-2\theta_j)$$

donde $K_1$ es el acoplamiento de a pares (dos cuerpos), $K_2$ el de tres cuerpos, $A^{(1)}$ y
$A^{(2)}$ son los tensores de adyacencia de primer y segundo orden, y $\langle d^{(1)}\rangle$,
$\langle d^{(2)}\rangle$ son los grados medios. El término de tres cuerpos tiene la forma
$\sin(\theta_k+\theta_l-2\theta_j)$ —llamada interacción $(1,1,-2)$—, que **emerge
naturalmente de una reducción de fase** (León et al.) y no es un término añadido de forma
ad hoc.

**Hallazgos principales del artículo:**

1. **Efecto no monótono (su resultado central).** Partiendo de condiciones iniciales
   **incoherentes**, el grado de sincronización $R$ alcanzado se **maximiza con un
   acoplamiento de orden superior $K_2$ pequeño pero no nulo**: las interacciones de grupo
   débiles *favorecen* la sincronización cuando se suman a las de a pares, mientras que las
   fuertes la *perjudican*. Esto contrasta con la visión previa de que las interacciones de
   orden superior siempre dificultan la sincronización.
2. **No es un efecto de tamaño finito.** El resultado se mantiene en hipergrafos aleatorios
   de 10 y 100 nodos y en un sistema global de 10 000 osciladores.
3. **Estados de dos clústeres.** Con $K_2$ grande, $R$ cae pero el parámetro de
   Kuramoto–Daido $R_2 = |\frac{1}{N}\sum_j e^{2i\theta_j}|$ se mantiene alto, lo que delata
   que el sistema se organiza en **dos grupos de fase** en lugar de volverse plenamente
   incoherente.
4. **Mecanismo analítico.** En el límite global, un análisis de campo medio muestra que
   $dR/dK_2|_{K_2=0} > 0$: un $K_2$ infinitesimal **comprime las fases** del clúster hacia su
   centro, lo que explica el aumento inicial de $R$.
5. **Asignación óptima bajo presupuesto.** Con un presupuesto fijo repartido entre aristas
   (de a pares) y tríangulos (de tres cuerpos), la configuración óptima casi nunca es "todo a
   uno": una **mezcla** de ambos tipos sincroniza mejor que cualquiera por separado.

### 6.3 Relevancia para la colonia de murciélagos

La conexión con nuestro problema es directa y, en varios puntos, afortunada:

- **Tamaño de grupo.** El artículo justifica su elección de $N_0=10$ como un régimen
  relevante para "grupos pequeños de individuos que coordinan sus movimientos", entre otras
  aplicaciones. Es exactamente la escala de las colonias que nos interesan (de unos pocos a
  unas decenas de individuos), donde además pesan las fluctuaciones de tamaño finito (H3).
- **El término $\sin(\theta_k+\theta_l-2\theta_j)$ como modelo de jamming de grupo.** Captura
  que la interferencia que sufre el murciélago $j$ depende de la **combinación** de las
  señales de $k$ y $l$, no de su suma lineal: dos pulsos que por separado no interferirían
  pueden, juntos, saturar la ventana de escucha.
- **El estado de dos clústeres es una hipótesis biológica atractiva.** Que $R$ sea baja
  mientras $R_2$ es alta describe una colonia que **no está sincronizada al unísono pero sí
  organizada en grupos de fase** —una forma de coordinación parcial que podría reducir el
  solapamiento sin requerir sincronía total. Esto encaja mejor con lo observado
  (solapamientos bajos, no sincronía) que el Kuramoto puramente de a pares, y sugiere medir
  $R_2$ además de $R$ en datos reales.
- **La asignación mixta bajo presupuesto** se traduce, en clave de control, en una pregunta
  de diseño: dado un estímulo acústico acotado, ¿conviene actuar sobre el acoplamiento de a
  pares, sobre el de grupo, o sobre una mezcla?

### 6.4 Plan de integración

El paquete `kuramoto_bats` está estructurado para admitir esta extensión sin reescribir el
núcleo: la función `phase_velocity` puede incorporar el término de tres cuerpos
$\sin(\theta_k+\theta_l-2\theta_j)$, el módulo `metrics` ya puede extenderse al parámetro de
Kuramoto–Daido $R_2$, y los experimentos de barrido (`sweep`, `sensitivity`) se reutilizan
para barrer $K_2$. Reproducir el resultado no monótono en nuestro sistema de dos
subpoblaciones —y verificar si el estado de dos clústeres tiene correlato en la organización
de emisiones de la colonia— es la continuación natural de este trabajo y el principal puente
con la literatura de dinámica no lineal.

> **Nota de método (de su Apéndice B).** Muolo et al. integran con Euler explícito (paso 0.05,
> 600 unidades de tiempo) y verifican con RK4 y paso 0.005. Nuestro integrador ya es RK4, así
> que la extensión de orden superior es compatible con su protocolo de verificación.

---

## 7. Reproducibilidad

Todo el código está en el paquete `kuramoto_bats/`. El pipeline completo se regenera con:

```bash
MPLCONFIGDIR=$PWD/.mplcache .venv/bin/python run_all.py          # ~7 min
```

El notebook `workshop_kuramoto_murcielagos.ipynb` reproduce cada figura de este documento
de forma interactiva. Los valores numéricos reportados provienen de la corrida completa
(50 réplicas por punto) registrada en `figures/summary.txt`.

---

## Referencias

**Dinámica no lineal y sincronización**

- Kuramoto Y. 1975. Self-entrainment of a population of coupled non-linear oscillators.
  *International Symposium on Mathematical Problems in Theoretical Physics.*
- Muolo R, Nakao H, Coraggio M. 2026. When higher-order interactions enhance synchronization:
  the case of the Kuramoto model. *Chaos: An Interdisciplinary Journal of Nonlinear Science*
  36(11):113106. doi:10.1063/5.0354134 (CC BY 4.0; publicado 2 nov 2026; preprint
  arXiv:2508.10992).
- León I, Muolo R, Hata S, Nakao H. 2024. Higher-order interactions induce anomalous
  transitions to synchrony. *Chaos* 34:013105. (Origen de la interacción de tres cuerpos
  $\sin(\theta_k+\theta_l-2\theta_j)$ por reducción de fase.)

**Ecolocalización, jamming y evitación**

- Kiai A, Clemens J, Kössl M, Poeppel D, Hechavarría J. 2023. Flexible control of vocal
  timing in *Carollia perspicillata* bats enables escape from acoustic interference.
  *Communications Biology* 6:1153. doi:10.1038/s42003-023-05507-5.
- Jarvis JP, Jackson W, Smotherman M. 2013. Groups of bats improve sonar efficiency through
  mutual suppression of pulse emissions. *Frontiers in Physiology* 4:140.
- Jarvis J, Bohn KM, Tressler J, Smotherman M. 2010. A mechanism for antiphonal echolocation
  by free-tailed bats. *Animal Behaviour* 79:787–796.
- Chiu C, Xian W, Moss CF. 2008. Flying in silence: echolocating bats cease vocalizing to
  avoid sonar jamming. *PNAS* 105(35):13116–13121.
- Ulanovsky N, Fenton MB, Tsoar A, Korine C. 2004. Dynamics of jamming avoidance in
  echolocating bats. *Proceedings of the Royal Society B* 271:1467–1475.
- Gillam EH, Ulanovsky N, McCracken GF. 2007. Rapid jamming avoidance in biosonar.
  *Proceedings of the Royal Society B* 274:651–660.
- Beleyur T, Goerlitz HR. 2019. Modeling active sensing reveals echo detection even in large
  groups of bats. *PNAS* 116(52):26662–26668.
- Mazar O, Yovel Y. 2020. A sensorimotor model shows why a spectral jamming avoidance
  response does not help bats deal with jamming. *eLife* 9:e55539.

**Datos y bibliotecas acústicas**

- Görföl T, et al. 2022. ChiroVox: a public library of bat calls. *PeerJ* 10:e12445.

*(Las referencias biológicas provienen del borrador de trabajo del proyecto; verificar
autores, años y formato antes de una publicación formal. La referencia de Muolo et al. se
verificó contra el registro de arXiv y el DOI de Chaos; confirmar la lista completa de
autores en la versión publicada.)*
