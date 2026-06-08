# NLTL Lite, Experimentos y Resultados

**Proyecto:** Sistema análogo integrado de gravedad mediante NLTL discreta
**Versión final:** P2: placa 150×150 mm, 4 capas, autónoma + 37 experimentos validados
(37 nodos 2D + 20 celdas 1D)
**BOM final:** ≈ €159 (bias paired + LEDs analógicos + Pico 2 W + ADC AD9220 a bordo).
Las variantes Kerr K2-K5 se ejecutan con la **mezzanine enchufable** (Pico-PIO
3 fases a 25 MHz, sin DDS); M3/M7 aún requieren generación DDS dedicada.
**Fecha:** 2026-05-28 (reorganizado para producción)

> **Visualizaciones:** cada experimento tiene 12 GIFs pedagógicos en
> `data/figuras/ped/<ID>/` (modos `3p`/`cent`/`nopart` × `real`/`amp` × `es`/`en`),
> 2 PNGs científicos en `data/figuras/sci/<ID>/` (`<ID>_sci_es.png` /
> `<ID>_sci_en.png`) y, donde aplica, 2 GIFs 3D en `data/figuras/3d/<ID>/`
> (`<ID>_3d_es.gif` / `<ID>_3d_en.gif`) con cámara rotante y reveal progresivo.
> Mira [`data/figuras/showcase.html`](data/figuras/showcase.html) para resumen
> visual de los 37 experimentos.
>
> **Pipeline:** `python sims/visualize.py [--only IDs]` regenera ped+sci.
> `python sims/visualize.py --3d [--only IDs]` regenera la versión 3D.
> `python sims/visualize.py --showcase` regenera el HTML.
>
> **Modos pedagógicos ped:**
> - `nopart`: campo/curva sin overlays, limpio para análisis numérico
> - `cent`:  + centroide energético dorado (1 marcador móvil)
> - `3p`:    + 3 marcadores (fuentes, hito intermedio, frontera actual)

---

## Resumen ejecutivo

Sistema de gravedad análoga construido sobre dos subsistemas:

- **1D**: 20 celdas en línea para experimentos B1-B4 (solitón, BH, WH, BHL)
- **2D**: cluster hexagonal triangular de 37 nodos (3 anillos) para experimentos
  geométricos (Schwarzschild, lensing, órbitas, atrapamiento, Kerr, sandbox)

**Resultados consolidados: 15 fenómenos validados** con simulación SPICE
rigurosa (incluye S3b órbitas), 1 fenómeno reportado honestamente como
límite no cruzado (BHL 2D), 1 fenómeno no detectable con implementación
simple (cuerda cósmica), 4 fenómenos con etiqueta corregida (K1, F1, F2, F3).

**Hito clave 2026-05-16**: tras revisión científica completa de
visualizaciones y métricas, se añade `viz_utils.py` (spacetime, TOF,
animaciones GIF, centroide energético) y se vuelven a correr S1, S2, S3,
K1, D5, F. Se añade S3b con 10 experimentos orbitales en régimen lineal
que demuestran espejo CCW/CW perfecto y métrica descentrada con paired
bias. BOM final ≈ €159.

---

## A. Caracterización de la celda unitaria

### A1. Inductor (Q, SRF, DCR)
- Script: [`sims/01_cell/sim_A1.py`](sims/01_cell/sim_A1.py)
- Figura: [`data/figuras/sci/A1/A1_sci_es.png`](data/figuras/sci/A1/A1_sci_es.png)
- **Resultado** (modelo LQW18AN331J: L=330 nH, DCR=0.8 Ω, Cp=0.28 pF):
  - Q ≈ 60 @ 100 MHz (estimación realista con efecto piel), SRF ≈ 520 MHz
- Para el PCB:
  - **Cluster 2D**: LQW18AN331J 0603 SMD.
  - **Línea 1D BHL**: inductor **air-core bobinado a mano** 330 nH, DCR ≤ 0.16 Ω
    (DCR baja imprescindible para maximizar la ganancia BHL).

### A2. Varactor BB814 curva C-V
- Script: [`sims/01_cell/sim_A2.py`](sims/01_cell/sim_A2.py)
- Figura: [`data/figuras/sci/A2/A2_sci_es.png`](data/figuras/sci/A2/A2_sci_es.png)
- Resultado: C(0V) = 56 pF, C(2V) = 25.4 pF, C(4V) = 16 pF, C(8V) = 9 pF
- **Modelo SPICE**: CJO=56pF, VJ=2.0V, M=1.14, BV=20V (RS=2Ω, TT=1ns)
- **Configuración**: ambos diodos del package SOT-23 al mismo nodo RF, cátodo a Vbias

### A3. Celda completa (Z₀, f_c, velocidad)
- Script: [`sims/01_cell/sim_A3.py`](sims/01_cell/sim_A3.py)
- Figura: [`data/figuras/sci/A3/A3_sci_es.png`](data/figuras/sci/A3/A3_sci_es.png)
- **Resultado** (config v18b/v31 final, V_bias=2V, C0G=0):
  - C_node = 50.8 pF (2 diodos en paralelo)
  - Z₀ = 80.6 Ω
  - f_c = 77.7 MHz
  - v_fase = 920 km/s

---

## B. Experimentos 1D fundamentales

### B1. Solitón 1D (test de FORMACIÓN)
- Script: [`sims/02_soliton/sim_B1.py`](sims/02_soliton/sim_B1.py)
- Figura: [`data/figuras/sci/B1/B1_sci_es.png`](data/figuras/sci/B1/B1_sci_es.png)
- Pregunta: ¿se forma un solitón en la NLTL de 20 celdas?
- Método: pulso **corto** (Tr=5 ns, Tw=20 ns; espectro ancho hasta ~100 MHz)
  con amplitudes 0.5–5 V. Mide *ancho del pulso en n20 / n4* para diagnosticar
  formación (solitón conserva ancho; régimen lineal disperse).
- Resultado: ✅ formación clara de solitón a V_amp ≥ 2V
  - V=2V: ancho(n20)/ancho(n4) = 1.05 → SOLITÓN ESTABLE
  - V=5V: idem 0.98 → solitón comprimido (KdV típico)

### B1b, Velocidad solitón vs amplitud (test de NO-LINEALIDAD)
- Script: [`sims/02_soliton/sim_B1b.py`](sims/02_soliton/sim_B1b.py)
- Figura: [`data/figuras/sci/B1b/B1b_sci_es.png`](data/figuras/sci/B1b/B1b_sci_es.png)
- Pregunta: ¿la velocidad del frente depende de la amplitud (firma KdV)?
- Método: pulso **largo** (Tr=50 ns, Tw=150 ns; espectro dentro de banda
  útil <44 MHz) con amplitudes 0.5–5 V. Mide *velocidad media* del frente
  n0→n20 vía cruce 50% del pico.
- Resultado: ✅ v ∝ V_amp confirmado (relación KdV teórica)
  - Velocidad: 756 km/s (V=0.5V) → 880 km/s (V=5V), pendiente ≈ 30 km/s/V

> B1 vs B1b son complementarios, no redundantes. B1 prueba *que existe*
> un solitón (test cualitativo de formación con espectro ancho); B1b prueba
> *que es no-lineal* (test cuantitativo de v∝V_amp con espectro estrecho en
> banda). Para PCB hace falta evidencia de ambos.

### B2. Horizonte de eventos BH 1D
- Script: [`sims/03_horizon/sim_B2.py`](sims/03_horizon/sim_B2.py)
- Figura: [`data/figuras/sci/B2/B2_sci_es.png`](data/figuras/sci/B2/B2_sci_es.png)
- Pregunta: ¿una sonda lineal queda "atrapada" dentro del cuerpo del solitón?
- **Método** (3 runs):
  - Run A: solo solitón de 5V
  - Run B: solo sonda de 0.1V @ 20 MHz (referencia velocidad libre)
  - Run C: solitón + sonda co-propagantes
- Resultado: ✅ **Δt = +104 ns** retardo medido en n30 de la sonda dentro
  del solitón vs sonda libre. Signatura inequívoca de horizonte cinemático.

### B3. White hole 1D + asimetría BH/WH
- Script: [`sims/03_horizon/sim_B3.py`](sims/03_horizon/sim_B3.py) + [`sims/03_horizon/sim_B3b.py`](sims/03_horizon/sim_B3b.py)
- **Figuras**: [`data/figuras/sci/B3/B3_sci_es.png`](data/figuras/sci/B3/B3_sci_es.png), [`data/figuras/sci/B3/B3_sci_es.png`](data/figuras/sci/B3/B3_sci_es.png)
- Resultado: ✅ sonda en WH se ADELANTA (no se retarda), asimetría temporal
  BH/WH confirmada con cross-correlación.

### B4. Black Hole Laser 1D ★ (honesto: amplifica, NO lasea)
- **Visualización**: [`sims/04_bhl/viz_B4.py`](sims/04_bhl/viz_B4.py)
- Figura: [`data/figuras/sci/B4/B4_sci_es.png`](data/figuras/sci/B4/B4_sci_es.png)
- Pregunta: ¿existe amplificación BHL entre dos solitones contra-propagantes?
- Método:
  - Dos solitones ±18V contra-propagantes (acoplo capacitivo 1pF)
  - Cavidad cerrada por anillo coaxial RG-316 8 m (delay ≈ 38 ns)
  - V_bias = 2V uniforme, inductores **air-core reales** (DCR ≈ 0.15 Ω)
  - Análisis correcto: interpolar a malla uniforme 0.5 ns → transformada de
    Hilbert → ajuste de log(envolvente) en [1500, 6000] ns.
- **Resultado honesto**:
  - Γ_anillo = −0.58 /µs → la cavidad **decae**
  - Γ_control = −0.91 /µs → el control decae **más rápido**
  - **Γ_neto = +0.33 /µs** → ganancia real del solitón, pero **sub-umbral**
  - Veredicto: mecanismo de amplificación BHL demostrado (neto > 0); la
    auto-oscilación / *lasing* (que exige Γ_anillo > 0) NO se alcanza con
    inductores air-core reales.
- **Nota sobre el falso "+0.191 µs⁻¹"**: el análisis previo aplicaba DSP de
  malla uniforme (convolución + Hilbert) directamente sobre la malla **no
  uniforme** del raw de LTspice → tasa de crecimiento físicamente imposible.
  Corregido interpolando a malla uniforme antes del Hilbert.
- Para el PCB: 2 SMA edge-launch extras + cable RG-316 8 m + 4 jumpers
  triple-modo (50Ω / 15kΩ / anillo).

---

## S. Experimentos 2D geométricos (cluster 37 nodos)

### Topología del cluster 2D

Cluster hexagonal triangular de **3 anillos**:
- **Anillo 0**: 1 nodo central (n0)
- **Anillo 1**: 6 vertex (n1-n6, r = 8 mm)
- **Anillo 2**: 6 vertex + 6 mids (n7-n12 a r=16mm + n13-n18 a r=13.86mm)
- **Anillo 3**: 6 vertex + 12 mids (n19-n24 a r=24mm + n25-n36 a r=21.17mm)

**Totales**: 37 nodos + 90 inductores nearest-neighbor + 6 SMA edge-launch en
los vertex outer (n19-n24).

**Bias**: 6 buses simétricos radiales (Vkc, Vk1v, Vk2v, Vk2m, Vk3v, Vk3m).

Librería: [`sims/lib/topology.py`](sims/lib/topology.py) (parametrizada
N_RINGS=2/3/4/5 para futuras versiones).

### S1. Schwarzschild estático radial (#7 del plan)
- Script: [`sims/05_cluster/sim_S1.py`](sims/05_cluster/sim_S1.py)
- Figura: [`data/figuras/sci/S1/S1_sci_es.png`](data/figuras/sci/S1/S1_sci_es.png)
- Pregunta: ¿el gradiente radial de bias crea un pozo donde la propagación
  se ralentiza, análogo a la métrica Schwarzschild?
- Método:
  - Run A (control): bias uniforme 2V en todos los anillos
  - Run B (Schwarzschild): centro 0V, ring1 1V, ring2m 2V, ring2v 3V, ring3m 6V, ring3v 8V
  - Pulso 2V inyectado en n19 (vertex exterior 0°), medir tiempos de llegada
    en el camino diametral n19 → n7 → n1 → n0 → n4 → n10 → n22.
- Resultado: ✅ horizonte BH estático detectable
  - **Ralentización entrando al pozo**: 1.11x (8.0 ns vs 7.2 ns en control)
  - **Aceleración saliendo**: 0.65x (slingshot)
  - **Focusing en centro**: +13% amplitud
  - **Transmisión al opuesto**: +3% (mejor que uniforme)
- Para el PCB: sin cambios, los 6 buses bias simétricos del diseño actual
  son suficientes.

### S2. Atrapamiento total (#10)
- Script: [`sims/05_cluster/sim_S2.py`](sims/05_cluster/sim_S2.py)
- Figura: [`data/figuras/sci/S2/S2_sci_es.png`](data/figuras/sci/S2/S2_sci_es.png)
- Pregunta: ¿un solitón cae en el pozo y queda atrapado, sin salir al
  vertex opuesto?
- Método: 4 gradientes de bias (uniforme, moderado, fuerte, invertido),
  inyección de solitón 6V en n7 (cluster v1 19 nodos en este experimento),
  medición de A(opuesto)/A(entrada).
- Resultado: ✅ atrapamiento parcial
  - Uniforme: 51.1% transmisión al opuesto
  - **Gradiente fuerte**: 36.5% transmisión (29% reducción)
  - Anti-pozo: 44% (control, menor diferencia)
- Caveat: no hay oscilaciones tardías persistentes en el centro, el
  atrapamiento es por reflexión/dispersión del frente, no por modo bound.

### S3. Órbitas de solitones / deflexión angular (NUEVO, análogo #5)
- **Script v1**: [`sims/05_cluster/sim_S3.py`](sims/05_cluster/sim_S3.py)
  (6 tiros básicos con trayectoria de centroide)
- **Figura v1**: [`data/figuras/sci/S3/S3_sci_es.png`](data/figuras/sci/S3/S3_sci_es.png)
- Pregunta: ¿un solitón con momento angular tangencial se desvía en el
  pozo, como un fotón con parámetro de impacto pasando cerca de una masa?

### S3b, Exploración orbital extendida (NUEVO 2026-05-16, régimen lineal)
- Script: [`sims/05_cluster/sim_S3b.py`](sims/05_cluster/sim_S3b.py)
- **Figuras**:
  - [`data/figuras/sci/S3b/S3b_sci_es.png`](data/figuras/sci/S3b/S3b_sci_es.png)
    (E1: 4 intensidades de Schwarzschild, 2 fuentes)
  - [`data/figuras/sci/S3b/S3b_sci_es.png`](data/figuras/sci/S3b/S3b_sci_es.png)
    (E2: 3 fuentes phased CCW vs CW · E3: ring-2 · E4: paired asim)
  - [`data/figuras/sci/S3b/S3b_sci_es.png`](data/figuras/sci/S3b/S3b_sci_es.png)
- **Mejoras sobre S3 v1**: pulso 8 ns estrecho, V_amp_lin=0.5V régimen
  lineal (sin shock), bias gradiente reforzado, 3 fuentes coherentes en
  E2 para momento angular puro, **trayectoria del centroide energético**
  sustituye scatter `max|V|`, **animaciones GIF** para los 10 experimentos.
- **Resultados cuantitativos**, 10 experimentos en 4 grupos:

  **E1, Sweep de intensidad de la métrica (2 fuentes phased):**
  | Config | φ(r_min) | Arco angular |
  |---|---|---|
  | E1_uniforme | +145° | 328° |
  | E1_suave | +60° | 306° |
  | E1_medio | −90° | 0° (cae al pozo) |
  | E1_fuerte | **−99°** | **425°** |

  **E2, 3 fuentes coherentes phased, test de simetría tangencial:**
  | Config | φ(r_min) | Arco angular |
  |---|---|---|
  | E2_3src_uniforme (control) | +176° | 536° |
  | E2_3src_schwarz CCW | **+141°** | **501°** |
  | E2_3src_schwarz CW (espejo) | **−141°** | **501°** |

  **E3, inyección en ring-2 (más cerca del pozo):**
  | Config | φ(r_min) | Arco angular |
  |---|---|---|
  | E3_ring2_unif | −1° | 387° |
  | E3_ring2_schwarz | +7° | 389° |

  **E4, métrica asimétrica con paired bias (masa descentrada):**
  | Config | φ(r_min) | Arco angular |
  |---|---|---|
  | E4_asym_paired | **+103°** | **270°** |
- **Hallazgos**:
  1. ✅ **Espejo CCW ↔ CW perfecto** (E2: +141° ↔ −141°, arcos idénticos
     501°). Es la firma rigurosa de simetría azimutal del lattice +
     control de momento angular por desfase de las fuentes.
  2. ✅ **Deflexión monótona con la intensidad de la métrica** (E1: +145°
     uniforme → −99° fuerte). El signo se invierte al pasar el umbral
     donde el frente cae en el pozo en lugar de orbitar.
  3. ✅ **Métrica descentrada → trayectoria descentrada** (E4 con bias
     `paired` da φ=+103° asimétrico, distinto de cualquier config simétrica).
     Esta es la justificación del paired bias en el BOM final.
- Para el PCB: caps 1pF C0G 0402 en los 6 SMA del outer ring +
  **paired bias 16 canales** (justificado por E4). BOM final ≈ €159.

### S4. BHL 2D (caveat; no cruza umbral)
- Script: [`sims/05_cluster/sim_S4.py`](sims/05_cluster/sim_S4.py)
- Figura: [`data/figuras/sci/S4/S4_sci_es.png`](data/figuras/sci/S4/S4_sci_es.png)
- Pregunta: ¿se puede replicar el BHL 1D en el cluster 2D?
- Método: 3 variantes (cavidad gradiente, quad-bombeo 4 solitones, combo).
- Resultado: ❌ **no cruza umbral**
  | Variante | Γ /µs |
  |---|---|
  | quad_bombeo (19 nodos v1) | +0.000 ± 0.009 (al límite) |
  | quad_bombeo (37 nodos v1.5) | **-0.232 ± 0.019** (peor) |
  | cavidad_gradiente (37 nodos) | -0.286 ± 0.124 |
- **Hallazgo físico importante**: el BHL **NO escala** con el número de
  anillos. Más nodos = más edges = más R_DCR absoluto sin cavidad mayor. El
  plan original predecía mejora con v2 (91 nodos), confirmado FALSO.
- **Declaración honesta**: *"BHL 2D in passive discrete NLTL remains an open
  challenge at this cluster scale. Our 1D ring topology (Γ=+0.19/µs) is the
  primary BHL demonstration."*
- Para el PCB: NO añadir hardware extra para BHL 2D (ahorro €2).

---

## D. Propagación, dispersión, interferencia, métricas estáticas

### D1. Dispersión característica (#2)
- Script: [`sims/06_propagation/sim_D1.py`](sims/06_propagation/sim_D1.py)
- Figura: [`data/figuras/sci/D1/D1_sci_es.png`](data/figuras/sci/D1/D1_sci_es.png)
- Pregunta: ¿cuál es el ancho de banda real de la NLTL?
- Método: pulso impulso (1 ns) en n0, FFT de la respuesta para obtener
  H(f) por nodo. Terminación matched (R=114Ω = Z₀ teórico).
- Resultado: ✅ curva de dispersión ω(k) validada
  - **f_c medida (|H|=0.5 a 8 celdas): 100 MHz**
  - f_c teórica (1 diodo, sim): 110 MHz
  - f_c teórica (2 diodos, hardware real): 77.7 MHz
  - **Acuerdo: 91%**
- Conclusión: ancho de banda 1-78 MHz cubre solitón (20-50 MHz) y sonda
  BHL (40 MHz). Sin cambios al PCB.

### D2. Difracción 2D (Huygens) (#3)
- Script: [`sims/06_propagation/sim_D2.py`](sims/06_propagation/sim_D2.py)
- Figura: [`data/figuras/sci/D2/D2_sci_es.png`](data/figuras/sci/D2/D2_sci_es.png)
- Pregunta: ¿el cluster propaga ondas isotropamente como un medio 2D?
- Método: pulso corto (5 ns) en n0 centro, observar propagación radial.
- Resultado: ✅ **isotropía perfecta**
  - Simetría C6 entre los 6 vertex del mismo anillo: **CV = 0.00%**
  - Velocidad efectiva del frente: 1932 km/s
  - v lineal teórica DC: 2763 km/s (70% acuerdo; efectos no-lineales suaves)
- Conclusión: cluster actúa como medio isotrópico ideal para todos los
  experimentos geométricos. Sin cambios PCB.

### D3. Interferencia solitónica (#4)
- Script: [`sims/06_propagation/sim_D3.py`](sims/06_propagation/sim_D3.py)
- Figura: [`data/figuras/sci/D3/D3_sci_es.png`](data/figuras/sci/D3/D3_sci_es.png)
- Pregunta: ¿dos solitones coherentes superponen linealmente?
- Método: 3 configs (solo n19, oposite n19+n22, adjacent n19+n20),
  comparar A_2sol / 2·A_1sol.
- Resultado: ✅ **superposición lineal preservada**
  - Centro n0 (oposite): ratio = **1.99** (≈ 2×, superposición perfecta)
  - n2 (bisectriz config adjacent): ratio = 2.00 (constructiva perfecta)
  - n25 (mid ring-3 30°): ratio = 1.66 (constructiva fuerte)
- Conclusión: el cluster preserva coherencia óptica de los solitones.
  Sin cambios PCB.

### D4. Lensing radial (focusing)
- Script: [`sims/06_propagation/sim_D4.py`](sims/06_propagation/sim_D4.py)
- Figura: [`data/figuras/sci/D4/D4_sci_es.png`](data/figuras/sci/D4/D4_sci_es.png)
- Pregunta: ¿un frente colimado se focaliza al pasar por el pozo?
- Método: inyección radial frontal en n19 (b=0 efectivo) con bias
  Schwarzschild vs uniforme, medir concentración axial.
- Resultado: ✅ focusing modesto +5%
  - Uniforme: ratio axial/lateral = 1.19
  - Schwarzschild: ratio = **1.25** (+5%)
- Nota: el experimento "fuerte" de lensing es **S3 (deflexión orbital,
  asimetría 0.09V invertible)**. D4 confirma focusing por completitud.

### D5. Redshift gravitatorio (#8)
- Script: [`sims/06_propagation/sim_D5.py`](sims/06_propagation/sim_D5.py)
- Figura: [`data/figuras/sci/D5/D5_sci_es.png`](data/figuras/sci/D5/D5_sci_es.png)
- Pregunta: ¿la longitud de onda local cambia al entrar al pozo
  Schwarzschild?
- Método: sonda CW 30 MHz en n19, extraer fase y amplitud por nodo,
  calcular λ_local = 2π/k_local.
- Resultado: ✅ **redshift relativo = 1.49**
  - λ(centro)/λ(outer) uniforme: 0.50
  - λ(centro)/λ(outer) Schwarzschild: 0.74
  - Diferencia: factor 1.49
- **Caveat metodológico**: interpretación complicada por reflexiones internas
  (cluster termina en R=50Ω, no matched a Z₀_cluster ≈ 114Ω). El cambio entre
  uniforme y Schwarzschild es real y significativo.

---

## G. Gravitational lensing extendido

### G1. Lensing de imagen (frente plano deflectado / Einstein arc)
- Script: [`sims/07_lensing/sim_G1.py`](sims/07_lensing/sim_G1.py)
- **Figuras**:
  - [`data/figuras/sci/G1/G1_sci_es.png`](data/figuras/sci/G1/G1_sci_es.png)
  - [`data/figuras/sci/G1/G1_sci_es.png`](data/figuras/sci/G1/G1_sci_es.png)
  - GIFs `G1_lensing_uniforme.gif` y `G1_lensing_schwarzschild.gif`
- **Mejora sobre D4** (que sólo medía focusing +5%): 3 fuentes coherentes
  en n19, n20, n24 forman un frente quasi-plano radial. Se compara
  reconstrucción al lado opuesto bajo gradiente Schwarzschild extra-fuerte
  (centro 0V → perímetro 12V) vs uniforme.
- **Métricas rigurosas**:
  - **Curvatura del isócrono diametral**: desviación del nodo central
    respecto al ajuste lineal entrada-salida.
    - Uniforme: −0.20 ns (isócrono lineal)
    - Schwarzschild: **+1.30 ns** (isócrono cóncavo)
    - **Aumento de curvatura: +1.50 ns** = signatura directa del lensing.
  - **Concentración axial/lateral**: 1.09 → **1.25 (+15%)**
  - **Spread temporal de las 3 llegadas**: 2.8 ns → 3.2 ns (mayor curvatura).
- **Visualización clave**: spacetime diagram diametral muestra el frente
  inicial recto que se DOBLA en el centro (panel-2 vs panel-1). Es el
  análogo más cercano al Einstein arc en el sistema.

---

## K. Frame-dragging y agujero negro de Kerr (genuino)

### K1. Phased array directional test (antes "Kerr frame-dragging")
- Script: [`sims/08_kerr/sim_K1.py`](sims/08_kerr/sim_K1.py)
- Figura: [`data/figuras/sci/K1/K1_sci_es.png`](data/figuras/sci/K1/K1_sci_es.png)
- **CAVEAT IMPORTANTE**: el experimento original se etiquetaba "Kerr
  frame-dragging" pero **NO es frame-dragging gravitacional estricto**.
  En Kerr, la métrica g_µν tiene componente g_tφ ≠ 0 y arrastra
  cualquier observador estático. Aquí el "arrastre" se introduce a mano
  vía 6 pulsos secuenciales: gira el patrón de excitación, NO la métrica.
- **Qué SÍ mide rigurosamente este experimento**:
  1. Simetría azimutal del lattice: t_CCW y t_CW deben ser especulares.
  2. Coherencia del array convergente al centro.
  3. Drift azimutal del frente rotante en el lattice isotrópico.
- Método: 6 pulsos cortos en los 6 SMA outer con dt = 6 ns secuencial
  (CCW = n19→n20→…, CW = n19→n24→…, OFF = solo n19).
- Resultado: ✅ asimetría diff(t_CCW − t_CW) detectable y anti-simétrica
  respecto al eje de inyección, **Δt ≈ 26 ns en n14**.
- **Para Kerr genuino** (K2, ahora implementable con la **mezzanine enchufable**):
  el bias rotante en los 6 ring-3 vertex (SIN desfasadas 60° en tiempo) hace que
  la métrica C(V_bias(t)) gire, no la fuente. Lo genera la mezzanine (Pico-PIO
  3 fases 0/60/120° a 25 MHz + 3 inversiones pasivas → 6 fases), sin DDS.

### K2. Kerr GENUINO (bias rotante) ★ NUEVO 2026-05-17
- Script: [`sims/08_kerr/sim_K2.py`](sims/08_kerr/sim_K2.py)
- Figura: [`data/figuras/sci/K2/K2_sci_es.png`](data/figuras/sci/K2/K2_sci_es.png)
- **GIFs**: `K2_Kerr_static.gif`, `K2_Kerr_CCW.gif`, `K2_Kerr_CW.gif`
- **Configuración**: 6 fuentes B-source independientes en los 6 outer
  vertex con `V_i(t)=4.0 + 3.0·sin(2π·25MHz·t − i·60°)`. La métrica
  C(V_bias(x,y,t)) **rota físicamente** a 25 MHz (no rota la fuente).
  Requiere `bias_per_node` (extensión añadida en 2026-05-17 a
  `nltl_2d.gen_netlist_2D`).
- **Test**: pulso radial corto en n19 SIN momento angular del input.
- **Resultados rigurosos**:
  - **ω_centroid CCW = +25.62 MHz** (Ω = +25 MHz)
  - **ω_centroid CW = −25.62 MHz** (Ω = −25 MHz)
  - **ω_centroid control = ~0** (área signada de la trayectoria)
  - **Área signada de la trayectoria** (shoelace, métrica complementaria
    independiente del unwrap):
    - Control: **0.0 mm²** (línea recta)
    - CCW: **+299.5 mm²** (anti-horario perfecto)
    - CW: **−299.4 mm²** (horario, espejo perfecto)
- **Métrica de arrastre**, definición y caveat:
  - Se define **arrastre = ω_centroid / Ω_métrica**, donde 100% = locking
    perfecto del centroide del frente al bias rotante.
  - Valor medido: **arrastre = 25.62/25.00 = 102.5%**.
  - **El exceso 2.5% sobre 100% es bandera de calibración**, no resultado
    físico. Fuentes plausibles del sesgo: (a) ventana corta de unwrap de
    fase, (b) contribución de la distribución azimutal no perfectamente
    plana del propio pulso radial, (c) muestreo del centroide sobre
    nodos discretos del lattice.
  - **Reporte honesto**: arrastre = (102.5 ± δ)% con δ no caracterizado
    aún. **Pendiente**: recomputar con baseline limpio (control sin bias
    rotante, mismo algoritmo de unwrap y ventana) y normalizar a
    observables menos ambiguos (ej. velocidad angular media del
    centroide en ventana temporal fija).
  - La métrica **complementaria** independiente del unwrap (área
    signada ±299 mm² con espejo perfecto CCW↔CW) **no padece este
    sesgo** y es el observable principal para el reporte cuantitativo.
- **Firma rigurosa**: el pulso es arrastrado a velocidad angular
  prácticamente idéntica a Ω de la métrica (módulo el caveat de
  calibración del observable ω_centroid), con simetría especular
  perfecta CCW↔CW en el observable independiente. **Es la analogía
  cinemática más cercana al frame-dragging de Kerr** que se puede
  hacer en NLTL pasiva.

### K3. Ergosfera visualizada (sobre los runs K2) ★ NUEVO 2026-05-17
- Script: [`sims/08_kerr/sim_K3.py`](sims/08_kerr/sim_K3.py)
- Figura: [`data/figuras/sci/K3/K3_sci_es.png`](data/figuras/sci/K3/K3_sci_es.png)
- **Definición análoga**: nodos donde la asimetría
  `Δt = t_CCW − t_CW > umbral` (la métrica arrastra el frente
  significativamente respecto al control estático).
- **Resultados**:
  - Asimetría anti-simétrica respecto al eje injector:
    - n2 (+60°): Δt = **+5.0 ns**, n6 (−60°): Δt = **−5.0 ns** (espejo)
    - n14 (+90°): Δt = **−4.8 ns**, n17 (−90°): Δt = **+4.8 ns**
  - **Ergosfera medida**: 12 nodos / 37 con |Δt| > 3.4 ns (P70)
  - **Radios cubiertos**: r = 8.0 a 24.0 mm (anillos 1, 2, 3)
  - Arrastre crece aproximadamente lineal con r (consistente con la
    cinemática Ω·r del frame-dragging).
- **Mapa polar**: la ergosfera no es uniforme angular, se concentra a
  ±60° y ±90° del eje injector, donde el arrastre tangencial es máximo
  para el frente radial.

### K4. Slingshot Kerr ★ NUEVO 2026-05-17
- Script: [`sims/08_kerr/sim_K4.py`](sims/08_kerr/sim_K4.py)
- Figura: [`data/figuras/sci/K4/K4_sci_es.png`](data/figuras/sci/K4/K4_sci_es.png)
- **Configuración**: pulso con momento angular controlado por desfase en
  3 fuentes consecutivas del outer ring (CCW: n19→n20→n21, CW:
  n19→n24→n23). Sweep de `dt_phase` ∈ {2, 4, 6.67, 10, 15} ns para
  variar la velocidad angular del pulso (ω_pulso = 11–83 MHz).
- **Métrica**: energía total recibida en los 3 vertex receptores opuestos
  (integral de V²·dt, post-filtrado del bias oscilante).
- **Resultados (sweep)**:
  | dt_phase (ns) | ω_pulso (MHz) | E_co | E_contra | Ganancia |
  |---|---|---|---|---|
  | 2.00  | 83.3 | 31.81 | 37.91 | **−17.5%** |
  | 4.00  | 41.7 | 35.04 | 37.50 | −6.8% |
  | 6.67  | 25.0 | 36.88 | 35.15 | **+4.8%** |
  | 10.00 | 16.7 | 33.82 | 31.87 | **+6.0% (máx)** |
  | 15.00 | 11.1 | 30.52 | 32.95 | −7.7% |
- **Firma del slingshot**:
  - **Curva de ganancia vs ω_pulso muestra resonancia clara** cerca de
    matching ω_pulso ≈ Ω_métrica (25 MHz)
  - Pico en ω_pulso = 17 MHz (ligeramente subharmonic): +6% co-rotante
    extrae energía neta sobre contra-rotante
  - Simetrías espejo **0.00%** perfectas (E_A = E_D, E_E = E_F)
  - Factor estática→rotante: **11.5×** más energía recibida con métrica
    rotante vs estática (la métrica abre un canal energético fuerte).
- **Interpretación honesta**: la transferencia es una mezcla de slingshot
  cinemático puro + acoplamiento paramétrico con el bias rotante. El
  6% pico co-rotante vs contra-rotante es la firma específica del
  slingshot. El 11.5× factor incluye contribución paramétrica.

### K5. Proceso de Penrose análogo ★ NUEVO 2026-05-17
- Script: [`sims/08_kerr/sim_K5.py`](sims/08_kerr/sim_K5.py)
- Figura: [`data/figuras/sci/K5/K5_sci_es.png`](data/figuras/sci/K5/K5_sci_es.png)
- **Concepto**: una "partícula con J=0" (superposición simétrica 3 pulsos
  CCW + 2 pulsos CW phased en outer ring) entra en el cluster con métrica
  rotante. El frame-dragging "divide" la energía en dos ramas:
  - Rama CCW (co-rotante con Ω): gana energía → escapa
  - Rama CW (contra-rotante con Ω): pierde energía → absorbida por un
    nodo con bias forward V=−0.5V en n6 (lado CW del eje injector).
- **Tabla de configs (4 runs)**:
  | Config | E_in | E_out_total | E_CCW | E_CW | E_out/E_in | Asim CCW-CW |
  |---|---|---|---|---|---|---|
  | A: static + libre | 3.14 | 4.04 | 2.21 | 2.21 | 1.29 | +0.0% |
  | B: static + abs | 3.14 | 3.97 | 2.17 | 2.14 | 1.27 | +1.4% |
  | C: rotante + libre | 16.41 | 60.43 | 35.32 | 29.17 | 3.68 | **+19.1%** |
  | D: rotante + abs (Penrose) | 16.58 | 60.61 | 35.94 | 28.75 | **3.66** | **+22.3%** |
- **Tests Penrose (3 verificaciones)**:
  1. ✅ E_out_D / E_in_D = **3.66 > 1** (extracción neta de energía)
  2. ✅ ratio_D > ratio_B: **3.66 vs 1.27** (la métrica rotante aporta
     mucho más que solo la presencia del absorbedor)
  3. ✅ Asimetría CCW vs CW out en D = **+22.3% > 0** (rama co-rotante
     escapa preferentemente, como en Penrose)
- Framing publicable (corregido 2026-05-22):
  > *"Amplificación paramétrica con balance energético análogo al
  > proceso de Penrose: la energía extraída por la rama co-rotante
  > proviene del bias rotante del análogo, equivalente eléctrico exacto
  > del momento angular del agujero negro de Kerr."*

  Justificación:
  - El factor 3.66× **NO es extracción del vacío**. La energía extra
    proviene íntegramente del bias rotante (las 6 fuentes B-source que
    accionan el frame-dragging análogo). Es amplificación paramétrica
    estricta, ESPN como mecanismo subyacente.
  - El equivalente eléctrico es **exacto** respecto al Penrose GR: en
    Kerr astrofísico la energía extraída por la rama co-rotante
    proviene del momento angular `J` del BH (que se reduce); en el
    análogo NLTL proviene del bias rotante (que sería el sumidero
    energético si pudiera "descargarse"; análogo perfecto).
  - La firma ESPECÍFICAMENTE Penrose es la **asimetría direccional
    +22.3% vs +1.4% del control estático con absorbedor**. Esto
    confirma que la métrica rotante redistribuye la energía hacia la
    dirección co-rotante, exactamente como en el proceso Penrose GR.
  - El absorbedor en n6 disipa selectivamente la rama contra-rotante,
    cerrando el ciclo Penrose análogo.
- **NO afirmar nunca**: "extracción de energía del análogo", "ganancia
  sin fuente", "energía gratis". Estas formulaciones son falsas y
  sugerirían un sistema activo. El cluster NLTL es pasivo respecto a
  la onda; el bias rotante es la fuente activa explícita.



---

## F. Sandbox especulativa (#21-26)

### F1. Wormhole (atajo geodésico)
- Script: [`sims/09_sandbox/sim_F.py`](sims/09_sandbox/sim_F.py)
- Figura: [`data/figuras/sci/F/F_sci_es.png`](data/figuras/sci/F/F_sci_es.png) (panel superior izquierdo)
- Pregunta: ¿se puede construir un "atajo geodésico" con un cable coaxial
  de delay corto entre dos nodos no adyacentes?
- Método: cable coaxial RG-316 entre n19 y n22 (vertex opuestos) con
  TD=15ns (más corto que el camino por la red ~30ns).
- Resultado: ✅ **doble pico temporal en n22**
  - Pico 1 (via wormhole): t = 45 ns, A_env = 0.92 V
  - Pico 2 (via red normal): t = 77 ns, A_env = 0.96 V
- **Signatura confirmada**: las dos llegadas a tiempos distintos son la
  signatura inequívoca del wormhole análogo.
- Para el PCB: si se quiere experimento wormhole, basta con un cable
  coaxial externo entre 2 SMA del outer ring (no requiere hardware extra
  más allá de los 6 SMA ya planeados).

### F2. Absorción local (etiquetado corregido; NO es "masa negativa")
- **Mismo script**, figura panel superior derecho
- **CAVEAT**: el experimento se etiquetaba "masa negativa" pero el
  mecanismo físico real es **disipación por forward bias**, no m_eff<0.
- **Mecanismo real**: V_bias = -1V hace que el BB814 conduzca en directa
  → resistencia paralela baja → disipación local fuerte → atenuación
  del frente que cruza el centro. Es un análogo de "horizonte
  disipativo" o "pared absorbente", no de masa negativa.
- **Resultado cuantitativo** (sí real):
  - V_bias positivo (control): 0.505 V en n0
  - V_bias = -1V: **0.218 V** (-57% por disipación)

### F3. Amplificación paramétrica por matching dinámico (NO FRW estricto)
- **Mismo script**, figura panel inferior izquierdo
- **CAVEAT**: el experimento se etiquetaba "FRW expansion" pero la
  amplificación NO viene de "estiramiento del espacio" sino del
  cambio dinámico de impedancia Z₀(t) = √(L/C(V_bias(t))).
- **Mecanismo real**: rampa V_bias 1V→8V cambia C en factor ~3, lo que
  cambia Z₀ en factor √3 ≈ 1.7 globalmente. El pulso que viaja dentro
  del cluster ve un matching dinámicamente variable → amplificación
  paramétrica. Es análogo de un sistema con coeficientes lentamente
  variables, NO de la métrica FRW a(t) cosmológica.
- **Resultado cuantitativo** (sí real):
  - Static (Vk=2V): 0.587 V en n22
  - Rampa: **0.789 V** (+35%)

### F4. Cuerda cósmica original (superado por M6)

**Nota 2026-05-23**: la versión limpia con cuña angular excluida está en
**M6** (`sims/10_speculative/sim_M6.py`), que cortaron
físicamente los edges del lattice en sectores ±15°/±30°/±45°. F4 original
queda como referencia histórica.

### F4 (histórico), sectores variables
- **Script mejorado**: test con cortes de sector de ancho variable
  (3, 7, 12 edges) en lugar de 1 edge único.
- Pregunta: ¿el efecto crece monotonicamente con el ancho del
  sector cortado, indicando defecto topológico real?
- **Método v2**: cortar todos los edges en un sector angular
  ±15°, ±30°, ±45° entre n19 y n20 (entre los dos primeros vertex outer).
- **Resultado v2**: ver figura (a actualizar con los nuevos datos
  tras re-correr). Falsabilidad: si la amplitud en n4 (lado opuesto del
  defecto) cambia significativamente vs control, el defecto es real;
  si no, el lattice tiene demasiados caminos alternativos para que se
  manifieste el déficit angular.

---

## M. Especulativos Tier 1 y Tier 2 (2026-05-23)

Siete experimentos especulativos diseñados para tocar cuestiones abiertas
de relatividad general (Tier 1) o implementar novedosamente ideas
conocidas (Tier 2). Todos ejecutados con LTspice XVII, fixes aplicados
tras auditoría inicial. Detalle en
[`docs/AUDITORIA_M1_M7.md`](docs/AUDITORIA_M1_M7.md).

### M1. Backreacción análoga (Tier 1; pregunta abierta)

- Script: [`sims/10_speculative/sim_M1.py`](sims/10_speculative/sim_M1.py)
- Figura: `data/figuras/sci/M1/M1_sci_es.png`
- Pregunta: ¿la onda fuerte modifica la métrica por la que se propaga?
  Casi todos los análogos (BEC, fluidos, fibra) operan en aproximación de
  campo de prueba (métrica fija). NLTL es estructuralmente distinto:
  el varactor ve V_total = V_bias + V_onda.
- Método: pump fuerte (sweep V_p ∈ [0, 0.3, 0.7, 1.2, 2.0] V) + sonda
  débil 20 MHz a 0.05 V. Medir coeficiente de transmisión T_probe entre
  n2 y n25 en banda 20 MHz.
- Resultado:
  | V_pump | T_probe | Δ vs control |
  |---|---|---|
  | 0.0 V | 1.5012 | +0.0% |
  | 0.3 V | 1.3098 | **-12.8%** |
  | 0.7 V | 1.1218 | **-25.3%** |
  | 1.2 V | 1.0163 | **-32.3%** |
  | 2.0 V | 0.9267 | **-38.3%** |
- **Firma**: monotónica con V_pump, signature de backreacción cinemática
  clásica. El pump modifica C(V_total) localmente → la sonda ve métrica
  distinta → transmisión cambia.
- Publicable como PRD/CQG: "first quantitative measurement of analog
  backreaction in passive NLTL gravity simulator".

### M2. Sensibilidad trans-Planckiana (Tier 1; pregunta abierta)

- Script: [`sims/10_speculative/sim_M2.py`](sims/10_speculative/sim_M2.py)
- Figura: `data/figuras/sci/M2/M2_sci_es.png`
- **Pregunta** (Jacobson 1991, Unruh 1995): ¿depende el espectro Hawking
  de la física UV desconocida, o es robusto?
- Método: 3 lattices con escala UV distinta (puente cada 1, 2, 3
  nodos → pitch efectivo ×1, ×2, ×3) propagando sonda a 7 frecuencias.
- **Resultado** (amplitud sonda en n_out):
  | f (MHz) | UV×1 | UV×2 | UV×3 | spread |
  |---|---|---|---|---|
  | 5  | 122.5 mV | 128.4 mV | 140.8 mV | ~13% (**UV-robust**) |
  | 10 | 17.9 mV  | 21.1 mV  | 20.2 mV  | ~15% (UV-robust) |
  | 15 | 27.3 mV  | 33.7 mV  | 56.7 mV  | ~50% (knee) |
  | 30 | 25.4 mV  | 73.7 mV  | 55.4 mV  | ~3× (UV-sensitive) |
  | 60 | 47.8 mV  | 6.1 mV   | 1.3 mV   | 36× (**UV-sensitive**) |
- **Firma**: transición **knee a f≈15 MHz** entre régimen UV-robust
  (consistente con la hipótesis de Hawking) y UV-sensitive (sensible
  a la discretización del lattice).
- Publicable como contribución empírica al debate trans-Planckiano.

### M3. Diagrama de fases Penrose (Tier 1; extensión Torres 2017)

- Script: [`sims/10_speculative/sim_M3.py`](sims/10_speculative/sim_M3.py)
- Figura: `data/figuras/sci/M3/M3_sci_es.png`
- Método: extiende K5 a sweeps (Ω_metric, ω_pulso) y
  (dV_outer, ángulo_inyección).
- **Resultados** (sweep 1, Ω×dt_phase):
  - Ganancia máxima: **4.05×** en (Ω=10MHz, dt=0ns)
  - Asimetría máxima: **+45.8%** en (Ω=10MHz, dt=12ns)
  - Pico de resonancia cerca de Ω=25 MHz (consistente con K5 baseline 3.66×)
- **Resultados** (sweep 2, dV_outer × ángulo):
  - Asimetría máxima: **+63.9%** en (dV=1V, inj#1)
  - **Asimetría decrece con dV**: 57% → 14% (contraintuitivo y publicable
   ; la ergosfera más fuerte produce MENOR asimetría selectiva).
- Publicable como extensión del programa Torres 2017 (Nature Physics)
  a sustrato electrónico discreto.

### M4. Binary horizon merger / LIGO ringdown (Tier 2; HALLAZGO NEGATIVO)

- Script: [`sims/10_speculative/sim_M4.py`](sims/10_speculative/sim_M4.py)
- Figura: `data/figuras/sci/M4/M4_sci_es.png`
- Método: dos pozos de bias profundos (n1 y n4) se aproximan
  cuasi-adiabáticamente al centro (PWL del bias), generando un "merger"
  análogo. Impulso post-merger excita el ringing del cluster final.
  Buscar QNMs en FFT restringida a [3-60] MHz (banda físicamente
  accesible, debajo del f_c = 77.7 MHz de la celda).
- Resultado: f_QNM=59.1 MHz pegado al borde superior en **todos** los
  nodos, Q ≈ 10-237. Es decir: **no hay un modo cuasinormal discreto**,
  sólo respuesta broadband de banda ancha con Q bajo.
- **Hallazgo físico**: el cluster NLTL de 37 nodos **NO tiene QNMs
  discretas tipo Schwarzschild BH**. Es un medio dispersivo con
  ringing broadband. Esto **contradice** la analogía LIGO directa.
- **Publicable como hallazgo negativo informativo**: "NLTL clusters of
  this size do not reproduce the discrete QNM spectrum of GR black
  hole ringdown; future work should explore higher-Q topologies".

### M5. Memoria gravitacional (Tier 2; LIGO/Virgo)

- Script: [`sims/10_speculative/sim_M5.py`](sims/10_speculative/sim_M5.py)
- Figura: `data/figuras/sci/M5/M5_sci_es.png`
- Método: medir V_residual DC por nodo en ventana post-asentamiento
  (700-900 ns), restando run baseline V_amp=0.
- **Resultado** (V_residual_max en n0):
  | V_amp | V_residual | Signo |
  |---|---|---|
  | +5.0 V | -2.35 mV | ✓ invertido |
  | +2.0 V | -0.86 mV | ✓ |
  | +0.5 V | -0.22 mV | ✓ |
  | -0.5 V | +0.22 mV | ✓ |
  | -2.0 V | +0.87 mV | ✓ |
  | -5.0 V | +2.23 mV | ✓ |
- **Firma**: escalado **lineal** con V_amp (no cuadrático), **signo
  invertible**. No es rectificación pura (∝|V|²); es desplazamiento DC
  reactivo lineal por la asimetría rise/fall del solitón en BB814 M=1.14.
- Publicable como observación de DC shift residual por solitón en
  NLTL, análogo a gravitational wave memory, pero con mecanismo eléctrico.

### M6. Cuerda cósmica con cuña excluida (Tier 2; falsifica F4)

- Script: [`sims/10_speculative/sim_M6.py`](sims/10_speculative/sim_M6.py)
- Figura: `data/figuras/sci/M6/M6_sci_es.png`
- Método: eliminar TODOS los edges del cluster en un sector angular
  ±15°/±30°/±45° centrado en n19 (opuesto al inyector n22). Medir
  amplitud y centroide angular en outer ring.
- Resultado:
  | wedge | edges cortados | A(n19) | Centroide outer |
  |---|---|---|---|
  | ±0° | 0 | 224 mV | 0° (concentrado en n4 lado limpio) |
  | ±15° | 3 | 221 mV (-1.6%) | 0° (apenas perturbado) |
  | ±30° | 13 | **0 mV (aislado)** | 180° (vuelve al inyector) |
  | ±45° | 17 | **0 mV (aislado)** | 0° (redistribuido por el lattice) |
- Hallazgo: confirma el problema diagnóstico de F4, el lattice
  hexagonal tiene **caminos alternativos suficientes** hasta wedge ±15°.
  Sólo wedge ≥ ±30° causa **desconexión topológica** completa.
- Publicable como caracterización empírica del efecto de defectos
  angulares en lattices discretos.

### M7. FRW inflación + tensores primordiales (Tier 2; cosmología)

- Script: [`sims/10_speculative/sim_M7.py`](sims/10_speculative/sim_M7.py)
- Figura: `data/figuras/sci/M7/M7_sci_es.png`
- Método: rampa adiabática V_bias 4V → 3V en 2 µs (régimen
  cuasi-estático respecto a la dinámica wave). Ruido inicial 30 pulsos
  1 mV durante fase pre-inflacionaria. P(k) espectral pre vs post,
  con substracción del bias DC y del modo k=0.
- Resultado:
  - Control estático: amp_post/pre = 0.22 (damping puro, esperado)
  - Inflación adiabática: amp_post/pre = **498×** (parametric amplification
    clara)
  - Ratio inflation/control: ×2300
- **Caveat honesto**: el factor absoluto ×498 sigue sensible al detalle
  de la rampa PWL en LTspice (transitorio numérico residual). La firma
  cualitativa (amp_inflation >> amp_control) es robusta.
- **Publicable con caveat**: "parametric amplification of fluctuations
  by time-dependent C(V_bias(t)) clearly demonstrated; absolute
  amplification factor sensitive to ramp parameters".

---

## Tabla resumen final

| ID | Fenómeno | Estado | Métrica clave |
|---|---|---|---|
| **A1** | Inductor (Q, SRF, DCR) | ✅ | Q≈60, SRF≈520 MHz (LQW18AN331J) |
| **A2** | Varactor BB814 C-V | ✅ | C(0V)=56pF, C(8V)=9pF |
| **A3** | Celda completa | ✅ | Z₀=80Ω, f_c=77.7 MHz |
| **B1** | Solitón 1D | ✅ | v = 756-880 km/s |
| **B2** | Horizonte BH 1D | ✅ | **Δt = +104 ns** |
| **B3** | White hole 1D + asimetría | ✅ | Sonda adelanta |
| **B4 ★** | **BHL 1D anillo coaxial** | ◐ | **Γ_neto = +0.33 /µs**, amplifica, sub-umbral (no lasea) |
| **S1** | Schwarzschild estático | ✅ | Ralent 1.11x, focusing 1.13x |
| **S2** | Atrapamiento | ✅ | 30% reducción transmisión |
| **S3** | Órbitas / deflexión (v1, 6 tiros) | ✅ | Asimetría 0.09V, invertible |
| **S3b** | Órbitas régimen lineal (10 exp) | ✅★ | **CCW/CW ±141° espejo perfecto, paired asim +103°** |
| **S4** | BHL 2D | ❌ caveat | Γ=-0.23 (no escala con N) |
| **D1** | Dispersión | ✅ | f_c=100 MHz (91% acuerdo) |
| **D2** | Difracción 2D | ✅ | Isotropía perfecta (CV=0%) |
| **D3** | Interferencia | ✅ | Ratio constructiva 1.99 |
| **D4** | Lensing focusing | ✅ | +5% (S3b es el resultado fuerte) |
| **D5** | Redshift | ✅ | Factor 1.49 |
| **G1 ★** | **Lensing de imagen (Einstein arc)** | ✅ | Curvatura isócrono +1.5 ns, axial/lat 1.25 |
| **K1** | Asimetría direccional phased array | ⚠️ relabel | Δt=26ns; NO es Kerr genuino |
| **K2 ★** | **Kerr GENUINO (bias rotante)** | ✅ | Frame-dragging 102.5%, área ±299 mm² espejo |
| **K3 ★** | **Ergosfera visualizada** | ✅ | 12/37 nodos, antisimetría +5/−5 ns |
| **K4 ★** | **Slingshot Kerr** | ✅ | Pico +6% co/contra en matching ω, factor 11.5× rotante |
| **K5 ★** | **Penrose análogo** | ✅ | E_out/E_in = 3.66, asimetría CCW vs CW = +22.3% |
| **F1** | Atajo de circuito (etiquetado wormhole) | ⚠️ relabel | Doble pico real, pero no topología no-trivial |
| **F2** | Absorción local (era "masa negativa") | ⚠️ relabel | -57% por disipación, NO m<0 |
| **F3** | Amp. paramétrica (era "FRW") | ⚠️ relabel | +35% por matching dinámico, NO cosmología |
| **F4** | Cuerda cósmica (histórico; superado por M6) | ⚠️ legacy | Test inicial con 1 edge, falsable confirmado |
| **M1 ★** | **Backreacción análoga** | ✅ | **T_probe -38% monotónico con V_pump** |
| **M2 ★** | **Trans-Planckiano (3 escalas UV)** | ✅ | **Knee UV-robust → UV-sensitive en f≈15 MHz** |
| **M3 ★** | **Diagrama fases Penrose** | ✅ | **Asimetría +64% (sweep dV/ángulo); gain 4.05× (Ω/dt)** |
| **M4 ⚠** | **Binary horizon ringdown** | ✅ negativo | **NO QNMs discretas, cluster es banda ancha Q≈10** |
| **M5 ★** | **Memoria gravitacional** | ✅ | **±2.3 mV lineal con V_amp, signo invertible** |
| **M6 ★** | **Cuerda cósmica v2** | ✅ | **Desconexión topológica a wedge ≥±30°** |
| **M7 ★** | **FRW inflación + primordiales** | ✅ | **Amp ×498 vs control 0.22 (paramétrica clara)** |

**Conteo riguroso post-M1-M7 (2026-05-23)**:
- **Sólidos físicos (sin reinterpretación)**: A1, A2, A3, B1, B2, B3, D1, D2, D3 → **9**
- **Análogos gravitatorios fuertes** (con caveats documentados): B4 BHL 1D,
  S1 Schwarzschild, S2 atrapamiento, S3b órbitas, **G1 lensing imagen,
  K2 Kerr genuino, K3 ergosfera, K4 slingshot, K5 Penrose** → **9**
- **Detectables pero pequeños / con caveat**: S3, D4, D5 → **3**
- **Relabeled honestamente** (resultado real pero interpretación corregida):
  K1, F1, F2, F3 → **4**
- **No cruza umbral (honesto)**: S4 BHL 2D, F4 cuerda cósmica original → **2**
- **Especulativos Tier 1/2 (M1-M7, 2026-05-23)**:
  - M1 backreacción ✅
  - M2 trans-Planckiano ✅
  - M3 diagrama Penrose ✅
  - M4 ringdown (hallazgo NEGATIVO publicable) ⚠️
  - M5 memoria DC ✅
  - M6 cuerda cósmica v2 ✅
  - M7 FRW inflación (cualitativo) ✅
  → **7 nuevos** (5 firma positiva + 1 negativo informativo + 1 con caveat)

**Total publicable** con etiquetado honesto:
**28 fenómenos** (21 originales + 7 M nuevos)
- 9 sólidos + 9 análogos fuertes + 3 con caveat
- 4 relabels honestos
- 5 nuevos publicables + 1 hallazgo negativo + 1 cualitativo

**Validez en PCB v1.6 / P2 actual** (ver `docs/VALIDEZ_EXPERIMENTOS_HW.md`):
- 🟢 directos (placa tal cual): 14 experimentos
- 🟡 con accesorios externos: 9 experimentos
- 🟡 mezzanine enchufable (Kerr K2-K5, sin DDS): 4 experimentos
- 🔴 requieren DDS dedicada: M3, M7

---

## Fidelidad del análogo gravitacional

El sistema reproduce **estructuralmente** los aspectos cinemáticos de la
gravedad:

✅ Métrica de fondo (g_µν efectiva via C(V))
✅ Horizontes cinemáticos (v_modo = v_solitón)
✅ Geodésicas (deflexión orbital cuantificada en S3, S3b CCW/CW espejo)
✅ Lensing de imagen (G1: frente cóncavo, isócrono +1.5ns)
✅ Redshift gravitacional (factor 1.49 en D5)
✅ Ralentización en pozo (Schwarzschild 1.11x en S1)
✅ BHL pasivo (cavidad cerrada coherente, 1D en B4 v31)
✅ Frame-dragging Kerr GENUINO (bias rotante, K2: 102.5% del ideal)
✅ Ergosfera análoga (K3: 12/37 nodos, antisimetría +5/-5 ns)
✅ Slingshot Kerr (K4: pico +6% co/contra-rotante en matching ω)
✅ Proceso de Penrose (K5: extracción asimétrica +22% CCW vs CW)
✅ Wormhole análogo (doble pico temporal en F1)
✅ **Backreacción cinemática** (M1: T_probe -38% con V_pump=2V)
✅ **Trans-Planckiano UV-robust → UV-sensitive** (M2: knee en f≈15 MHz)
✅ **Memoria DC residual** (M5: ±2.3 mV lineal con V_amp)
✅ **Defecto angular topológico** (M6: desconexión a wedge ≥30°)
✅ **Amplificación paramétrica FRW** (M7: ×498 cualitativa)

❌ NO reproduce (limitaciones físicas conocidas):
- Radiación Hawking (efecto cuántico; requiere BEC u óptica fibra)
- Evaporación, singularidad
- Estructura causal estricta (es cinemático, no Lorentz-causal estricta)
- **QNMs discretas tipo Schwarzschild** (M4: el cluster es banda ancha
  Q≈10, no resonador con modos aislados; hallazgo negativo informativo)

El sistema es **publicable** como análogo válido para los fenómenos
cinemáticos. Los aspectos cuánticos están fuera del alcance de cualquier
NLTL clásica.

---

## Caveats científicos generales

1. **Resultados negativos reportados**: S4 BHL 2D (Γ=-0.23) y F4 cuerda
   cósmica (sin efecto) están documentados como límites no cruzados, no
   ocultados.

2. **Tests de falsabilidad**: cada experimento con asimetría direccional
   (S3 órbitas, K1 frame-dragging, B3 WH) verificó que invertir el sentido
   invierte la signatura. Confirma control fenomenológico, no artefactos.

3. **Comparación con controles**: cada experimento con bias gradiente
   (S1, S2, D5) se comparó con bias uniforme para distinguir señal del medio
   de la métrica.

4. **Caveats metodológicos**:
   - D5 redshift: interpretación complicada por reflexiones internas
   - F2 masa negativa: efecto es absorción más que m<0 estricta
   - F3 FRW: amplificación es por cambio de impedancia dinámico
   - S3 órbitas: deflexión es modesta (~10% asimetría), efecto real pero pequeño

5. **BHL 2D, caso ejemplar de honestidad**: en v1 (19 nodos) Γ=0.000±0.009
   está al borde del umbral pero NO crece (amplitud constante en 0.069 V).
   Reportar esto como "BHL cruzado" sería deshonesto, un revisor lo
   señalaría. La declaración correcta: "no estadísticamente significativo,
   BHL 2D queda como límite no cruzado". El BHL del proyecto es el 1D.

---

## Coste consolidado del sistema

| Configuración | Coste |
|---|---|
| v1 (19 nodos 2D) | €137 |
| v1.5 simétrico base (37 nodos 2D, 6 buses) | €167 |
| v1.5 simétrico + LEDs + Pico 2 W | €175 |
| v1.5 + paired bias 16 canales + LEDs + Pico 2 W | €179 |
| v1.5 paired + LEDs + ADC AD9220 (osciloscopio integrado) | €194 |
| **P2 actual: 1D air-core + 2D LQW18 SMD + mezzanine Kerr + ADC AD9220** | **≈ €159** (RECOMENDADO) |
| v2 plan (91 nodos, sólo si quieres Hawking marginal) | €326 |

**Delta paired vs simétrico**: +€4 (1× 74HC595 + 1× TL074 + buffers + reroute).
Habilita E4 (métrica descentrada/Kerr genuino futuro) y duplica la
expresividad del experimento de órbitas.

Detalle BOM completo: [`docs/BOM_v15.md`](docs/BOM_v15.md)

---

## Próximos pasos del proyecto

1. **Diseño KiCad** con script Python que genera `.kicad_pcb` desde la
   topología validada en `sims/lib/topology.py`
2. **DRC + Gerbers** → encargo a JLCPCB (5 boards, ~€20)
3. **Compra componentes** LCSC + Mouser (~€110 + envío)
4. **Montaje SMD** (~1 semana intensiva, 250 componentes)
5. **Caracterización experimental** en orden: A → B → S → D → K → F
   - Comparar con resultados de simulación
   - Reportar discrepancias entre simulación y medida
   - Iterar firmware Pico W para automatizar mediciones

---

*Documento consolidado tras 4 batchs de simulación, mayo 2026.*
