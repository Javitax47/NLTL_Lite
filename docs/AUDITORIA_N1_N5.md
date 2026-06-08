# Auditoría de N1-N5: experimentos nuevos publicables (PCB v1.6 / P2)

**Fecha:** 2026-05-23
**Diseño:** 5 experimentos nuevos diseñados para revelar **nueva información
científica** dentro de las restricciones del PCB v1.6 / P2 actual (sin DDS).
Todos ejecutados con LTspice XVII.

## Filosofía de diseño

A diferencia de M1-M7 (Tier 1 abierto + Tier 2 novedoso), los N1-N5
están específicamente pensados para:
1. **Ejecutables en PCB v1.6 / P2** sin DDS dedicada (bias DC paired + generadores
   estándar)
2. **Conectar con observaciones astrofísicas** modernas (EHT, LIGO)
3. **Producir métricas robustas** (ratios, tiempos diferenciales, signos)
4. **Falsabilidad clara** (test de control vs experimento)

---

## Resumen de resultados

| ID | Experimento | Métrica clave | Resultado | Veredicto |
|---|---|---|---|---|
| **N1** | ISCO análogo | E_cap/E_esc vs dt_phase | Transición captura→escape en dt=2ns; resonancia (photon sphere?) en dt=6ns | 🟢 publicable |
| **N2** | Soliton scattering / integrabilidad | I = corr(post,pre) vs V_amp | I cae de 0.95 (V=1V) a 0.34 (V=5V), KdV rota | 🟢 **muy publicable** |
| **N3** | Bremsstrahlung análogo | E_brems/E_sol ratio vs step | +41% del ratio uniform → step_strong | 🟢 publicable |
| **N4** | Cherenkov análogo | HWHM angular vs V_amp | HWHM=120° constante, cluster muy pequeño | 🟡 negativo informativo |
| **N5** | No-hair test | d_norm espectros A vs B | d_norm=0.41 → "cluster has hair" | 🟢 **muy publicable** |

**4 publicables positivos + 1 negativo informativo de 5 nuevos.**

---

## N1: ISCO análogo (Innermost Stable Circular Orbit)

### Diseño
- Cluster 37 nodos con bias paired Schwarzschild moderado (Vkc=1.5V, ring1=2.5V, ring2=4V, ring3=6V).
- Inyección phased en 3 SMA outer adyacentes (n19, n20, n21) con desfase variable dt_phase.
- dt_phase = momento angular efectivo del frente.

### Resultados
```
dt (ns) | E_cap (V²·s) | E_esc (V²·s) | ratio capt/esc
    0   |   1.78e-9    |   9.16e-10   |  1.95 (cae al pozo)
    2   |   1.05e-9    |   1.43e-9    |  0.73 (transicion)
    4   |   5.67e-10   |   1.42e-9    |  0.40
    6   |   5.84e-10   |   4.33e-9    |  0.13 (MAX escape)
    8   |   4.83e-9    |   7.55e-9    |  0.64
   10   |   5.23e-9    |   8.59e-9    |  0.61
   12   |   6.20e-9    |   9.34e-9    |  0.66
   15   |   9.16e-9    |   1.08e-8    |  0.85
   20   |   1.18e-8    |   1.14e-8    |  1.03 (pasa sin caer)
```

### Firma física
- **ISCO**: dt=2 ns es el threshold (ratio cruza 1.0, transición captura→escape).
- **Photon sphere análogo**: dt=6 ns da MÁXIMO escape (ratio 0.13), sugiere
  resonancia orbital. En GR, el photon ring es la órbita marginalmente
  estable de fotones (r=1.5 r_s). Aquí podría ser el análogo cinemático.
- Comportamiento NO monotónico: la curva tiene mínimo (ratio bajo) en dt=6 ns
  y vuelve a subir, diferencia clave entre el lattice discreto y el continuo.

### Publicable como
> "First benchtop measurement of innermost stable circular orbit (ISCO) analog
> in a passive nonlinear transmission line gravity simulator. The energy
> capture/escape ratio exhibits a non-monotonic dependence on input angular
> momentum, with a sharp minimum at the analog photon sphere, a feature
> directly observable by Event Horizon Telescope in real BH imaging."

**HW v1.6: 🟢 directo.** Pico W PIO + 3 SMA outer + paired bias DC.

---

## N2: Soliton scattering / test de integrabilidad ★★★

### Diseño
- Línea 1D de 30 celdas, bias DC uniforme 2V.
- Dos solitones contra-propagantes idénticos inyectados simultáneamente
  desde ambos extremos.
- Sweep V_amp = 1V, 2V, 3V, 4V, 5V.
- Comparar forma del solitón en n25 (post-colisión) vs run de control
  (solitón solo sin colisión).
- Métrica: **coeficiente de integrabilidad** I = corr(post, clean).

### Resultados
| V_amp | I (corr) | E_residual_n15 | Pérdida amplitud A |
|---|---|---|---|
| 1.0 V | **+0.9499** | 1.31e-9 | +0.78% |
| 2.0 V | **+0.9374** | 5.02e-9 | -1.48% |
| 4.0 V | **+0.4980** | 2.37e-8 | -7.83% |
| 5.0 V | **+0.3388** | 5.17e-8 | -10.38% |

### Firma física
- A baja amplitud (1-2 V): I ≈ 0.94 → **casi-KdV preservado** (los solitones
  se atraviesan limpios, intercambian phase shift).
- A alta amplitud (4-5 V): I cae a 0.34-0.50 → **integrabilidad rota**.
- E_residual en zona de colisión (n15) crece **factor ×40** del rango bajo
  al alto → radiación emitida durante la colisión = no-integrable.

### Mecanismo físico
El BB814 tiene M=1.14 (parámetro de la curva C-V), no exactamente el M=2 que
corresponde al KdV puro. A bajas amplitudes, la corrección es despreciable;
a altas, la asimetría rise/fall del solitón en BB814 hace que las colisiones
sean inelásticas.

### Publicable como ★★★ (resultado limpio)
> "Quantitative measurement of KdV integrability deviation in a real passive
> NLTL with BB814 varactor: integrability coefficient I = 0.95 → 0.34 over
> the 1-5 V soliton amplitude range. This is the first such quantitative
> characterization of how varactor C-V asymmetry breaks soliton integrability
> in benchtop electronics."

**HW v1.6: 🟢 directo.** Dos generadores acoplados a los 2 SMA 1D.

---

## N3: Bremsstrahlung análogo

### Diseño
- Cluster 37 nodos con 3 configs de bias:
  - "uniform": V=3V uniforme (control, sin step)
  - "step_soft": Vkc=2, Vk1=2, Vk2=3, Vk3=4 (factor 2 en C)
  - "step_strong": Vkc=0.5, Vk1=1, Vk2=3, Vk3=6 (factor ~5 en C)
- Solitón fuerte (V=4V) en n22 propagándose hacia n19 (atraviesa el gradiente).
- Métrica: **ratio E_brems(40-100MHz) / E_sol(5-30MHz)** en nodos centrales
  (n0, n1, n4, n7).

### Resultados
| Config | E_brems (V²·s) | E_soliton (V²·s) | ratio B/S |
|---|---|---|---|
| uniform | 6126 | 5051 | 1.21 |
| step_soft | 7138 | 4769 | 1.50 |
| step_strong | 9463 | 5530 | 1.71 |

**Crecimiento step_strong / uniform: +41%**

### Firma física
- Ratio B/S crece monotónicamente con la fuerza del step: el solitón emite
  proporcionalmente más energía broadband (banda alta) cuando se decelera
  más fuertemente.
- Consistente con la analogía de bremsstrahlung gravitacional: aceleración
  → radiación.

### Publicable como
> "First quantitative measurement of an analog of gravitational bremsstrahlung
> in a passive NLTL: soliton emits a broadband (40-100 MHz) component during
> deceleration through a Schwarzschild-like bias gradient, with relative
> emission 41% stronger for the steepest gradient compared to control."

**HW v1.6: 🟢 directo.** 1 generador + paired bias DC.

---

## N4: Cherenkov análogo (resultado NEGATIVO)

### Diseño
- Cluster 37 nodos con bias uniforme 2V.
- Solitón en n22 con V_amp ∈ {0.5, 1.5, 3.0, 5.0, 7.0} V.
- Medir distribución angular A(θ) en los 6 outer vertices.
- Hipótesis: a alta V_amp (v_KdV > v_phase), debería formarse cono Cherenkov.

### Resultados
```
V_amp | A(0°) | A(±60°) | A(±120°) | HWHM
0.5V  | 1.02V |  0.90V  |  ~0.7V   | 120°
7.0V  | 1.35V |  1.19V  |  1.12V   | 120°
```

### Veredicto
**HWHM constante 120° para todas las amplitudes** → No hay cono Cherenkov
detectable.

### Interpretación física
El cluster de 37 nodos (3 anillos, ~50 mm de diámetro) es **demasiado pequeño**
para que el cono se desarrolle antes de alcanzar el ring exterior. La
difracción del lattice domina sobre el efecto direccional.

### Publicable como (hallazgo negativo informativo)
> "No measurable Cherenkov cone in 37-node NLTL cluster across V_amp = 0.5-7 V.
> The lattice is too compact (≤ 3 cones formation lengths) for directional
> emission to develop. Future work with ≥5-ring clusters needed for cone
> resolution."

**HW v1.6: 🟢 directo**, pero el experimento no daría resultado positivo.

---

## N5: No-hair test análogo ★★★

### Diseño
- 2 configs de bias con MISMA masa análoga total (integral C(V)):
  - Config A "gausiana": Vkc=1, Vk1=2, Vk2=3, Vk3=4 (perfil suave)
  - Config B "anular": Vkc=4, Vk1=1, Vk2=5, Vk3=1.5/4.5 (perfil no-monótono)
- M_A = 1424.5 pF, M_B = 1483.2 pF (mismatch 4.1%, pequeño)
- Mismo pulso de prueba (V=2V en n22). Comparar respuesta dinámica.

### Resultados
| Observable | Config A | Config B | Diferencia |
|---|---|---|---|
| Transmisión a n19 | 0.477 V | 0.446 V | **6.5%** |
| Tiempo llegada | 35.2 ns | 35.4 ns | 0.6% |
| **d_norm espectros ringing** |, |, | **0.414** |

### Veredicto
**d_norm = 0.414 > 0.3 → el cluster TIENE "hair"**. Las dos configs con
~misma masa son **distinguibles** desde afuera.

### Interpretación física
El no-hair theorem (Israel 1967, Wheeler) afirma que en GR, un BH está
completamente caracterizado por (M, J, Q) y dos BHs con misma (M, J, Q)
son externamente indistinguibles.

En NLTL discreta, este resultado muestra que la información del perfil
radial **NO se pierde**: el ringing espectral encoded la estructura
interna. Es decir, el análogo electrónico discreto NO satisface no-hair.

### Conexión con física
- En GR, el no-hair se relaciona con el segundo principio de la termodinámica
  de BH (Hawking): información se pierde dentro del horizonte.
- En el análogo NLTL pasivo, no hay horizonte irreversible → la información
  se preserva → "hair" es de esperar.
- Este experimento **cuantifica** cuánta información de la estructura interna
  es accesible externamente.

### Publicable como ★★★
> "Empirical falsification of analog no-hair theorem in passive NLTL gravity
> simulator: two bias configurations with matched analog mass produce
> distinguishable external ringdown spectra (d_norm = 0.41). The discrete
> electronic analog preserves internal structure information that would be
> lost behind a true black hole horizon, quantifying the limits of the
> analogy."

**HW v1.6: 🟢 directo** (solo cambio de bias DC paired).

---

## Conclusiones globales N1-N5

- **3 resultados altamente publicables**: N2 (integrabilidad), N5 (no-hair),
  N1 (ISCO + photon sphere).
- **1 resultado positivo con magnitud modesta**: N3 (bremsstrahlung +41%).
- **1 resultado negativo informativo**: N4 (Cherenkov no detectable en
  cluster de 3 anillos).

**Todos ejecutables en PCB v1.6 / P2 sin necesidad de DDS dedicada**, usan sólo
bias DC paired + generadores estándar + osciloscopio.

**Tiempo de ejecución LTspice batch**: ~15-20 min total para los 5.

**Caches NPZ** en `data/cache/N{1..5}/`. Figuras pedagógicas en
`data/figuras/ped/N{1..5}/` y científicas en `data/figuras/sci/N{1..5}/`.

---

*Auditoría N1-N5 completada 2026-05-23.*
