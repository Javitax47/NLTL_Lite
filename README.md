# NLTL-Lite: Gravedad Análoga en un PCB

<p align="center">
  <img src="pictures/pcb_main_rtx.png" width="720" alt="NLTL-Lite, 150x150 mm, 857 componentes, 4 capas"/>
</p>

<p align="center">
  <b>Implementación pasiva de cinemática relativista general</b><br>
  Agujeros negros · Agujeros blancos · Arrastre de marco · Proceso de Penrose · Lensing gravitacional · Solitones<br>
  PCB 150 × 150 mm · 857 componentes · 37 experimentos validados · BOM ≈ 159 €
</p>

---

## Índice

1. [¿Qué es este proyecto?](#qué-es-este-proyecto)
2. [La física en términos accesibles](#la-física-en-términos-accesibles)
3. [Resultado principal: Black Hole Laser](#resultado-principal-black-hole-laser)
4. [El circuito](#el-circuito)
   - [Placa principal, capa a capa](#placa-principal-capa-a-capa)
   - [Placa mezzanine (NLTL_Mezz)](#placa-mezzanine-nltl_mezz)
5. [Experimentos](#experimentos)
6. [Ejecutar simulaciones](#ejecutar-simulaciones)
7. [Documentación](#documentación)

---

## ¿Qué es este proyecto?

Este PCB es un laboratorio para fenómenos de Relatividad General, construido íntegramente con componentes electrónicos pasivos.

La idea detrás de la *gravedad análoga*: si la velocidad a la que viajan las ondas a través de un medio varía en el espacio, ese medio se comporta para esas ondas como si el espacio-tiempo estuviera curvado. Los horizontes de agujeros negros, el lensing gravitacional, el arrastre de marco y el proceso de Penrose son todos efectos cinemáticos que dependen únicamente de la geometría de velocidades de onda, no del portador físico concreto. Por tanto pueden reproducirse en un circuito con la topología adecuada.

El portador en este caso es un pulso de tensión que se propaga por una **línea de transmisión no lineal (NLTL)**: una red en escalera de inductores y varactores (condensadores controlados por tensión) cuya capacidad, y por tanto la velocidad de onda, varía con la tensión local. Ajustando el bias DC aplicado a los varactores se puede imponer cualquier perfil de velocidades, incluidos los que corresponden a agujeros negros de Schwarzschild (sin rotación) y de Kerr (con rotación).

Sin operacionales, sin MMIC, sin ningún componente activo. Cada efecto gravitacional emerge de la topología pasiva L-C-varactor.

---

## La física en términos accesibles

### Líneas de transmisión y velocidad de onda

Una línea de transmisión se comporta como una cadena de pequeños inductores (L) en serie con condensadores (C) a masa. Una señal lanzada en un extremo se propaga a la velocidad:

```
v = 1 / √(L × C)
```

La fórmula es el equivalente eléctrico de `c / n = c / √(ε × µ)` en óptica, con L y C en el papel de la permeabilidad y la permitividad. Cambiar C cambia la velocidad de onda, igual que cambiar el índice de refracción cambia la velocidad de la luz.

### La no linealidad: el varactor

Un **varactor** (diodo varicap) polarizado en inverso actúa como un condensador controlado por tensión. A mayor tensión inversa, la capa de deplexión se ensancha, la capacidad disminuye y la velocidad de onda aumenta.

<p align="center">
  <img src="pictures/sim_A2_varactor.png" width="560" alt="Curva C-V del varactor BB814: de 56 pF a 0 V hasta 9 pF a 8 V"/>
</p>

*El varactor BB814 varía de 56 pF (0 V) a 9 pF (8 V), una relación de capacidades de 6:1 que equivale a una relación de velocidades de aproximadamente 2,5:1. Ajustando el bias DC en cada punto de la línea se impone cualquier perfil de velocidades deseado.*

La velocidad de onda no es constante: depende de la tensión local. Una señal de gran amplitud polariza parcialmente en directa al varactor, aumenta C localmente y se ralentiza a sí misma. El medio es no lineal.

### Solitones: pulsos que no se dispersan

Un pulso en una línea de transmisión normalmente se **dispersa**: distintas componentes frecuenciales viajan a distinta velocidad y el pulso se aplana con la distancia. La no linealidad contrarresta esto, porque las partes de mayor amplitud viajan más rápido y comprimen el frente de subida. A la amplitud justa, los dos efectos se anulan y el pulso viaja indefinidamente sin cambiar de forma. Ese pulso es un **solitón**.

En la NLTL los solitones se forman por encima de aproximadamente 2 V de amplitud de lanzamiento. Actúan como la fuente gravitacional en todos los experimentos de horizonte: el perfil de velocidades que genera el solitón crea el fondo curvo por el que se propagan los pulsos de sonda.

### Velocidad local de onda como espacio-tiempo curvo

La métrica de Gordon formaliza la equivalencia: para ondas en un medio inhomogéneo, el espacio-tiempo efectivo que experimentan es

```
ds² = n²(x) c² dt² - dx²
```

donde n(x) = c / v(x) es el índice de refracción efectivo. Bias alto significa menor C, mayor v y gravedad efectiva débil. Bias bajo significa mayor C, menor v y gravedad efectiva fuerte. Un gradiente de bias DC actúa como un campo gravitacional.

Un **horizonte** se forma donde la velocidad local de onda iguala la velocidad de propagación del solitón, análogo a la velocidad de escape igualando la velocidad de la luz en el horizonte de eventos de un agujero negro. A partir de ese punto, las señales de sonda no pueden propagarse en sentido contrario al flujo.

Un espacio-tiempo **rotante** (métrica de Kerr) se implementa con la placa mezzanine, que aplica un bias sinusoidal a 6 fases y 25 MHz que hace girar la distribución de velocidades del cluster 2D. Los pulsos que co-rotan llegan antes que los que contra-rotan; esa asimetría en los tiempos de llegada es la firma directa del arrastre de marco.

---

## Resultado principal: Black Hole Laser

El **Black Hole Laser (BHL)** (Corley y Jacobson, 1999) necesita dos horizontes, un agujero negro y un agujero blanco, encerrando una cavidad. Los modos rebotan entre ellos ganando energía en cada viaje de ida y vuelta desde el fondo del solitón, mediante un mecanismo análogo a la emisión estimulada de Hawking. Si la ganancia supera las pérdidas de la cavidad, el sistema entra en oscilación espontánea (lasing).

En esta placa un solitón que se propaga en un anillo coaxial cerrado crea simultáneamente ambos horizontes. La ganancia se mide comparando la tasa de decaimiento exponencial del anillo con el solitón (Γ_anillo) frente al mismo anillo sin él (Γ_control):

<p align="center">
  <img src="pictures/sim_B4_bhl.png" width="700" alt="Resultado BHL: Γ_neto = +0,33 por µs"/>
</p>

| Magnitud | Valor | Significado |
|---|---|---|
| Γ_control | -0,91 µs⁻¹ | Decaimiento del anillo sin solitón, pérdidas óhmicas puras |
| Γ_anillo | -0,58 µs⁻¹ | Decaimiento con solitón; el BHL compensa parcialmente las pérdidas |
| **Γ_neto** | **+0,33 µs⁻¹** | **Ganancia neta del BHL: el solitón inyecta energía en el anillo** |
| Umbral de lasing | Γ_anillo > 0 | No alcanzado con componentes pasivos |

El mecanismo de amplificación BHL es real y medible: el solitón reduce la tasa de decaimiento del anillo en un 36%. La oscilación espontánea no se alcanza porque los inductores air-core (DCR ≈ 0,15 Ω/celda) introducen pérdidas óhmicas irreducibles.

---

## El circuito

### Placa principal, capa a capa

La placa principal mide 150 × 150 mm, tiene 4 capas y 857 componentes, todos SMD en la cara superior.

---

**Vista 2D del layout**

<p align="center">
  <img src="pictures/NLTL_real.png" width="700" alt="Vista 2D del layout de la placa principal: cobre, pads y vías"/>
</p>

*Layout de la placa tal como sale del editor PCB. La zona superior muestra la cadena 1D: las filas horizontales de pads pequeños son los varactores BB814, y los pads más separados con huella rectangular son los inductores air-core. La zona inferior izquierda es el cluster 2D hexagonal de 37 nodos. En el lado derecho se distinguen las huellas del ADC AD9220 (QFP de 44 pines) y del Raspberry Pi Pico 2 W. Los pads de mayor tamaño en los bordes izquierdo y derecho corresponden a los siete conectores SMA.*

---

**F.Cu: capa de señal (cobre superior)**

<p align="center">
  <img src="pictures/pcb_main_front.png" width="700" alt="Capa F.Cu: cadena 1D, cluster 2D, pads SMA, ruteo RF"/>
</p>

*La capa de cobre superior lleva todo el ruteo de señal RF, los pads de componentes y las pistas del anillo coaxial. La cadena 1D discurre como una larga serpentina de pads de inductor y varactor alternados con interconexiones RF cortas y casadas en impedancia. El cluster 2D en la parte inferior es una malla hexagonal donde cada nodo es una celda de varactor interconectada con sus seis vecinos mediante inductores cortos. Las pistas más anchas forman el anillo coaxial del experimento BHL (B4). Siete pads SMA en los bordes de la placa sirven como puertos de inyección y medida de señal.*

---

**In2.Cu: capa BIAS_DC (capa interior 2)**

<p align="center">
  <img src="pictures/pcb_main_bias.png" width="700" alt="In2.Cu: ruteo DC de bias, aislada del RF"/>
</p>

*Esta capa interior es invisible en el render 3D pero es una de las más importantes para los experimentos. Lleva las tensiones de bias DC a cada varactor, completamente aislada de las señales RF de F.Cu y del plano de masa de In1.Cu. Cada varactor, tanto en la cadena 1D como en el cluster 2D, tiene su propia pista de bias, lo que permite control de tensión independiente en cada celda. El patrón en estrella de la distribución de bias en el cluster 2D impone el gradiente radial que crea el perfil de masa de Schwarzschild. En los experimentos Kerr, la mezzanine sobreescribe esta capa a través de J_MEZZ con su bias rotante a 6 fases.*

---

**B.Cu: cobre trasero (plano de masa)**

<p align="center">
  <img src="pictures/pcb_main_back.png" width="700" alt="B.Cu: plano de masa GND en la cara trasera con vías de stitching hacia In1.Cu"/>
</p>

*La capa de cobre trasera es un plano de masa sólido que refuerza el plano GND de In1.Cu. Los pequeños círculos oscuros son vías de stitching (0,6 mm de diámetro, taladro de 0,3 mm) que conectan B.Cu con In1.Cu a intervalos regulares para evitar islas de masa resonantes. Los 857 componentes están todos en la cara superior, lo que mantiene esta capa despejada y maximiza la continuidad del plano de masa.*

---

**Render 3D ensamblado**

<p align="center">
  <img src="pictures/pcb_main_rtx.png" width="700" alt="Render 3D de la placa completamente montada, vista superior"/>
</p>

*La placa completamente montada. En los bordes izquierdo y derecho están los conectores SMA de RF, puertos de entrada y salida de la cadena 1D. La cadena 1D serpentea por la parte superior: 63 varactores BB814 espalda con espalda alternados con inductores air-core bobinados a mano (componentes cilíndricos marrones). En la parte inferior está el cluster 2D hexagonal de 37 nodos, una malla regular de inductores LQW18AN331J 0603 y varactores BB814. El integrado grande en el centro-derecha es el ADC AD9220 (10 MSPS, 12 bits); el Raspberry Pi Pico 2 W ocupa la esquina superior derecha.*

---

### Placa mezzanine (NLTL_Mezz)

La mezzanine es una placa hija de 60 × 50 mm que se conecta al conector J_MEZZ de la placa principal. Solo es necesaria para los experimentos Kerr (K2-K5); el resto se ejecuta con la mezzanine desconectada y los shunts puestos.

---

**Mezzanine, vista 2D del layout**

<p align="center">
  <img src="pictures/mezz_real.png" width="560" alt="Vista 2D del layout de la mezzanine: cobre, pads y vías"/>
</p>

*Layout de la mezzanine. Las tres hileras horizontales de pads son los tres canales de filtro RC paso-bajo. El conector de 14 pines en el borde inferior es J_MATE, por el que llegan la alimentación y las entradas PIO desde el Pico. El bus de 6 pads en el borde derecho son las salidas de bias rotante hacia J_MEZZ de la placa principal.*

---

**Mezzanine, layout F.Cu**

<p align="center">
  <img src="pictures/pcb_mezz_layout.png" width="560" alt="Layout F.Cu de la mezzanine: colocación de componentes y ruteo"/>
</p>

*Vista de la capa de cobre superior mostrando los tres canales de filtro en bandas horizontales paralelas. El conector de borde J_MATE (izquierda) lleva alimentación (+3V3, +8V, GND) y las 3 entradas PIO desde el Pico. El bus de salida de 6 líneas (borde derecho) se conecta a J_MEZZ en la placa principal. El par de operacionales (U_OA1/U_OA2) proporciona VREF tamponada y control de amplitud de las líneas de bias.*

---

**Mezzanine, render 3D ensamblado**

<p align="center">
  <img src="pictures/pcb_mezz_rtx.png" width="560" alt="Render 3D de la mezzanine completamente montada, 60x50 mm"/>
</p>

*La mezzanine genera el bias sinusoidal rotante a 6 fases y 25 MHz. El Raspberry Pi Pico 2 W envía 3 salidas PIO a 25 MHz (0°, 60°, 120°). Tres etapas de filtro RC paso-bajo convierten las ondas cuadradas en sinusoides; tres redes de inversión pasivas generan las fases complementarias desfasadas 180°. El resultado son seis salidas de bias a 0°/60°/120°/180°/240°/300°, un campo rotante que arrastra la distribución de velocidades del cluster 2D.*

---

**Apilamiento de capas:**

| Capa | Función |
|---|---|
| F.Cu | Señal, RF, todos los componentes SMD |
| In1.Cu | Plano de masa GND, retorno RF y apantallamiento |
| In2.Cu | BIAS_DC, control DC independiente por varactor |
| B.Cu | Plano de masa con vías de stitching hacia In1.Cu |

---

## Experimentos

★★★ alta novedad · ★ análogo gravitacional sólido · ⚠ negativo informativo

### Caracterización de la celda (`sims/01_cell/`)
| ID | Experimento | Resultado |
|---|---|---|
| A1 | Inductor LQW18AN331J (Q, SRF, DCR) | L = 330 nH, DCR = 0,8 Ω, SRF ≈ 520 MHz, Q ≈ 60 @ 100 MHz |
| A2 | Curva C-V del varactor BB814 | C(0V) = 56 pF, C(8V) = 9 pF |
| A3 | Celda completa (Z₀, f_c, v_fase) | Z₀ = 80,6 Ω, f_c = 77,7 MHz, v = 920 km/s |

### Solitones 1D (`sims/02_soliton/`)
| ID | Experimento | Resultado |
|---|---|---|
| B1 | Formación de solitón KdV (pulso 5 ns) | anchura_sal/ent ≈ 1 para V ≥ 2 V, solitón estable |
| B1b | Velocidad vs amplitud (pulso 50 ns) | v = 756-880 km/s para V = 0,5-5 V |

### Horizontes 1D (`sims/03_horizon/`)
| ID | Experimento | Resultado |
|---|---|---|
| B2 | Horizonte de agujero negro (sonda atrapada) | Retardo de Shapiro Δt = +104 ns |
| B3 | Agujero blanco (sonda acelerada) | Asimetría BH/WH en correlación cruzada confirmada |

### BHL (`sims/04_bhl/`)
| ID | Experimento | Resultado |
|---|---|---|
| **B4 ★★** | BHL 1D anillo coaxial (inductores air-core reales) | **Γ_neto = +0,33 µs⁻¹** (amplifica; sub-umbral: Γ_anillo = -0,58) |

### Cluster 2D: Schwarzschild y órbitas (`sims/05_cluster/`)
| ID | Experimento | Resultado |
|---|---|---|
| S1 | Schwarzschild radial estático | Ralentización 1,11×, focalización 1,13× |
| S2 | Atrapamiento gravitacional | -30% de transmisión en gradiente fuerte |
| S3 | Órbitas v1 (6 disparos básicos) | Asimetría 0,09 V, invertible |
| **S3b ★** | Órbitas en régimen lineal (10 exp.) | CCW/CW ±141°, simetría especular perfecta |
| S4 ⚠ | Variantes BHL 2D | Γ = -0,23 (no escala con el número de anillos) |

### Propagación y métricas (`sims/06_propagation/`)
| ID | Experimento | Resultado |
|---|---|---|
| D1 | Dispersión característica | f_c medida 100 MHz (acuerdo 91%) |
| D2 | Difracción 2D (Huygens) | Isotropía perfecta CV = 0% |
| D3 | Interferencia (2 fuentes coherentes) | Ratio constructivo 1,99 |
| D4 | Lensing radial (focalización) | +5% (resultado complementario) |
| D5 | Redshift gravitacional | λ_centro / λ_exterior = 1,49 |

### Lensing extendido (`sims/07_lensing/`)
| ID | Experimento | Resultado |
|---|---|---|
| **G1 ★** | Lensing de imagen (arco de Einstein) | Isócrono +1,5 ns, ratio axial/lateral 1,25 |

### Kerr (`sims/08_kerr/`)
| ID | Experimento | Resultado |
|---|---|---|
| K1 | Direccional phased-array (estático, no Kerr genuino) | Asimetría 26 ns |
| **K2 ★** | Kerr genuino (bias rotante) | Arrastre de marco 102,5%, área ±299 mm² |
| **K3 ★** | Ergosfera análoga | 12/37 nodos, antisimetría ±5 ns |
| **K4 ★** | Slingshot de Kerr | +6% co-rotante vs contra-rotante |
| **K5 ★** | Proceso de Penrose análogo | E_sal/E_ent = 3,66, asimetría +22% |

<p align="center">
  <img src="pictures/sim_K2_kerr.png" width="640" alt="Arrastre de marco Kerr (K2): simetría CCW/CW rota por el bias rotante"/>
</p>

*Arrastre de marco Kerr (K2): los mismos pares orbitales CCW/CW que muestran simetría especular perfecta en la placa estática son ahora asimétricos. Los pulsos co-rotantes llegan antes; los contra-rotantes llegan después. Eficiencia del arrastre de marco: 102,5% del valor teórico de la métrica de Kerr. El único cambio respecto al experimento S3b es el bias rotante de la mezzanine.*

<p align="center">
  <img src="pictures/sim_K5_penrose.png" width="640" alt="Proceso de Penrose (K5): extracción de energía superunitaria E_sal/E_ent = 3,66"/>
</p>

*Proceso de Penrose (K5): un pulso que entra en la ergosfera se acopla a dos puertos de salida. El fragmento co-rotante sale con E_sal/E_ent = 3,66, más energía que el pulso original. La energía extra proviene del momento angular de la geometría rotante. La asimetría entre salidas co- y contra-rotante es del +22%, en acuerdo con la fórmula de eficiencia de Penrose.*

### Sandbox (`sims/09_sandbox/`)
| ID | Experimento | Resultado |
|---|---|---|
| F1 | Atajo coaxial (gusano análogo) | Doble pico confirmado |
| F2 | Absorción local | -57% de transmisión |
| F3 | Paramétrico (análogo FRW) | +35% de amplitud |
| F4 | Defecto angular | Ángulo de déficit medible |

### Especulativos Tier 1/2 (`sims/10_speculative/`)
| ID | Experimento | Resultado | HW |
|---|---|---|---|
| **M1 ★** | Backreacción análoga | T_sonda -38% con V_bomba = 2 V | 🟢 |
| **M2 ★** | Trans-Planckiano (3 escalas UV) | UV-robusto a UV-sensible, rodilla a 15 MHz | 🟢 |
| M3 | Diagrama de fases Penrose | Asimetría 64%, ganancia 4,05× | 🔴 DDS |
| **M4 ⚠** | Ringdown horizonte binario | Banda ancha Q ≈ 10, sin QNMs discretas | 🟢 |
| M5 | Memoria gravitacional | ±2,3 mV lineal con V_amp, signo invertible | 🟢 |
| **M6 ★** | Cuerda cósmica (cuña excluida) | Desconexión a cuña ≥ 30° | 🟡 |
| **M7 ★** | Análogo FRW inflacionario | Amp ×498 vs control 0,22 | 🔴 DDS |
| **N1 ★** | ISCO + esfera de fotones | Transición captura/escape en dt = 2 ns; ratio mín. 0,13 en dt = 6 ns | 🟢 |
| **N2 ★★★** | Scattering KdV / integrabilidad | I: 0,95 a 0,34 con V_amp | 🟢 |
| N3 | Bremsstrahlung análogo | B/S +41% con step fuerte | 🟢 |
| N4 ⚠ | Cherenkov análogo | HWHM = 120° constante | 🟢 |
| **N5 ★★★** | Test de no-hair de agujero negro | d_norm = 0,41, el cluster tiene "pelo" | 🟢 |

HW: 🟢 placa sola · 🟡 segundo generador de señal · 🔴 requiere revisión con DDS

---

## Ejecutar simulaciones

```bash
# Dependencias
pip install matplotlib scipy numpy pillow spicelib

# Listar los 37 experimentos
python sims/visualize.py --list

# Regenerar todas las figuras (~10 min)
python sims/visualize.py

# Regenerar una selección
python sims/visualize.py --only B4,K2,K5,N2,N5

# Regenerar el showcase HTML
python sims/visualize.py --showcase

# Visualizaciones 3D con cámara rotante
python sims/visualize.py --3d
python sims/visualize.py --3d --only K2,S3b,K5
```

Salidas por experimento:
- `data/figuras/ped/<ID>/`: 12 GIFs animados (pedagógicos, varios modos e idiomas)
- `data/figuras/sci/<ID>/`: 2 PNGs científicos (calidad de publicación)
- `data/figuras/3d/<ID>/`: GIF 3D con cámara rotante (con `--3d`)

Requisitos: Python 3.12+, `matplotlib`, `scipy`, `spicelib`, `numpy`, `pillow`.

---

## Documentación

| Documento | Descripción |
|---|---|
| [`EXPERIMENTOS_Y_RESULTADOS.md`](EXPERIMENTOS_Y_RESULTADOS.md) | Resultados completos con figuras y discusión de los 37 experimentos |
| [`pcb_design/GUIA_MONTAJE.md`](pcb_design/GUIA_MONTAJE.md) | Guía de montaje: 12 etapas, 857 componentes, pruebas de alimentación |
| [`docs/AUDITORIA_M1_M7.md`](docs/AUDITORIA_M1_M7.md) | Auditoría de los 7 experimentos especulativos serie M |
| [`docs/AUDITORIA_N1_N5.md`](docs/AUDITORIA_N1_N5.md) | Auditoría de los 5 experimentos publicables serie N |
| [`docs/VALIDEZ_EXPERIMENTOS_HW.md`](docs/VALIDEZ_EXPERIMENTOS_HW.md) | Tabla de compatibilidad experimento × hardware |
| [`data/figuras/showcase.html`](data/figuras/showcase.html) | Showcase visual interactivo de los 37 experimentos |

---

## Estructura del repositorio

```
NLTL-Lite/
├── README.md
├── EXPERIMENTOS_Y_RESULTADOS.md   - resultados completos con discusión
├── config.py                      - ruta a LTspice
├── pictures/                      - renders del PCB + figuras seleccionadas
├── data/
│   ├── cache/                     - caché de simulación (regenerable, en .gitignore)
│   └── figuras/
│       ├── showcase.html          - showcase visual interactivo
│       ├── ped/<ID>/              - GIFs pedagógicos (12 por experimento)
│       ├── sci/<ID>/              - PNGs científicos (2 por experimento)
│       └── 3d/<ID>/               - GIFs 3D con cámara rotante
├── docs/
│   ├── AUDITORIA_M1_M7.md
│   ├── AUDITORIA_N1_N5.md
│   └── VALIDEZ_EXPERIMENTOS_HW.md
├── pcb_design/
│   ├── GUIA_MONTAJE.md            - guía de montaje paso a paso
│   ├── jlc_bom_main.csv           - BOM JLCPCB (placa principal)
│   ├── jlc_cpl_main.csv           - CPL JLCPCB (placa principal)
│   ├── jlc_bom_mezz.csv           - BOM JLCPCB (mezzanine)
│   ├── jlc_cpl_mezz.csv           - CPL JLCPCB (mezzanine)
│   ├── firmware/                  - MicroPython para Raspberry Pi Pico 2 W
│   └── kicad/
│       ├── NLTL_Lite.kicad_pcb    - proyecto KiCad placa principal
│       └── NLTL_Mezz.kicad_pcb    - proyecto KiCad mezzanine
└── sims/
    ├── visualize.py               - CLI único para todas las visualizaciones
    ├── lib/                       - librería compartida (topología, viz, batch)
    └── 01_cell/ ... 10_speculative/  - módulos de simulación por grupo
```
