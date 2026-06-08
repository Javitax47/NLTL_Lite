# Validez de los experimentos en el PCB v1.6 / P2 actual

**Fecha:** 2026-05-22 (reconciliado 2026-06-03 a la placa P2 / v1.6 + mezzanine)
**Estado del diseño:** PCB v1.6 / P2 + paired bias 16 canales (74HC595 + R-2R DAC + TL074), 6 SMA outer ring, 2 SMA línea 1D, cable RG-316 8m, Pico 2 W, ADC AD9220 a bordo (autónomo), **mezzanine Kerr enchufable**.

Esta tabla mapea cada experimento validado en simulación contra lo que el
PCB v1.6 puede ejecutar realmente en banco. Categorías:

- 🟢 **Directo**: ejecutable con el PCB v1.6 tal como está. Sólo requiere
  bias DC paired (74HC595 SPI) + un generador de pulsos al SMA + osciloscopio.
- 🟡 **Con accesorios externos / mezzanine**: necesita instrumental adicional de
  lab (generador RF, segundo canal, cable coaxial) o la mezzanine enchufable
  (Kerr), pero sin re-fabricar la placa base.
- 🔴 **Requiere DDS dedicada**: la placa base no tiene generación RF multicanal
  del bias; necesita un DDS multicanal (rev futura) o generador externo.

---

## Subsistema 1D

| ID | Experimento | Requisitos HW | Categoría | Notas |
|---|---|---|---|---|
| A1 | Inductor Q/SRF/DCR | Multímetro + VNA opcional | 🟢 | Caracterización del primer inductor del 1D vía SMA |
| A2 | Varactor BB814 C-V | Bias DC sweep (SPI) + meter | 🟢 | El '595 cubre el sweep 0-8V con resolución 8-bit |
| A3 | Celda completa | TDR método (pulso + osciloscopio) | 🟢 | SMA_1D_IN como inyector |
| B1 | Solitón 1D | Pulse gen 0.5-5V + osciloscopio | 🟢 | Modo `[50Ω]` ambos extremos |
| B1b | Velocidad v(V_amp) | Idem B1 con sweep | 🟢 | Misma config, automatizable por firmware |
| B2 | Horizonte BH (Δt=+104ns) | Solitón fuerte + sonda débil 20 MHz | 🟡 | Necesita generador RF para sonda 20 MHz coaxial con solitón. Pico puede sintetizar pero a 2 MHz max sin shenanigans. **Opción**: usar generador externo o sumador pasivo + Pico para solitón |
| B3 | White hole + asimetría | Idem B2 con polaridad invertida | 🟡 | Mismo equipamiento que B2 |
| B4 ★ | **BHL 1D anillo coaxial** | Cable RG-316 8m + 2 solitones ±18V | 🟢 | El PCB tiene los 2 SMA y el cable. Los ±18V se generan con boost converter externo o batería |

---

## Subsistema 2D: bias estático y phased array

| ID | Experimento | Requisitos HW | Categoría | Notas |
|---|---|---|---|---|
| S1 | Schwarzschild estático | Bias DC paired (16 ch) + pulso | 🟢 | El '595 cubre los 16 canales sin problema |
| S2 | Atrapamiento total | Idem S1 + sweep de gradientes | 🟢 | |
| S3/S3b | Órbitas (CCW/CW ±141°) | 2-3 SMA con phased array via PIO | 🟢 | El Pico 2 W PIO sintetiza pulsos con delay programable ns-precision. Los caps 1pF C0G del outer ring están en el BOM |
| S4 | BHL 2D | Quad-bombeo 4 solitones | 🟢 | Ya negativo en sim; no se espera que cruce. Documentar como caveat |
| D1 | Dispersión ω(k) | Sweep frecuencia 1-100 MHz | 🟡 | Necesita generador con sweep. Alternativa: pulso impulso + FFT post-proceso |
| D2 | Difracción 2D | Pulso corto al centro + multi-canal scope | 🟢 | Pico puede inyectar; observación con osciloscopio multi-canal o secuencial |
| D3 | Interferencia | 2 SMAs simultáneos coherentes | 🟢 | Pico 2 W PIO permite sincronía ns |
| D4 | Lensing radial | Frente cuasi-plano + scope | 🟢 | Necesita 1 SMA injector + medida en n0 |
| D5 | Redshift | Sonda CW 30 MHz + medida fase | 🟡 | Requiere generador RF estable; Pico no llega a 30 MHz limpio |
| G1 ★ | Lensing de imagen (Einstein arc) | 3 SMAs coherentes phased | 🟢 | Pico PIO + caps 1pF C0G; equipo en BOM |

---

## Subsistema 2D: Kerr (bias rotante)

| ID | Experimento | Requisitos HW | Categoría | Notas |
|---|---|---|---|---|
| K1 | Phased array directional | 6 pulsos secuenciales con dt=6ns | 🟢 | Pico 2 W PIO + SPDT switching de los 6 SMA. **No es Kerr genuino pero sí ejecutable** |
| K2 ★ | **Kerr genuino (bias rotante)** | 6× SIN 25 MHz desfase 60° en buses outer | 🟡 | **Resuelto con la mezzanine enchufable**: Pico-PIO 3 fases 0/60/120° a 25 MHz + 3 inversiones pasivas → 6 fases; sin DDS. Al enchufarla se quitan los shunts estáticos |
| K3 ★ | **Ergosfera** | Mismas runs de K2 | 🟡 | Ídem K2 (mezzanine) |
| K4 ★ | **Slingshot Kerr** | K2 + pulso con momento angular en input | 🟡 | Ídem K2 (mezzanine) |
| K5 ★ | **Penrose análogo** | K2 + absorbedor en n6 (bias −0.5V) | 🟡 | El absorbedor es DC (sirve el '595); la métrica rotante la da la mezzanine |

---

## Subsistema 2D: Sandbox

| ID | Experimento | Requisitos HW | Categoría | Notas |
|---|---|---|---|---|
| F1 | Wormhole (atajo coaxial) | Cable coaxial extra entre 2 SMA | 🟢 | Hay 6 SMA libres en outer ring; cable de 50cm sirve |
| F2 | Absorción local (relabel) | Bias DC negativo en n0 | 🟢 | El '595 NO emite negativo per se; requiere offset DC o pull-down a −V. **Mitigación**: añadir 1 channel con offset −2V (componente extra €0.10) o invertir polaridad de bias via TL074 con vref |
| F3 | Amp paramétrica (relabel) | Rampa V_bias 1V→8V en ~µs | 🟢 | El '595 SPI puede hacer rampas escalonadas a ~1 MS/s |
| F4 | Cuerda cósmica v2 | Edges cortados físicamente | 🟡 | Requiere jumpers físicos o tracks de PCB con micro-cuchilla. **Diseñar tracks "ablacionables" en una rev futura** |

---

## Resumen y plan de campaña experimental

### Lo que va de inmediato al banco (PCB v1.6 / P2)

Día 1-2 (Fase A del TEST_PLAN): A1, A2, A3 + power-on.

Día 3-4 (Fase C 1D): B1, B1b, B2, B3, B4. B2/B3 con generador RF
externo si está disponible; si no, usar Pico para la sonda a frecuencia
más baja (2-5 MHz), el horizonte sigue siendo detectable porque el
mecanismo es cinemático, no dependiente de la frecuencia específica.

Día 5-7 (Fase D 2D estático): S1, S2, S3/S3b, S4, D2, D3, D4. Todo
con Pico + paired bias + osciloscopio multi-canal.

Día 8-10 (Fase E 2D dinámico no-Kerr): D1 (FFT post-proceso), D5
(con generador externo), G1 (3 SMA con Pico PIO), K1 (phased array).

Día 11+ (Fase F sandbox): F1 (cable coaxial extra), F2 (bias
negativo con vref ajustada), F3 (rampas '595), F4 (cuerda cósmica con
edges físicamente cortados, requiere muestra dedicada o jumpers).

### Lo que necesita la mezzanine o equipamiento externo

- **K2, K3, K4, K5**: **resueltos con la mezzanine enchufable** (Pico-PIO 3 fases
  25 MHz, sin DDS). Antes se estimaban como "rev con DDS"; ya no hace falta.
- **M3, M7**: generación DDS dedicada (modulación RF del bias) → rev futura o
  DDS externo.
- **F4 limpio**: tracks ablacionables (rev futura) o board separado.
- **M-series**: ver validez individual en el header de cada `sim_M*.py`.

---

## Experimentos especulativos nuevos (M1-M7): validez detallada

| ID | Experimento | Requisitos HW | Categoría | Razón |
|---|---|---|---|---|
| **M1** | **Backreacción análoga** (solitón pump + sonda) | Pump fuerte + sonda débil a frecuencia distinta + osciloscopio | 🟡 | 2 generadores acoplados via cap o splitter; medir desplazamiento del horizonte vs amplitud del pump. **Robusto: ratio de desplazamiento. Frágil: valor absoluto del desplazamiento del horizonte.** |
| **M2** | **Sensibilidad trans-Planckiana** (variar λ_UV) | Jumpers para puentear nodos cada 2 (lattice efectivo a la mitad) | 🟢 | Modifica `PITCH_M` efectivo cortocircuitando inductores. La placa NO tiene pads dedicados para jumpers entre n_par y n_par+2 → una rev futura lo facilitaría; ahora requiere soldar puentes manuales (factible pero invasivo). En sim, basta cambiar L_NH y PITCH_M. |
| **M3** | **Diagrama de fases Penrose** (sweep Ω, ω_pulso, área ergosférica) | DDS multicanal | 🔴 | Igual K5 ampliado a barrido sistemático |
| **M4** | **Binary horizon merger** (LIGO ringdown) | 2 regiones BH approaching → bias paired con switching ≤kHz | 🟢 | El '595 puede hacer transiciones en µs; el "merger" se simula con bias gradual no RF. Medir ringdown con ADC del Pico (2 MS/s alcanza f_QNM <1 MHz esperada) |
| **M5** | **Memoria gravitacional análoga** (DC residual post-solitón) | Multímetro de alta resolución o ADC Pico en modo DC | 🟢 | Mide V_residual en cada nodo después del paso del solitón. Robusto: signo + signo de la asimetría. Frágil: valor absoluto |
| **M6** | **Cuerda cósmica cuña excluida** (déficit angular físico) | Jumpers físicos cortando edges en sector ±15°/±30°/±45° | 🟡 | La placa NO tiene pads de corte programable; requiere remover componentes (inductores) en el sector o board dedicado. Alternativa: tracks ablacionables en una rev futura |
| **M7** | **FRW inflación + tensores primordiales** (C(V) modulada globalmente) | DDS para V_bias(t) global RF | 🔴 | Modulación a 1-50 MHz del bias global → '595 no llega |

**Categoría neta de los 7 nuevos**:
- 🟢 Directos: M2 (con soldadura manual de puentes), M4, M5 → **3 publicables sin nuevo HW**
- 🟡 Con accesorios: M1, M6 → 2 con bench gear o board dedicado
- 🔴 Rev DDS: M3, M7 → 2 difiriéndose

### Métricas robustas vs frágiles (ver TEST_PLAN.md anexo)

- Robustas: ratios, asimetrías, tests de simetría (S1-S3, B1-B3, D2-D3, K1, F1, F2).
- Frágiles: Γ_BHL absoluta (B4), factor Penrose 3.66× (K5).
- **Anticipar degradación 20-40%** en métricas absolutas por
  parásitos PCB + tolerancia BB814 ±25% + ruido térmico.

---

## Implicaciones para el reporte final

La separación honesta sim vs banco queda así:

> De los 21 fenómenos validados en simulación SPICE, **17 son directamente
> ejecutables en el PCB v1.6 / P2** (suite 1D, series S/D/G, K1 phased array,
> sandbox F1/F2/F3). La suite Kerr K2-K5 (frame-dragging por bias rotante,
> ergosfera, slingshot, Penrose) se ejecuta con la **mezzanine enchufable**
> (Pico-PIO 3 fases 25 MHz, sin DDS). M3 y M7 sí requieren generación DDS
> dedicada (rev futura o externa). Todos los resultados Kerr de este reporte
> son simulación SPICE; la validación en banco está pendiente de montar la
> mezzanine.

Esto es la separación honesta entre lo validado por sim y lo validado
por banco. Es el estándar que cualquier revisor de PRD/CQG exigirá.
