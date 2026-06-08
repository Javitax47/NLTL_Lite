# Guía de montaje paso a paso: NLTL_Lite v1.6

> Manual tipo "LEGO": se monta por **subsistemas** y en **orden de soldadura** (SMD pequeño → integrados → conectores/THT al final). Cada etapa termina con una **casilla de verificación**; las etapas de alimentación incluyen una **prueba** antes de seguir.

- **Placa:** 150 × 150 mm, 4 capas, componentes en **una sola cara (F.Cu / superior)**.
- **Total componentes:** 857.
- **El ensamblaje real usa el archivo CPL** (posiciones X/Y/rotación). Esta guía es para montaje/inspección manual y depuración.

## Antes de empezar: herramientas y reglas

- [ ] Estación de soldadura con punta fina + **flux** + estaño 0.5 mm + malla desoldadora
- [ ] **Aire caliente o reflow** muy recomendado: hay muchos 0402 (imposibles cómodos a mano)
- [ ] Pinzas finas, lupa/microscopio, multímetro, alcohol isopropílico
- [ ] **Pulsera antiestática (ESD)**, hay varactores, MOSFET y ADC sensibles
- [ ] Pasta de soldar + stencil si haces reflow (recomendado para los 0402)

**Técnica general (cada etapa SMD):** aplica pasta/flux → coloca los componentes de la etapa → reflow/aire caliente → inspecciona puentes con lupa → continúa. Suelda **primero lo más bajo** (0402/0603), luego integrados, y deja **conectores y THT para el final**.

## Etapa 1: Alimentacion y regulacion  (15 comp. SMD)

Genera los raíles 3V3 / 5V / 8V / 12V. **Se monta y se prueba primero**: sin raíles correctos no debe continuarse.

- [ ] **1×** `100n`, Condensador R_0402_1005Metric  ·  ref **C_DEC_RAIL_12V_100n**  ·  pos (75.5, 8.3) mm
- [ ] **1×** `100n`, Condensador R_0402_1005Metric  ·  ref **C_DEC_RAIL_3V3_100n**  ·  pos (89.5, 8.3) mm
- [ ] **1×** `100n`, Condensador R_0402_1005Metric  ·  ref **C_DEC_RAIL_8V_100n**  ·  pos (82.5, 8.3) mm
- [ ] **1×** `10u`, Condensador C_0805_2012Metric  ·  ref **C_DEC_RAIL_12V_10u**  ·  pos (72.0, 8.3) mm
- [ ] **1×** `10u`, Condensador C_0805_2012Metric  ·  ref **C_DEC_RAIL_3V3_10u**  ·  pos (86.0, 8.3) mm
- [ ] **1×** `10u`, Condensador C_1210_3225Metric  ·  ref **C_BOOST_OUT**  ·  pos (40.0, 124.5) mm
- [ ] **1×** `10u`, Condensador C_0805_2012Metric  ·  ref **C_DEC_RAIL_8V_10u**  ·  pos (79.0, 8.3) mm
- [ ] **1×** `22u`, Condensador C_1206_3216Metric  ·  ref **C_BOOST_IN**  ·  pos (30.0, 130.2) mm
- [ ] **1×** `22u`, Inductor L_Wuerth_WE-PD_7x7  ·  ref **L_BOOST**  ·  pos (26.0, 124.5) mm
- [ ] **1×** `SMAJ12A`, Diodo/LED/varactor D_SMA  ·  ref **D_TVS**  ·  pos (58.0, 4.5) mm
- [ ] **1×** `SS54`, Diodo/LED/varactor D_SMA  ·  ref **D_BOOST**  ·  pos (34.0, 124.5) mm
- [ ] **1×** `AP2112K-3.3`, Circuito integrado SOT-23-5  ·  ref **U_LDO_3V3**  ·  pos (68.0, 4.5) mm
- [ ] **1×** `LM2585S-ADJ`, Circuito integrado TO-263-5_TabPin3  ·  ref **U_BOOST**  ·  pos (16.0, 124.5) mm
- [ ] **1×** `XC6206P802`, Circuito integrado SOT-89-3  ·  ref **U_LDO_8V**  ·  pos (63.5, 4.5) mm
- [ ] **1×** `1A`, Componente C_1206_3216Metric  ·  ref **F1**  ·  pos (52.5, 4.5) mm

### ✅ PRUEBA DE ALIMENTACIÓN (no continúes sin pasarla)

1. **Sin Pico ni nada más montado todavía** salvo esta etapa.
2. Alimenta por `J_DC` (o bench supply con límite de corriente ~200 mA).
3. Mide con multímetro respecto a `TP_GND`:
   - [ ] Raíl **3V3** (AP2112K-3.3) = 3.30 ± 0.1 V
   - [ ] Raíl **8V** (XC6206P802) = 8.0 ± 0.3 V
   - [ ] Raíl **12V** (boost LM2585) = 12.0 ± 0.5 V
4. [ ] Consumo en vacío razonable (< 50 mA) y **nada se calienta**.
> El raíl **5V** (AP2112K-5.0, `U_LDO_5V_ADC`) se monta y verifica en la etapa del ADC.
> Si un raíl falla: revisa orientación de `U_BOOST`, `U_LDO_*`, `D_BOOST` y polaridad de los electrolíticos.

**Fin etapa 1:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 2: Control / MCU (Raspberry Pi Pico 2 W)  (9 comp. SMD)

El cerebro: Pico 2 W, USB-C, botón de reset y los registros de desplazamiento 74HC595 que controlan el bias.

- [ ] **4×** `100n`, Condensador R_0402_1005Metric  ·  zona X 92–99 / Y 62–62 mm  ·  refs: C_DEC_SR1, C_DEC_SR2, C_DEC_SR3, C_DEC_SR4
- [ ] **4×** `74HC595`, Circuito integrado SOIC-16_3.9x9.9mm_P1.27mm  ·  zona X 91–112 / Y 68–68 mm  ·  refs: U_SR1, U_SR2, U_SR3, U_SR4
- [ ] **1×** `Pico 2 W`, Circuito integrado Pico_2W  ·  ref **U_MCU**  ·  pos (134.0, 86.0) mm

**Fin etapa 2:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 3: DAC R-2R + multiplexado de bias  (70 comp. SMD)

Red R-2R que convierte los bits del 74HC595 en tensión de bias, multiplexada con los CD74HC4051 hacia cada varactor.

- [ ] **30×** `10k`, Resistencia R_0603_1608Metric  ·  zona X 99–119 / Y 84–93 mm  ·  (30 uds, posiciones exactas en el CPL)
- [ ] **30×** `20k`, Resistencia R_0603_1608Metric  ·  zona X 99–119 / Y 85–94 mm  ·  (30 uds, posiciones exactas en el CPL)
- [ ] **5×** `100n`, Condensador R_0402_1005Metric  ·  zona X 101–110 / Y 62–62 mm  ·  refs: C_DEC_MUX1, C_DEC_MUX2, C_DEC_MUX3, C_DEC_MUX4, C_DEC_MUX5
- [ ] **5×** `CD74HC4051`, Circuito integrado SOIC-16_3.9x9.9mm_P1.27mm  ·  zona X 90–119 / Y 55–55 mm  ·  refs: U_MUX1, U_MUX2, U_MUX3, U_MUX4, U_MUX5

**Fin etapa 3:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 4: Adquisicion (ADC de alta velocidad + antialiasing)  (14 comp. SMD)

Cadena de medida: filtro antialiasing, buffer y ADC AD9220 de alta velocidad.

- [ ] **2×** `100`, Resistencia R_0603_1608Metric  ·  zona X 72–78 / Y 130–130 mm  ·  refs: R_AAF_1, R_AAF_2
- [ ] **4×** `100n`, Condensador R_0402_1005Metric  ·  zona X 84–93 / Y 132–132 mm  ·  refs: C_DEC_ADC_1, C_DEC_ADC_2, C_DEC_ADC_3, C_DEC_ADC_4
- [ ] **2×** `100n`, Condensador R_0603_1608Metric  ·  zona X 101–105 / Y 124–124 mm  ·  refs: C_REF_ADC_1, C_REF_ADC_2
- [ ] **2×** `68p`, Condensador R_0402_1005Metric  ·  zona X 75–81 / Y 130–132 mm  ·  refs: C_AAF_1, C_AAF_2
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_ADC**  ·  pos (77.5, 124.5) mm
- [ ] **1×** `AD9220ARSZ`, Circuito integrado SOIC-28_7.5x17.9mm_P1.27mm  ·  ref **U_ADC_HS**  ·  pos (88.0, 124.5) mm
- [ ] **1×** `ADA4807-1`, Circuito integrado SOT-23-5  ·  ref **U_BUF_ADC**  ·  pos (70.0, 124.5) mm
- [ ] **1×** `AP2112K-5.0`, Circuito integrado SOT-23-5  ·  ref **U_LDO_5V_ADC**  ·  pos (74.0, 124.5) mm

**Fin etapa 4:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 5: Buffers analogicos y snubbers  (8 comp. SMD)

Buffers TL074 para sondeo analógico y redes snubber.

- [ ] **1×** `10`, Resistencia R_0603_1608Metric  ·  ref **R_SNUB_N**  ·  pos (55.5, 130.2) mm
- [ ] **1×** `10`, Resistencia R_0603_1608Metric  ·  ref **R_SNUB_P**  ·  pos (52.0, 130.2) mm
- [ ] **2×** `100n`, Condensador R_0402_1005Metric  ·  zona X 112–114 / Y 62–62 mm  ·  refs: C_DEC_BUF1, C_DEC_BUF2
- [ ] **1×** `1n`, Condensador R_0402_1005Metric  ·  ref **C_SNUB_P**  ·  pos (59.0, 130.2) mm
- [ ] **1×** `1n`, Condensador R_0402_1005Metric  ·  ref **C_SNUB_N**  ·  pos (61.5, 130.2) mm
- [ ] **2×** `TL074`, Circuito integrado SOIC-14_3.9x8.7mm_P1.27mm  ·  zona X 119–119 / Y 66–78 mm  ·  refs: U_BUF1, U_BUF2

**Fin etapa 5:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 6: Driver del soliton (VSOL) + bias  (17 comp. SMD)

Etapa de potencia que inyecta el pulso/soliton (MOSFETs + driver MIC4452) y la ferrita de bias de reserva.

- [ ] **1×** `1k`, Resistencia R_0603_1608Metric  ·  ref **R_VSOL_FB_LO**  ·  pos (17.5, 130.2) mm
- [ ] **1×** `1k`, Resistencia R_0603_1608Metric  ·  ref **R_VSOL_GATE_P**  ·  pos (44.0, 130.2) mm
- [ ] **1×** `1k`, Resistencia R_0603_1608Metric  ·  ref **R_VSOL_GATE_N**  ·  pos (47.5, 130.2) mm
- [ ] **1×** `4.7k`, Resistencia R_0603_1608Metric  ·  ref **R_VSOL_FB_HI**  ·  pos (14.0, 130.2) mm
- [ ] **10×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  zona X 124–141 / Y 55–57 mm  ·  (10 uds, posiciones exactas en el CPL)
- [ ] **1×** `IRF7416`, Transistor SOIC-8_3.9x4.9mm_P1.27mm  ·  ref **Q_PMOS_VSOL**  ·  pos (53.0, 124.5) mm
- [ ] **1×** `IRF7470`, Transistor SOIC-8_3.9x4.9mm_P1.27mm  ·  ref **Q_NMOS_VSOL**  ·  pos (60.0, 124.5) mm
- [ ] **1×** `MIC4452YM`, Circuito integrado SOIC-8_3.9x4.9mm_P1.27mm  ·  ref **U_DRV_VSOL**  ·  pos (46.0, 124.5) mm

**Fin etapa 6:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 7: Linea 1D (NLTL principal)  (194 comp. SMD)

La línea de transmisión no lineal 1D: 21 celdas L-C con varactor BB814, rectificador, LED indicador y buffers por celda.

- [ ] **21×** `100k`, Resistencia R_0603_1608Metric  ·  zona X 10–140 / Y 35–35 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **1×** `15k`, Resistencia R_0603_1608Metric  ·  ref **R_T_1D_IN_15K**  ·  pos (4.0, 39.3) mm
- [ ] **1×** `15k`, Resistencia R_0603_1608Metric  ·  ref **R_T_1D_OUT_15K**  ·  pos (147.0, 39.3) mm
- [ ] **21×** `470`, Resistencia R_0603_1608Metric  ·  zona X 10–140 / Y 28–28 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **1×** `49.9`, Resistencia R_0603_1608Metric  ·  ref **R_T_1D_IN_50**  ·  pos (4.0, 37.0) mm
- [ ] **1×** `49.9`, Resistencia R_0603_1608Metric  ·  ref **R_T_1D_OUT_50**  ·  pos (147.0, 37.0) mm
- [ ] **1×** `49.9`, Resistencia R_0603_1608Metric  ·  ref **R_INJ_1D_OUT**  ·  pos (143.0, 18.0) mm
- [ ] **1×** `49.9`, Resistencia R_0603_1608Metric  ·  ref **R_INJ_1D_IN**  ·  pos (7.0, 18.0) mm
- [ ] **21×** `100n`, Condensador R_0402_1005Metric  ·  zona X 10–140 / Y 33–33 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **21×** `1n`, Condensador R_0402_1005Metric  ·  zona X 10–140 / Y 39–39 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **10×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  zona X 124–141 / Y 51–53 mm  ·  (10 uds, posiciones exactas en el CPL)
- [ ] **21×** `BAT54`, Diodo/LED/varactor SOT-23  ·  zona X 10–140 / Y 37–37 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **10×** `BB814`, Diodo/LED/varactor SOT-23  ·  zona X 13–130 / Y 23–23 mm  ·  (10 uds, posiciones exactas en el CPL)
- [ ] **21×** `LED-red`, Diodo/LED/varactor LED_0603_1608Metric  ·  zona X 10–140 / Y 26–26 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **21×** `BC847B`, Transistor SOT-23  ·  zona X 10–140 / Y 30–30 mm  ·  (21 uds, posiciones exactas en el CPL)
- [ ] **21×** `BSS84`, Transistor SOT-23  ·  zona X 92–118 / Y 99–106 mm  ·  (21 uds, posiciones exactas en el CPL)

**Fin etapa 7:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 8: Cluster 2D (malla hexagonal)  (418 comp. SMD)

La malla hexagonal 2D de 37 nodos: misma celda que la 1D pero con inductor 0603 SMD; es la mayor parte del recuento.

- [ ] **36×** `100k`, Resistencia R_0603_1608Metric  ·  zona X 9–138 / Y 137–137 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **36×** `470`, Resistencia R_0603_1608Metric  ·  zona X 9–138 / Y 144–144 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **6×** `49.9`, Resistencia R_0603_1608Metric  ·  zona X 5–87 / Y 47–115 mm  ·  refs: R_T_2D_19, R_T_2D_20, R_T_2D_21, R_T_2D_22, R_T_2D_23, R_T_2D_24
- [ ] **36×** `100n`, Condensador R_0402_1005Metric  ·  zona X 9–138 / Y 139–139 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **36×** `1n`, Condensador R_0402_1005Metric  ·  zona X 9–138 / Y 147–147 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **6×** `1p`, Condensador R_0402_1005Metric  ·  zona X 5–87 / Y 47–115 mm  ·  refs: C_AC_n19, C_AC_n20, C_AC_n21, C_AC_n22, C_AC_n23, C_AC_n24
- [ ] **90×** `330n`, Inductor L_0603_1608Metric  ·  zona X 13–79 / Y 48–110 mm  ·  (90 uds, posiciones exactas en el CPL)
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_BIAS_2D_R1V**  ·  pos (135.6, 53.0) mm
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_BIAS_2D_C**  ·  pos (132.7, 53.0) mm
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_BIAS_2D_R2V**  ·  pos (138.5, 53.0) mm
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_BIAS_2D_R3M**  ·  pos (126.9, 55.0) mm
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_BIAS_2D_R3V**  ·  pos (124.0, 55.0) mm
- [ ] **1×** `BLM18AG-600R`, Ferrita R_0603_1608Metric  ·  ref **FB_BIAS_2D_R2M**  ·  pos (141.4, 53.0) mm
- [ ] **36×** `BAT54`, Diodo/LED/varactor SOT-23  ·  zona X 9–138 / Y 134–134 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **16×** `BB814`, Diodo/LED/varactor SOT-23  ·  zona X 13–79 / Y 73–113 mm  ·  (16 uds, posiciones exactas en el CPL)
- [ ] **6×** `BB814`, Diodo/LED/varactor SOT-23  ·  zona X 15–77 / Y 51–107 mm  ·  refs: D2D_OV19, D2D_OV20, D2D_OV21, D2D_OV22, D2D_OV23, D2D_OV24
- [ ] **36×** `LED-red`, Diodo/LED/varactor LED_0603_1608Metric  ·  zona X 13–79 / Y 50–108 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **36×** `BC847B`, Transistor SOT-23  ·  zona X 9–138 / Y 142–142 mm  ·  (36 uds, posiciones exactas en el CPL)
- [ ] **36×** `BSS84`, Transistor SOT-23  ·  zona X 92–118 / Y 106–116 mm  ·  (36 uds, posiciones exactas en el CPL)

**Fin etapa 8:** [ ] inspeccionada con lupa, sin puentes, todos los polarizados (diodos/LED/ICs) bien orientados.

## Etapa 9: Conectores, THT y elementos altos (al final)

Se sueldan **los últimos** porque son altos y/o pasantes y estorbarían al reflow del SMD. Incluye el inductor **air-core 1D bobinado a mano**.

- [ ] [Alimentacion y regulacion] **1×** `Jack-DC`, Conector BarrelJack_5.5x2.1mm  ·  ref **J_DC**  ·  pos (46.0, 4.5) mm
- [ ] [Control / MCU (Raspberry Pi Pico 2 W)] **1×** `1x16-2.54mm`, Conector PinHeader_1x16  ·  ref **J_HEADER**  ·  pos (146.5, 86.0) mm
- [ ] [Control / MCU (Raspberry Pi Pico 2 W)] **1×** `Push Button`, Pulsador SW_SPST_TL3342  ·  ref **BTN_RESET**  ·  pos (95.0, 76.5) mm
- [ ] [Control / MCU (Raspberry Pi Pico 2 W)] **1×** `USB-C`, Conector USB_C_Receptacle_GCT_USB4105  ·  ref **J_USB**  ·  pos (78.0, 4.5) mm
- [ ] [Driver del soliton (VSOL) + bias] **1×** `SMA-vert`, Conector SMA_Amphenol_132134-11_Vertical  ·  ref **J_SMA_VSOL**  ·  pos (6.0, 124.5) mm  ⚠️ RF: soldadura limpia, sin exceso de estaño en el pin central.
- [ ] [Linea 1D (NLTL principal)] **20×** `330n air-core`, Inductor L_AirCore_DIY_P5.08mm  ·  zona X 13–137 / Y 14–14 mm  ·  (20 uds, posiciones exactas en el CPL)  ⚠️ **Bobinar a mano** (330 nH air-core, paso 5.08 mm); ver nota al final.
- [ ] [Linea 1D (NLTL principal)] **1×** `1x3-2.54mm`, Conector PinHeader_1x03  ·  ref **J_JUMP_1D_OUT**  ·  pos (145.0, 31.0) mm
- [ ] [Linea 1D (NLTL principal)] **1×** `SMA-edge`, Conector SMA_Amphenol_132289_EdgeMount  ·  ref **J_SMA_1D_OUT**  ·  pos (150.0, 18.0) mm  ⚠️ RF: soldadura limpia, sin exceso de estaño en el pin central.
- [ ] [Linea 1D (NLTL principal)] **1×** `SMA-edge`, Conector SMA_Amphenol_132289_EdgeMount  ·  ref **J_SMA_1D_IN**  ·  pos (0.0, 18.0) mm  ⚠️ RF: soldadura limpia, sin exceso de estaño en el pin central.
- [ ] [Linea 1D (NLTL principal)] **1×** `1x3-2.54mm`, Conector PinHeader_1x03  ·  ref **J_JUMP_1D_IN**  ·  pos (4.0, 31.0) mm
- [ ] [Cluster 2D (malla hexagonal)] **6×** `1x2-2.54mm`, Conector PinHeader_1x02  ·  zona X 5–87 / Y 47–115 mm  ·  refs: J_JUMP_2D_19, J_JUMP_2D_20, J_JUMP_2D_21, J_JUMP_2D_22, J_JUMP_2D_23, J_JUMP_2D_24
- [ ] [Cluster 2D (malla hexagonal)] **6×** `SMA-vert`, Conector SMA_Amphenol_132134-11_Vertical  ·  zona X 5–87 / Y 47–115 mm  ·  refs: J_SMA_2D_19, J_SMA_2D_20, J_SMA_2D_21, J_SMA_2D_22, J_SMA_2D_23, J_SMA_2D_24  ⚠️ RF: soldadura limpia, sin exceso de estaño en el pin central.
- [ ] [Mezzanine, modo estatico y mecanica] **1×** `Mezzanine K2-K5`, Conector PinHeader_1x14  ·  ref **J_MEZZ**  ·  pos (110.0, 44.0) mm
- [ ] [Mezzanine, modo estatico y mecanica] **1×** `Static-mode shunts`, Conector PinHeader_2x06_P2.54mm_Vertical  ·  ref **J_STAT**  ·  pos (138.0, 44.0) mm

**Fin etapa 9:** [ ] conectores a escuadra, SMA firmes, headers rectos, air-core bien anclado.

## Etapa 10: Mecánica y puntos de prueba (no se sueldan)

- [ ] **3×** fiduciales, no se montan (referencia óptica de fábrica)
- [ ] **4×** taladros M3, coloca separadores/tornillos de montaje
- [ ] **62×** puntos de prueba (TestPoint_Pad_D1.5mm): pads de sondeo, no se montan

## Etapa 11: Encendido funcional y verificación

1. [ ] Inspección visual final con lupa de toda la placa (puentes, faltantes, orientaciones).
2. [ ] Continuidad: GND continuo; **ningún raíl en cortocircuito a GND** (mide con óhmetro antes de alimentar).
3. [ ] Alimenta y repite la PRUEBA DE ALIMENTACIÓN (raíles OK con todo montado).
4. [ ] Conecta USB-C y comprueba que el **Pico 2 W enumera** y carga el firmware.
5. [ ] Test de bias: el firmware barre el DAC R-2R; comprueba tensión en algún `TP1D`/`TP2D`.
6. [ ] Inyecta señal por `J_SMA_1D_IN` y observa salida en `J_SMA_1D_OUT` (osciloscopio).
7. [ ] LEDs de celda encienden según amplitud, indicador visual de propagación.

> Modo estático vs Kerr: con los **shunts de `J_STAT` puestos** = modo estático; con el **mezzanine K2-K5 en `J_MEZZ` y los shunts quitados** = modos dinámicos.

## Anexo: Inductor air-core 1D (bobinado a mano)

Los 20 inductores `L1D` de la línea 1D son **air-core de 330 nH** (no SMD) para minimizar pérdidas (DCR ≤ 0.16 Ω, clave para el experimento BHL):

- Hilo de cobre esmaltado ~0.5–0.6 mm, diámetro de bobina ~5 mm.
- ~8–10 espiras (ajustar a 330 nH; verificar con medidor LCR si es posible).
- Paso de pads 5.08 mm; lijar el esmalte de las patillas antes de soldar.
- Mantenerlos **separados entre sí** y del plano para no degradar Q.

## Recuento por subsistema

> Total de componentes de cada subsistema (SMD + THT juntos). Las etapas SMD y la etapa THT del cuerpo reparten estos mismos componentes según el orden de soldadura.

| Subsistema | Componentes |
|------------|------------:|
| Alimentacion y regulacion | 16 |
| Control / MCU (Raspberry Pi Pico 2 W) | 12 |
| DAC R-2R + multiplexado de bias | 70 |
| Adquisicion (ADC de alta velocidad + antialiasing) | 14 |
| Buffers analogicos y snubbers | 8 |
| Driver del soliton (VSOL) + bias | 18 |
| Linea 1D (NLTL principal) | 239 |
| Cluster 2D (malla hexagonal) | 467 |
| Mezzanine, modo estatico y mecanica | 13 |
| **TOTAL** | **857** |
