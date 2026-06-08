# pcb_design/: Diseño final del PCB NLTL_Lite (P2 / v1.6)

Carpeta con todo lo necesario para fabricar, montar y operar el PCB.
Para el proceso de montaje paso a paso, ver [`GUIA_MONTAJE.md`](GUIA_MONTAJE.md).

## Estado de referencia (2026-05-31)

- **PCB:** 150×150 mm, 4 capas (F.Cu señal/RF · In1.Cu GND · In2.Cu BIAS · B.Cu GND), FR-4, stackup estándar JLC.
- **Componentes:** 857 (línea 1D de 20 celdas con inductores air-core DIY ≤0.16 Ω + varactores BB814, malla 2D de 37 nodos con inductores SMD LQW18AN331J 0603, 57 LED, 57 Schottky, electrónica de control).
- **Coste:** ~€159 completo (incluye Pico 2 W y mezzanine).
- **Autonomía:** completa on-board sin osciloscopio ni generador externo (PIO+driver+MOSFET para excitación, Pico+74HC595+R-2R+varactores para bias, BSS84+5×CD74HC4051+ADA4807+AD9220 10 MS/s para lectura).
- **Kerr K2–K5:** mezzanine enchufable (daughterboard de bias rotante a 6 fases 25 MHz por PIO).
- **DRC:** ambos boards a 0 errores; 280 pistas/vías críticas locked. Pendiente el ruteo no-crítico (autorouter) y Fill zones.

## Trabajo en KiCad

El proyecto KiCad vive en [`kicad/`](kicad/) (`NLTL_Lite.kicad_pcb` placa principal + `NLTL_Mezz.kicad_pcb` mezzanine). Las 280 pistas/vías críticas (cadena RF de la línea 1D y alimentación de las 6 fases MEZZ) están locked: no moverlas. El resto del ruteo no-crítico se completa con Fill zones + autorouter. Tras cualquier cambio, correr DRC (objetivo: 0 errores en ambos boards).

## Archivos

| Archivo | Función |
|---|---|
| `GUIA_MONTAJE.md` | Guía de montaje paso a paso (12 etapas, listas de verificación, pruebas de alimentación) |
| `kicad/NLTL_Lite.kicad_pcb` | Placa principal (proyecto KiCad) |
| `kicad/NLTL_Mezz.kicad_pcb` | Mezzanine K2–K5 (proyecto KiCad) |
| `jlc_cpl_main.csv` / `jlc_bom_main.csv` | Ficheros de ensamblaje JLCPCB (placa principal) |
| `jlc_cpl_mezz.csv` / `jlc_bom_mezz.csv` | Ficheros de ensamblaje JLCPCB (mezzanine) |
| `firmware/` | Firmware MicroPython del Pico 2 W |

## Flujo de fabricación (resumen)

1. Abrir el proyecto en KiCad. DRC inicial: 0 errores, críticas locked.
2. Fill zones + autorouter para el ruteo no-crítico. DRC de nuevo.
3. Plot Gerbers + drill. Exportar CPL y BOM para JLCPCB (PCBA SMD + THT a mano).
4. Soldar a mano la lista THT: SMA, headers, Pico, 20 inductores air-core, 33 BB814.
5. Power-on (raíles +12/+8/+5/+3V3, <100 mA). Desplegar firmware. WiFi `NLTL_Lite`.
6. Calibrar bias/ADC/varactores y operar por web.

## Pendientes antes del bring-up

1. El backend del AD9220 (L3) está sin implementar en el firmware (`adc._init_ext_ad9220` lanza NotImplementedError). El mapa de pines de `config.py` también debe reconciliarse con el esquemático (bias CLK/LATCH/OE, modelo de mux). Es el trabajo nº1 antes de medir.
2. BHL sub-umbral: Γ_neto = +0.33/µs con inductor air-core real, amplifica pero no lasea (Γ_anillo = -0.58/µs < 0). Cruzar el umbral requeriría inductores de menor DCR.
3. LCSC pendientes en la mezzanine: revisar filas con nota `VERIFICAR` en `jlc_bom_mezz.csv` (incl. AD8054) antes de encargar.
