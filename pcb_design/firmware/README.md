# Firmware NLTL_Lite: Pico 2 W

Firmware MicroPython para Raspberry Pi Pico 2 W (RP2350) que controla el PCB (P2 / 150×150 mm) de forma autónoma: genera estímulos, captura señales, analiza, almacena y expone resultados por web.

El hardware está cableado para autonomía completa: excitación PIO+MIC4452+push-pull MOSFET (±18 V) y lectura por AD9220 10 MS/s. El backend del AD9220 está pendiente de implementar (ver pendientes abajo).

## Estructura

```
firmware/
├── main.py                 - entry point (arranca AP wifi + servidor)
├── config.py               - pins, calibración ADC/DAC, parámetros
├── hardware/               - drivers de bajo nivel
│   ├── bias.py             - 6 buses bias DC via R-2R + 74HC595
│   ├── mux.py              - CD74HC4051 8:1 readout
│   ├── adc.py              - ADC RP2350 + DMA + buffering
│   ├── pulse_gen.py        - generador pulsos via PIO
│   └── pio_programs.py     - programas PIO ensamblados
├── experiments/            - clases de experimento (uno por fenómeno)
│   ├── _base.py            - clase Experiment abstracta
│   ├── B1_soliton.py       - solitón 1D
│   ├── B2_horizonte.py     - horizonte BH 1D
│   ├── B4_BHL.py           - black hole laser 1D
│   ├── S1_schwarzschild.py - métrica radial 2D
│   ├── S3_orbitas.py       - deflexión / órbitas
│   ├── K1_kerr.py          - frame-dragging Kerr
│   └── ...
├── analysis/               - procesamiento on-board
│   ├── envelope.py         - envolvente Hilbert simplificada
│   ├── fit_expo.py         - ajuste exponencial (BHL Γ)
│   ├── crosscorr.py        - correlación cruzada (tiempos vuelo)
│   └── stats.py            - media, std, percentiles
├── storage/                - persistencia
│   ├── flash_log.py        - log circular en flash interna
│   └── sd_card.py          - CSV en microSD (opcional, SPI)
└── ui/                     - interfaz web
    ├── webserver.py        - servidor HTTP + REST + WebSocket
    ├── api.py              - endpoints /api/...
    └── static/             - assets servidos al navegador
        ├── index.html
        ├── app.js          - lógica frontend (fetch + uPlot)
        └── style.css
```

## Arranque

1. Conectar Pico 2 W al PCB (header J1).
2. Encender alimentación principal (12 V, los reguladores generan +3.3/+5/+18 V).
3. LED on-board parpadea 3 veces cuando el AP wifi `NLTL_Lite` está activo.
4. Conectar al SSID `NLTL_Lite` (sin contraseña).
5. Navegador en `http://192.168.4.1`.
6. Seleccionar experimento, pulsar "Run" y ver resultados en vivo.

## Formato de datos

Cada ejecución genera un CSV con cabecera de metadatos:

```csv
# experiment: B4_BHL
# date: 2026-05-16T14:23:10
# bias_V: 2.0
# V_sol_V: 18.0
# N_runs: 16
# git_sha: a1b2c3d
# firmware: v0.1
# ---
t_ns, n0, n5, n10, n15, n20
0.0, 0.001, 0.000, 0.000, 0.000, 0.000
...
```

Descargable por `/api/data/<run_id>.csv` o copiando a microSD si está insertada.

## Pendientes de bring-up

1. **Backend AD9220** (`adc._init_ext_ad9220`) lanza `NotImplementedError`. El default lee el SAR interno (GP26), que no está conectado al mux. Hay que enrutar la lectura por SPI al AD9220.
2. **Pines de bias** en `config.py` deben reconciliarse con el esquemático (CLK/LATCH/OE del 74HC595).
3. **`mux.py`** necesita reescribirse con el modelo real (5× CD74HC4051, enable por mux, `NODE_TO_MUX` con el layout final).
4. El muestreo de tiempo equivalente (resolución fina < 100 ns) está pendiente de implementar.
