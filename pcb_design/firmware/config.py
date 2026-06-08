"""
config.py — pines, calibración y parámetros globales del PCB (placa P2, v1.6).

Las asignaciones de GPIO se corresponden con el conector J1 (header 20-pin
hacia el Pico 2 W) tal como está documentado en MANUAL_FINAL.md.
"""

# ---------------------------------------------------------------------------
# Versión
# ---------------------------------------------------------------------------
FIRMWARE_VERSION = "0.1.0-scaffold"
PCB_VERSION = "v1.6"

# ---------------------------------------------------------------------------
# WiFi AP
# ---------------------------------------------------------------------------
WIFI_SSID = "NLTL_Lite"
WIFI_PASSWORD = ""          # AP abierto; cambiar si se expone fuera del banco
WIFI_CHANNEL = 6

# ---------------------------------------------------------------------------
# Pinout (GPIO numbers en la RP2350)
# ---------------------------------------------------------------------------

# 6 buses bias DC — vía 2× 74HC595 cascada (R-2R 8-bit DAC por bus)
PIN_BIAS_SR_DATA = 2        # SER  (shift register)
PIN_BIAS_SR_CLK = 3         # SRCLK
PIN_BIAS_SR_LATCH = 4       # RCLK
PIN_BIAS_SR_OE = 5          # /OE (active low)

BIAS_BUS_NAMES = ["Vkc", "Vk1v", "Vk2m", "Vk2v", "Vk3m", "Vk3v"]
BIAS_VREF_MAX_V = 10.0       # con buffer opamp después del R-2R
BIAS_DAC_BITS = 8

# Mux 8:1 readout (lee 8 nodos de 57)
# OJO (reconciliacion v1.5 -> P2): el hardware actual (segun el esquematico)
# enruta SOLO 3 lineas de seleccion de mux: MUX_SEL_A/B/C = GP10/11/12, que
# coinciden con S0/S1/S2 de abajo. El enable y el bank-select de la v1.5
# (GP13/14/15) CHOCAN con las 3 fases del mezzanine K2-K5 (ver MEZZANINE abajo),
# que en P2 SON GP13/14/15. Por eso EN/BANK se mueven a GPIO libres del esquematico
# como PLACEHOLDER hasta cerrar el readout final de P2. No deben volver a
# GP13/14/15 mientras el mezzanine los use.
PIN_MUX_S0 = 10
PIN_MUX_S1 = 11
PIN_MUX_S2 = 12
PIN_MUX_EN = 16             # PLACEHOLDER P2 (era GP13, ahora MEZZ_PH0)
PIN_MUX_BANK_SEL = [26, 27, 28]   # PLACEHOLDER P2 (eran GP14/15/16)

# ADC (RP2350 SAR interno + opcional AD9220 externo SPI)
PIN_ADC_INTERNAL = 26        # ADC0 del RP2350 (12-bit, hasta 500 kS/s usable)
PIN_ADC_EXT_CS = 17          # AD9220 (L3, opcional)
PIN_ADC_EXT_SCK = 18
PIN_ADC_EXT_MISO = 19

# Generador de pulsos (PIO)
PIN_PULSE_OUT_A = 6          # pulso digital → buffer MIC4452 (V_sol L)
PIN_PULSE_OUT_B = 7          # pulso digital → buffer MIC4452 (V_sol R)
PIN_PULSE_OUT_PERT = 8       # perturbación pequeña (BHL trigger)
PIN_PULSE_OUT_PROBE = 9      # sonda CW para barrido frecuencias

# ---------------------------------------------------------------------------
# MEZZANINE K2-K5 (bias rotante 6 fases) — daughterboard enchufable
# ---------------------------------------------------------------------------
# El mezzanine (daughterboard enchufable) genera el bias rotante que
# las simulaciones K2-K5 exigen: V_i(t) = 4.0 + 3.0*sin(2*pi*25MHz*t + i*60deg)
# en los 6 vertices del anillo exterior (des-emparejados, catodos VK_2D_OV_19..24).
#
# El Pico solo aporta 3 ONDAS CUADRADAS de fase (0/60/120 deg) por PIO; el
# mezzanine las filtra a senoidal (bandpass LC 25MHz), las desplaza a 4.0+-3.0V
# y deriva las 3 fases restantes (180/240/300) por inversion analogica. La FASE
# (el observable critico de frame-dragging) es EXACTA porque la fija el PIO;
# la AMPLITUD (~3.0V) es aproximada (filtro pasivo) y se ajusta en banco.
#
# GP13/14/15 = 3 GPIO CONSECUTIVOS -> una sola maquina PIO con sideset de 3 bits
# genera las 3 fases con 1 tick = 60 deg (clk 150MHz / 6 = 25MHz exacto).
PIN_MEZZ_PH0   = 13          # GP13 -> J_MEZZ.2 -> bandpass fase 0deg   (vtx 19)
PIN_MEZZ_PH60  = 14          # GP14 -> J_MEZZ.3 -> bandpass fase 60deg  (vtx 20)
PIN_MEZZ_PH120 = 15          # GP15 -> J_MEZZ.4 -> bandpass fase 120deg (vtx 21)
# (deben ser consecutivos: el sideset PIO ataca PIN_MEZZ_PH0 + 0,1,2)

MEZZ_PIO_SM      = 4         # PIO1 SM0 (PIO0 SM0-3 los usa pulse_gen)
MEZZ_CARRIER_MHZ = 25.0      # portadora = centro del bandpass del mezzanine
MEZZ_PIO_SYS_MHZ = 150.0     # clk del sistema RP2350 (6 ticks/periodo => 25MHz)
MEZZ_V_OFFSET    = 4.0       # offset DC del bias rotante (divisor 10k/10k preciso)
MEZZ_V_AMP       = 3.0       # amplitud nominal (aprox; trim por R_F/R_FI en banco)
MEZZ_V_INNER     = 2.0       # bias estatico DC de los anillos interiores (K2-K5)
# Mapa fase de salida -> vertice exterior (OUTER_VTX en orden angular 60deg):
MEZZ_OUT_TO_VTX  = {0: 19, 60: 20, 120: 21, 180: 22, 240: 23, 300: 24}
# Requisito operativo K2-K5: mezzanine ENCHUFADO en J_MEZZ y los 6 shunts de
# J_STAT QUITADOS (en estatico/no-Kerr van puestos: atan VK_2D_OV_* a VK_2D_R3V).

# I/O auxiliar
PIN_LED_USER = 25            # LED on-board (RP2350)
PIN_SD_CS = 20               # microSD (SPI1)
PIN_SD_SCK = 21
PIN_SD_MOSI = 22
PIN_SD_MISO = 23

# ---------------------------------------------------------------------------
# Calibración (placeholder — se actualiza tras el primer power-on)
# ---------------------------------------------------------------------------
# ADC: V_real = ADC_CAL_GAIN * adc_counts + ADC_CAL_OFFSET
ADC_CAL_GAIN = 3.3 / 4095.0
ADC_CAL_OFFSET = 0.0

# Bias DAC: count = round((V_target / BIAS_VREF_MAX_V) * (2**BIAS_DAC_BITS - 1))
BIAS_CAL_GAIN = [1.0] * 6    # corrección por bus (medido con DMM)
BIAS_CAL_OFFSET = [0.0] * 6

# ---------------------------------------------------------------------------
# Constantes físicas del PCB (de pcb_design/MANUAL_FINAL.md)
# ---------------------------------------------------------------------------
N_CELLS_1D = 20
N_NODES_2D = 37
N_RINGS_2D = 3

CELL_INDUCTANCE_NH = 330     # air-core DIY (1D) / LQW18AN331J 0603 (2D)
CELL_VARACTOR = "BB814"
CELL_DCR_OHM = 0.15          # air-core 1D (~0.15 Ω); LQW18 2D ~0.8 Ω

# Velocidad de fase típica (v_phi en km/s) — calibrar tras fab
V_PHI_BIAS_2V_KMS = 880.0
V_PHI_BIAS_8V_KMS = 1100.0

# ---------------------------------------------------------------------------
# Storage
# ---------------------------------------------------------------------------
FLASH_LOG_PATH = "/runs"     # filesystem interno
SD_MOUNT_POINT = "/sd"
MAX_RUNS_FLASH = 50          # rotación FIFO si se llena
