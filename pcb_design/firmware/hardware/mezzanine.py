"""
mezzanine.py — driver del bias rotante 6 fases (experimentos K2-K5).

El mezzanine es una daughterboard enchufable (placa NLTL_Mezz) que convierte
3 ondas cuadradas de fase del Pico (0/60/120 deg, GP13/14/15) en el bias rotante
que las simulaciones K2-K5 exigen en el anillo exterior:

    V_i(t) = 4.0 + 3.0 * sin(2*pi*25MHz*t + i*60deg),  i = 0..5  (vtx 19..24)

El Pico SOLO genera las 3 fases base con una maquina PIO (sideset 3-bit, 1 tick =
60 deg, 25 MHz exacto a 150 MHz). El mezzanine filtra a senoidal (bandpass LC),
desplaza a 4.0+-3.0 V e invierte para las fases 180/240/300. La FASE es exacta
(la fija el PIO); la amplitud es aproximada (filtro pasivo, trim en banco).

Tres modos (= las 3 configs de sim_K2):
    start_rotation(+1)  -> CCW (Omega>0): metrica rota anti-horario.
    start_rotation(-1)  -> CW  (Omega<0): metrica rota horario.
    stop()              -> Omega=0: el carrier decae y las 6 salidas del
                           mezzanine se asientan a 4.0 V DC (VREF) = control.

REQUISITO HW: mezzanine ENCHUFADO en J_MEZZ y los 6 shunts de J_STAT QUITADOS.
Con el mezzanine fuera (shunts puestos) los 6 catodos van a VK_2D_R3V (bias DC
estatico) y NINGUN experimento Kerr rotante es posible (solo K1 y no-Kerr).

API:
    init()                          deja la SM creada e inactiva (salidas 4V DC)
    start_rotation(direction=+1, carrier_mhz=None)
    stop()                          Omega=0 (control)
    is_running() -> bool
    status() -> dict
"""
import machine
import rp2

import config
from hardware import pio_programs


_sm = None
_state = "off"          # "off" | "CCW" | "CW"
_carrier_mhz = config.MEZZ_CARRIER_MHZ


def _sm_freq_hz(carrier_mhz: float) -> int:
    """Frecuencia de ejecucion de la SM: 6 ticks por periodo de portadora."""
    # Salida = freq_SM / 6. Para 25 MHz -> 150 MHz (div=1, maximo). carrier>25
    # es imposible (clamp): el sys clk del RP2350 es 150 MHz.
    c = max(1.0, min(config.MEZZ_PIO_SYS_MHZ / 6.0, float(carrier_mhz)))
    return int(round(c * 6.0 * 1e6))


def init():
    """Crea la state machine (inactiva). Salidas del mezzanine ~4.0 V DC."""
    global _sm, _state
    # Las 3 fases salen por pines consecutivos a partir de PIN_MEZZ_PH0.
    base = machine.Pin(config.PIN_MEZZ_PH0)
    _sm = rp2.StateMachine(
        config.MEZZ_PIO_SM, pio_programs.kerr_phase_ccw,
        freq=_sm_freq_hz(config.MEZZ_CARRIER_MHZ), sideset_base=base)
    _sm.active(0)
    _state = "off"


def start_rotation(direction: int = +1, carrier_mhz: float = None):
    """
    Arranca el bias rotante.
        direction  +1 = CCW (Omega>0), -1 = CW (Omega<0)
        carrier_mhz  portadora (default config.MEZZ_CARRIER_MHZ = 25 MHz);
                     <25 reduce el acoplo via el bandpass (spin efectivo menor).
    Reconstruye la SM con el programa del sentido pedido (el sentido se fija por
    el orden temporal del sideset, no se puede invertir en caliente sin recrear).
    """
    global _sm, _state, _carrier_mhz
    _carrier_mhz = carrier_mhz if carrier_mhz else config.MEZZ_CARRIER_MHZ
    prog = (pio_programs.kerr_phase_ccw if direction >= 0
            else pio_programs.kerr_phase_cw)
    if _sm is not None:
        _sm.active(0)
    base = machine.Pin(config.PIN_MEZZ_PH0)
    _sm = rp2.StateMachine(
        config.MEZZ_PIO_SM, prog,
        freq=_sm_freq_hz(_carrier_mhz), sideset_base=base)
    _sm.active(1)
    _state = "CCW" if direction >= 0 else "CW"


def stop():
    """Para la rotacion. Modo control Omega=0 (salidas decaen a 4.0 V DC)."""
    global _state
    if _sm is not None:
        _sm.active(0)
    _state = "off"


def is_running() -> bool:
    return _state in ("CCW", "CW")


def status() -> dict:
    return {
        "state": _state,                       # off | CCW | CW
        "carrier_mhz": _carrier_mhz,
        "v_offset": config.MEZZ_V_OFFSET,
        "v_amp": config.MEZZ_V_AMP,
        "out_to_vtx": config.MEZZ_OUT_TO_VTX,
    }
