"""
mux.py — 8 CD74HC4051 (8:1 analog mux) para muestrear 57 nodos del PCB.

Bancos:
    bank 0 → nodos n0..n7   (1D cells)
    bank 1 → nodos n8..n15
    bank 2 → n16..n23
    bank 3 → n24..n31
    bank 4 → n32..n36 + 3 sondas auxiliares
    bank 5 → 1D ring taps (nodos del cable coaxial)
    bank 6 → señales de servicio (V_sol monitor, +18V monitor, etc.)
    bank 7 → reservado

Solo un mux activo a la vez (3 GPIO seleccionan el banco). La salida común
de los muxes va al ADC interno del RP2350 (o al AD9220 externo si L3).
"""
import machine

import config


_pin_s = []
_pin_en = None
_pin_bank = []
_current_bank = -1
_current_ch = -1


# Mapa nodo → (bank, channel) — se rellena tras layout final
NODE_TO_MUX = {
    # 1D cells
    **{f"n{i}": (0, i) for i in range(8)},
    **{f"n{i+8}": (1, i) for i in range(8)},
    # 2D extra
    **{f"n{i+16}": (2, i) for i in range(8)},
    **{f"n{i+24}": (3, i) for i in range(8)},
    **{f"n{i+32}": (4, i) for i in range(5)},
    # ring taps
    "ring_a": (5, 0), "ring_b": (5, 1), "ring_c": (5, 2), "ring_d": (5, 3),
    # service rails
    "V_sol_mon": (6, 0), "V18_mon": (6, 1), "V5_mon": (6, 2), "V33_mon": (6, 3),
}


def init():
    global _pin_s, _pin_en, _pin_bank
    _pin_s = [
        machine.Pin(config.PIN_MUX_S0, machine.Pin.OUT, value=0),
        machine.Pin(config.PIN_MUX_S1, machine.Pin.OUT, value=0),
        machine.Pin(config.PIN_MUX_S2, machine.Pin.OUT, value=0),
    ]
    _pin_en = machine.Pin(config.PIN_MUX_EN, machine.Pin.OUT, value=1)  # disabled
    _pin_bank = [machine.Pin(p, machine.Pin.OUT, value=0)
                 for p in config.PIN_MUX_BANK_SEL]


def select(node_name: str):
    """Conecta el nodo al pin del ADC."""
    global _current_bank, _current_ch
    if node_name not in NODE_TO_MUX:
        raise ValueError(f"Nodo '{node_name}' no mapeado")
    bank, ch = NODE_TO_MUX[node_name]
    _select_raw(bank, ch)
    _current_bank, _current_ch = bank, ch


def _select_raw(bank: int, ch: int):
    _pin_en.value(1)                # disable mientras cambia
    for i in range(3):
        _pin_bank[i].value((bank >> i) & 1)
        _pin_s[i].value((ch >> i) & 1)
    _pin_en.value(0)


def settle_us() -> int:
    """Tiempo de asentamiento típico tras cambio de canal."""
    return 5    # CD74HC4051 con carga capacitiva pequeña
