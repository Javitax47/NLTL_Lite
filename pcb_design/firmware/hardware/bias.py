"""
bias.py — 6 buses bias DC controlados vía 74HC595 + R-2R DAC.

Cada bus tiene un R-2R 8-bit cuyo nibble alto/bajo viene de la cascada de
shift registers. Se hace shift de 48 bits (8 por bus × 6) y se latchea de
una vez.

API:
    init()                   inicializa pines (estado seguro = 0V)
    set(name, volts)         setea un bus por nombre ("Vk2m", ...)
    set_all(volts)           setea todos al mismo valor
    get(name) -> float       devuelve la última tensión seteada (cache)
    flush()                  push de la cache al hardware (latch SR)
"""
import machine
import time

import config


_pin_data = None
_pin_clk = None
_pin_latch = None
_pin_oe = None
_cache = {n: 0.0 for n in config.BIAS_BUS_NAMES}


def init():
    global _pin_data, _pin_clk, _pin_latch, _pin_oe
    _pin_data = machine.Pin(config.PIN_BIAS_SR_DATA, machine.Pin.OUT, value=0)
    _pin_clk = machine.Pin(config.PIN_BIAS_SR_CLK, machine.Pin.OUT, value=0)
    _pin_latch = machine.Pin(config.PIN_BIAS_SR_LATCH, machine.Pin.OUT, value=0)
    _pin_oe = machine.Pin(config.PIN_BIAS_SR_OE, machine.Pin.OUT, value=1)
    set_all(0.0)
    _pin_oe.value(0)   # habilita outputs tras setear ceros


def _volts_to_code(volts: float, bus_idx: int) -> int:
    g = config.BIAS_CAL_GAIN[bus_idx]
    o = config.BIAS_CAL_OFFSET[bus_idx]
    v_corr = (volts - o) / g
    full = (1 << config.BIAS_DAC_BITS) - 1
    code = round((v_corr / config.BIAS_VREF_MAX_V) * full)
    return max(0, min(full, code))


def set(name: str, volts: float):
    if name not in _cache:
        raise ValueError(f"Bus '{name}' no existe. Buses: {config.BIAS_BUS_NAMES}")
    _cache[name] = volts
    flush()


def set_all(volts: float):
    for n in _cache:
        _cache[n] = volts
    flush()


def get(name: str) -> float:
    return _cache[name]


def flush():
    """Empuja toda la cache (6 bytes) por el shift register y latchea."""
    codes = [
        _volts_to_code(_cache[name], i)
        for i, name in enumerate(config.BIAS_BUS_NAMES)
    ]
    # MSB first, último bus primero (porque cascada termina en el más lejano)
    for code in reversed(codes):
        for bit in range(7, -1, -1):
            _pin_data.value((code >> bit) & 1)
            _pin_clk.value(1)
            _pin_clk.value(0)
    _pin_latch.value(1)
    _pin_latch.value(0)


def schwarzschild_profile():
    """Carga el perfil radial usado en S1/B4 (validado en simulación)."""
    profile = {"Vkc": 0.0, "Vk1v": 1.0, "Vk2m": 2.0,
               "Vk2v": 3.0, "Vk3m": 6.0, "Vk3v": 8.0}
    for k, v in profile.items():
        _cache[k] = v
    flush()


def uniform_profile(volts: float = 2.0):
    set_all(volts)
