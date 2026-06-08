"""
adc.py — captura ADC.

Dos backends:
    * `internal`: SAR del RP2350. 12-bit, ~500 kS/s usable single-shot,
      ~2 MS/s con DMA y FIFO. Suficiente para B1/S1/D1 hasta ~50 MHz.
    * `ext_ad9220` (L3 opcional): 10 MS/s 12-bit por SPI/PIO. Para BHL
      donde el solitón tiene componentes >30 MHz.

API:
    init()
    read_quick(pin) -> float        un sample bloqueante (volts)
    capture_burst(node, n_samples, fs_hz) -> array.array('H')
    capture_multi(nodes, n_samples, fs_hz) -> dict[node] = array
"""
import array
import time
import machine

import config


_adc_internal = None
_backend = "internal"


def init(backend: str = "internal"):
    global _adc_internal, _backend
    _backend = backend
    _adc_internal = machine.ADC(config.PIN_ADC_INTERNAL)
    if backend == "ext_ad9220":
        _init_ext_ad9220()


def _init_ext_ad9220():
    # TODO: configurar PIO SPI a 10 MHz, CS en PIN_ADC_EXT_CS
    raise NotImplementedError("Backend AD9220 — pendiente milestone L3")


def read_quick(pin: int = None) -> float:
    """Single sample, blocking. Devuelve volts ya calibrados."""
    raw = _adc_internal.read_u16()      # 0..65535
    counts = raw >> 4                   # → 12-bit equivalente
    return config.ADC_CAL_GAIN * counts + config.ADC_CAL_OFFSET


def capture_burst(node_name: str, n_samples: int, fs_hz: int):
    """
    Captura n_samples del nodo dado a fs_hz.

    Implementación L1 (sync polling) — válida hasta ~200 kHz reales.
    Para fs>500kHz usar la versión PIO+DMA que está como TODO.
    """
    from hardware import mux
    mux.select(node_name)
    time.sleep_us(mux.settle_us())

    buf = array.array('H', [0] * n_samples)
    period_us = max(1, int(1_000_000 // fs_hz))
    t0 = time.ticks_us()
    for i in range(n_samples):
        target = time.ticks_add(t0, i * period_us)
        while time.ticks_diff(target, time.ticks_us()) > 0:
            pass
        buf[i] = _adc_internal.read_u16()
    return buf


def capture_burst_dma(node_name: str, n_samples: int, fs_hz: int):
    """
    Captura rápida vía PIO+DMA. Hasta ~2 MS/s.
    TODO: implementar tras validación L1 — usa pio_programs.adc_clock_sm
    + machine.mem32 DMA channel programming.
    """
    raise NotImplementedError("DMA capture — milestone L2")


def capture_multi(node_names, n_samples: int, fs_hz: int) -> dict:
    """Captura secuencial multi-nodo. Para captura sincrona usar PIO multi-canal."""
    out = {}
    for n in node_names:
        out[n] = capture_burst(n, n_samples, fs_hz)
    return out


def to_volts(buf) -> list:
    g, o = config.ADC_CAL_GAIN, config.ADC_CAL_OFFSET
    return [g * (s >> 4) + o for s in buf]
