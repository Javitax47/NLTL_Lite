"""
pulse_gen.py — generación de pulsos vía PIO state machines.

4 canales independientes:
    A     → buffer MIC4452 → V_sol_L (push-pull MOSFET +18V, polaridad +)
    B     → buffer MIC4452 → V_sol_R (polaridad -, lado opuesto del 1D)
    PERT  → perturbación pequeña vía Cap acoplo (BHL trigger, 0.3V/2ns)
    PROBE → CW sinusoidal aproximada para barrido frecuencias

Cada canal usa una PIO state machine que ejecuta el patrón:
    delay → rise → high → fall → off
con resoluciones de ~6.7 ns (clock 150 MHz).

API:
    init()
    pulse(channel, width_ns, delay_ns=0, polarity=1)
    burst(channel, width_ns, period_ns, n_pulses)
    cw(channel, freq_hz)
    stop_all()
"""
import machine

import config
from hardware import pio_programs


CHANNELS = {"A": None, "B": None, "PERT": None, "PROBE": None}

_PIN_MAP = {
    "A": config.PIN_PULSE_OUT_A,
    "B": config.PIN_PULSE_OUT_B,
    "PERT": config.PIN_PULSE_OUT_PERT,
    "PROBE": config.PIN_PULSE_OUT_PROBE,
}


def init():
    import rp2
    for i, (name, pin_no) in enumerate(_PIN_MAP.items()):
        pin = machine.Pin(pin_no, machine.Pin.OUT, value=0)
        sm = rp2.StateMachine(i, pio_programs.pulse_prog,
                              freq=150_000_000, set_base=pin, sideset_base=pin)
        CHANNELS[name] = sm
    stop_all()


def pulse(channel: str, width_ns: int, delay_ns: int = 0, polarity: int = 1):
    """Dispara un pulso único. polarity 1 = up, -1 = inverted (logic)."""
    sm = CHANNELS[channel]
    if sm is None:
        raise RuntimeError("pulse_gen no inicializado")
    cycles_high = max(1, width_ns * 150 // 1000)   # ns → ciclos PIO
    cycles_delay = max(0, delay_ns * 150 // 1000)
    # FIFO format: [delay_cycles][high_cycles] como words
    sm.active(0)
    sm.restart()
    sm.put(cycles_delay)
    sm.put(cycles_high)
    sm.active(1)


def burst(channel: str, width_ns: int, period_ns: int, n_pulses: int):
    """Tren periódico. Implementación: loop en CPU + pulse()."""
    # NOTA: para timing ajustado <100ns jitter, ampliar pio_programs.pulse_prog
    # con loop interno y cargar (n_pulses, width, period) en FIFO.
    import time
    for _ in range(n_pulses):
        pulse(channel, width_ns)
        time.sleep_us(max(0, (period_ns - width_ns) // 1000))


def cw(channel: str, freq_hz: float):
    """CW cuadrada (placeholder de sine). Útil para sweep dispersión."""
    period_ns = int(1e9 / freq_hz)
    width_ns = period_ns // 2
    # TODO: usar una SM con loop infinito autopullando period/width
    burst(channel, width_ns, period_ns, n_pulses=10_000)


def stop_all():
    for sm in CHANNELS.values():
        if sm is not None:
            sm.active(0)
