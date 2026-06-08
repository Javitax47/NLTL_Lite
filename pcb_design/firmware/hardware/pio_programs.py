"""
pio_programs.py — programas PIO ensamblados.

PIO de la RP2350 corre a hasta 150 MHz (6.67 ns/cycle). Aquí definimos:
    * pulse_prog        — pulso configurable por FIFO (delay + high)
    * adc_clock_prog    — clock + capture trigger (futuro, para DMA ADC)
    * cw_prog           — onda cuadrada infinita auto-pull (TODO)
"""
import rp2


@rp2.asm_pio(set_init=rp2.PIO.OUT_LOW, sideset_init=rp2.PIO.OUT_LOW)
def pulse_prog():
    """
    Espera cycles_delay (FIFO word 1), luego cycles_high (FIFO word 2).
    Después permanece en bajo hasta el siguiente reset.
    """
    pull()              # delay_cycles
    mov(x, osr)
    pull()              # high_cycles
    mov(y, osr)
    label("wait_delay")
    jmp(x_dec, "wait_delay")
    set(pins, 1)        # rising edge
    label("hold_high")
    jmp(y_dec, "hold_high")
    set(pins, 0)        # falling edge
    wrap_target()
    nop()
    wrap()


@rp2.asm_pio(set_init=rp2.PIO.OUT_LOW)
def adc_clock_prog():
    """Clock SCK del AD9220 a fs/2 + trigger DMA. Placeholder."""
    wrap_target()
    set(pins, 1)
    set(pins, 0)
    wrap()


# ---------------------------------------------------------------------------
# Bias rotante 6 fases para K2-K5 (mezzanine).
# ---------------------------------------------------------------------------
# Genera 3 cuadradas de 25 MHz desfasadas 0/60/120 deg sobre 3 pines sideset
# consecutivos (PIN_MEZZ_PH0 + 0,1,2 = GP13/14/15). El mezzanine las filtra a
# senoidal e invierte para sacar las 6 fases (0..300 deg) que rotan la metrica.
#
# A 150 MHz: periodo de 25 MHz = 40 ns = 6 ticks PIO; 60 deg = 1 tick. El loop
# son 6 nop()+sideset (1 ciclo c/u) => 6 ticks/vuelta => 25 MHz EXACTO. Cada
# tick fija el patron 3-bit de las 3 fases (bit0=PH0, bit1=PH60, bit2=PH120):
#   tick  : PH0 PH60 PH120 -> word
#    0    :  1   0    0    -> 0b001  (cada cuadrada en alto medio periodo=3 ticks)
#    1    :  1   1    0    -> 0b011
#    2    :  1   1    1    -> 0b111
#    3    :  0   1    1    -> 0b110
#    4    :  0   0    1    -> 0b100
#    5    :  0   0    0    -> 0b000
# La secuencia CCW = [1,3,7,6,4,0]; invertir el orden temporal da CW (la onda
# gira al reves => arrastre frame-dragging opuesto). Dos programas, se elige por
# sentido al (re)crear la state machine. Parar la SM => las salidas del mezzanine
# decaen a 4.0 V DC (VREF) = el control Omega=0 honesto de las sims K2.

@rp2.asm_pio(sideset_init=(rp2.PIO.OUT_LOW,) * 3)
def kerr_phase_ccw():
    """3 fases 25 MHz, sentido CCW (Omega > 0). 1 tick = 60 deg."""
    wrap_target()
    nop().side(0b001)   # tick 0
    nop().side(0b011)   # tick 1
    nop().side(0b111)   # tick 2
    nop().side(0b110)   # tick 3
    nop().side(0b100)   # tick 4
    nop().side(0b000)   # tick 5
    wrap()


@rp2.asm_pio(sideset_init=(rp2.PIO.OUT_LOW,) * 3)
def kerr_phase_cw():
    """3 fases 25 MHz, sentido CW (Omega < 0) = CCW con el orden temporal invertido."""
    wrap_target()
    nop().side(0b001)   # tick 0
    nop().side(0b000)   # tick 1
    nop().side(0b100)   # tick 2
    nop().side(0b110)   # tick 3
    nop().side(0b111)   # tick 4
    nop().side(0b011)   # tick 5
    wrap()


# TODO: cw_prog con auto-pull para sweep dispersión D1
