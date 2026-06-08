"""
K4 — Slingshot Kerr: transferencia de energia metrica -> pulso.

Maniobra de slingshot (sim_K4): un pulso que entra en la ergosfera CO-ROTANTE
con Omega gana energia a costa de la energia rotacional del "agujero negro"; uno
CONTRA-ROTANTE la pierde. Reusa el bias rotante del mezzanine (runs tipo K2).

Observable: energia que escapa por el anillo exterior OPUESTO al inyector,
E = sum(V^2) en los receptores. Firma del slingshot:

    GANANCIA% = 100 * (E_co - E_contra) / E_media  > 0
      E_co     = energia de salida con drive CO-rotante (CCW)
      E_contra = energia de salida con drive CONTRA-rotante (CW)
      control (Omega=0): E_co ~ E_contra (sin transfer)  -> baseline

NOTA DE HONESTIDAD (sim vs banco): el sim_K4 inyecta un pulso PHASED en 3 vertices
(n19,n20,n24) con dt para dar momento angular tangencial al input. El readout de
banco (ADC+mux secuencial, 1 inyector de pulso util) usa el proxy equivalente:
un unico pulso radial y la ASIMETRIA la aporta el sentido de la metrica rotante
(co vs contra). La inyeccion phased multi-nodo queda como mejora (requiere atacar
los SMA exteriores con varios canales) y NO cambia la firma del signo.

REQUISITO HW: mezzanine ENCHUFADO en J_MEZZ, los 6 shunts de J_STAT QUITADOS.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc, mezzanine
import config
import time


def _energy(v):
    """Proxy de int(V^2)dt sobre la captura (resta media para quitar offset DC)."""
    n = len(v) or 1
    mu = sum(v) / n
    return sum((x - mu) * (x - mu) for x in v)


class K4_Slingshot(Experiment):
    ID = "K4"
    NAME = "Slingshot Kerr"
    DESCRIPTION = "Transfer de energia de la metrica rotante al pulso co-rotante."

    PARAMS = {
        "V_in":        (1.0, 0.5, 8.0, "V"),
        "width_ns":    (8,   2,   40,  "ns"),
        "carrier_mhz": (25.0, 5.0, 25.0, "MHz"),
        "fs_Msps":     (10.0, 0.5, 10.0, "Msps"),
        "n_samples":   (1024, 256, 4096, "samples"),
        "settle_ms":   (3,   1,   50,  "ms"),
    }
    ACCEPTANCE = {"gain_pct": (2.0, 300.0, "%")}

    SRC = "n19"
    # Receptores: anillo exterior opuesto al inyector (antipoda 180 +/- vecinos).
    RX_NODES = ["n21", "n22", "n23"]

    def configure(self):
        bias.uniform_profile(config.MEZZ_V_INNER)
        mezzanine.init()
        mezzanine.stop()
        pulse_gen.stop_all()

    def _escape_energy(self, direction):
        if direction == 0:
            mezzanine.stop()
        else:
            mezzanine.start_rotation(direction, self.params["carrier_mhz"])
        time.sleep_ms(int(self.params["settle_ms"]))
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        e = 0.0
        for n in self.RX_NODES:
            e += _energy(adc.to_volts(adc.capture_burst(n, N, fs)))
        return e

    def run(self):
        self.raw = {
            "E_co":     self._escape_energy(+1),   # co-rotante (CCW)
            "E_contra": self._escape_energy(-1),   # contra-rotante (CW)
            "E_ctl":    self._escape_energy(0),    # Omega=0
        }
        mezzanine.stop()

    def analyze(self):
        Eco, Ect, E0 = self.raw["E_co"], self.raw["E_contra"], self.raw["E_ctl"]
        emed = max(0.5 * (Eco + Ect), 1e-12)
        gain = 100.0 * (Eco - Ect) / emed
        # el control debe ser ~simetrico: |E_co-E_contra|_ctl pequeño no se mide
        # aqui (un solo E_ctl); se usa E_ctl como referencia de magnitud.
        self.metrics = {
            "E_co": Eco,
            "E_contra": Ect,
            "E_control": E0,
            "ratio_co_contra": Eco / max(Ect, 1e-12),
            "gain_pct": gain,
            "ok": bool(self._check_acceptance("gain_pct", gain) and Eco > Ect),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["summary"] = (
            f"slingshot: E_co/E_contra={m['ratio_co_contra']:.2f}, "
            f"ganancia={m['gain_pct']:+.1f}% ({'OK' if m['ok'] else 'FAIL'})")
        return d
