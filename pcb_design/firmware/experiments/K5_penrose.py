"""
K5 — Proceso de Penrose analogo.

Penrose en Kerr: una particula J=0 entra en la ergosfera y se DIVIDE; la rama
co-rotante escapa con E_A > E1, la contra-rotante cae al horizonte con energia
negativa. Resultado: se extrae energia rotacional del agujero negro.

En NLTL (sim_K5):
  - "Particula J=0": superposicion CCW+CW (momento angular neto cero).
  - "Division": en la metrica rotante (mezzanine CCW) la rama CCW gana energia
    (slingshot, K4) y la CW la pierde.
  - "Absorbedor del horizonte": bias FORWARD en un nodo del lado CW que disipa
    la rama contra-rotante.
  - "Salida al infinito": energia en los vertices exteriores del lado CCW.

4 configuraciones (= sim_K5), ratio E_out/E_in cada una:
    D rot+abs   : mezzanine CCW + absorbedor   -> Penrose
    B static+abs: mezzanine OFF + absorbedor    -> solo absorcion (control)
    C rot+noabs : mezzanine CCW sin absorbedor  -> sin division
    A ctl       : OFF + sin absorbedor          -> control completo

Firma del Penrose:  ratio_D > 1  Y  ratio_D > ratio_B.

NOTA DE HONESTIDAD (sim vs banco): el absorbedor del sim actua en un nodo INTERIOR
concreto (n6) del lado CW. La cadena de bias del scaffold no direcciona un nodo 2D
arbitrario con precision (el bias rotante per-vertex SOLO existe en el anillo
exterior des-emparejado, via mezzanine). Aqui el absorbedor se modela como un bias
forward en un BUS designado (ABSORBER_BUS); afinar su localizacion exacta es
trabajo de calibracion post-fab. La estructura de 4 configs y la firma de signo se
conservan.

REQUISITO HW: mezzanine ENCHUFADO en J_MEZZ, los 6 shunts de J_STAT QUITADOS.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc, mezzanine
import config
import time


def _energy(v):
    n = len(v) or 1
    mu = sum(v) / n
    return sum((x - mu) * (x - mu) for x in v)


class K5_Penrose(Experiment):
    ID = "K5"
    NAME = "Proceso de Penrose analogo"
    DESCRIPTION = "Extraccion de energia rotacional: division J=0 + absorbedor."

    PARAMS = {
        "V_in":         (1.0, 0.5, 8.0, "V"),
        "width_ns":     (8,   2,   40,  "ns"),
        "carrier_mhz":  (25.0, 5.0, 25.0, "MHz"),
        "absorber_v":   (0.2, 0.0, 2.0, "V"),    # bias forward (disipativo) bajo
        "fs_Msps":      (10.0, 0.5, 10.0, "Msps"),
        "n_samples":    (1024, 256, 4096, "samples"),
        "settle_ms":    (3,   1,   50,  "ms"),
    }
    ACCEPTANCE = {"penrose_ratio": (1.0, 100.0, "E_out/E_in")}

    SRC = "n19"
    # Salida = vertices exteriores del lado CCW (donde escapa la rama co-rotante).
    RX_CCW = ["n20", "n21"]
    ABSORBER_BUS = "Vk1v"   # bus designado como absorbedor (lado CW) — ver nota

    def configure(self):
        bias.uniform_profile(config.MEZZ_V_INNER)
        mezzanine.init()
        mezzanine.stop()
        pulse_gen.stop_all()

    def _ratio(self, rotating: bool, absorber: bool):
        # absorbedor: baja un bus a bias forward disipativo; off = fondo uniforme.
        bias.set(self.ABSORBER_BUS,
                 self.params["absorber_v"] if absorber else config.MEZZ_V_INNER)
        if rotating:
            mezzanine.start_rotation(+1, self.params["carrier_mhz"])
        else:
            mezzanine.stop()
        time.sleep_ms(int(self.params["settle_ms"]))
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        e_in = _energy(adc.to_volts(adc.capture_burst(self.SRC, N, fs)))
        e_out = 0.0
        for n in self.RX_CCW:
            e_out += _energy(adc.to_volts(adc.capture_burst(n, N, fs)))
        return e_out / max(e_in, 1e-12)

    def run(self):
        self.raw = {
            "ratio_D_rot_abs":   self._ratio(rotating=True,  absorber=True),
            "ratio_B_static_abs": self._ratio(rotating=False, absorber=True),
            "ratio_C_rot_noabs":  self._ratio(rotating=True,  absorber=False),
            "ratio_A_control":    self._ratio(rotating=False, absorber=False),
        }
        mezzanine.stop()
        bias.set(self.ABSORBER_BUS, config.MEZZ_V_INNER)

    def analyze(self):
        D = self.raw["ratio_D_rot_abs"]
        B = self.raw["ratio_B_static_abs"]
        C = self.raw["ratio_C_rot_noabs"]
        A = self.raw["ratio_A_control"]
        extraction = D - B          # extraccion especifica de la metrica
        self.metrics = {
            "ratio_D_rot_abs": D,
            "ratio_B_static_abs": B,
            "ratio_C_rot_noabs": C,
            "ratio_A_control": A,
            "penrose_ratio": D,
            "metric_extraction": extraction,
            "ok": bool(self._check_acceptance("penrose_ratio", D) and D > B),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["summary"] = (
            f"Penrose: E_out/E_in (rot+abs)={m['penrose_ratio']:.3f} vs "
            f"(static+abs)={m['ratio_B_static_abs']:.3f}; "
            f"extraccion={m['metric_extraction']:+.3f} "
            f"({'OK' if m['ok'] else 'FAIL'})")
        return d
