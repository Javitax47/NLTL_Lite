"""
K2 — Kerr GENUINO: bias rotante (la metrica gira, no la fuente).

Diferencia con K1: en K1 la FUENTE rota (6 pulsos secuenciales) sobre un lattice
estatico. En K2 el BIAS de los 6 vertices exteriores rota de verdad:

    V_i(t) = 4.0 + 3.0 * sin(2*pi*25MHz*t + i*60deg)   (sim_K2.py)

=> la metrica efectiva C(V_bias(x,y,t)) ROTA -> analogo honesto de g_t,phi != 0.
Lo genera el MEZZANINE enchufable (hardware.mezzanine), no la cadena 595/DAC.

Firma rigurosa (sim_K2): se inyecta un pulso RADIAL corto desde n19 SIN momento
angular; el centroide energetico sufre ARRASTRE AZIMUTAL en el sentido de Omega.
Aqui se mide el proxy de banco (ADC+mux secuencial): la asimetria de tiempo de
vuelo entre el vecino CCW (n20, +60deg) y el vecino CW (n24, -60deg) del inyector.

    drag(drive) = TOF(n19->n24) - TOF(n19->n20)   [ns]
      drive CCW (Omega>0): el camino CCW se favorece -> drag > 0
      drive CW  (Omega<0): se invierte            -> drag < 0
      drive control (Omega=0, mezzanine parado)    -> drag ~ 0  (baseline)

NOTA DE RESOLUCION: el arrastre es de escala ns y a fs<=10 MSPS una muestra son
>=100 ns. delay_subsample interpola el pico de correlacion a sub-muestra y la
RESTA CCW-CW + baseline control cancela sesgos comunes, lo que da la ESTRUCTURA
(signos, orden relativo) de forma fiable. El numero absoluto en ns exige muestreo
de tiempo-equivalente (promediar muchos disparos con retardo de trigger barrido) o
el ADC rapido L3 — misma limitacion que el resto del scaffold (p.ej. K1).

REQUISITO HW: mezzanine ENCHUFADO en J_MEZZ, los 6 shunts de J_STAT QUITADOS.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc, mezzanine
from analysis import crosscorr
import config
import time


class K2_KerrGenuine(Experiment):
    ID = "K2"
    NAME = "Kerr genuino (bias rotante)"
    DESCRIPTION = "Metrica rotante real via mezzanine -> arrastre azimutal (frame-dragging)."

    PARAMS = {
        "V_in":        (1.0, 0.5, 8.0, "V"),
        "width_ns":    (8,   2,   40,  "ns"),
        "carrier_mhz": (25.0, 5.0, 25.0, "MHz"),  # 25 = max acoplo bandpass
        "fs_Msps":     (10.0, 0.5, 10.0, "Msps"),
        "n_samples":   (1024, 256, 4096, "samples"),
        "settle_ms":   (3,   1,   50,  "ms"),     # asentar el carrier antes del pulso
    }
    # firma: |drag_asym| medible y signos correctos (rango orientativo; el numero
    # exacto lo fija el sim/calibracion post-fab, como en K1).
    ACCEPTANCE = {"drag_asym_ns": (1.5, 60.0, "ns")}

    # n19 = inyector (vtx 0deg); n20 = vecino CCW (+60); n24 = vecino CW (-60)
    SRC, CCW_NODE, CW_NODE = "n19", "n20", "n24"

    def configure(self):
        # Fondo radial estatico en el cluster interior (2.0 V, cluster matching).
        # El anillo exterior NO lo gobierna esta cadena: lo conduce el mezzanine.
        bias.uniform_profile(config.MEZZ_V_INNER)
        mezzanine.init()
        mezzanine.stop()
        pulse_gen.stop_all()

    def _shot(self, direction):
        """Un disparo bajo un sentido de rotacion (+1 CCW, -1 CW, 0 control)."""
        if direction == 0:
            mezzanine.stop()
        else:
            mezzanine.start_rotation(direction, self.params["carrier_mhz"])
        time.sleep_ms(int(self.params["settle_ms"]))
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        cap = {
            self.SRC:      adc.capture_burst(self.SRC, N, fs),
            self.CCW_NODE: adc.capture_burst(self.CCW_NODE, N, fs),
            self.CW_NODE:  adc.capture_burst(self.CW_NODE, N, fs),
        }
        return cap

    def run(self):
        self.raw = {
            "fs_hz": int(self.params["fs_Msps"] * 1e6),
            "CCW":     self._shot(+1),
            "CW":      self._shot(-1),
            "control": self._shot(0),
        }
        mezzanine.stop()

    def _drag_ns(self, cap, fs):
        v = {k: adc.to_volts(cap[k]) for k in cap}
        # TOF(src->nodo): el nodo aguas-abajo RETRASA respecto al inyector. La
        # correlacion solo busca lags >=0 (mide cuanto ADELANTA el 2o arg al 1o),
        # asi que el nodo (retrasado) va PRIMERO y el inyector (adelantado) 2o.
        # delay_subsample interpola el pico a sub-muestra (mejor que delay_seconds).
        tof_ccw = crosscorr.delay_subsample(v[self.CCW_NODE], v[self.SRC], fs)
        tof_cw = crosscorr.delay_subsample(v[self.CW_NODE], v[self.SRC], fs)
        return (tof_cw - tof_ccw) * 1e9   # >0 => camino CCW favorecido

    def analyze(self):
        fs = self.raw["fs_hz"]
        drag_ccw = self._drag_ns(self.raw["CCW"], fs)
        drag_cw = self._drag_ns(self.raw["CW"], fs)
        drag_ctl = self._drag_ns(self.raw["control"], fs)
        asym = drag_ccw - drag_cw
        signs_ok = (drag_ccw > 0) and (drag_cw < 0)
        ctl_ok = abs(drag_ctl) <= max(abs(drag_ccw), abs(drag_cw), 1e-6) * 0.5
        self.metrics = {
            "drag_CCW_ns": drag_ccw,
            "drag_CW_ns": drag_cw,
            "drag_control_ns": drag_ctl,
            "drag_asym_ns": asym,
            "signs_ok": signs_ok,
            "control_small": ctl_ok,
            "ok": bool(self._check_acceptance("drag_asym_ns", asym)
                       and signs_ok and ctl_ok),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["summary"] = (
            f"drag CCW={m['drag_CCW_ns']:+.1f} / CW={m['drag_CW_ns']:+.1f} / "
            f"ctrl={m['drag_control_ns']:+.1f} ns; asym={m['drag_asym_ns']:+.1f} ns "
            f"({'OK' if m['ok'] else 'FAIL'})")
        return d
