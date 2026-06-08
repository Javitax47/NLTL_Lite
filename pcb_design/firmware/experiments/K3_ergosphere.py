"""
K3 — Ergosfera analoga: mapa de arrastre vs velocidad libre.

Ergosfera analoga (sim_K3): region donde la velocidad de arrastre de la metrica
rotante EXCEDE la velocidad libre de la sonda -> una sonda no puede mantenerse
estatica ni propagarse contra-rotante. Se reusan runs tipo K2 (mezzanine CCW y
CW) y por cada nodo interior se mide:

    delta_t(n) = t_arr_CCW(n) - t_arr_CW(n)

El SIGNO indica el sentido de arrastre que favorece la llegada; |delta_t| grande
=> nodo "atrapado" por el frame-dragging => dentro de la ergosfera. El umbral es
el percentil 70 de |delta_t| (igual criterio que sim_K3).

REQUISITO HW: mezzanine ENCHUFADO en J_MEZZ, los 6 shunts de J_STAT QUITADOS.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc, mezzanine
from analysis import crosscorr, stats
import config
import time


class K3_Ergosphere(Experiment):
    ID = "K3"
    NAME = "Ergosfera analoga"
    DESCRIPTION = "Mapa de arrastre delta_t(CCW-CW) por nodo -> contorno de ergosfera."

    PARAMS = {
        "V_in":        (1.0, 0.5, 8.0, "V"),
        "width_ns":    (8,   2,   40,  "ns"),
        "carrier_mhz": (25.0, 5.0, 25.0, "MHz"),
        "fs_Msps":     (10.0, 0.5, 10.0, "Msps"),
        "n_samples":   (1024, 256, 4096, "samples"),
        "settle_ms":   (3,   1,   50,  "ms"),
    }
    ACCEPTANCE = {"n_in_ergo": (1, 64, "nodos")}

    SRC = "n19"
    # Muestra de nodos interiores repartidos por el cluster (mux NODE_TO_MUX).
    PROBE_NODES = ["n25", "n27", "n28", "n30", "n31", "n33", "n34", "n36"]

    def configure(self):
        bias.uniform_profile(config.MEZZ_V_INNER)
        mezzanine.init()
        mezzanine.stop()
        pulse_gen.stop_all()

    def _arrival_times(self, direction):
        """t_arr(n) desde el inyector para cada nodo sonda, bajo un sentido."""
        mezzanine.start_rotation(direction, self.params["carrier_mhz"])
        time.sleep_ms(int(self.params["settle_ms"]))
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        ref = adc.to_volts(adc.capture_burst(self.SRC, N, fs))
        t = {}
        for n in self.PROBE_NODES:
            v = adc.to_volts(adc.capture_burst(n, N, fs))
            # nodo (retrasado) 1o, inyector 2o; sub-muestra (ver K2._drag_ns).
            t[n] = crosscorr.delay_subsample(v, ref, fs) * 1e9   # ns
        return t

    def run(self):
        self.raw = {
            "t_CCW": self._arrival_times(+1),
            "t_CW":  self._arrival_times(-1),
        }
        mezzanine.stop()

    def analyze(self):
        tC, tW = self.raw["t_CCW"], self.raw["t_CW"]
        delta = {n: tC[n] - tW[n] for n in self.PROBE_NODES}
        mags = [abs(d) for d in delta.values()]
        umbral = stats.percentile(mags, 70)
        in_ergo = [n for n in self.PROBE_NODES if abs(delta[n]) >= umbral and umbral > 0]
        self.metrics = {
            "delta_t_ns": {n: round(delta[n], 2) for n in self.PROBE_NODES},
            "umbral_P70_ns": round(umbral, 2),
            "max_abs_dt_ns": round(max(mags) if mags else 0.0, 2),
            "n_in_ergo": len(in_ergo),
            "nodes_in_ergo": in_ergo,
            "ok": bool(self._check_acceptance("n_in_ergo", len(in_ergo))
                       and (max(mags) if mags else 0.0) > 0),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["plots"] = [{
            "type": "bar",
            "x": list(m["delta_t_ns"].keys()),
            "y": list(m["delta_t_ns"].values()),
            "label": "delta_t = t_CCW - t_CW (ns)",
        }]
        d["summary"] = (
            f"ergosfera: {m['n_in_ergo']} nodos sobre umbral P70="
            f"{m['umbral_P70_ns']} ns (max|dt|={m['max_abs_dt_ns']} ns) "
            f"({'OK' if m['ok'] else 'FAIL'})")
        return d
