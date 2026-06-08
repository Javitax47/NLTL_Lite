"""
K1 — Kerr frame-dragging.

Aplica un perfil bias rotacionalmente asimétrico (gradiente angular además
del radial) y mide la diferencia entre CCW y CW.

Target validado: asimetría 26 ns entre tiempos de vuelo CCW vs CW.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc
from analysis import crosscorr


class K1_Kerr(Experiment):
    ID = "K1"
    NAME = "Kerr frame-dragging"
    DESCRIPTION = "Bias angular asimétrico → ΔTOF entre CCW y CW."

    PARAMS = {
        "V_in":      (3.0, 0.5, 8.0, "V"),
        "width_ns":  (20,  5,   100, "ns"),
        "spin":      (1.0, 0.0, 2.0, "—"),  # intensidad del frame-dragging
        "fs_Msps":   (2.0, 0.5, 10.0, "Msps"),
        "n_samples": (1024, 256, 4096, "samples"),
    }
    ACCEPTANCE = {"delta_tof_ns": (10, 60, "ns")}

    def _apply_kerr(self, spin):
        # perfil radial Schwarzschild + asimetría angular en Vk2m vs Vk2v
        bias.set("Vkc", 0.0)
        bias.set("Vk1v", 1.0)
        bias.set("Vk2m", 2.0 - 0.3 * spin)
        bias.set("Vk2v", 2.0 + 0.3 * spin)
        bias.set("Vk3m", 6.0 - 0.6 * spin)
        bias.set("Vk3v", 6.0 + 0.6 * spin)

    def configure(self):
        self._apply_kerr(self.params["spin"])
        pulse_gen.stop_all()

    def run(self):
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        # Pulso A en vértice 1 (n19), captura recorrido CCW y CW
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        self.raw = {
            "n19": adc.capture_burst("n19", N, fs),
            "n22": adc.capture_burst("n22", N, fs),    # CCW (60°)
            "n34": adc.capture_burst("n34", N, fs),    # CW  (-60°)
            "fs_hz": fs,
        }

    def analyze(self):
        fs = self.raw["fs_hz"]
        v = {k: adc.to_volts(self.raw[k]) for k in ["n19", "n22", "n34"]}
        tof_ccw = crosscorr.delay_seconds(v["n19"], v["n22"], fs)
        tof_cw = crosscorr.delay_seconds(v["n19"], v["n34"], fs)
        dt = abs(tof_ccw - tof_cw) * 1e9
        self.metrics = {
            "tof_CCW_ns": tof_ccw * 1e9,
            "tof_CW_ns": tof_cw * 1e9,
            "delta_tof_ns": dt,
            "ok": self._check_acceptance("delta_tof_ns", dt),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["summary"] = (f"ΔTOF = {m['delta_tof_ns']:.1f} ns "
                        f"({'OK' if m['ok'] else 'FAIL'})")
        return d
