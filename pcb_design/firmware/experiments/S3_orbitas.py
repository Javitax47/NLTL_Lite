"""
S3 — Órbitas / deflexión angular.

Inyecta dos pulsos en vértices adyacentes con desfase pequeño (≈4 ns) para
dar momento angular y observa la asimetría en los nodos de salida según el
signo del desfase.

Target: asimetría 0.09V invertible al cambiar el signo del desfase.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc
from analysis import stats


class S3_Orbitas(Experiment):
    ID = "S3"
    NAME = "Órbitas / deflexión 2D"
    DESCRIPTION = "Inyección tangencial: deflexión por gradiente Schwarzschild."

    PARAMS = {
        "V_in":      (3.0, 0.5, 8.0, "V"),
        "width_ns":  (40,  10,  200, "ns"),
        "phase_ns":  (4,   1,   20,  "ns"),
        "fs_Msps":   (2.0, 0.5, 10.0, "Msps"),
        "n_samples": (1024, 256, 4096, "samples"),
    }
    DEFAULT_BIAS = {"Vkc": 0.0, "Vk1v": 1.0, "Vk2m": 2.0,
                    "Vk2v": 3.0, "Vk3m": 6.0, "Vk3v": 8.0}
    ACCEPTANCE = {"asym_V": (0.05, 0.20, "V")}

    def _capture_with_phase(self, phase_sign: int):
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        phi = int(self.params["phase_ns"]) * phase_sign
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        pulse_gen.pulse("B", width_ns=int(self.params["width_ns"]),
                        delay_ns=phi if phi > 0 else 0)
        if phi < 0:
            pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]),
                            delay_ns=-phi)
        # leer nodos opuestos a la inyección (n22, n28)
        return {n: adc.capture_burst(n, N, fs) for n in ["n22", "n28"]}, fs

    def run(self):
        traces_pos, fs = self._capture_with_phase(+1)
        traces_neg, _ = self._capture_with_phase(-1)
        self.raw = {"pos": traces_pos, "neg": traces_neg, "fs_hz": fs}

    def analyze(self):
        pos = {k: adc.to_volts(v) for k, v in self.raw["pos"].items()}
        neg = {k: adc.to_volts(v) for k, v in self.raw["neg"].items()}
        # asimetría = (peak n22 - peak n28) cambia de signo al invertir phase
        asym_pos = stats.peak_to_peak(pos["n22"]) - stats.peak_to_peak(pos["n28"])
        asym_neg = stats.peak_to_peak(neg["n22"]) - stats.peak_to_peak(neg["n28"])
        asym_total = (asym_pos - asym_neg) / 2
        self.metrics = {
            "asym_pos_V": asym_pos,
            "asym_neg_V": asym_neg,
            "asym_V": abs(asym_total),
            "sign_inverts": (asym_pos * asym_neg) < 0,
            "ok": self._check_acceptance("asym_V", abs(asym_total)),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        inv = "✓" if m["sign_inverts"] else "✗"
        d["summary"] = (f"asym={m['asym_V']*1000:.1f} mV, "
                        f"inversión {inv} "
                        f"({'OK' if m['ok'] else 'FAIL'})")
        return d
