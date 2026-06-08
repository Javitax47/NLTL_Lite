"""
B2 — Horizonte BH 1D.

Aplica un gradiente decreciente de bias a lo largo del 1D (V_kc alto en
n0 → bajo en n20) que ralentiza el pulso. Mide el retardo extra Δt respecto
al caso uniforme.

Validado: Δt = +104 ns con gradiente 8→0V.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc
from analysis import crosscorr


class B2_Horizonte(Experiment):
    ID = "B2"
    NAME = "Horizonte BH 1D"
    DESCRIPTION = "Retardo extra inducido por gradiente bias (analogía BH)."

    PARAMS = {
        "V_in":      (4.0, 0.5, 12.0, "V"),
        "width_ns":  (40,  10,  200,  "ns"),
        "V_hi":      (8.0, 1.0, 10.0, "V"),
        "V_lo":      (0.5, 0.0, 5.0,  "V"),
        "fs_Msps":   (2.0, 0.5, 10.0, "Msps"),
        "n_samples": (4096, 512, 16384, "samples"),
    }
    ACCEPTANCE = {"delta_t_ns": (50, 200, "ns")}

    def _set_gradient(self, v_hi, v_lo):
        # bias central decrece linealmente: el 1D usa principalmente Vkc/Vk1v
        # (el 2D usa los 6 buses; el 1D, los del lado donde físicamente cae)
        bias.set("Vkc", v_hi)
        bias.set("Vk1v", (v_hi + v_lo) / 2)
        bias.set("Vk2m", v_lo)

    def configure(self):
        bias.set_all(self.params["V_hi"])    # uniforme primero
        pulse_gen.stop_all()

    def run(self):
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        # corrida uniforme
        bias.set_all(self.params["V_hi"])
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        traces_U = {n: adc.capture_burst(n, N, fs) for n in ["n0", "n20"]}
        # corrida con gradiente
        self._set_gradient(self.params["V_hi"], self.params["V_lo"])
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        traces_G = {n: adc.capture_burst(n, N, fs) for n in ["n0", "n20"]}
        self.raw = {"uniform": traces_U, "gradient": traces_G, "fs_hz": fs}

    def analyze(self) -> dict:
        fs = self.raw["fs_hz"]
        u = {k: adc.to_volts(v) for k, v in self.raw["uniform"].items()}
        g = {k: adc.to_volts(v) for k, v in self.raw["gradient"].items()}
        tof_u = crosscorr.delay_seconds(u["n0"], u["n20"], fs)
        tof_g = crosscorr.delay_seconds(g["n0"], g["n20"], fs)
        dt = (tof_g - tof_u) * 1e9
        self.metrics = {
            "tof_uniform_ns": tof_u * 1e9,
            "tof_gradient_ns": tof_g * 1e9,
            "delta_t_ns": dt,
            "ok": self._check_acceptance("delta_t_ns", dt),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["summary"] = (f"Δt = {m['delta_t_ns']:+.1f} ns "
                        f"({'OK' if m['ok'] else 'FAIL'})")
        return d
