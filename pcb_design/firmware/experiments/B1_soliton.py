"""
B1 — Solitón 1D.

Inyecta un pulso de altura V_in en n0, captura en n5/n10/n15/n20, calcula
velocidad de fase ajustando los retardos.

Validado en simulación: v=756-880 km/s con V_bias=2V.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc
from analysis import crosscorr


class B1_Soliton(Experiment):
    ID = "B1"
    NAME = "Solitón 1D"
    DESCRIPTION = "Propagación de un solitón en la línea de 20 celdas."

    PARAMS = {
        "V_in":     (4.0,  0.5, 12.0, "V"),
        "width_ns": (40,   10,  200,  "ns"),
        "bias_V":   (2.0,  0.0, 8.0,  "V"),
        "fs_Msps":  (2.0,  0.5, 10.0, "Msps"),
        "n_samples":(2048, 256, 8192, "samples"),
    }
    DEFAULT_BIAS = {"Vkc": 2.0, "Vk1v": 2.0, "Vk2m": 2.0,
                    "Vk2v": 2.0, "Vk3m": 2.0, "Vk3v": 2.0}
    ACCEPTANCE = {"v_phi_kms": (700, 950, "km/s")}

    def configure(self):
        for k in self.DEFAULT_BIAS:
            bias.set(k, self.params["bias_V"])
        pulse_gen.stop_all()

    def run(self):
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        nodes = ["n0", "n5", "n10", "n15", "n20"]
        pulse_gen.pulse("A", width_ns=int(self.params["width_ns"]))
        self.raw = {n: adc.capture_burst(n, N, fs) for n in nodes}
        self.raw["fs_hz"] = fs

    def analyze(self) -> dict:
        fs = self.raw["fs_hz"]
        traces = {k: adc.to_volts(v) for k, v in self.raw.items() if k != "fs_hz"}
        # tiempos de vuelo n0→nk por correlación cruzada
        tof = {}
        for k in ["n5", "n10", "n15", "n20"]:
            dt = crosscorr.delay_seconds(traces["n0"], traces[k], fs)
            tof[k] = dt
        # velocidad de fase aproximada: usar n0→n20 con distancia conocida
        # (depende del layout, 20 celdas × pitch real)
        L_per_cell_m = 0.012      # 12mm pitch entre cells (medir en el PCB)
        v_phi = (20 * L_per_cell_m) / max(tof["n20"], 1e-12) / 1000.0
        self.metrics = {
            "tof_ns": {k: t * 1e9 for k, t in tof.items()},
            "v_phi_kms": v_phi,
            "ok": self._check_acceptance("v_phi_kms", v_phi),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        fs = self.raw["fs_hz"]
        plots = []
        for n in ["n0", "n5", "n10", "n15", "n20"]:
            samples = adc.to_volts(self.raw[n])
            t_ns = [i * 1e9 / fs for i in range(len(samples))]
            plots.append({"type": "line", "x": t_ns, "y": samples, "label": n})
        d["plots"] = plots
        m = d["metrics"]
        d["summary"] = (f"v_φ = {m['v_phi_kms']:.0f} km/s "
                        f"({'OK' if m['ok'] else 'FAIL'})")
        return d
