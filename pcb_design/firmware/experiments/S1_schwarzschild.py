"""
S1 — Schwarzschild estático en cluster 2D.

Aplica el perfil radial validado y mide ralentización + focusing al
inyectar un pulso desde un vértice exterior hacia el centro.

Target: ralentización 1.11×, focusing 1.13×.
"""
from experiments._base import Experiment
from hardware import bias, pulse_gen, adc
from analysis import crosscorr, stats


class S1_Schwarzschild(Experiment):
    ID = "S1"
    NAME = "Schwarzschild estático 2D"
    DESCRIPTION = "Perfil radial bias 0→8V; ralentización y focusing radial."

    PARAMS = {
        "V_in":      (3.0, 0.5, 10.0, "V"),
        "width_ns":  (20,  5,   100,  "ns"),
        "fs_Msps":   (2.0, 0.5, 10.0, "Msps"),
        "n_samples": (2048, 256, 8192, "samples"),
        "inj_node":  ("n19", "n19", "n36", "node"),  # vértice externo
    }
    DEFAULT_BIAS = {"Vkc": 0.0, "Vk1v": 1.0, "Vk2m": 2.0,
                    "Vk2v": 3.0, "Vk3m": 6.0, "Vk3v": 8.0}
    ACCEPTANCE = {
        "slowdown_ratio": (1.05, 1.20, "—"),
        "focusing_ratio": (1.05, 1.25, "—"),
    }

    def _resolve(self, user):
        # PARAMS con strings hay que tratarlo manualmente
        out = {}
        for k, spec in self.PARAMS.items():
            default = spec[0]
            v = user.get(k, default)
            if isinstance(default, str):
                out[k] = v
            else:
                lo, hi = spec[1], spec[2]
                if not (lo <= v <= hi):
                    raise ValueError(f"{k}={v} fuera de [{lo}, {hi}]")
                out[k] = v
        return out

    def run(self):
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["n_samples"])
        # corrida con gradiente (Schwarzschild)
        for k, v in self.DEFAULT_BIAS.items():
            bias.set(k, v)
        pulse_gen.pulse("PROBE", width_ns=int(self.params["width_ns"]))
        traces_S = {n: adc.capture_burst(n, N, fs)
                    for n in [self.params["inj_node"], "n0"]}   # vértice → centro
        # corrida con bias uniforme (referencia plana)
        bias.set_all(2.0)
        pulse_gen.pulse("PROBE", width_ns=int(self.params["width_ns"]))
        traces_U = {n: adc.capture_burst(n, N, fs)
                    for n in [self.params["inj_node"], "n0"]}
        self.raw = {"schw": traces_S, "uniform": traces_U, "fs_hz": fs}

    def analyze(self):
        fs = self.raw["fs_hz"]
        inj = self.params["inj_node"]
        s = {k: adc.to_volts(v) for k, v in self.raw["schw"].items()}
        u = {k: adc.to_volts(v) for k, v in self.raw["uniform"].items()}
        tof_s = crosscorr.delay_seconds(s[inj], s["n0"], fs)
        tof_u = crosscorr.delay_seconds(u[inj], u["n0"], fs)
        slowdown = tof_s / max(tof_u, 1e-12)
        peak_s = stats.peak_to_peak(s["n0"])
        peak_u = stats.peak_to_peak(u["n0"])
        focusing = peak_s / max(peak_u, 1e-12)
        self.metrics = {
            "tof_schw_ns": tof_s * 1e9,
            "tof_uniform_ns": tof_u * 1e9,
            "slowdown_ratio": slowdown,
            "focusing_ratio": focusing,
            "ok_slowdown": self._check_acceptance("slowdown_ratio", slowdown),
            "ok_focusing": self._check_acceptance("focusing_ratio", focusing),
        }
        self.metrics["ok"] = (self.metrics["ok_slowdown"] and
                              self.metrics["ok_focusing"])
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        m = d["metrics"]
        d["summary"] = (f"slow={m['slowdown_ratio']:.2f}× "
                        f"focus={m['focusing_ratio']:.2f}× "
                        f"({'OK' if m['ok'] else 'FAIL'})")
        return d
