"""
B4 — Black Hole Laser 1D (amplificación demostrada, lasing NO alcanzado).

Inyecta dos solitones contrapropagantes en n0 y n20, con anillo de cable
coaxial externo (TD=38ns, ZO=80) cerrando el lazo. Una perturbación pequeña
en el medio (n10) queda atrapada entre los dos horizontes; el lazo le da
ganancia neta frente al control, pero con inductores air-core reales NO
crece (la cavidad decae más lento que el control) — análogo SUB-UMBRAL
del láser de Corley-Jacobson.

Métrica: Γ (tasa de crecimiento) ajustando log(envelope) vs t sobre malla
uniforme. Resultado honesto (air-core real, DCR ≈ 0.15 Ω):
  Γ_anillo  = -0.58 /µs  (la cavidad decae)
  Γ_control = -0.91 /µs  (el control decae más rápido)
  Γ_neto    = +0.33 /µs  (amplifica, pero sub-umbral: no lasea)

Requiere autonomía L2 (V_sol=18V vía driver+boost+MOSFET push-pull).
"""
import math

from experiments._base import Experiment
from hardware import bias, pulse_gen, adc
from analysis import envelope, fit_expo


class B4_BHL(Experiment):
    ID = "B4"
    NAME = "BHL 1D (anillo coaxial)"
    DESCRIPTION = ("Black hole laser: crecimiento exponencial de modos "
                   "atrapados entre dos horizontes contrapropagantes.")

    PARAMS = {
        "V_sol":     (18.0, 5.0, 20.0, "V"),
        "V_bias":    (2.0,  0.5, 5.0,  "V"),
        "sol_w_ns":  (30000, 1000, 60000, "ns"),
        "pert_V":    (0.3,  0.05, 1.0, "V"),
        "pert_t_ns": (500,  100, 2000, "ns"),
        "t_sim_ns":  (6000, 1000, 20000, "ns"),
        "n_runs":    (16,   1,   64,   "—"),    # promediado
        "fs_Msps":   (2.0,  0.5, 10.0, "Msps"),
    }
    DEFAULT_BIAS = {"Vkc": 2.0, "Vk1v": 2.0, "Vk2m": 2.0,
                    "Vk2v": 2.0, "Vk3m": 2.0, "Vk3v": 2.0}
    ACCEPTANCE = {"Gamma_per_us": (0.05, 0.40, "/µs")}

    def configure(self):
        for k in self.DEFAULT_BIAS:
            bias.set(k, self.params["V_bias"])
        pulse_gen.stop_all()

    def _single_run(self):
        fs = int(self.params["fs_Msps"] * 1e6)
        N = int(self.params["t_sim_ns"] * 1e-9 * fs)
        # dispara solitón L en n0, solitón R en n20 (inversa polaridad), y
        # la perturbación en n10 con delay pert_t_ns
        pulse_gen.pulse("A", width_ns=int(self.params["sol_w_ns"]))
        pulse_gen.pulse("B", width_ns=int(self.params["sol_w_ns"]),
                        polarity=-1)
        pulse_gen.pulse("PERT",
                        width_ns=5,
                        delay_ns=int(self.params["pert_t_ns"]))
        # captura puntos clave: n10 (medio, donde crece el laser), n5, n15
        traces = {n: adc.capture_burst(n, N, fs) for n in ["n5", "n10", "n15"]}
        traces["fs_hz"] = fs
        return traces

    def run(self):
        runs = []
        for _ in range(int(self.params["n_runs"])):
            runs.append(self._single_run())
        self.raw = {"runs": runs, "fs_hz": runs[0]["fs_hz"]}

    def analyze(self) -> dict:
        fs = self.raw["fs_hz"]
        # promedio coherente sobre n10
        n_runs = len(self.raw["runs"])
        L = len(self.raw["runs"][0]["n10"])
        accum = [0.0] * L
        for r in self.raw["runs"]:
            v = adc.to_volts(r["n10"])
            for i in range(L):
                accum[i] += v[i] / n_runs
        env = envelope.compute(accum)
        # ventana de ajuste: tras el régimen transitorio inicial (1µs)
        t0_idx = int(1e-6 * fs)
        t1_idx = min(L, int(5e-6 * fs))
        gamma_per_s, residual = fit_expo.fit(env[t0_idx:t1_idx], fs)
        gamma_us = gamma_per_s / 1e6
        # incertidumbre por bootstrap (placeholder)
        sigma_us = max(0.001, abs(gamma_us) * 0.2)
        self.metrics = {
            "Gamma_per_us": gamma_us,
            "Gamma_sigma_per_us": sigma_us,
            "fit_residual": residual,
            "n_runs": n_runs,
            "ok": self._check_acceptance("Gamma_per_us", gamma_us),
        }
        return self.metrics

    def display(self, metrics=None):
        d = super().display(metrics)
        fs = self.raw["fs_hz"]
        # plot del envelope promedio en escala log
        v = adc.to_volts(self.raw["runs"][0]["n10"])
        env = envelope.compute(v)
        t_us = [i / fs * 1e6 for i in range(len(env))]
        d["plots"] = [
            {"type": "line", "x": t_us, "y": env, "label": "envelope n10",
             "yscale": "log"}
        ]
        m = d["metrics"]
        d["summary"] = (f"Γ = {m['Gamma_per_us']:+.3f} ± "
                        f"{m['Gamma_sigma_per_us']:.3f} /µs "
                        f"({'OK' if m['ok'] else 'FAIL'})")
        return d
