"""
_base.py — clase base abstracta para experimentos.

Cada experimento concreto (B1, B2, B4, S1, S3, K1, ...) hereda de
`Experiment` e implementa al menos:

    PARAMS         — dict de parámetros configurables {nombre: (default, min, max, unit)}
    configure()    — aplica bias y prepara hardware
    run()          — dispara estímulo y captura
    analyze()      — postprocesa la captura (devuelve dict con métricas)
    display()      — devuelve estructuras serializables para la UI

El flujo lo orquesta `ui/api.py`:
    exp = Experiment(params); exp.configure(); exp.run(); res = exp.analyze();
    return exp.display(res)
"""
import time

from hardware import bias, pulse_gen, adc


class Experiment:
    ID = "X0"
    NAME = "abstract"
    DESCRIPTION = ""
    PARAMS = {}            # {key: (default, min, max, unit)}
    DEFAULT_BIAS = {}      # {bus: V}

    # acceptance criteria del test plan (para display de OK/FAIL automático)
    ACCEPTANCE = {}        # {metric: (low, high, unit)}

    def __init__(self, params: dict = None):
        self.params = self._resolve(params or {})
        self.raw = None
        self.metrics = None
        self.t_start = None

    # ---- helpers ------------------------------------------------------
    def _resolve(self, user_params: dict) -> dict:
        out = {}
        for k, (default, lo, hi, _u) in self.PARAMS.items():
            v = user_params.get(k, default)
            if not (lo <= v <= hi):
                raise ValueError(f"{k}={v} fuera de [{lo}, {hi}]")
            out[k] = v
        return out

    def _check_acceptance(self, key: str, value: float):
        if key not in self.ACCEPTANCE:
            return None
        lo, hi, _ = self.ACCEPTANCE[key]
        return lo <= value <= hi

    # ---- lifecycle ----------------------------------------------------
    def configure(self):
        """Setea bias y deja hardware en estado pre-disparo."""
        for k, v in self.DEFAULT_BIAS.items():
            bias.set(k, v)
        pulse_gen.stop_all()
        time.sleep_ms(50)   # bias settle

    def run(self):
        """Dispara estímulo + captura. Llena self.raw."""
        raise NotImplementedError

    def analyze(self) -> dict:
        """Procesa self.raw y devuelve métricas. Llena self.metrics."""
        raise NotImplementedError

    def display(self, metrics: dict = None) -> dict:
        """
        Estructura para la UI:
            {
                "id": ..., "name": ...,
                "params": {...},
                "metrics": {... + "ok": bool},
                "plots": [{"type": "line", "x": [...], "y": [...], "label": ...}],
                "summary": "Γ = +0.18 ± 0.04 /µs (OK)",
            }
        """
        metrics = metrics if metrics is not None else self.metrics
        return {
            "id": self.ID,
            "name": self.NAME,
            "params": self.params,
            "metrics": metrics,
            "plots": [],
            "summary": "",
        }

    # ---- convenience --------------------------------------------------
    def full_cycle(self) -> dict:
        self.configure()
        self.t_start = time.time()
        self.run()
        m = self.analyze()
        return self.display(m)
