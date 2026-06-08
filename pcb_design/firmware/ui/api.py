"""
api.py — endpoints REST.

Rutas (todas precedidas por /api/):
    GET  experiments               → lista de experimentos disponibles
    GET  experiments/<id>          → metadata + PARAMS de un experimento
    POST experiments/<id>/run      → body JSON con params; dispara y devuelve resultado
    GET  runs                      → lista de runs guardados
    GET  runs/<fname>              → descarga CSV
    DELETE runs/<fname>            → borra un run
    GET  bias                      → estado actual de los buses bias
    POST bias                      → setea {name: V} o todos
    GET  status                    → temperatura, uptime, runs en flash, etc.
"""
import json
import time

import experiments
from storage import flash_log
from hardware import bias


_uptime_start = time.time()


def dispatch(method: str, path: str, body: str):
    parts = path.strip("/").split("/")
    try:
        if parts[0] == "experiments":
            return _experiments(method, parts[1:], body)
        if parts[0] == "runs":
            return _runs(method, parts[1:], body)
        if parts[0] == "bias":
            return _bias(method, body)
        if parts[0] == "status":
            return 200, "application/json", _status()
        return 404, "text/plain", "unknown route"
    except Exception as e:
        return 500, "text/plain", f"error: {e}"


# --- /api/experiments ---------------------------------------------------
def _experiments(method, sub, body):
    if not sub:
        if method == "GET":
            return 200, "application/json", experiments.list_all()
        return 405, "text/plain", "method not allowed"
    exp_id = sub[0]
    cls = experiments.get(exp_id)
    if len(sub) == 1 and method == "GET":
        # metadata
        return 200, "application/json", {
            "id": cls.ID, "name": cls.NAME,
            "description": cls.DESCRIPTION,
            "params": {k: {"default": v[0], "min": v[1], "max": v[2],
                           "unit": v[3]} for k, v in cls.PARAMS.items()},
            "acceptance": cls.ACCEPTANCE,
        }
    if len(sub) == 2 and sub[1] == "run" and method == "POST":
        params = json.loads(body) if body else {}
        exp = cls(params)
        result = exp.full_cycle()
        # guardar a flash
        # nota: traces en result["plots"] — sólo guardamos los primeros 4 plots
        traces = {}
        fs_hz = exp.raw.get("fs_hz", 0) if isinstance(exp.raw, dict) else 0
        for p in result["plots"][:8]:
            traces[p["label"]] = p["y"]
        fname = flash_log.save_run(cls.ID, exp.params,
                                   result["metrics"], traces, fs_hz)
        result["saved_as"] = fname
        return 200, "application/json", result
    return 405, "text/plain", "method not allowed"


# --- /api/runs ----------------------------------------------------------
def _runs(method, sub, body):
    if not sub and method == "GET":
        return 200, "application/json", {"runs": flash_log.list_runs()}
    if len(sub) == 1:
        fname = sub[0]
        if method == "GET":
            return 200, "text/csv", flash_log.read_run(fname)
        if method == "DELETE":
            flash_log.delete_run(fname)
            return 200, "application/json", {"deleted": fname}
    return 405, "text/plain", "method not allowed"


# --- /api/bias ----------------------------------------------------------
def _bias(method, body):
    if method == "GET":
        return 200, "application/json", {
            n: bias.get(n) for n in
            __import__("config").BIAS_BUS_NAMES
        }
    if method == "POST":
        data = json.loads(body) if body else {}
        if "preset" in data:
            if data["preset"] == "schwarzschild":
                bias.schwarzschild_profile()
            elif data["preset"] == "uniform":
                bias.uniform_profile(float(data.get("V", 2.0)))
            else:
                return 400, "text/plain", "preset desconocido"
        else:
            for k, v in data.items():
                bias.set(k, float(v))
        return 200, "application/json", {"ok": True}
    return 405, "text/plain", "method not allowed"


# --- /api/status --------------------------------------------------------
def _status():
    import gc, machine
    gc.collect()
    return {
        "uptime_s": int(time.time() - _uptime_start),
        "free_mem_kb": gc.mem_free() // 1024,
        "runs_stored": len(flash_log.list_runs()),
        "temp_C": _read_temp_c(),
        "firmware": __import__("config").FIRMWARE_VERSION,
        "pcb": __import__("config").PCB_VERSION,
    }


def _read_temp_c():
    try:
        import machine
        adc = machine.ADC(4)        # sensor interno RP2350
        raw = adc.read_u16() * 3.3 / 65535
        return round(27 - (raw - 0.706) / 0.001721, 1)
    except Exception:
        return None
