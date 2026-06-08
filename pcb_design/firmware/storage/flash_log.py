"""
flash_log.py — log circular de runs en el filesystem interno.

Almacena cada ejecución como un CSV en /runs/<exp_id>_<timestamp>.csv.
Rota FIFO cuando se superan config.MAX_RUNS_FLASH archivos.
"""
import os
import time

import config


def init():
    try:
        os.mkdir(config.FLASH_LOG_PATH)
    except OSError:
        pass    # ya existe


def list_runs():
    try:
        files = os.listdir(config.FLASH_LOG_PATH)
    except OSError:
        return []
    files = [f for f in files if f.endswith(".csv")]
    files.sort()
    return files


def save_run(exp_id: str, params: dict, metrics: dict,
             traces: dict, fs_hz: int, git_sha: str = "unknown"):
    """
    traces: {"n0": [v0, v1, ...], "n5": [...], ...}  todos misma longitud.
    Genera CSV con header de metadatos.
    """
    init()
    _rotate()
    ts = _timestamp()
    fname = f"{exp_id}_{ts}.csv"
    path = f"{config.FLASH_LOG_PATH}/{fname}"
    _write_csv(path, exp_id, params, metrics, traces, fs_hz, git_sha)
    return fname


def read_run(fname: str) -> str:
    path = f"{config.FLASH_LOG_PATH}/{fname}"
    with open(path, "r") as f:
        return f.read()


def delete_run(fname: str):
    path = f"{config.FLASH_LOG_PATH}/{fname}"
    try:
        os.remove(path)
    except OSError:
        pass


def _rotate():
    runs = list_runs()
    while len(runs) > config.MAX_RUNS_FLASH:
        os.remove(f"{config.FLASH_LOG_PATH}/{runs[0]}")
        runs = list_runs()


def _timestamp() -> str:
    t = time.localtime()
    return "{:04d}{:02d}{:02d}T{:02d}{:02d}{:02d}".format(*t[:6])


def _write_csv(path, exp_id, params, metrics, traces, fs_hz, git_sha):
    nodes = list(traces.keys())
    L = len(traces[nodes[0]]) if nodes else 0
    with open(path, "w") as f:
        # header de metadatos
        f.write(f"# experiment: {exp_id}\n")
        f.write(f"# date: {_timestamp()}\n")
        f.write(f"# fs_hz: {fs_hz}\n")
        f.write(f"# firmware: {config.FIRMWARE_VERSION}\n")
        f.write(f"# pcb: {config.PCB_VERSION}\n")
        f.write(f"# git_sha: {git_sha}\n")
        for k, v in params.items():
            f.write(f"# param.{k}: {v}\n")
        for k, v in metrics.items():
            f.write(f"# metric.{k}: {v}\n")
        f.write("# ---\n")
        f.write("t_ns," + ",".join(nodes) + "\n")
        dt_ns = 1e9 / fs_hz
        for i in range(L):
            row = [f"{i * dt_ns:.3f}"]
            for n in nodes:
                row.append(f"{traces[n][i]:.6f}")
            f.write(",".join(row) + "\n")
