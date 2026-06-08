"""
============================================================
  render_3d.py — Visualizaciones 3D para todos los experimentos
============================================================

Para cada experimento con cache disponible, genera 1 GIF 3D
en `data/figuras/3d/<ID>/<ID>_3d_<lang>.gif`.

  - 1D (B1, B2, B3, B4): surface 3D (cell, t, V) con cámara rotante
  - 2D (S, K, M, N, etc.): surface 3D (x_mm, y_mm, V) con triangulación
  - Trayectorias 2D: trayectoria 3D (x_mm, y_mm, t_ns) para órbitas

Uso: `python sims/visualize.py --3d` o `python sims/visualize.py --3d --only K4`
"""

import os, sys
import numpy as np

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "05_cluster"))
# Force-load sims/lib/viz.py to avoid name collision with per-folder viz.py.
import importlib.util as _ilu
_VIZ_PATH = os.path.join(os.path.dirname(__file__), "viz.py")
_spec = _ilu.spec_from_file_location("nltl_viz_lib", _VIZ_PATH)
vu = _ilu.module_from_spec(_spec)
sys.modules["nltl_viz_lib"] = vu
_spec.loader.exec_module(vu)

DATA = os.path.join(PROJECT_ROOT, "data")


def _out_path(exp_id, lang):
    out_dir = os.path.join(DATA, "figuras", "3d", exp_id)
    os.makedirs(out_dir, exist_ok=True)
    return os.path.join(out_dir, f"{exp_id}_3d_{lang}.gif")


def _load_cache(subdir, name):
    p = os.path.join(DATA, "cache", subdir, f"{name}.npz")
    if not os.path.exists(p):
        return None
    return vu.load_run(p)


def _has_cache(subdir):
    return os.path.isdir(os.path.join(DATA, "cache", subdir))


# Mapping: exp_id → (cache_subdir, cache_name) for 2D experiments
EXP_2D = {
    "S1": ("S1", "schwarzschild"),
    "S2": ("S2", "G2_fuerte"),
    "S3": ("S3", "T2_tang_schwarz_CCW"),
    "S3b": ("S3b", "E2_3src_schwarz"),
    "G1": ("G1", "schwarzschild"),
    "K1": ("K1", "CCW"),
    "K2": ("K2", "CCW"),
    "K3": ("K2", "CCW"),
    "K4": ("K4", "A_dt6.67_CCW_CCW"),
    "K5": ("K5", "D_rot_abs"),
    "D2": ("D2", "D2"),
    "D4": ("D4", "schwarzschild"),
    "D5": ("D5", "schwarzschild"),
    "F": ("F", "F4_sec_wide"),
    "M1": ("M1", "pump_2p0V"),
    "M2": ("M2", "UV1_2_f30MHz"),
    "M3": ("M3", "S1_om25_dt0"),
    "M4": ("M4", "merger"),
    "M5": ("M5", "vamp_p2p00"),
    "M6": ("M6", "wedge_30"),
    "M7": ("M7", "inflation"),
    "N1": ("N1", "dt_6ns"),
    "N3": ("N3", "step_strong"),
    "N4": ("N4", "V5p0"),
    "N5": ("N5", "B"),
}

# Mapping for 1D experiments
EXP_1D = {
    "B1": ("B1", "V2.0"),       # KdV formation V=2V
    "B2": ("B2", "C_both"),     # 1D BH horizon: soliton + probe
    "B3": ("B3", "C_WH"),       # 1D WH horizon: inverse soliton + probe
    "B4": ("B4_v31", "ring"),   # BHL 1D ring topology
    "N2": ("N2", "V2p0_sol"),   # KdV scattering: soliton V=2V (dict format)
}


STRINGS_3D = {
    "es": {
        "title_2d": "{exp_id} — Visualización 3D del campo V(x,y,t)",
        "title_1d": "{exp_id} — Spacetime 3D V(celda, t)",
        "subtitle": "Superficie 3D con cámara rotante · z = amplitud V",
        "verdict": "Visualización 3D · navega la cámara para ver la dinámica",
    },
    "en": {
        "title_2d": "{exp_id} — 3D field visualization V(x,y,t)",
        "title_1d": "{exp_id} — 3D spacetime V(cell, t)",
        "subtitle": "3D surface with rotating camera · z = amplitude V",
        "verdict": "3D visualization · rotating camera reveals dynamics",
    },
}


def _get_2d_coords():
    """Cargar coordenadas 2D del cluster (3 anillos)."""
    sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
    import topology as topo
    return topo.get_topology(3)["coords"]


def render_2d_experiment_3d(exp_id, lang):
    """Render 3D surface GIF for a 2D experiment."""
    if exp_id not in EXP_2D:
        return False
    subdir, name = EXP_2D[exp_id]
    out = _load_cache(subdir, name)
    if out is None:
        print(f"  [SKIP] {exp_id}: no cache {subdir}/{name}")
        return False
    time_ns, data = out
    coords = _get_2d_coords()
    S = STRINGS_3D[lang]
    title = (S["title_2d"].format(exp_id=exp_id) + "\n" + S["subtitle"])
    verdict = S["verdict"]
    out_path = _out_path(exp_id, lang)
    print(f"  -> {os.path.relpath(out_path, PROJECT_ROOT)}")
    vu.render_3d_surface_2d(out_path, coords, data, time_ns,
                              title=title, verdict=verdict, dpi=70)
    return True


def render_1d_experiment_3d(exp_id, lang):
    """Render 3D surface GIF for a 1D experiment.

    Soporta dos formatos de cache:
      - `{time_ns, V}` con V de forma (N_cells, N_t)        — formato directo
      - `{time, data}` donde data es dict {node_idx: array} — formato legacy
    """
    if exp_id not in EXP_1D:
        return False
    subdir, name = EXP_1D[exp_id]
    p = os.path.join(DATA, "cache", subdir, f"{name}.npz")
    if not os.path.exists(p):
        print(f"  [SKIP] {exp_id}: no cache {subdir}/{name}")
        return False
    z = np.load(p, allow_pickle=True)
    keys = z.files
    if "V" in keys and ("time_ns" in keys or "time" in keys):
        V = z["V"]
        time_ns = z["time_ns"] if "time_ns" in keys else z["time"]
    elif "data" in keys and ("time" in keys or "time_ns" in keys):
        time_ns = z["time_ns"] if "time_ns" in keys else z["time"]
        d_obj = z["data"]
        data = d_obj.item() if d_obj.dtype == object else d_obj
        n_cells = max(data.keys()) + 1
        V = np.zeros((n_cells, len(time_ns)))
        for k, v in data.items():
            V[int(k)] = v
    else:
        print(f"  [SKIP] {exp_id}: cache format no reconocido ({keys})")
        return False
    S = STRINGS_3D[lang]
    title = S["title_1d"].format(exp_id=exp_id) + "\n" + S["subtitle"]
    verdict = S["verdict"]
    out_path = _out_path(exp_id, lang)
    print(f"  -> {os.path.relpath(out_path, PROJECT_ROOT)}")
    vu.render_3d_surface_1d(out_path, V, time_ns,
                              title=title, verdict=verdict, dpi=70)
    return True


def render_all_3d(only=None):
    print("Generando visualizaciones 3D...")
    n_ok = 0
    n_fail = 0
    exp_2d_ids = list(EXP_2D.keys())
    exp_1d_ids = list(EXP_1D.keys())
    all_ids = exp_1d_ids + exp_2d_ids
    target = (set(only.split(",")) if only else set(all_ids))

    for lang in ["es", "en"]:
        print(f"\n--- Language: {lang} ---")
        for exp_id in all_ids:
            if exp_id not in target:
                continue
            try:
                if exp_id in EXP_1D:
                    ok = render_1d_experiment_3d(exp_id, lang)
                else:
                    ok = render_2d_experiment_3d(exp_id, lang)
                n_ok += 1 if ok else 0
                n_fail += 0 if ok else 1
            except Exception as e:
                print(f"  [FAIL] {exp_id}: {e}")
                n_fail += 1
    print(f"\nResumen 3D: {n_ok} OK · {n_fail} fail/skip")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--only", help="IDs separados por comas")
    args = p.parse_args()
    render_all_3d(only=args.only)
