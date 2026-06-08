"""
============================================================
  sims/visualize.py — CLI único de visualizaciones
============================================================

Auto-discovers `viz.py` en cada carpeta de experimento y orquesta
la regeneración de ped GIFs + sci PNGs.

Salidas:
  data/figuras/ped/<ID>/<ID>_<mode>_<vel>_<lang>.gif    (12 por experimento)
  data/figuras/sci/<ID>/<ID>_sci_<lang>.png             (2 por experimento)

Uso:
    python sims/visualize.py                  # regenera ped + sci (todo)
    python sims/visualize.py --only K4        # un experimento
    python sims/visualize.py --only K4,K5,S1  # varios
    python sims/visualize.py --list           # listar IDs disponibles
    python sims/visualize.py --showcase       # regenera showcase.html
    python sims/visualize.py --3d             # genera viz 3D (todos)
    python sims/visualize.py --3d --only K4   # 3D de un experimento
"""

import os
import sys
import argparse
import importlib
import time

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SIMS_DIR = os.path.join(PROJECT_ROOT, "sims")

# Carpetas con experimentos (orden de presentación)
EXP_FOLDERS = [
    "01_cell", "02_soliton", "03_horizon", "04_bhl",
    "05_cluster", "06_propagation", "07_lensing", "08_kerr",
    "09_sandbox", "10_speculative",
]


def discover_registry():
    """Importa viz.py de cada carpeta y combina sus REGISTRY dicts."""
    registry = {}
    for folder in EXP_FOLDERS:
        folder_path = os.path.join(SIMS_DIR, folder)
        if not os.path.isdir(folder_path):
            continue
        sys.path.insert(0, folder_path)
        try:
            # Forzar recarga si ya estaba importado de otra carpeta
            if "viz" in sys.modules:
                del sys.modules["viz"]
            mod = importlib.import_module("viz")
            if not hasattr(mod, "REGISTRY"):
                continue
            for exp_id, fn in mod.REGISTRY.items():
                registry[exp_id] = (folder, fn)
        except Exception as e:
            print(f"  [WARN] no pude cargar {folder}/viz.py: {e}")
        finally:
            if folder_path in sys.path:
                sys.path.remove(folder_path)
    return registry


def list_experiments(registry):
    print(f"Experimentos disponibles ({len(registry)}):")
    by_folder = {}
    for exp_id, (folder, _) in registry.items():
        by_folder.setdefault(folder, []).append(exp_id)
    for folder in EXP_FOLDERS:
        if folder in by_folder:
            ids = sorted(by_folder[folder])
            print(f"  {folder:<20}  {', '.join(ids)}")


def render(registry, exp_ids):
    print(f"Renderizando {len(exp_ids)} experimentos: {', '.join(exp_ids)}")
    results = []
    for exp_id in exp_ids:
        if exp_id not in registry:
            print(f"\n[SKIP] {exp_id}: no en registry")
            results.append((exp_id, False, 0))
            continue
        folder, fn = registry[exp_id]
        print(f"\n{'='*60}")
        print(f"  {exp_id}  ({folder})")
        print(f"{'='*60}")
        t0 = time.time()
        try:
            fn()
            ok = True
        except Exception as e:
            print(f"  ERROR: {e}")
            import traceback; traceback.print_exc()
            ok = False
        results.append((exp_id, ok, time.time() - t0))
    print(f"\n{'='*60}\n  Resumen\n{'='*60}")
    for exp_id, ok, dt in results:
        status = "OK  " if ok else "FAIL"
        print(f"  [{status}]  {exp_id:<6}  {dt:6.1f} s")
    total = sum(dt for _, _, dt in results)
    print(f"\nTiempo total: {total:.1f} s ({total/60:.1f} min)")


def render_showcase():
    print("Regenerando data/figuras/showcase.html ...")
    sys.path.insert(0, os.path.join(SIMS_DIR, "lib"))
    import showcase
    html, n = showcase.generate_html()
    out = os.path.join(PROJECT_ROOT, "data", "figuras", "showcase.html")
    with open(out, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"  -> {out}  ({n} experimentos)")


def render_3d(only=None):
    sys.path.insert(0, os.path.join(SIMS_DIR, "lib"))
    import render_3d as r3d
    r3d.render_all_3d(only=only)


def main():
    p = argparse.ArgumentParser(
        description="NLTL_Lite — regenera visualizaciones (ped + sci).")
    p.add_argument("--only", help="IDs separados por comas (ej: K4,K5,S1)")
    p.add_argument("--list", action="store_true",
                   help="Listar experimentos disponibles")
    p.add_argument("--showcase", action="store_true",
                   help="Regenerar data/figuras/showcase.html")
    p.add_argument("--3d", action="store_true", dest="three_d",
                   help="Generar visualizaciones 3D en data/figuras/3d/")
    args = p.parse_args()

    if args.three_d:
        render_3d(only=args.only)
        return

    registry = discover_registry()

    if args.list:
        list_experiments(registry)
        return
    if args.showcase:
        render_showcase()
        return

    exp_ids = (args.only.split(",") if args.only
               else sorted(registry.keys()))
    render(registry, exp_ids)


if __name__ == "__main__":
    main()
