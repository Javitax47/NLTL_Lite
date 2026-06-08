"""
============================================================
  generate_showcase.py — Regenera data/figuras/showcase.html
============================================================

Escanea data/figuras/{ped,sci}/<ID>/ y genera una página HTML con
todos los GIFs pedagógicos y PNGs científicos del proyecto.

Para cada experimento muestra:
  - Su GIF pedagógico 3p_real_es (el más informativo)
  - Su PNG científico es
"""

import os, sys
from datetime import date

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIG_DIR = os.path.join(PROJECT_ROOT, "data", "figuras")

# Orden de presentación por bloques temáticos
ORDER = [
    ("Cell characterization (A)", ["A1", "A2", "A3"]),
    ("1D fundamentals (B)", ["B1", "B1b", "B2", "B3", "B4"]),
    ("2D geometry (S)", ["S1", "S2", "S3", "S3b", "S4"]),
    ("Propagation & metrics (D, G)", ["D1", "D2", "D3", "D4", "D5", "G1"]),
    ("Kerr (K)", ["K1", "K2", "K3", "K4", "K5"]),
    ("Sandbox (F)", ["F"]),
    ("Speculative (M)", ["M1", "M2", "M3", "M4", "M5", "M6", "M7"]),
    ("New publishable (N)", ["N1", "N2", "N3", "N4", "N5"]),
]


def has_outputs(exp_id):
    ped = os.path.join(FIG_DIR, "ped", exp_id)
    sci = os.path.join(FIG_DIR, "sci", exp_id)
    return os.path.exists(ped) or os.path.exists(sci)


def pick_ped(exp_id):
    """Pick a representative pedagogical GIF: 3p_real_es, else first."""
    ped = os.path.join(FIG_DIR, "ped", exp_id)
    if not os.path.isdir(ped):
        return None
    pref = f"{exp_id}_3p_real_es.gif"
    if os.path.exists(os.path.join(ped, pref)):
        return f"ped/{exp_id}/{pref}"
    gifs = sorted(f for f in os.listdir(ped) if f.endswith(".gif"))
    return f"ped/{exp_id}/{gifs[0]}" if gifs else None


def pick_sci(exp_id):
    sci = os.path.join(FIG_DIR, "sci", exp_id)
    if not os.path.isdir(sci):
        return None
    pref = f"{exp_id}_sci_es.png"
    if os.path.exists(os.path.join(sci, pref)):
        return f"sci/{exp_id}/{pref}"
    pngs = sorted(f for f in os.listdir(sci) if f.endswith(".png"))
    return f"sci/{exp_id}/{pngs[0]}" if pngs else None


def pick_3d(exp_id):
    """Return relative path to <exp_id>_3d_es.gif, or None if missing."""
    p = os.path.join(FIG_DIR, "3d", exp_id, f"{exp_id}_3d_es.gif")
    return f"3d/{exp_id}/{exp_id}_3d_es.gif" if os.path.exists(p) else None


def generate_html():
    parts = ["""<!doctype html>
<html lang="es">
<head>
<meta charset="utf-8"/>
<title>NLTL_Lite — Showcase de visualizaciones</title>
<style>
  body { font-family: -apple-system, Segoe UI, sans-serif;
         max-width: 1400px; margin: 0 auto; padding: 20px;
         background: #f0f0f0; color: #222; }
  h1 { font-size: 28px; margin-bottom: 4px; }
  .subtitle { color: #555; margin-bottom: 30px; }
  h2 { border-bottom: 2px solid #444; padding-bottom: 6px; margin-top: 40px; }
  .grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(380px, 1fr));
          gap: 24px; }
  .card { background: white; border-radius: 8px; padding: 12px;
          box-shadow: 0 2px 6px rgba(0,0,0,0.08); }
  .card h3 { margin: 0 0 8px 0; font-size: 18px; color: #1a4480; }
  .pair { display: flex; flex-direction: column; gap: 8px; }
  .imgwrap { background: #fafafa; padding: 6px; border-radius: 4px;
             border: 1px solid #ddd; }
  .imgwrap img { width: 100%; display: block; }
  .file { font-family: monospace; font-size: 10px; color: #777;
          margin-top: 2px; text-align: center; }
  .legend { color: #666; font-size: 13px; margin-bottom: 16px; }
</style>
</head>
<body>
""", f"<h1>NLTL_Lite — Showcase de visualizaciones</h1>",
        f"<div class='subtitle'>Generado {date.today().isoformat()} · "
        f"data/figuras/{{ped,sci}}/&lt;ID&gt;/</div>",
        "<div class='legend'>Por experimento se muestra el GIF pedagógico "
        "(modo 3 partículas, velocidad real, español), la versión científica, "
        "y (si existe) la vista 3D animada con cámara rotante. "
        "Cada experimento tiene 12 GIFs ped adicionales (modes × velocidades × idiomas), "
        "una variante PNG en inglés, y una versión 3D en/es.</div>"]

    total = 0
    for section, exps in ORDER:
        parts.append(f"<h2>{section}</h2>")
        parts.append("<div class='grid'>")
        for exp_id in exps:
            if not has_outputs(exp_id):
                continue
            ped_path = pick_ped(exp_id)
            sci_path = pick_sci(exp_id)
            d3_path = pick_3d(exp_id)
            parts.append(f"<div class='card'><h3>{exp_id}</h3><div class='pair'>")
            if ped_path:
                parts.append(f"<div class='imgwrap'><img loading='lazy' "
                              f"src='{ped_path}' alt='{exp_id} ped'></div>")
                parts.append(f"<div class='file'>{ped_path}</div>")
            if sci_path:
                parts.append(f"<div class='imgwrap'><img loading='lazy' "
                              f"src='{sci_path}' alt='{exp_id} sci'></div>")
                parts.append(f"<div class='file'>{sci_path}</div>")
            if d3_path:
                parts.append(f"<div class='imgwrap'><img loading='lazy' "
                              f"src='{d3_path}' alt='{exp_id} 3d'></div>")
                parts.append(f"<div class='file'>{d3_path}</div>")
            parts.append("</div></div>")
            total += 1
        parts.append("</div>")

    parts.append(f"<p style='margin-top:40px;color:#666;font-size:12px'>"
                  f"Total experimentos: {total}</p>")
    parts.append("</body></html>")
    return "\n".join(parts), total


if __name__ == "__main__":
    html, n = generate_html()
    out = os.path.join(FIG_DIR, "showcase.html")
    with open(out, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"Generated {out} with {n} experiments")
