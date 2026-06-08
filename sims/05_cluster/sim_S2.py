"""
============================================================
  Experimento S2 — Atrapamiento total radial 2D (#10)
============================================================

Soliton inyectado en ring-2 vertex con gradiente radial FUERTE
(pozo profundo en el centro). El soliton cae al pozo y queda
atrapado: NO sale por el vertice opuesto.

Diferencia con S1 (Schwarzschild estatico):
  S1: sonda lineal pequena, mide redshift/ralentizacion
  S2: soliton de gran amplitud, busca atrapamiento dinamico

Tres niveles de gradiente:
  G0: uniforme V=2V                            (control, soliton escapa)
  G1: gradiente moderado (0/1/4/6V)             (Schwarzschild S1)
  G2: gradiente fuerte   (0/2/6/8V, contraste mayor)  (atrapamiento)
  G3: invertido          (8/6/4/0V, anti-pozo)  (anti-atrapamiento)

Metrica: ratio amplitud(opuesto) / amplitud(entrada). Si la onda
queda atrapada en el pozo, el ratio baja.

Tambien: contar oscilaciones residuales en el centro (modos
atrapados) -- signatura cuasi-bound state.
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH
sys.path.insert(0, os.path.dirname(__file__))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "S2")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

INJ_VERTEX = 7
OPP_VERTEX = 10

def bias_dict(v_centro, v_r1, v_r2m, v_r2v):
    return {
        "Vkc":   v_centro,
        "Vk1a":  v_r1, "Vk1b":  v_r1, "Vk1c":  v_r1,
        "Vk2va": v_r2v, "Vk2vb": v_r2v, "Vk2vc": v_r2v,
        "Vk2ma": v_r2m, "Vk2mb": v_r2m, "Vk2mc": v_r2m,
    }

GRADIENTES = {
    "G0_uniforme":      bias_dict(2.0, 2.0, 2.0, 2.0),
    "G1_moderado":      bias_dict(0.0, 1.0, 4.0, 6.0),  # Schwarzschild S1
    "G2_fuerte":        bias_dict(0.0, 2.0, 6.0, 8.0),  # atrapamiento
    "G3_anti_pozo":     bias_dict(8.0, 6.0, 4.0, 0.0),  # invertido (control)
}

V_SOL   = 6.0   # amplitud soliton (grande, no-lineal)
T_DELAY = "30n"
T_RISE  = "10n"
T_FALL  = "10n"
T_WIDTH = "40n"
T_SIM   = 800
T_STEP  = "0.2n"

NODOS_SAVE = sorted(set([INJ_VERTEX, OPP_VERTEX, 0, 1, 4,
                          13, 14, 15, 16, 17, 18,
                          8, 9, 11, 12]))


def run_one(label, bias_voltages, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    sources = [
        f"V_in  src  0  PULSE(0 {V_SOL} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in  src  n{INJ_VERTEX}  50",
    ]
    terminations = {v: ("R", 50) for v in n2d.IDX_RING2_VERTEX if v != INJ_VERTEX}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias_voltages, save_nodes=list(range(n2d.N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
    )
    net = os.path.join(SIM_DIR, f"_tmp_S2_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  ERROR {label}: {res.stderr[:200]}")
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM + dt / 2, dt)
    data = {}
    for n in range(n2d.N_NODES):
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            pass
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    vu.save_run(cache_path, time_ns, data, meta={"label": label})
    return time_ns, data


# ------------------------------------------------------------
print("=" * 70)
print(f"Sim S2 — Atrapamiento total radial 2D (#10 del plan)")
print(f"  Soliton V_amp={V_SOL}V inyectado en n{INJ_VERTEX} hacia opuesto n{OPP_VERTEX}")
print("=" * 70)

resultados = {}
for label, bias in GRADIENTES.items():
    print(f"\n  {label}: V(centro)={bias['Vkc']}V, V(r1)={bias['Vk1a']}V, "
          f"V(r2m)={bias['Vk2ma']}V, V(r2v)={bias['Vk2va']}V...",
          end=" ", flush=True)
    out = run_one(label, bias)
    if out:
        resultados[label] = out
        print("OK")
    else:
        print("ERROR")

# ------------------------------------------------------------
# Analisis: ratio amplitud(opuesto)/amplitud(entrada)
# ------------------------------------------------------------
print()
print("Analisis de atrapamiento:")
print()
print(f"  {'Config':<20}  {'A(inj)':>8}  {'A(cen)':>8}  {'A(opp)':>8}  "
      f"{'A_cen/A_inj':>11}  {'A_opp/A_inj':>11}  {'E_cen_tardia':>13}")
print("  " + "-" * 92)

t_late_min = 300.0  # ns: ventana de "cola tardia" para detectar atrapamiento
analisis = {}
for label, (time_ns, data) in resultados.items():
    a_inj = float(np.max(np.abs(data[INJ_VERTEX])))
    a_cen = float(np.max(np.abs(data[0])))
    a_opp = float(np.max(np.abs(data[OPP_VERTEX])))
    # Energia residual en el centro despues de t_late_min (modos atrapados)
    mask = time_ns >= t_late_min
    e_late = float(np.sum(data[0][mask]**2)) / mask.sum()
    e_late_sqrt = np.sqrt(e_late)
    ratio_cen = a_cen / a_inj
    ratio_opp = a_opp / a_inj
    analisis[label] = {
        "a_inj": a_inj, "a_cen": a_cen, "a_opp": a_opp,
        "ratio_cen": ratio_cen, "ratio_opp": ratio_opp,
        "e_late": e_late_sqrt,
    }
    print(f"  {label:<20}  {a_inj:>7.3f}V {a_cen:>7.3f}V {a_opp:>7.3f}V  "
          f"{ratio_cen:>10.2%}  {ratio_opp:>10.2%}  {e_late_sqrt:>11.4f}V")

print()
# Compare G2 (atrapamiento) vs G0 (uniforme)
if "G0_uniforme" in analisis and "G2_fuerte" in analisis:
    r_G0 = analisis["G0_uniforme"]["ratio_opp"]
    r_G2 = analisis["G2_fuerte"]["ratio_opp"]
    if r_G2 < 0.7 * r_G0:
        print(f"  -> ATRAPAMIENTO CONFIRMADO en G2_fuerte:")
        print(f"     A_opp/A_inj baja de {r_G0:.1%} (uniforme) a {r_G2:.1%} (gradiente)")
    elif r_G2 < r_G0:
        print(f"  -> Atrapamiento parcial: ratio cae de {r_G0:.1%} a {r_G2:.1%}")
    else:
        print(f"  -> No hay atrapamiento detectable")
    print()
    e_G0 = analisis["G0_uniforme"]["e_late"]
    e_G2 = analisis["G2_fuerte"]["e_late"]
    print(f"  Energia residual tardia en n0:")
    print(f"     G0 uniforme:  {e_G0:.4f}V  (referencia)")
    print(f"     G2 atrapamiento: {e_G2:.4f}V  ({e_G2/max(e_G0,1e-6):.2f}x)")


# ============================================================
# Figuras mejoradas: spacetime + bias overlay + dispersion
# ============================================================
COORDS = n2d.hex_coords()
EDGES = n2d.hex_edges()
N_NODES = n2d.N_NODES

# Camino diametral n7 -> n0 -> n10
CAMINO_DIAM = [INJ_VERTEX, 13, 1, 0, 4, 16, OPP_VERTEX]
# Note: el camino exacto depende de la geometria v1 (19 nodos)
# Ajustamos al camino disponible
CAMINO_DIAM = [n for n in CAMINO_DIAM if n in resultados.get("G0_uniforme", (None, {}))[1]]
if not CAMINO_DIAM:
    CAMINO_DIAM = [INJ_VERTEX, 0, OPP_VERTEX]

fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim S2 — Atrapamiento radial: dispersion en pozo vs propagacion libre\n"
             f"Soliton {V_SOL}V en n{INJ_VERTEX}, 4 gradientes de bias",
             fontsize=11)

colors_g = {"G0_uniforme": "gray", "G1_moderado": "navy",
            "G2_fuerte": "crimson", "G3_anti_pozo": "darkgreen"}

# (1, 2) Spacetime uniforme vs G2 fuerte
for i, key in enumerate(["G0_uniforme", "G2_fuerte"]):
    if key not in resultados: continue
    ax = fig.add_subplot(2, 3, i + 1)
    time_ns, data = resultados[key]
    vu.spacetime_diagram(time_ns, data, CAMINO_DIAM, ax=ax,
                        title=f"Spacetime {key}\n"
                              f"diametro n{INJ_VERTEX} -> n0 -> n{OPP_VERTEX}",
                        t_max=200, sym_clip=V_SOL*0.5)

# (3) Bias overlay del G2 fuerte
ax = fig.add_subplot(2, 3, 3)
bias_per_node = np.array([
    GRADIENTES["G2_fuerte"].get(n2d.bias_bus_for_node(i), 2.0)
    for i in range(N_NODES)])
vu.bias_overlay_map(COORDS, bias_per_node, ax=ax,
                   title="G2 fuerte: bias por nodo\n(pozo profundo en centro)",
                   cmap="plasma", annotate=False)
ax.plot(COORDS[INJ_VERTEX, 0]*1e3, COORDS[INJ_VERTEX, 1]*1e3,
        "*", color="lime", ms=18, mec="k", mew=1.2)

# (4) V en centro: comparacion de los 4 gradientes
ax = fig.add_subplot(2, 3, 4)
for label, (time_ns, data) in resultados.items():
    if 0 in data:
        ax.plot(time_ns, data[0], color=colors_g[label], lw=1.3,
                label=label, alpha=0.85)
ax.axvspan(t_late_min, T_SIM, color="gold", alpha=0.15)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V en n0 (centro)")
ax.set_title("Senal en centro n0 (zona amarilla = ventana 'cola tardia')",
            fontsize=9)
ax.legend(fontsize=7)

# (5) V en opuesto
ax = fig.add_subplot(2, 3, 5)
for label, (time_ns, data) in resultados.items():
    if OPP_VERTEX in data:
        ax.plot(time_ns, data[OPP_VERTEX], color=colors_g[label], lw=1.3,
                label=label, alpha=0.85)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel(f"V en n{OPP_VERTEX} (opuesto)")
ax.set_title("Senal en opuesto: G2_fuerte muestra atenuacion\n"
            "(transmision reducida = dispersion del frente)", fontsize=9)
ax.legend(fontsize=7)

# (6) Ratios y energia residual (caracterizacion cuantitativa)
ax = fig.add_subplot(2, 3, 6)
labels = list(analisis.keys())
r_cen = [analisis[l]["ratio_cen"] for l in labels]
r_opp = [analisis[l]["ratio_opp"] for l in labels]
e_late = [analisis[l]["e_late"] for l in labels]
x = np.arange(len(labels))
w = 0.27
ax.bar(x - w, r_cen, w, color="orange", alpha=0.85, label="A_cen/A_inj")
ax.bar(x,     r_opp, w, color="purple", alpha=0.85, label="A_opp/A_inj")
ax2 = ax.twinx()
ax2.bar(x + w, e_late, w, color="teal", alpha=0.85,
        label="<E_late>^(1/2) en n0")
ax.set_xticks(x); ax.set_xticklabels(labels, rotation=20, fontsize=8)
ax.set_ylabel("ratio")
ax2.set_ylabel("E_residual tardia (V)")
ax.set_title("Cuantificacion: ratios + energia residual\n"
            "G2_fuerte: A_opp baja, E_late ALTA = atrapamiento parcial",
            fontsize=9)
# Combine legends
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7, loc="upper left")

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "S2_atrapamiento.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# Animacion comparativa: G0 uniforme vs G2 fuerte
try:
    for key in ["G0_uniforme", "G2_fuerte"]:
        if key not in resultados: continue
        time_ns, data = resultados[key]
        gif_path = os.path.join(FIG_DIR, f"S2_{key}.gif")
        vu.propagation_animation(
            COORDS, time_ns, data, EDGES, gif_path,
            fps=20, t_window=(0, 350), sym_clip=V_SOL*0.6, dpi=80,
            title=f"S2 {key}: propagacion del soliton")
        print(f"Animacion: {gif_path}")
except Exception as e:
    print(f"Animacion fallida: {e}")
