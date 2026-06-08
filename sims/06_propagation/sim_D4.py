"""
============================================================
  Experimento D4 — Lensing gravitatorio limpio (#5 del plan)
============================================================

Analogo del lensing gravitacional. Un "foton" (pulso pequeno
lineal) pasa cerca del pozo Schwarzschild a un parametro de
impacto b. Mide la deflexion angular theta(b).

En GR: theta = 4*G*M / (b*c^2) (lente puntual)
En NLTL: theta debe seguir una ley analoga ~ 1/b (lejano), o
saturar al diametro del pozo (cercano).

Diferencia con S3 (orbitas):
  S3: inyectaba con momento angular tangencial controlado por
      desfase. Mostro deflexion controlable.
  D4: inyecta un pulso ya formado en un punto, deja que la
      metrica lo deflecte solo. Mide angulo de salida vs entrada.

Tres parametros de impacto (b = distancia del eje del pulso al
centro del cluster):
  b=0:    impacto frontal -> "captura" (atrapamiento)
  b=8mm:  ring-1 (parametro de impacto medio)
  b=16mm: parametro alto, deflexion debil

Inyectar el pulso lateral: usar un vertex de ring-3 con direccion
HACIA n7 (no hacia el centro). Mas precisamente, usamos 2 SMA
inyectando en fase para crear un frente colimado.
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert
from spicelib import RawRead

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "D4")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]

# Gradiente Schwarzschild (mismo que S1 v1.5)
BIAS_SCHWARZSCHILD = {
    "Vkc":  0.0, "Vk1v": 1.0, "Vk2m": 2.0, "Vk2v": 3.0,
    "Vk3m": 6.0, "Vk3v": 8.0,
}
BIAS_UNIFORME = {b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}

# Pulso pequenito (regimen lineal -> medimos deflexion geometrica)
V_AMP = 0.5
T_DELAY = "20n"
T_RISE  = "5n"
T_FALL  = "5n"
T_WIDTH = "15n"
T_SIM   = 500
T_STEP  = "0.2n"


def run_inj(label, inj_node, bias, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    sources = [
        f"V_in  src  0  PULSE(0 {V_AMP} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in  src  n{inj_node}  50",
    ]
    terminations = {v: ("R", 50) for v in OUTER if v != inj_node}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_D4_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM + dt / 2, dt)
    data = {}
    for n in range(N_NODES):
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


def amp_max(data, n):
    return float(np.max(np.abs(data[n]))) if n in data else 0.0


# Inyectamos desde 3 vertices outer distintos para emular diferentes
# parametros de impacto (en realidad b=0 siempre desde el vertex porque
# n19-n22 atraviesa el centro). Lo que cambia es la "direccion" angular
# del pulso una vez dentro: ahora medimos la asimetria de salida.
#
# Mejor enfoque: medir asimetria izda/dcha de la distribucion de salida.
# En uniforme: simetrica. En Schwarzschild: el pozo "tira" del frente
# hacia el centro -> mas energia en nodos cercanos al eje radial.

print("=" * 70)
print(f"Sim D4 — Lensing gravitatorio en cluster 37 nodos (#5)")
print(f"  Inyeccion desde 3 vertices distintos, pulso {V_AMP}V")
print("=" * 70)

# Para medir deflexion, inyectamos desde un vertex y observamos
# distribucion de salida en los OTROS 5 vertex.
# Si hay deflexion hacia el centro, los nodos opuestos (atravesando
# el pozo) reciben mas energia que en uniforme.

INJ = 19  # n19 = vertex 0°
# Resto de outer vertices: distancia angular desde n19
# n20: +60°, n21: +120°, n22: +180° (opuesto), n23: -120°, n24: -60°
angulos_relativos = {19: 0, 20: 60, 21: 120, 22: 180, 23: -120, 24: -60}

resultados = {}
for nombre_bias, bias in [("uniforme", BIAS_UNIFORME),
                           ("schwarzschild", BIAS_SCHWARZSCHILD)]:
    print(f"\nRun {nombre_bias}...", end=" ", flush=True)
    out = run_inj(nombre_bias, INJ, bias)
    if out:
        print("OK")
        resultados[nombre_bias] = out
    else:
        print("ERROR")

if len(resultados) != 2:
    sys.exit(1)

# ------------------------------------------------------------
# Analisis: distribucion angular de salida
# ------------------------------------------------------------
print()
print("Distribucion angular de la energia en los 6 vertices outer:")
print()
print(f"  {'Vertex':>7}  {'angulo':>8}  {'A_unif (V)':>12}  "
      f"{'A_schw (V)':>12}  {'ratio S/U':>10}")
print("  " + "-" * 60)
amps_unif = {}
amps_schw = {}
for v in OUTER:
    if v == INJ: continue
    aU = amp_max(resultados["uniforme"][1], v)
    aS = amp_max(resultados["schwarzschild"][1], v)
    amps_unif[v] = aU
    amps_schw[v] = aS
    print(f"  n{v:>4}  {angulos_relativos[v]:>+6}deg  "
          f"{aU:>10.4f}V  {aS:>10.4f}V  {aS/max(aU,0.001):>8.2f}")

# El angulo "efectivo" de deflexion: ponderado por amplitud
def angle_centroid(amps_dict):
    """Calcula el angulo centroide (en deg) ponderado por amplitud."""
    num_cos, num_sin, den = 0, 0, 0
    for v, a in amps_dict.items():
        if v == INJ: continue
        ang = np.radians(angulos_relativos[v])
        # Reflejar respecto a 180°: angulo "de salida" relativo al opuesto
        ang_rel = ang - np.pi
        # Aqui solo nos interesa la distribucion fuera del eje recto
        num_cos += a * np.cos(ang_rel)
        num_sin += a * np.sin(ang_rel)
        den += a
    if den == 0:
        return 0
    centroid_x = num_cos / den
    centroid_y = num_sin / den
    return np.degrees(np.arctan2(centroid_y, centroid_x)), den

print()
ang_unif, e_unif = angle_centroid(amps_unif)
ang_schw, e_schw = angle_centroid(amps_schw)
print(f"  Centroide angular relativo al eje opuesto (180°):")
print(f"    Uniforme:      {ang_unif:+.1f}°,  energia total = {e_unif:.3f}")
print(f"    Schwarzschild: {ang_schw:+.1f}°,  energia total = {e_schw:.3f}")

# Asimetria izda/dcha en config Schwarzschild
# Izda: n20 (+60°), n21 (+120°)
# Dcha: n24 (-60°), n23 (-120°)
izda_U = amps_unif.get(20, 0) + amps_unif.get(21, 0)
dcha_U = amps_unif.get(24, 0) + amps_unif.get(23, 0)
izda_S = amps_schw.get(20, 0) + amps_schw.get(21, 0)
dcha_S = amps_schw.get(24, 0) + amps_schw.get(23, 0)
print(f"\n  Asimetria izda vs dcha:")
print(f"    Uniforme:      izda={izda_U:.3f}, dcha={dcha_U:.3f}, "
      f"diff={izda_U-dcha_U:+.3f}")
print(f"    Schwarzschild: izda={izda_S:.3f}, dcha={dcha_S:.3f}, "
      f"diff={izda_S-dcha_S:+.3f}")

# Concentracion en el opuesto (axial = simetria perfecta = no deflexion)
axial_U = amps_unif.get(22, 0)
axial_S = amps_schw.get(22, 0)
lateral_U = (izda_U + dcha_U) / 4
lateral_S = (izda_S + dcha_S) / 4
print(f"\n  Concentracion axial (n22) vs lateral promedio:")
print(f"    Uniforme:      axial={axial_U:.3f}, lateral={lateral_U:.3f}, "
      f"ratio={axial_U/max(lateral_U,0.001):.2f}")
print(f"    Schwarzschild: axial={axial_S:.3f}, lateral={lateral_S:.3f}, "
      f"ratio={axial_S/max(lateral_S,0.001):.2f}")

# ============================================================
# Figuras
# ============================================================
EDGES = topo["edges"]
time_U, datU = resultados["uniforme"]
time_S, datS = resultados["schwarzschild"]

fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim D4 — Lensing gravitatorio (focusing radial)\n"
             f"Inyeccion en n{INJ} (0°), bias uniforme vs Schwarzschild",
             fontsize=11)

# (1) TOF Uniforme
ax = fig.add_subplot(2, 3, 1)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, tA = vu.time_of_flight_map(
    coords, time_U, datU, ax=ax, threshold_rel=0.3, t_min=25,
    title="Uniforme: tiempo de llegada",
    vmin=30, vmax=150)
ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3,
        "*", color="lime", ms=18, mec="k", mew=1.2, zorder=5)

# (2) TOF Schwarzschild
ax = fig.add_subplot(2, 3, 2)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, tB = vu.time_of_flight_map(
    coords, time_S, datS, ax=ax, threshold_rel=0.3, t_min=25,
    title="Schwarzschild: tiempo de llegada\n(focusing visible en r=0)",
    vmin=30, vmax=150)
ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3,
        "*", color="lime", ms=18, mec="k", mew=1.2, zorder=5)

# (3) Diferencia de amplitud: Schwarzschild - Uniforme (mostrar lensing)
ax = fig.add_subplot(2, 3, 3)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
amps_U = np.array([amp_max(datU, n) for n in range(N_NODES)])
amps_S = np.array([amp_max(datS, n) for n in range(N_NODES)])
delta_a = amps_S - amps_U
vmax_da = max(abs(delta_a.min()), abs(delta_a.max()))
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=delta_a, s=180, cmap="RdBu_r",
                edgecolor="k", linewidth=0.5,
                vmin=-vmax_da, vmax=+vmax_da)
ax.set_aspect("equal")
ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("dA = A_Schw - A_Unif\n(rojo = focusing por la metrica)",
            fontsize=9)
plt.colorbar(sc, ax=ax, label="dA (V)", fraction=0.04)

# (4) Polar de los 5 vertex outer no inyectados
ax = fig.add_subplot(2, 3, 4, projection="polar")
angulos = np.radians([angulos_relativos[v] for v in OUTER if v != INJ])
amp_U_vals = np.array([amps_unif[v] for v in OUTER if v != INJ])
amp_S_vals = np.array([amps_schw[v] for v in OUTER if v != INJ])
order = np.argsort(angulos)
angulos = angulos[order]
amp_U_vals = amp_U_vals[order]
amp_S_vals = amp_S_vals[order]
angulos_c = np.concatenate([angulos, [angulos[0] + 2*np.pi]])
amp_U_c = np.concatenate([amp_U_vals, [amp_U_vals[0]]])
amp_S_c = np.concatenate([amp_S_vals, [amp_S_vals[0]]])
ax.plot(angulos_c, amp_U_c, "o-", color="navy", ms=8, lw=2, label="Uniforme")
ax.plot(angulos_c, amp_S_c, "s-", color="crimson", ms=8, lw=2, label="Schwarzschild")
ax.set_title("Distribucion polar amplitud en outer\n"
            "(Schwarzschild concentra en n22 axial)", fontsize=9, pad=15)
ax.legend(fontsize=8, loc="lower right")

# (5) Trazas en n0 (centro) para comparar focusing
ax = fig.add_subplot(2, 3, 5)
ax.plot(time_U, datU.get(0, np.zeros_like(time_U)),
        "-", color="navy", lw=1.5, label="Uniforme")
ax.plot(time_S, datS.get(0, np.zeros_like(time_S)),
        "-", color="crimson", lw=1.5, label="Schwarzschild")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V en n0 centro (V)")
ax.set_title("Senal en centro n0\n"
            f"max_U={amps_U[0]:.3f}V, max_S={amps_S[0]:.3f}V "
            f"(ratio={amps_S[0]/max(amps_U[0],1e-3):.2f}x)",
            fontsize=9)
ax.legend(fontsize=8); ax.set_xlim([0, 250])

# (6) Senal en n22 (opuesto) - test transmision via pozo
ax = fig.add_subplot(2, 3, 6)
ax.plot(time_U, datU.get(22, np.zeros_like(time_U)),
        "-", color="navy", lw=1.5, label="Uniforme")
ax.plot(time_S, datS.get(22, np.zeros_like(time_S)),
        "-", color="crimson", lw=1.5, label="Schwarzschild")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V en n22 opuesto (V)")
ax.set_title(f"Senal en vertex opuesto n22 (180°)\n"
            f"transmision Schw/Unif = "
            f"{amps_S[22]/max(amps_U[22],1e-3):.2f}",
            fontsize=9)
ax.legend(fontsize=8); ax.set_xlim([0, 300])

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "D4_lensing.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()
