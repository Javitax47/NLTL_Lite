"""
============================================================
  Experimento D2 — Difraccion 2D (#3 del plan)
============================================================

Pulso corto inyectado en el centro del cluster 37 nodos.
Observar la propagacion radial del frente de onda y verificar
simetria hexagonal (rotacion C6 del lattice).

Analogia: principio de Huygens. Cada nodo se convierte en un
emisor secundario, generando un frente de onda circular.

Para verificar isotropia: comparar amplitud en los 6 vertex de
cada anillo. En lattice triangular, hay anisotropia natural
(la red prefiere direcciones 0°/60°/...), pero deberia ser
< 10-20% para que el cluster sea util como medio 2D.

Configuracion:
  - V_bias uniforme = 2V (medio homogeneo, sin gradiente)
  - Pulso 1V, 5ns ancho en n0 (centro)
  - Terminacion 50 Ohm en los 6 vertex outer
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "D2")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]

# Pulso de excitacion (Gaussian-like)
V_AMP   = 1.0
T_DELAY = "20n"
T_RISE  = "2n"
T_FALL  = "2n"
T_WIDTH = "5n"
T_SIM   = 400
T_STEP  = "0.2n"


def run_sim(force=False):
    cache_path = os.path.join(CACHE_DIR, "D2.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    # Inyeccion en CENTRO (n0)
    sources = [
        f"V_in  src  0  PULSE(0 {V_AMP} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in  src  n0  50",
    ]
    # Terminacion 50 Ohm en TODOS los 6 vertex outer
    terminations = {v: ("R", 50) for v in OUTER}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages={b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)},
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, "_tmp_D2.cir")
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
    vu.save_run(cache_path, time_ns, data, meta={"experiment": "D2"})
    return time_ns, data


def t_llegada_envelope(time_ns, v, t_min=20.0):
    """Tiempo del max envelope."""
    mask = time_ns >= t_min
    t = time_ns[mask]
    sub = v[mask] - v[mask].mean()
    env = np.abs(hilbert(sub))
    if env.max() < 1e-4:
        return None, 0.0
    i = int(np.argmax(env))
    return float(t[i]), float(env.max())


# ------------------------------------------------------------
print("=" * 70)
print(f"Sim D2 — Difraccion 2D en cluster 37 nodos (#3 del plan)")
print(f"  Inyeccion en n0 (centro), pulso {V_AMP}V x {T_WIDTH}")
print("=" * 70)

out = run_sim()
if out is None:
    print("ERROR")
    sys.exit(1)
time_ns, data = out
print(f"  Sim OK ({len(time_ns)} puntos, {len(data)} nodos)")

# ------------------------------------------------------------
# Analisis: amplitud y tiempo de llegada por anillo
# ------------------------------------------------------------
coords = topo["coords"]
radii = np.hypot(coords[:, 0], coords[:, 1]) * 1e3   # mm

# Agrupar nodos por radio
from collections import defaultdict
grupos_radio = defaultdict(list)
for n in range(N_NODES):
    r_key = round(radii[n] * 10) / 10  # 0.1 mm precision
    grupos_radio[r_key].append(n)

print("\nAmplitud max y tiempo de llegada por anillo:")
print(f"  {'r (mm)':>8}  {'N_nodos':>7}  {'<A_max> (V)':>11}  {'std A':>8}  "
      f"{'<t_llegada> (ns)':>17}  {'asim ang':>8}")
print("  " + "-" * 80)
resumen = []
for r in sorted(grupos_radio.keys()):
    nodos = grupos_radio[r]
    amps = []
    tiempos = []
    for n in nodos:
        if n in data:
            t, a = t_llegada_envelope(time_ns, data[n])
            if t: tiempos.append(t); amps.append(a)
    if amps:
        a_mean = np.mean(amps)
        a_std = np.std(amps)
        t_mean = np.mean(tiempos)
        asim = (max(amps) - min(amps)) / max(a_mean, 1e-6) if len(amps) > 1 else 0
        resumen.append({"r": r, "nodos": nodos, "a_mean": a_mean,
                        "a_std": a_std, "t_mean": t_mean, "asim": asim})
        print(f"  {r:>7.2f}  {len(nodos):>7}  {a_mean:>9.4f}  "
              f"{a_std:>7.4f}  {t_mean:>15.1f}  {asim:>7.2%}")

# Verificar simetria hexagonal C6 en cada anillo
print("\nVerificacion simetria C6 (rotacion 60°):")
ring1_vtx = topo["IDX_RING_VERTEX"][0]
ring3_vtx = topo["IDX_RING_VERTEX"][2]
for nombre, ring in [("Ring-1 vertex", ring1_vtx), ("Ring-3 vertex", ring3_vtx)]:
    amps = []
    for n in ring:
        if n in data:
            _, a = t_llegada_envelope(time_ns, data[n])
            amps.append(a)
    if amps:
        a_arr = np.array(amps)
        cv = np.std(a_arr) / np.mean(a_arr)  # coeficiente de variacion
        print(f"  {nombre}: A = {amps}, CV = {cv:.2%}")

# Velocidad del frente: r vs t_llegada
print("\nVelocidad del frente de Huygens (radio vs tiempo de llegada):")
r_arr = np.array([x["r"] for x in resumen if x["r"] > 0])
t_arr = np.array([x["t_mean"] for x in resumen if x["r"] > 0])
if len(r_arr) > 2:
    # Ajuste lineal r(t) = v*(t - t0)
    coef = np.polyfit(t_arr, r_arr, 1)
    v_huygens = coef[0]  # mm/ns = 10^6 m/s = 1000 km/s
    print(f"  Velocidad efectiva del frente: {v_huygens*1000:.0f} km/s")
    print(f"  v lineal teorica DC (LC):     {1e3 * 8e-3 / np.sqrt(330e-9 * 25.4e-12) / 1e6:.0f} km/s ish (depende de freq)")

# ============================================================
# Figura principal: 6 paneles
# ============================================================
EDGES = topo["edges"]
fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim D2 — Difraccion 2D (Huygens) en cluster 37 nodos\n"
             "Pulso 5ns en n0 (centro), bias uniforme 2V",
             fontsize=11)

# (1) Tiempo de llegada por nodo (PRINCIPAL: muestra frente esferico)
ax = fig.add_subplot(2, 3, 1)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, t_arr_n = vu.time_of_flight_map(
    coords, time_ns, data, ax=ax, threshold_rel=0.3, t_min=15,
    title="Tiempo de llegada por nodo\n"
          "anillos concentricos = frente esferico (Huygens)")
ax.plot(0, 0, "*", color="lime", ms=20, mec="k", mew=1.2, zorder=5)

# (2) Mapa de amplitud sin saturacion
ax = fig.add_subplot(2, 3, 2)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
vu.peak_amplitude_map(coords, time_ns, data, ax=ax,
                     title="Amplitud max |V| (percentil 95)\n"
                           "decae con r como esperado en 2D",
                     clip_percentile=95)
ax.plot(0, 0, "*", color="lime", ms=20, mec="k", mew=1.2, zorder=5)

# (3) Snapshot del frente a t=40ns (clave: muestra el anillo de Huygens)
ax = fig.add_subplot(2, 3, 3)
t_snapshot = 40
idx_t = int(np.argmin(np.abs(time_ns - t_snapshot)))
V_t = np.array([data[i][idx_t] if i in data else 0 for i in range(N_NODES)])
sym = np.percentile(np.abs(V_t), 99) * 0.8
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3, c=V_t,
                s=200, cmap="RdBu_r", edgecolor="k", linewidth=0.5,
                vmin=-sym, vmax=+sym)
ax.set_aspect("equal")
ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title(f"Snapshot V(x,y) a t={t_snapshot}ns\n"
            "frente concentrico visible", fontsize=9)
plt.colorbar(sc, ax=ax, label="V (V)", fraction=0.04)

# (4) r vs t (velocidad del frente Huygens)
ax = fig.add_subplot(2, 3, 4)
ax.plot(t_arr, r_arr, "o", color="black", ms=10, label="Datos por anillo")
if len(r_arr) > 2:
    t_fit = np.linspace(t_arr.min(), t_arr.max(), 50)
    r_fit = np.polyval(coef, t_fit)
    ax.plot(t_fit, r_fit, "--", color="red", lw=1.8,
            label=f"v = {v_huygens*1000:.0f} km/s")
ax.set_xlabel("Tiempo de llegada (ns)")
ax.set_ylabel("Radio del anillo (mm)")
ax.set_title("Frente de onda r(t): expansion isotropica\n"
            "(linealidad confirma v constante = medio homogeneo)",
            fontsize=9)
ax.legend(fontsize=9)

# (5) Diagrama polar: amplitud y t_llegada en los 6 vertex ring-3
ax = fig.add_subplot(2, 3, 5, projection="polar")
ring3_v = topo["IDX_RING_VERTEX"][2]
angs = np.array([np.arctan2(coords[n, 1], coords[n, 0]) for n in ring3_v])
amps_r3 = np.array([vu.first_arrival(time_ns, data[n], 0.3, 15)[1]
                    for n in ring3_v])
# Cerrar el ciclo
ang_plot = np.concatenate([angs, [angs[0]]])
amp_plot = np.concatenate([amps_r3, [amps_r3[0]]])
ax.plot(ang_plot, amp_plot, "o-", color="crimson", lw=2, ms=8)
ax.fill(ang_plot, amp_plot, color="crimson", alpha=0.2)
ax.set_title(f"Amplitud en ring-3 vertex (test isotropia)\n"
            f"CV = {np.std(amps_r3)/np.mean(amps_r3)*100:.1f}% "
            f"(< 5% es isotropico)", fontsize=9, pad=15)

# (6) Trazas radiales
ax = fig.add_subplot(2, 3, 6)
camino = [0, 1, 7, 19]
nombres = ["n0 centro", "n1 ring1 (r=8mm)",
           "n7 ring2v (r=16mm)", "n19 ring3v (r=24mm)"]
colors = ["black", "navy", "darkgreen", "crimson"]
for i, (n, name, c) in enumerate(zip(camino, nombres, colors)):
    if n in data:
        ax.plot(time_ns, data[n] + i*0.2, color=c, lw=1.3,
                label=name)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V + offset")
ax.set_title("Trazas radiales (waterfall offset)\n"
            "retardo proporcional a r = velocidad constante", fontsize=9)
ax.legend(fontsize=7, loc="upper right")
ax.set_xlim([0, 120])

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "D2_difraccion.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
# Snapshot grid temporal
# ============================================================
fig = plt.figure(figsize=(18, 7))
t_targets = [20, 30, 40, 50, 65, 90]
vu.snapshot_grid(coords, time_ns, data, t_targets, edges=EDGES,
                fig=fig, suptitle="D2 — Frente de Huygens (snapshots)")
out_path2 = os.path.join(FIG_DIR, "D2_difraccion_snapshots.png")
plt.savefig(out_path2, dpi=140, bbox_inches="tight")
print(f"Snapshots: {out_path2}")
plt.close()


# Animacion
try:
    gif_path = os.path.join(FIG_DIR, "D2_difraccion.gif")
    vu.propagation_animation(
        coords, time_ns, data, EDGES, gif_path,
        fps=20, t_window=(0, 120), dpi=80,
        title="D2: frente Huygens desde n0")
    print(f"Animacion: {gif_path}")
except Exception as e:
    print(f"Animacion fallida: {e}")
