"""
============================================================
  Experimento S1 v1.5 — Schwarzschild radial 37 nodos
============================================================

Version 3-anillos (37 nodos, 90 edges, diametro 48mm) del horizonte
BH estatico radial. Comparamos con S1 v1 (19 nodos, ralentizacion 1.40x).

Mejoras esperadas:
  - 8 saltos diametrales (vs 4 en v1) -> mas distancia para acumular efecto
  - 6 niveles radiales independientes (vs 4 en v1) -> gradiente mas suave
  - Mayor diametro (48 vs 32 mm) -> mas tiempo de transito

Configuracion bias (modo simetrico, 6 buses):
  Vkc  = 0V    (centro, maxima C, minima v)
  Vk1v = 1V    (ring-1)
  Vk2m = 2V    (ring-2 mid, r=14mm)
  Vk2v = 3V    (ring-2 vertex, r=16mm)
  Vk3m = 6V    (ring-3 mid, r=21mm)
  Vk3v = 8V    (ring-3 vertex, r=24mm - anillo exterior, maxima v)

Control: bias uniforme 2V.
Inyeccion: n19 (ring-3 vertex 0°) -> opuesto n22 (ring-3 vertex 180°)
Camino diametral: n19 -> mid_r3 -> n7 (r2v) -> n1 (r1) -> n0 (centro)
                  -> n4 (r1) -> n10 (r2v) -> mid_r3 -> n22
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "S1")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]

# SMA en outer vertex (ring-3): n19..n24
OUTER = topo["IDX_OUTER_VERTEX"]   # [19, 20, 21, 22, 23, 24]
INJ = OUTER[0]    # n19 (0°)
OPP = OUTER[3]    # n22 (180°)

# Camino diametral n19 -> n22
# Vamos a localizar el mid del ring-3 a 0° (entre n19 y otro vertex... pero
# el ring-3 mid esta entre vertex consecutivos, no en angulos como 0°).
# El ring-3 mid mas cercano al eje n19-n0: probablemente ninguno esta sobre el
# eje exacto. La conexion mas directa de n19 al centro es via n7 (ring-2
# vertex a 0°) -> n1 (ring-1 vertex a 0°) -> n0.

# El camino diametral atraviesa solo vertex:
CAMINO_DIAM = [INJ, 7, 1, 0, 4, 10, OPP]


def bias_uniforme():
    return {b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}

def bias_schwarzschild():
    return {
        "Vkc":  0.0,
        "Vk1v": 1.0,
        "Vk2m": 2.0,
        "Vk2v": 3.0,
        "Vk3m": 6.0,
        "Vk3v": 8.0,
    }


V_AMP   = 2.0
T_DELAY = "30n"
T_RISE  = "5n"
T_FALL  = "5n"
T_WIDTH = "30n"
T_SIM   = 800
T_STEP  = "0.2n"

NODOS_SAVE = sorted(set(range(N_NODES)))   # todos los nodos


def run_one(label, bias_voltages, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    sources = [
        f"V_in  src  0  PULSE(0 {V_AMP} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in  src  n{INJ}  50",
    ]
    terminations = {v: ("R", 50) for v in OUTER if v != INJ}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias_voltages, save_nodes=NODOS_SAVE,
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_S1v15_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=1200)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  ERROR {label}: {res.stderr[:200]}")
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM + dt / 2, dt)
    data = {}
    for n in NODOS_SAVE:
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


def t_llegada(time_ns, v, t_min=35.0, t_max=400.0):
    mask = (time_ns >= t_min) & (time_ns <= t_max)
    t = time_ns[mask]
    sub = v[mask] - v[mask].mean()
    env = np.abs(hilbert(sub))
    if env.max() < 1e-4:
        return None, 0.0
    i = int(np.argmax(env))
    return float(t[i]), float(env.max())


# ------------------------------------------------------------
print("=" * 72)
print(f"Sim S1 v1.5 — Schwarzschild en 37 nodos (3 anillos, 90 edges)")
print(f"  Inyeccion: n{INJ} (ring-3 vertex 0°)")
print(f"  Opuesto:   n{OPP} (ring-3 vertex 180°)")
print(f"  Diametro: {2 * N_RINGS * n2d.PITCH_M * 1e3:.0f} mm")
print(f"  Camino diametral: {CAMINO_DIAM}")
print("=" * 72)

print("\nRun A: bias uniforme V=2V (control)...", end=" ", flush=True)
outA = run_one("uniforme", bias_uniforme())
print("OK" if outA else "ERROR")

print("Run B: bias Schwarzschild (gradiente 0V->8V)...", end=" ", flush=True)
outB = run_one("schwarzschild", bias_schwarzschild())
print("OK" if outB else "ERROR")

if not (outA and outB):
    sys.exit(1)

time_ns, datA = outA
_,       datB = outB


# Analisis por nodo en camino diametral
print()
print("Tiempo de llegada y amplitud en camino diametral:")
print(f"  {'Nodo':<6}  {'UNIFORME':>22}  {'SCHWARZSCHILD':>22}")
print(f"  {'':<6}  {'t (ns)':>10}{'A_max (V)':>11}  "
      f"{'t (ns)':>10}{'A_max (V)':>11}")
print("  " + "-" * 70)
tiempos_A = {}; tiempos_B = {}; ampA = {}; ampB = {}
for n in CAMINO_DIAM:
    tA, aA = t_llegada(time_ns, datA.get(n, np.zeros_like(time_ns)))
    tB, aB = t_llegada(time_ns, datB.get(n, np.zeros_like(time_ns)))
    tiempos_A[n] = tA; tiempos_B[n] = tB
    ampA[n] = aA; ampB[n] = aB
    print(f"  n{n:<5}  {tA or 0:>8.1f}  {aA:>9.3f}  "
          f"{tB or 0:>8.1f}  {aB:>9.3f}")

# Tiempos clave: entrada -> centro -> opuesto
print()
if tiempos_A[INJ] and tiempos_A[0] and tiempos_A[OPP]:
    t_in_A, t_cen_A, t_out_A = tiempos_A[INJ], tiempos_A[0], tiempos_A[OPP]
    t_in_B, t_cen_B, t_out_B = tiempos_B[INJ], tiempos_B[0], tiempos_B[OPP]
    print(f"  Tiempos de transito (entrada vs centro vs opuesto):")
    print(f"    Uniforme:      in->cen = {t_cen_A-t_in_A:>5.1f}ns, "
          f"cen->out = {t_out_A-t_cen_A:>5.1f}ns "
          f"(total {t_out_A-t_in_A:>5.1f}ns)")
    print(f"    Schwarzschild: in->cen = {t_cen_B-t_in_B:>5.1f}ns, "
          f"cen->out = {t_out_B-t_cen_B:>5.1f}ns "
          f"(total {t_out_B-t_in_B:>5.1f}ns)")
    factor_in = (t_cen_B-t_in_B) / max(0.1, (t_cen_A-t_in_A))
    factor_out = (t_out_B-t_cen_B) / max(0.1, (t_out_A-t_cen_A))
    print(f"    Factor de ralentizacion (Schw/Unif):")
    print(f"      entrando al pozo:  {factor_in:.2f}x")
    print(f"      saliendo del pozo: {factor_out:.2f}x")
    print()
    print(f"  Amplitud en centro (focusing):")
    print(f"    Uniforme:      {ampA[0]:.3f}V")
    print(f"    Schwarzschild: {ampB[0]:.3f}V "
          f"(ratio = {ampB[0]/max(ampA[0],1e-3):.2f}x)")
    print()
    print(f"  Amplitud en opuesto (transmision):")
    print(f"    Uniforme:      {ampA[OPP]:.3f}V")
    print(f"    Schwarzschild: {ampB[OPP]:.3f}V "
          f"(ratio = {ampB[OPP]/max(ampA[OPP],1e-3):.2f}x)")
    print()
    print(f"  COMPARACION CON v1 (19 nodos):")
    print(f"    Ralentizacion v1:  1.40x (era 4 saltos)")
    print(f"    Ralentizacion v1.5: {factor_in:.2f}x ({(factor_in-1)/0.4*100:+.0f}% vs v1)")

# ============================================================
# Figura principal: 6 paneles informativos
# ============================================================
COORDS = topo["coords"]
EDGES = topo["edges"]

fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim S1 v1.5 — Schwarzschild en cluster 37 nodos (diametro 48 mm)\n"
             "Gradiente bias 0V (centro) -> 8V (ring-3 vertex)",
             fontsize=11)

# (1) Spacetime UNIFORME a lo largo del diametro
ax = fig.add_subplot(2, 3, 1)
vu.spacetime_diagram(time_ns, datA, CAMINO_DIAM, ax=ax,
                    title="Spacetime UNIFORME (control)\n"
                          "frente diagonal = velocidad cte",
                    t_max=150, sym_clip=V_AMP*0.5)

# (2) Spacetime SCHWARZSCHILD
ax = fig.add_subplot(2, 3, 2)
vu.spacetime_diagram(time_ns, datB, CAMINO_DIAM, ax=ax,
                    title="Spacetime SCHWARZSCHILD\n"
                          "frente se curva al cruzar el pozo",
                    t_max=150, sym_clip=V_AMP*0.5)

# (3) Bias overlay (la metrica)
ax = fig.add_subplot(2, 3, 3)
bias_per_node = np.array([
    bias_schwarzschild().get(
        n2d.bias_bus_for_node(i, N_RINGS=N_RINGS, paired=False), 2.0)
    for i in range(N_NODES)])
vu.bias_overlay_map(COORDS, bias_per_node, ax=ax,
                   title="Metrica: bias por nodo\n(pozo gravitatorio analogo)",
                   cmap="plasma", annotate=False)
# Marcar camino diametral encima
for n in CAMINO_DIAM:
    ax.plot(COORDS[n, 0]*1e3, COORDS[n, 1]*1e3,
            marker="o", mfc="none", mec="lime", ms=14, mew=1.5)

# (4) Tiempo de llegada por nodo - Schwarzschild
ax = fig.add_subplot(2, 3, 4)
for a, b in EDGES:
    ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
            [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc_t, t_arr_B = vu.time_of_flight_map(
    COORDS, time_ns, datB, ax=ax, threshold_rel=0.30, t_min=30,
    title="Tiempo de llegada (Schwarzschild)\n"
          "el frente tarda mas atravesando el pozo",
    vmin=32, vmax=55)
# Inyeccion
ax.plot(COORDS[INJ, 0]*1e3, COORDS[INJ, 1]*1e3,
        marker="*", color="lime", ms=20, mec="k", mew=1.2, zorder=5)

# (5) Diferencia de tiempos Schw - Unif (efecto puro de la metrica)
ax = fig.add_subplot(2, 3, 5)
for a, b in EDGES:
    ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
            [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
delta_t = np.full(N_NODES, np.nan)
for n in range(N_NODES):
    if n in datA and n in datB:
        tA_, _ = vu.first_arrival(time_ns, datA[n], 0.30, 30,
                                  baseline_window=(0, 25))
        tB_, _ = vu.first_arrival(time_ns, datB[n], 0.30, 30,
                                  baseline_window=(0, 25))
        if not (np.isnan(tA_) or np.isnan(tB_)):
            delta_t[n] = tB_ - tA_
valid = ~np.isnan(delta_t)
if valid.any():
    vmax_dt = np.nanpercentile(np.abs(delta_t), 95)
    sc = ax.scatter(COORDS[valid, 0]*1e3, COORDS[valid, 1]*1e3,
                    c=delta_t[valid], s=180, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.5,
                    vmin=-vmax_dt, vmax=+vmax_dt)
    ax.scatter(COORDS[~valid, 0]*1e3, COORDS[~valid, 1]*1e3,
              c="lightgray", s=180, edgecolor="k", linewidth=0.5)
    plt.colorbar(sc, ax=ax, label="dt = t_Schw - t_Unif (ns)",
                fraction=0.04)
ax.set_aspect("equal")
ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Retardo gravitatorio: dt(Schw) - dt(Unif)\n"
            "rojo = atraso por pozo (firma horizonte estatico)", fontsize=9)

# (6) Snapshots del frente en 3 tiempos (Schwarzschild)
ax = fig.add_subplot(2, 3, 6)
xs = list(range(len(CAMINO_DIAM)))
ts_A_arr = [tiempos_A[n] or np.nan for n in CAMINO_DIAM]
ts_B_arr = [tiempos_B[n] or np.nan for n in CAMINO_DIAM]
ax.plot(xs, ts_A_arr, "o-", color="navy", lw=2, label="UNIFORME")
ax.plot(xs, ts_B_arr, "s-", color="crimson", lw=2, label="SCHWARZSCHILD")
ax.fill_between(xs, ts_A_arr, ts_B_arr,
                where=[(b or 0) > (a or 0) for a, b in zip(ts_A_arr, ts_B_arr)],
                color="crimson", alpha=0.2, label="zona retardo")
ax.set_xticks(xs)
ax.set_xticklabels([f"n{n}" for n in CAMINO_DIAM], fontsize=8)
ax.set_ylabel("Tiempo de llegada (ns)")
ax.set_xlabel("Camino diametral n19 -> n22")
ax.set_title("Tiempo de llegada por nodo\n"
            f"(slope = 1/v_local; ratio cen-in = "
            f"{(tiempos_B[0]-tiempos_B[INJ])/(tiempos_A[0]-tiempos_A[INJ]):.2f}x)",
            fontsize=9)
ax.legend(fontsize=8, loc="upper left")

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "S1_v15_Schwarzschild.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura principal: {out_path}")
plt.close()


# ============================================================
# Snapshot grid (anexo): V(x,y) en 6 instantes para Schwarzschild
# ============================================================
fig = plt.figure(figsize=(18, 7))
t_targets = [40, 60, 80, 100, 120, 150]
vu.snapshot_grid(COORDS, time_ns, datB, t_targets, edges=EDGES,
                fig=fig, sym_clip=V_AMP*0.5,
                suptitle="S1 — Frente atravesando el pozo Schwarzschild (snapshots)")
out_path2 = os.path.join(FIG_DIR, "S1_v15_snapshots.png")
plt.savefig(out_path2, dpi=140, bbox_inches="tight")
print(f"Snapshots: {out_path2}")
plt.close()


# Animacion GIF
try:
    gif_path = os.path.join(FIG_DIR, "S1_v15_Schwarzschild.gif")
    vu.propagation_animation(
        COORDS, time_ns, datB, EDGES, gif_path,
        fps=20, t_window=(30, 250), sym_clip=V_AMP*0.5, dpi=80,
        title="S1: pulso atravesando pozo Schwarzschild")
    print(f"Animacion: {gif_path}")
except Exception as e:
    print(f"Animacion fallida (no critico): {e}")
