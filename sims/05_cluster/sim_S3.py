"""
============================================================
  Experimento S3 — Deflexion analoga (geodesica con L != 0)
============================================================

OBJETIVO HONESTO:
  Verificar que un frente con momento angular impreso (dos
  fuentes con desfase temporal) sufre deflexion ADICIONAL
  por el pozo Schwarzschild respecto del control de bias
  uniforme.

  El efecto ES un analogo de geodesica con parametro de impacto
  no nulo. NO se afirma "orbita" en sentido estricto: lo que
  se mide es el angulo de desviacion del centroide energetico
  del frente al pasar por la zona central.

METRICAS RIGUROSAS:
  1. Centroide energetico (sum w*r dividido por sum w, w=V^2)
     a lo largo del tiempo  -> trayectoria curva.
  2. Tiempo de llegada por nodo -> mapa de propagacion del
     frente (no max|V|).
  3. Angulo de desviacion phi_def = atan2(y_cen, x_cen) en
     t = t_focusing (cuando el centroide pasa cerca de x=0).
  4. Test de falsabilidad: invertir el dt invierte phi_def.

CONFIG (sin cambios de hardware):
  Inyeccion en n19 (0 deg) y n20 (60 deg) del ring-3 (vertex
  outer = SMA edge-launch). El dt entre fuentes introduce el
  momento angular.

  v_lin =~ 2000 km/s, pitch = 8 mm -> tau_node =~ 4 ns.
  dt = 4 ns equivale a 60 deg de fase entre nodos adyacentes.

Comparaciones:
  - uniforme (control)
  - Schwarzschild gradiente
  - dt > 0 vs dt < 0 (CCW vs CW)
  - radial puro (sin n20) vs tangencial
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "S3")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
COORDS = topo["coords"]
EDGES = topo["edges"]
OUTER = topo["IDX_OUTER_VERTEX"]   # n19..n24

# Inyeccion: n19 (0 deg) y n20 (60 deg) -- vertex del anillo exterior
INJ_A = OUTER[0]   # 19
INJ_B = OUTER[1]   # 20

# Gradiente Schwarzschild (mismo que S1 v1.5)
BIAS_SCHWARZSCHILD = {
    "Vkc":  0.0,
    "Vk1v": 1.0,
    "Vk2m": 2.0,
    "Vk2v": 3.0,
    "Vk3m": 6.0,
    "Vk3v": 8.0,
}
BIAS_UNIFORME = {b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}

# Parametros de pulso (mas corto para mejor localizacion del frente)
V_SOL = 4.0
T_DELAY_A = 30   # ns
T_RISE    = "4n"
T_FALL    = "4n"
T_WIDTH   = "15n"
T_SIM     = 400
T_STEP    = "0.2n"

# Ventana de analisis (pre-eco): el primer eco del borde llega a ~250 ns
T_WIN_ANALYSIS = (30.0, 220.0)

# Tiros: (label, dt_b_ns or None, bias)
TIROS = {
    "T1_radial_uniforme":      (None,  BIAS_UNIFORME),
    "T1_radial_schwarz":       (None,  BIAS_SCHWARZSCHILD),
    "T2_tang_uniforme_CCW":    ( +4.0, BIAS_UNIFORME),
    "T2_tang_schwarz_CCW":     ( +4.0, BIAS_SCHWARZSCHILD),
    "T3_tang_schwarz_fuerte":  ( +6.0, BIAS_SCHWARZSCHILD),
    "T4_tang_schwarz_CW":      ( -4.0, BIAS_SCHWARZSCHILD),
}


def gen_sources(t_delay_b_ns, v_amp_b=V_SOL):
    src = [
        f"V_A  sA  0  PULSE(0 {V_SOL} {T_DELAY_A}n {T_RISE} {T_FALL} "
        f"{T_WIDTH} 10u)",
        f"R_A  sA  n{INJ_A}  50",
    ]
    if t_delay_b_ns is not None:
        td_b = T_DELAY_A + t_delay_b_ns
        src += [
            f"V_B  sB  0  PULSE(0 {v_amp_b} {td_b}n {T_RISE} {T_FALL} "
            f"{T_WIDTH} 10u)",
            f"R_B  sB  n{INJ_B}  50",
        ]
    return src


def run_one(label, sources, bias, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    # Terminacion 50 Ohm en los 4 vertex outer no usados (impedancia
    # nominal del SMA; matched aproximadamente al BNC del osciloscopio)
    used = {INJ_A, INJ_B}
    terminations = {v: ("R", 50) for v in OUTER if v not in used}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias, save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM, N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_S3_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  ERROR {label}: {res.stderr[:200]}")
        return None, None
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


# ============================================================
print("=" * 78)
print("Sim S3 v2 — Deflexion analoga geodesica")
print(f"  Inyeccion n{INJ_A} (0 deg) + n{INJ_B} (+60 deg) con desfase dt")
print(f"  Pulso {V_SOL}V, ancho 15ns, ventana analisis {T_WIN_ANALYSIS} ns")
print("=" * 78)

resultados = {}
for label, (dt_b, bias) in TIROS.items():
    print(f"  [{label}] dt={dt_b}...", end=" ", flush=True)
    sources = gen_sources(dt_b)
    time_ns, data = run_one(label, sources, bias)
    if data:
        resultados[label] = (time_ns, data, bias, dt_b)
        print("OK")
    else:
        print("ERROR")


# ============================================================
# Analisis: trayectoria del centroide energetico
# ============================================================
print()
print("Analisis cuantitativo de deflexion:")
print(f"  {'Tiro':<30} {'phi_max':>9} {'r_min':>8} {'asim TOF':>10}")
print("  " + "-" * 65)

trayectorias = {}
for label, (time_ns, data, bias, dt_b) in resultados.items():
    # Centroide energetico
    traj = vu.energy_centroid_trajectory(
        COORDS, time_ns, data, n_steps=80, t_window=T_WIN_ANALYSIS)
    trayectorias[label] = traj

    # phi_max: angulo (deg) del centroide en el momento de maximo r=|cen|
    valid = ~np.isnan(traj[:, 1])
    if not valid.any():
        print(f"  {label:<30}     N/A")
        continue
    r_cen = np.hypot(traj[valid, 1], traj[valid, 2])
    phi_cen = np.degrees(np.arctan2(traj[valid, 2], traj[valid, 1]))
    # phi al instante de cruce del centro (r minimo)
    idx_min = int(np.argmin(r_cen))
    r_min = r_cen[idx_min] * 1e3   # mm
    phi_min = phi_cen[idx_min]

    # Asimetria TOF entre lado CCW (n10, 180 grados) y CW (n23, -60 grados)
    # Mejor: comparar t_arrival en n9 (120 deg) y n12 (300 deg)
    t9, _ = vu.first_arrival(time_ns, data.get(9, np.zeros_like(time_ns)),
                             threshold_rel=0.3, t_min=20)
    t12, _ = vu.first_arrival(time_ns, data.get(12, np.zeros_like(time_ns)),
                              threshold_rel=0.3, t_min=20)
    asim_tof = (t12 - t9) if (not np.isnan(t9) and not np.isnan(t12)) else np.nan

    print(f"  {label:<30} {phi_min:>+8.1f}° {r_min:>6.1f}mm "
          f"{asim_tof:>+8.2f}ns")


# ============================================================
# Figura principal: 6 paneles
#   Fila 1: time-of-flight maps (uniforme vs schwarz vs schwarz-fuerte)
#   Fila 2: trayectoria centroide (3 paneles equivalentes)
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim S3 v2 — Deflexion analoga del frente (Schwarzschild vs uniforme)\n"
             f"Inyeccion n{INJ_A}+n{INJ_B}, V={V_SOL}V, dt = momento angular impreso",
             fontsize=11)

# Tiros principales a graficar
panels = [
    ("T2_tang_uniforme_CCW",   "Tangencial CCW + UNIFORME (control)"),
    ("T2_tang_schwarz_CCW",    "Tangencial CCW + SCHWARZSCHILD"),
    ("T4_tang_schwarz_CW",     "Tangencial CW (dt invertido) + SCHWARZSCHILD"),
]

# Fila 1: time-of-flight maps
for i, (label, title) in enumerate(panels):
    if label not in resultados:
        continue
    ax = fig.add_subplot(2, 3, i + 1)
    time_ns, data, bias, dt_b = resultados[label]
    # Bias por nodo
    bias_per_node = np.array([
        bias.get(n2d.bias_bus_for_node(i, N_RINGS=N_RINGS, paired=False), 2.0)
        for i in range(N_NODES)])
    # Dibuja edges en gris claro
    for a, b in EDGES:
        ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
                [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
                color="lightgray", lw=0.6, zorder=0)
    sc, t_arr = vu.time_of_flight_map(
        COORDS, time_ns, data, ax=ax, threshold_rel=0.30, t_min=25,
        title=title, vmin=30, vmax=120, show_cbar=(i == 2), annotate=False)
    # Marcar inyeccion
    for inj in [INJ_A, INJ_B]:
        ax.plot(COORDS[inj, 0]*1e3, COORDS[inj, 1]*1e3,
                marker="*", color="lime", ms=18, mec="k", mew=1.2, zorder=5)

# Fila 2: trayectorias del centroide
for i, (label, title) in enumerate(panels):
    if label not in resultados:
        continue
    ax = fig.add_subplot(2, 3, 4 + i)
    traj = trayectorias[label]
    for a, b in EDGES:
        ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
                [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    ax.scatter(COORDS[:, 0]*1e3, COORDS[:, 1]*1e3,
               c="lightgray", s=40, edgecolor="k", linewidth=0.3, zorder=1)
    valid = ~np.isnan(traj[:, 1])
    if valid.any():
        x = traj[valid, 1] * 1e3
        y = traj[valid, 2] * 1e3
        sc = ax.scatter(x, y, c=traj[valid, 0], cmap="plasma",
                        s=35, zorder=3, edgecolor="k", linewidth=0.3)
        ax.plot(x, y, "-", color="black", lw=1.0, alpha=0.6, zorder=2)
        # Marcar entrada y salida con anotaciones
        ax.annotate("inicio", xy=(x[0], y[0]),
                    xytext=(x[0]+3, y[0]+3),
                    fontsize=8, color="navy",
                    arrowprops=dict(arrowstyle="->", color="navy"))
        ax.annotate("fin", xy=(x[-1], y[-1]),
                    xytext=(x[-1]+3, y[-1]-3),
                    fontsize=8, color="darkred",
                    arrowprops=dict(arrowstyle="->", color="darkred"))
        # Cuantificacion
        r_cen = np.hypot(x, y)
        idx_min = int(np.argmin(r_cen))
        ax.plot(0, 0, "k+", ms=12, mew=2)
        ax.text(0.02, 0.98,
                f"r_min = {r_cen[idx_min]:.1f} mm\n"
                f"phi(r_min) = {np.degrees(np.arctan2(y[idx_min], x[idx_min])):+.1f}°",
                transform=ax.transAxes, va="top", fontsize=8,
                bbox=dict(boxstyle="round", fc="white", ec="gray"))
    ax.set_aspect("equal")
    ax.set_xlim([-30, 30]); ax.set_ylim([-30, 30])
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title("Trayectoria centroide energetico (color = t)", fontsize=9)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "S3_orbitas.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura principal: {out_path}")
plt.close()


# ============================================================
# Figura secundaria: comparativa cuantitativa
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
fig.suptitle("Sim S3 v2 — Cuantificacion de deflexion (cinco tiros)", fontsize=11)

# Panel 1: trayectorias superpuestas (etiquetadas por color)
ax = axes[0]
for a, b in EDGES:
    ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
            [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
            color="lightgray", lw=0.4, zorder=0)
ax.scatter(COORDS[:, 0]*1e3, COORDS[:, 1]*1e3,
           c="lightgray", s=25, edgecolor="k", linewidth=0.2, zorder=1)
colors = {
    "T2_tang_uniforme_CCW":   ("blue",   "uniforme CCW"),
    "T2_tang_schwarz_CCW":    ("red",    "Schwarz CCW"),
    "T3_tang_schwarz_fuerte": ("crimson","Schwarz fuerte"),
    "T4_tang_schwarz_CW":     ("orange", "Schwarz CW (inverso)"),
    "T1_radial_schwarz":      ("green",  "radial Schwarz (control)"),
}
for label, (color, leg) in colors.items():
    if label not in trayectorias: continue
    traj = trayectorias[label]
    valid = ~np.isnan(traj[:, 1])
    if not valid.any(): continue
    x = traj[valid, 1] * 1e3
    y = traj[valid, 2] * 1e3
    ax.plot(x, y, "-", color=color, lw=1.6, alpha=0.85,
            label=leg, zorder=3)
    ax.plot(x[0], y[0], "o", color=color, ms=7, mec="k", mew=0.5, zorder=4)
ax.plot(0, 0, "k+", ms=14, mew=2)
ax.set_aspect("equal")
ax.set_xlim([-28, 28]); ax.set_ylim([-28, 28])
ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Trayectorias centroide superpuestas\n(pozo central marcado +)",
             fontsize=10)
ax.legend(loc="upper right", fontsize=7, framealpha=0.95)

# Panel 2: phi en r_min y delta phi vs control
ax = axes[1]
data_bar = []
for label, (color, leg) in colors.items():
    if label not in trayectorias: continue
    traj = trayectorias[label]
    valid = ~np.isnan(traj[:, 1])
    if not valid.any():
        data_bar.append((leg, 0, color))
        continue
    x = traj[valid, 1] * 1e3
    y = traj[valid, 2] * 1e3
    r = np.hypot(x, y)
    i_min = int(np.argmin(r))
    phi = np.degrees(np.arctan2(y[i_min], x[i_min]))
    data_bar.append((leg, phi, color))

xs = np.arange(len(data_bar))
ax.bar(xs, [d[1] for d in data_bar],
       color=[d[2] for d in data_bar],
       edgecolor="k", alpha=0.85)
ax.axhline(0, color="k", lw=0.6)
ax.set_xticks(xs)
ax.set_xticklabels([d[0] for d in data_bar], rotation=20, ha="right",
                  fontsize=8)
ax.set_ylabel("phi(r_min)  (deg)")
ax.set_title("Angulo del centroide en aproximacion maxima\n"
             "(falsabilidad: CCW vs CW debe invertir signo)",
             fontsize=10)
for i, d in enumerate(data_bar):
    ax.text(i, d[1] + (1 if d[1] >= 0 else -3),
            f"{d[1]:+.1f}", ha="center", fontsize=8)

plt.tight_layout()
out_path2 = os.path.join(FIG_DIR, "S3_orbitas_cuantif.png")
plt.savefig(out_path2, dpi=140, bbox_inches="tight")
print(f"Figura cuantificacion: {out_path2}")
plt.close()


# ============================================================
# Animacion GIF para el tiro estrella
# ============================================================
star = "T3_tang_schwarz_fuerte"
if star in resultados:
    time_ns, data, _, _ = resultados[star]
    gif_path = os.path.join(FIG_DIR, "S3_orbitas.gif")
    vu.propagation_animation(
        COORDS, time_ns, data, EDGES, gif_path,
        fps=20, t_window=T_WIN_ANALYSIS, dpi=80,
        title="S3: deflexion tangencial CCW + Schwarzschild fuerte")
    print(f"Animacion: {gif_path}")
