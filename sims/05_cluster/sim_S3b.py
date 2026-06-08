"""
============================================================
  S3b — Exploracion mejorada de orbitas (PCB v1.6 actual)
============================================================

Mejoras sobre S3 v2 (todas dentro de la PCB v1.6 actual + paired bias):

1. REGIMEN LINEAL (V_amp = 0.5V): elimina el self-trapping no-lineal
   que distorsionaba el centroide. La respuesta es puramente metrica.

2. PULSO MAS CORTO (T_WIDTH = 8 ns): mejor localizacion espacial del
   wave-packet -> centroide menos ruidoso.

3. TRES FUENTES PHASED (n19, n20, n21 con dt 0/4/8 ns en CCW):
   crea un frente rotante coherente con L bien definido, mas robusto
   que 2 fuentes.

4. INYECCION INTERIOR (n7, n8 ring-2 vertex): el wave-packet pasa
   mas tiempo en la zona de gradiente fuerte (r < 16mm) -> mayor
   deflexion acumulada.

5. METRICA ASIMETRICA (PAIRED BIAS, requiere v1.6 paired DEFAULT):
   gradiente Schwarzschild *descentrado* en y=+4mm via Vk1v_a != Vk1v_b
   -> parametro de impacto b != 0 NATURALMENTE.

6. BARRIDO DE INTENSIDAD DEL POZO: 4 valores de gradiente
   (uniforme, suave, medio, fuerte) -> medir como crece la deflexion
   con la 'masa' del analogo.

EXPECTATIVAS RIGUROSAS:
  - Linear + narrow + 3 fuentes -> trayectoria suave, deflexion clara.
  - Inyeccion ring-2 -> mayor magnitud del efecto.
  - Schwarzschild descentrado -> el centroide deberia 'curvar' hacia
    el lado del pozo (test sin ambiguedad de la deflexion).
  - Mayor gradiente -> mayor angulo de deflexion (test linealidad).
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "S3b")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
COORDS = topo["coords"]
EDGES = topo["edges"]
OUTER = topo["IDX_OUTER_VERTEX"]   # n19..n24

# Parametros base regimen LINEAL
V_AMP_LIN = 0.5
T_DELAY_BASE = 30
T_RISE = "3n"; T_FALL = "3n"; T_WIDTH = "8n"
T_SIM = 350
T_STEP = "0.2n"

# Ventana de analisis: post-arranque, pre-eco (estimado)
T_WIN = (30.0, 250.0)

# Gradientes Schwarzschild de intensidad variable (paired=False compatible)
BIAS_UNIF  = {b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}
BIAS_SUAVE = {"Vkc": 1.0, "Vk1v": 1.5, "Vk2m": 2.0, "Vk2v": 2.5,
              "Vk3m": 3.0, "Vk3v": 3.5}
BIAS_MED   = {"Vkc": 0.5, "Vk1v": 1.0, "Vk2m": 2.0, "Vk2v": 3.0,
              "Vk3m": 4.5, "Vk3v": 6.0}
BIAS_FUERTE = {"Vkc": 0.0, "Vk1v": 1.0, "Vk2m": 2.0, "Vk2v": 3.0,
               "Vk3m": 6.0, "Vk3v": 8.0}

# Bias asimetrico (requiere paired=True: Vk1va y Vk1vb separados)
# Pozo descentrado hacia +x: el ring-1 vertex en +x (n1) tiene bias bajo
# (centro del pozo), mientras que n4 en -x tiene bias alto. paired=True
# en N=3 da: Vkc, Vk1va,Vk1vb,Vk1vc, Vk2va..., Vk2ma..., Vk3va..., Vk3ma...
BIAS_ASIM_PAIRED = {
    "Vkc":   0.5,
    # Pareados ring-1 vertex: a=(n1, n4) pero a/b/c son sub-buses unicos
    # paired=True hace: pair = local%3 -> sub-bus a/b/c
    # n1 (vertex 0°, local=0), n4 (vertex 180°, local=3), ambos -> Vk1va
    # n2 (60°) -> Vk1vb, n5 (240°) -> Vk1vb
    # n3 (120°) -> Vk1vc, n6 (300°) -> Vk1vc
    # Asi pues paired ring1 SOLO da pares opuestos. NO es asimetria
    # angular pura. Para asimetria, hace falta bias individual.
    "Vk1va": 0.5, "Vk1vb": 1.5, "Vk1vc": 2.5,
    "Vk2va": 1.0, "Vk2vb": 3.0, "Vk2vc": 4.0,
    "Vk2ma": 1.5, "Vk2mb": 2.0, "Vk2mc": 3.0,
    "Vk3va": 3.0, "Vk3vb": 6.0, "Vk3vc": 7.0,
    "Vk3ma": 3.5, "Vk3mb": 4.0, "Vk3mc": 6.0,
}


def gen_3_phased_sources(inj_nodes, dt_ns, v_amp=V_AMP_LIN, t_width=T_WIDTH):
    """Genera 3 fuentes con desfase dt_ns entre consecutivas (CCW si dt>0)."""
    src = []
    for i, n in enumerate(inj_nodes):
        td = T_DELAY_BASE + i * dt_ns
        src += [
            f"V_p{i}  s{i}  0  PULSE(0 {v_amp} {td}n {T_RISE} {T_FALL} {t_width} 10u)",
            f"R_p{i}  s{i}  n{n}  50",
        ]
    return src


def gen_2_sources(inj_a, inj_b, dt_b_ns=None, v_amp=V_AMP_LIN):
    """Inyeccion en 2 nodos: A en t=T_DELAY_BASE, B en t=T_DELAY_BASE+dt_b."""
    src = [
        f"V_A  sA  0  PULSE(0 {v_amp} {T_DELAY_BASE}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_A  sA  n{inj_a}  50",
    ]
    if dt_b_ns is not None:
        td = T_DELAY_BASE + dt_b_ns
        src += [
            f"V_B  sB  0  PULSE(0 {v_amp} {td}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_B  sB  n{inj_b}  50",
        ]
    return src


def run_one(label, sources, bias, used_terminations=None, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    if used_terminations is None:
        used_terminations = set()
    terminations = {v: ("R", 50) for v in OUTER if v not in used_terminations}
    paired = any(k.endswith(("a", "b", "c")) and k.startswith("Vk")
                 for k in bias.keys())
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias, save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM, N_RINGS=N_RINGS, paired=paired,
    )
    net = os.path.join(SIM_DIR, f"_tmp_S3b_{label}.cir")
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
# Configuracion de experimentos
# ============================================================
EXPERIMENTOS = {
    # ----- E1: barrido de intensidad del pozo (ring-3 outer, dt CCW) -----
    "E1_unif_2src":      ("2src ring-3 dt=4 CCW UNIFORME",
                           lambda: (gen_2_sources(19, 20, 4.0), BIAS_UNIF, {19, 20})),
    "E1_suave_2src":     ("2src ring-3 dt=4 CCW Schw_suave",
                           lambda: (gen_2_sources(19, 20, 4.0), BIAS_SUAVE, {19, 20})),
    "E1_med_2src":       ("2src ring-3 dt=4 CCW Schw_med",
                           lambda: (gen_2_sources(19, 20, 4.0), BIAS_MED, {19, 20})),
    "E1_fuerte_2src":    ("2src ring-3 dt=4 CCW Schw_FUERTE",
                           lambda: (gen_2_sources(19, 20, 4.0), BIAS_FUERTE, {19, 20})),
    # ----- E2: 3 fuentes phased para mayor L coherente -----
    "E2_3src_uniforme":  ("3src n19,20,21 phased CCW UNIFORME",
                           lambda: (gen_3_phased_sources([19, 20, 21], 4.0),
                                    BIAS_UNIF, {19, 20, 21})),
    "E2_3src_schwarz":   ("3src n19,20,21 phased CCW Schw_fuerte",
                           lambda: (gen_3_phased_sources([19, 20, 21], 4.0),
                                    BIAS_FUERTE, {19, 20, 21})),
    "E2_3src_schwarz_CW": ("3src n19,24,23 phased CW Schw_fuerte (control inverso)",
                           lambda: (gen_3_phased_sources([19, 24, 23], 4.0),
                                    BIAS_FUERTE, {19, 24, 23})),
    # ----- E3: inyeccion desde ring-2 (mas tiempo en el pozo) -----
    "E3_ring2_unif":     ("2src ring-2 n7,n8 dt=4 UNIFORME",
                           lambda: (gen_2_sources(7, 8, 4.0), BIAS_UNIF, set())),
    "E3_ring2_schwarz":  ("2src ring-2 n7,n8 dt=4 Schw_fuerte",
                           lambda: (gen_2_sources(7, 8, 4.0), BIAS_FUERTE, set())),
    # ----- E4: bias ASIMETRICO (paired) - masa descentrada -----
    "E4_asym_paired":    ("2src n19 + n20 dt=4 SCHW ASIMETRICO paired (masa +x)",
                           lambda: (gen_2_sources(19, 20, 4.0),
                                    BIAS_ASIM_PAIRED, {19, 20})),
}

print("=" * 78)
print("Sim S3b - Exploracion regimen LINEAL + 3 fuentes + asimetria paired")
print(f"  V_AMP_LIN={V_AMP_LIN}V, pulso {T_WIDTH}, T_SIM={T_SIM}ns")
print("=" * 78)

resultados = {}
for label, (desc, get_config) in EXPERIMENTOS.items():
    print(f"  [{label}] {desc}...", end=" ", flush=True)
    sources, bias, used = get_config()
    time_ns, data = run_one(label, sources, bias, used)
    if data:
        resultados[label] = (time_ns, data, bias)
        print("OK")
    else:
        print("ERROR")


# ============================================================
# Calcular trayectorias del centroide
# ============================================================
trayectorias = {}
print("\nTrayectorias del centroide energetico (regimen lineal):")
print(f"  {'Experimento':<28} {'r_min(mm)':>10} {'phi(r_min)':>11} "
      f"{'arco':>8}")
print("  " + "-" * 65)

for label, (time_ns, data, _) in resultados.items():
    traj = vu.energy_centroid_trajectory(
        COORDS, time_ns, data, n_steps=120, t_window=T_WIN,
        threshold_rel=0.02)
    trayectorias[label] = traj
    valid = ~np.isnan(traj[:, 1])
    if not valid.any():
        continue
    x = traj[valid, 1] * 1e3; y = traj[valid, 2] * 1e3
    r = np.hypot(x, y); phi = np.degrees(np.arctan2(y, x))
    i_min = int(np.argmin(r))
    # Arco angular: max(phi) - min(phi) usando phi unwrapped
    phi_unwrap = np.unwrap(np.radians(phi))
    arco = np.degrees(phi_unwrap.max() - phi_unwrap.min())
    print(f"  {label:<28} {r[i_min]:>9.2f} {phi[i_min]:>+9.1f}° {arco:>6.1f}°")


# ============================================================
# Figura 1: Comparativa de intensidad del pozo (E1)
# ============================================================
fig, axes = plt.subplots(1, 4, figsize=(20, 5.5))
fig.suptitle("S3b E1 - Trayectoria del centroide vs intensidad del pozo "
             "(regimen lineal, ring-3 inj, dt=4ns CCW)", fontsize=11)
e1_labels = ["E1_unif_2src", "E1_suave_2src", "E1_med_2src", "E1_fuerte_2src"]
e1_titles = ["UNIFORME (sin pozo)", "Schw SUAVE (3.5V max)",
             "Schw MEDIO (6V max)", "Schw FUERTE (8V max)"]
for ax, label, title in zip(axes, e1_labels, e1_titles):
    if label not in trayectorias: continue
    traj = trayectorias[label]
    valid = ~np.isnan(traj[:, 1])
    for a, b in EDGES:
        ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
                [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    ax.scatter(COORDS[:, 0]*1e3, COORDS[:, 1]*1e3,
               c="lightgray", s=25, edgecolor="k", linewidth=0.2, zorder=1)
    if valid.any():
        x = traj[valid, 1] * 1e3; y = traj[valid, 2] * 1e3
        sc = ax.scatter(x, y, c=traj[valid, 0], cmap="plasma",
                        s=30, zorder=3, edgecolor="k", linewidth=0.3)
        ax.plot(x, y, "-", color="black", lw=1.0, alpha=0.6, zorder=2)
        ax.plot(x[0], y[0], "o", color="lime", ms=10, mec="k", mew=0.8,
                zorder=5, label="inicio")
        # Marcar fuentes
        ax.plot(COORDS[19, 0]*1e3, COORDS[19, 1]*1e3, "*",
                color="cyan", ms=14, mec="k", mew=0.8, zorder=4)
        ax.plot(COORDS[20, 0]*1e3, COORDS[20, 1]*1e3, "*",
                color="cyan", ms=14, mec="k", mew=0.8, zorder=4)
    ax.plot(0, 0, "+", color="red", ms=18, mew=2, zorder=4)
    ax.set_aspect("equal")
    ax.set_xlim([-28, 28]); ax.set_ylim([-28, 28])
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(title, fontsize=10)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "S3b_E1_intensity_sweep.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura E1 (intensidad pozo): {out_path}")
plt.close()


# ============================================================
# Figura 2: Comparativa de geometria (E2 vs E3 vs E4)
# ============================================================
fig, axes = plt.subplots(1, 4, figsize=(20, 5.5))
fig.suptitle("S3b E2-E4 - Mejoras geometricas: 3 fuentes phased, "
             "ring-2 injection, paired asimetrico",
             fontsize=11)

panels = [
    ("E2_3src_schwarz",    "E2: 3 fuentes phased CCW + Schw fuerte"),
    ("E2_3src_schwarz_CW", "E2 control: 3 fuentes phased CW"),
    ("E3_ring2_schwarz",   "E3: ring-2 inj (closer to pozo) + Schw"),
    ("E4_asym_paired",     "E4: bias ASIMETRICO paired (masa descentrada +x)"),
]
for ax, (label, title) in zip(axes, panels):
    if label not in trayectorias: continue
    traj = trayectorias[label]
    valid = ~np.isnan(traj[:, 1])
    for a, b in EDGES:
        ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
                [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    # Para E4, dibujar el pozo descentrado
    if "asym" in label:
        bias = resultados[label][2]
        for i in range(N_NODES):
            bus = n2d.bias_bus_for_node(i, N_RINGS=N_RINGS, paired=True)
            b_val = bias.get(bus, 2.0)
            ax.scatter(COORDS[i, 0]*1e3, COORDS[i, 1]*1e3,
                       c=[b_val], s=80, cmap="plasma_r", vmin=0, vmax=8,
                       edgecolor="k", linewidth=0.3, zorder=1)
    else:
        ax.scatter(COORDS[:, 0]*1e3, COORDS[:, 1]*1e3,
                   c="lightgray", s=25, edgecolor="k", linewidth=0.2, zorder=1)
    if valid.any():
        x = traj[valid, 1] * 1e3; y = traj[valid, 2] * 1e3
        sc = ax.scatter(x, y, c=traj[valid, 0], cmap="viridis",
                        s=30, zorder=3, edgecolor="k", linewidth=0.3)
        ax.plot(x, y, "-", color="black", lw=1.0, alpha=0.6, zorder=2)
        ax.plot(x[0], y[0], "o", color="lime", ms=10, mec="k", mew=0.8,
                zorder=5)
    ax.plot(0, 0, "+", color="red", ms=18, mew=2, zorder=4)
    ax.set_aspect("equal")
    ax.set_xlim([-28, 28]); ax.set_ylim([-28, 28])
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(title, fontsize=9)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "S3b_E2E3E4_geometries.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"Figura E2-E4 (geometrias): {out_path}")
plt.close()


# ============================================================
# Figura 3: Resumen cuantitativo - phi(r_min) y arco angular
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
fig.suptitle("S3b - Cuantificacion de deflexion (todos los experimentos)",
             fontsize=11)

# Panel izq: phi(r_min) por experimento
ax = axes[0]
labels_q = []
phis = []
arcos = []
for label, traj in trayectorias.items():
    valid = ~np.isnan(traj[:, 1])
    if not valid.any():
        labels_q.append(label); phis.append(0); arcos.append(0)
        continue
    x = traj[valid, 1] * 1e3; y = traj[valid, 2] * 1e3
    r = np.hypot(x, y); phi = np.degrees(np.arctan2(y, x))
    i_min = int(np.argmin(r))
    labels_q.append(label)
    phis.append(phi[i_min])
    phi_un = np.unwrap(np.radians(phi))
    arcos.append(np.degrees(phi_un.max() - phi_un.min()))
xs = np.arange(len(labels_q))
colors_q = ["gray" if "unif" in l else
            ("crimson" if "CW" in l else "navy") for l in labels_q]
ax.bar(xs, phis, color=colors_q, edgecolor="k", alpha=0.85)
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(xs)
ax.set_xticklabels(labels_q, rotation=30, ha="right", fontsize=7)
ax.set_ylabel("phi(r_min) (deg)")
ax.set_title("Angulo del centroide en aproximacion maxima\n"
             "(positivo = deflexion CCW)", fontsize=10)
for i, p in enumerate(phis):
    ax.text(i, p + (3 if p >= 0 else -7), f"{p:+.0f}",
            ha="center", fontsize=7)

# Panel der: arco angular barrido
ax = axes[1]
ax.bar(xs, arcos, color=colors_q, edgecolor="k", alpha=0.85)
ax.set_xticks(xs)
ax.set_xticklabels(labels_q, rotation=30, ha="right", fontsize=7)
ax.set_ylabel("Arco angular barrido (deg)")
ax.set_title("Arco angular total del centroide\n"
             "(rango unwrapped de phi durante T_WIN)", fontsize=10)
for i, a in enumerate(arcos):
    ax.text(i, a + 5, f"{a:.0f}", ha="center", fontsize=7)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "S3b_cuantif.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"Figura cuantificacion: {out_path}")
plt.close()


# ============================================================
# Animaciones de los 3 experimentos estrella
# ============================================================
estrellas = ["E2_3src_schwarz", "E3_ring2_schwarz", "E4_asym_paired"]
for label in estrellas:
    if label not in resultados: continue
    time_ns, data, _ = resultados[label]
    gif_path = os.path.join(FIG_DIR, f"S3b_{label}.gif")
    try:
        vu.propagation_animation(
            COORDS, time_ns, data, EDGES, gif_path,
            fps=15, t_window=T_WIN, sym_clip=V_AMP_LIN*0.5, dpi=80,
            title=f"S3b {label}")
        print(f"Animacion: {gif_path}")
    except Exception as e:
        print(f"  Animacion {label} fallida: {e}")
