"""
============================================================
  K3 - Ergosfera analoga: mapa de "arrastre vs velocidad libre"
============================================================

Definicion analoga de ergosfera:
  Region donde la velocidad de arrastre por la metrica rotante
  EXCEDE la velocidad libre de la sonda en cualquier direccion
  tangencial. En GR Kerr: g_tt > 0 (limite estatico).
  En NLTL: en la ergosfera, una sonda no puede mantenerse
  ESTATICA NI propagarse en sentido contra-rotante.

Metodologia:
  Reusamos los runs K2 (CCW, CW, static) y medimos para cada
  nodo interior del cluster:
    1. t_arr_CCW(n): tiempo de primera llegada desde n19 con
       metrica rotando en CCW.
    2. t_arr_CW(n): idem con CW.
    3. delta_t(n) = t_arr_CCW - t_arr_CW. SIGNO indica que sentido
       de arrastre favorece la llegada.
  Si |delta_t(n)| > umbral_ergosfera, ese nodo esta "atrapado" en
  el frame-dragging -> dentro de la ergosfera.

Visualizaciones:
  1. Mapa 2D de delta_t(x,y) coloreado (rojo/azul = arrastre +/-)
  2. Contorno de la "ergosfera medida" (region |delta_t| > umbral)
  3. Comparacion con la prediccion geometrica: a un radio r, el
     arrastre cinematico esperado es Omega * r. Mientras Omega*r
     supere la velocidad libre v0, estamos en ergosfera.
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import tri as mtri

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR_K2 = os.path.join(DATA_DIR, "cache", "K2")
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

F_ROT_MHZ = 25  # Mismo que K2

# Cargar resultados K2 (cache compartida)
print("=" * 70)
print("Sim K3 — Ergosfera analoga (sobre los runs K2)")
print("=" * 70)
print(f"\nCargando cache K2 desde {CACHE_DIR_K2}...")
try:
    time_0, dat0 = vu.load_run(os.path.join(CACHE_DIR_K2, "static.npz"))
    time_C, datC = vu.load_run(os.path.join(CACHE_DIR_K2, "CCW.npz"))
    time_W, datW = vu.load_run(os.path.join(CACHE_DIR_K2, "CW.npz"))
    print("  OK - 3 runs cargados")
except Exception as e:
    print(f"  ERROR: {e}")
    print("  Ejecuta primero: python sims/06_v15/sim_K2_Kerr_genuino.py")
    sys.exit(1)


# Filtrar baseline oscilante (igual que K2)
def subtract_oscillating_bias(time_ns, data, f_rot_mhz=F_ROT_MHZ):
    out = {}
    T_period_ns = 1000.0 / f_rot_mhz
    dt_step = time_ns[1] - time_ns[0]
    win = max(int(T_period_ns / dt_step), 5)
    kernel = np.ones(win) / win
    for n, v in data.items():
        out[n] = v - np.convolve(v, kernel, mode="same")
    return out

dat0_f = subtract_oscillating_bias(time_0, dat0)
datC_f = subtract_oscillating_bias(time_C, datC)
datW_f = subtract_oscillating_bias(time_W, datW)


# ============================================================
# Calcular tiempo de primera llegada por nodo (en cada config)
# ============================================================
def compute_tof_map(time_ns, data, threshold_rel=0.30):
    N = coords.shape[0]
    t_arr = np.full(N, np.nan)
    a_arr = np.zeros(N)
    # Pulso entra ~30ns, antes hay solo bias residual
    for i in range(N):
        if i in data:
            t_arr[i], a_arr[i] = vu.first_arrival(
                time_ns, data[i], threshold_rel, t_min=32,
                baseline_window=(0, 25))
    return t_arr, a_arr

tof_0, amp_0 = compute_tof_map(time_0, dat0_f)
tof_C, amp_C = compute_tof_map(time_C, datC_f)
tof_W, amp_W = compute_tof_map(time_W, datW_f)

# Asimetria CCW-CW: positiva = la llegada en CCW es MAS TARDE que en CW
# (el pulso prefiere CW -> arrastre favorece llegada CW al nodo)
# Pero ojo: la metrica gira en CCW (Omega=+25MHz), arrastra al pulso en CCW
# desde n19 (vertex 0°). Si la metrica arrastra al pulso en sentido CCW,
# alcanza ANTES los nodos en angulos positivos. Y MAS TARDE los de angulos
# negativos (-y) por tener que dar la vuelta contra-rotante.
delta_t = tof_C - tof_W

print()
print(f"Asimetria t_CCW - t_CW por nodo (firma de ergosfera):")
print(f"  {'nodo':>5}  {'r(mm)':>6}  {'phi(°)':>7}  "
      f"{'t_static':>9}  {'t_CCW':>7}  {'t_CW':>7}  {'dt':>7}")
print("  " + "-" * 70)
nodos_test = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12,
              13, 14, 15, 16, 17, 18,
              19, 20, 21, 22, 23, 24]
for n in nodos_test:
    r = np.hypot(coords[n, 0], coords[n, 1]) * 1e3
    phi = np.degrees(np.arctan2(coords[n, 1], coords[n, 0]))
    print(f"  n{n:>3}  {r:>5.1f}  {phi:>+6.1f}  "
          f"{tof_0[n] if not np.isnan(tof_0[n]) else 0:>7.1f}    "
          f"{tof_C[n] if not np.isnan(tof_C[n]) else 0:>5.1f}    "
          f"{tof_W[n] if not np.isnan(tof_W[n]) else 0:>5.1f}    "
          f"{delta_t[n] if not np.isnan(delta_t[n]) else 0:>+5.1f}")


# ============================================================
# Definir ergosfera analoga: nodos donde |delta_t| > umbral
# ============================================================
valid = ~np.isnan(delta_t)
print(f"\nRango de |delta_t|: 0 a {np.nanmax(np.abs(delta_t)):.1f} ns")
# Umbral = 75 percentile de |delta_t|
umbral = np.nanpercentile(np.abs(delta_t[valid]), 70)
print(f"Umbral ergosfera (P70 de |delta_t|): {umbral:.1f} ns")

en_ergo = (np.abs(delta_t) >= umbral) & valid
print(f"Nodos dentro de la ergosfera analoga: {en_ergo.sum()} / {valid.sum()}")
# Su rango de radio
if en_ergo.any():
    r_in_ergo = np.hypot(coords[en_ergo, 0], coords[en_ergo, 1]) * 1e3
    print(f"  Rango radial de la ergosfera: r = {r_in_ergo.min():.1f} a "
          f"{r_in_ergo.max():.1f} mm")

# Para cada radio (anillo), reportar |delta_t| medio
print(f"\nArrastre medio por anillo:")
radios_anillos = {"centro": [0], "ring1": list(range(1, 7)),
                  "ring2v": [7, 8, 9, 10, 11, 12],
                  "ring2m": [13, 14, 15, 16, 17, 18],
                  "ring3v": list(OUTER),
                  "ring3m": list(range(25, 37))}
print(f"  {'anillo':>10}  {'r(mm)':>6}  {'<|dt|>':>8}  {'max|dt|':>9}")
for nombre, nodos in radios_anillos.items():
    dts = [abs(delta_t[n]) for n in nodos if not np.isnan(delta_t[n])]
    if not dts: continue
    rs = [np.hypot(coords[n, 0], coords[n, 1]) * 1e3 for n in nodos]
    print(f"  {nombre:>10}  {np.mean(rs):>5.1f}   "
          f"{np.mean(dts):>6.2f}    {max(dts):>6.2f}")


# ============================================================
# Figura
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("K3 — Ergosfera analoga: mapa de arrastre por la metrica rotante "
             f"(Omega = {F_ROT_MHZ} MHz)\n"
             "delta_t = t_CCW - t_CW; positivo = arrastre CW (sentido opuesto a Omega)",
             fontsize=10)

# (1, 2, 3): TOF para CCW, CW, static
for idx, (tof, label, title) in enumerate([
    (tof_0, "static", "static (control: simetrico, sin arrastre)"),
    (tof_C, "CCW", f"CCW (Omega=+{F_ROT_MHZ}MHz): pulso llega antes por +y"),
    (tof_W, "CW", f"CW (Omega=-{F_ROT_MHZ}MHz): pulso llega antes por -y"),
]):
    ax = fig.add_subplot(2, 3, idx + 1)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    valid_n = ~np.isnan(tof)
    if valid_n.any():
        sc = ax.scatter(coords[valid_n, 0]*1e3, coords[valid_n, 1]*1e3,
                        c=tof[valid_n], s=140, cmap="viridis",
                        edgecolor="k", linewidth=0.4,
                        vmin=30, vmax=110)
        ax.scatter(coords[~valid_n, 0]*1e3, coords[~valid_n, 1]*1e3,
                   c="lightgray", s=140, edgecolor="k", linewidth=0.4)
        plt.colorbar(sc, ax=ax, label="t llegada (ns)", fraction=0.04)
    # Marcar inyeccion n19
    ax.plot(coords[OUTER[0], 0]*1e3, coords[OUTER[0], 1]*1e3,
            "*", color="lime", ms=18, mec="k", mew=1, zorder=5)
    ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(f"TOF {title}", fontsize=9)

# (4) Mapa de delta_t = arrastre azimutal
ax = fig.add_subplot(2, 3, 4)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
valid_n = ~np.isnan(delta_t)
if valid_n.any():
    vmax_dt = float(np.nanpercentile(np.abs(delta_t), 95))
    sc = ax.scatter(coords[valid_n, 0]*1e3, coords[valid_n, 1]*1e3,
                    c=delta_t[valid_n], s=180, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.5,
                    vmin=-vmax_dt, vmax=+vmax_dt)
    ax.scatter(coords[~valid_n, 0]*1e3, coords[~valid_n, 1]*1e3,
               c="lightgray", s=180, edgecolor="k", linewidth=0.5)
    plt.colorbar(sc, ax=ax, label="dt = t_CCW - t_CW (ns)", fraction=0.04)
ax.plot(coords[OUTER[0], 0]*1e3, coords[OUTER[0], 1]*1e3,
        "*", color="lime", ms=18, mec="k", mew=1, zorder=5)
ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Arrastre = t_CCW - t_CW\n"
             "anti-simetria respecto al eje de inyeccion (n19→n22)",
             fontsize=9)

# (5) Ergosfera: |delta_t| coloreado + region en_ergo destacada
ax = fig.add_subplot(2, 3, 5)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
abs_dt = np.abs(delta_t)
valid_n = ~np.isnan(abs_dt)
if valid_n.any():
    sc = ax.scatter(coords[valid_n, 0]*1e3, coords[valid_n, 1]*1e3,
                    c=abs_dt[valid_n], s=180, cmap="hot",
                    edgecolor="k", linewidth=0.4,
                    vmin=0, vmax=float(np.nanpercentile(abs_dt, 95)))
    plt.colorbar(sc, ax=ax, label="|dt| (ns) = magnitud del arrastre",
                 fraction=0.04)
    # Destacar los nodos dentro de la ergosfera con anillos
    for i in np.where(en_ergo)[0]:
        ax.plot(coords[i, 0]*1e3, coords[i, 1]*1e3, "o",
                ms=22, mfc="none", mec="cyan", mew=2, zorder=4)
ax.plot(coords[OUTER[0], 0]*1e3, coords[OUTER[0], 1]*1e3,
        "*", color="lime", ms=18, mec="k", mew=1, zorder=5)
ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title(f"Ergosfera analoga (anillos cyan)\n"
             f"|dt| > {umbral:.1f}ns ({en_ergo.sum()} nodos)",
             fontsize=9)

# (6) Arrastre vs radio (prediccion cinematica: ~ Omega * r)
ax = fig.add_subplot(2, 3, 6)
# Prediccion teorica del arrastre: el frame-dragging cinematico provoca
# que un pulso se demore ~ 2*pi*r*(1/v_eff) por cada vuelta, lo que se
# traduce en dt ~ (4*pi*r/v_eff) para un pulso azimutal de ida y vuelta.
# Pero aqui medimos en realidad la asimetria CCW-CW del frente radial.
# Esperamos |dt| ~ const * r * Omega para arrastre proporcional al radio.
rs_all = np.hypot(coords[:, 0], coords[:, 1]) * 1e3
abs_dt_no_nan = abs_dt.copy()
abs_dt_no_nan[~valid_n] = 0
# Promediar por bin de radio
bins = np.linspace(0, rs_all.max(), 9)
bin_centers = 0.5 * (bins[:-1] + bins[1:])
mean_dt = []
for i in range(len(bins) - 1):
    m = (rs_all >= bins[i]) & (rs_all < bins[i+1]) & valid_n
    mean_dt.append(np.mean(abs_dt[m]) if m.any() else 0.0)
mean_dt = np.array(mean_dt)
ax.bar(bin_centers, mean_dt, width=bins[1]-bins[0], color="steelblue",
       edgecolor="k", alpha=0.7, label="<|dt|> medido por bin de radio")
# Linea de prediccion ~ r
slope_pred = mean_dt.max() / max(bin_centers[np.argmax(mean_dt)], 1)
ax.plot(bin_centers, slope_pred * bin_centers, "r--", lw=2,
        label="prediccion ~ r (arrastre cinematico)")
ax.axhline(umbral, color="cyan", lw=2, linestyle=":",
           label=f"umbral ergosfera = {umbral:.1f}ns")
ax.set_xlabel("Radio del nodo (mm)")
ax.set_ylabel("|t_CCW - t_CW| medio (ns)")
ax.set_title("Magnitud del arrastre vs radio\n"
             "ergosfera donde excede la velocidad libre",
             fontsize=9)
ax.legend(fontsize=7, loc="best"); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "K3_ergosfera.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


print()
print("Resumen K3:")
print(f"  Umbral de ergosfera (P70 de |dt|): {umbral:.1f} ns")
print(f"  Nodos dentro: {en_ergo.sum()} / {valid.sum()}")
if en_ergo.any():
    r_in = np.hypot(coords[en_ergo, 0], coords[en_ergo, 1]) * 1e3
    print(f"  Radios cubiertos: {r_in.min():.1f} a {r_in.max():.1f} mm")
print(f"  Test de simetria: la ergosfera medida debe ser ROTACIONALMENTE")
print(f"  inhomogenea (concentrada cerca de la trayectoria del pulso).")
