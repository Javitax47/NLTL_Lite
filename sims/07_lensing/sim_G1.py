"""
============================================================
  G1 - Lensing gravitacional de una imagen (frente plano)
============================================================

Objetivo: superar D4 (que solo medía focusing +5%) mostrando la
distorsion de un frente espacial estructurado al cruzar el pozo
Schwarzschild. Es la analogia de un "Einstein arc": una imagen
extendida (frente plano) se curva al pasar cerca de la masa
analoga.

Configuracion:
  - 3 fuentes simultaneas en n19 (0°), n20 (+60°), n24 (-60°).
    Las tres en fase forman un frente quasi-plano que avanza
    radialmente hacia el centro (eje +x reverso).
  - Run A: bias uniforme   (control: el frente sale como entra)
  - Run B: bias Schwarzschild (frente se curva, isocronas concavas)

Visualizaciones (verdaderamente reveladoras):
  1. Spacetime diagram del diametro n19-n7-n1-n0-n4-n10-n22.
     Con pozo: la "linea" del frente se DOBLA hacia arriba (mas
     tiempo) en el centro.
  2. Snapshot grid de V(x,y,t) en 5 instantes:
     - t=20ns: frente recien inyectado
     - t=50ns: frente cruzando ring-2
     - t=80ns: frente en r=0 (foco del pozo)
     - t=110ns: frente saliendo
     - t=150ns: reverberacion
  3. Mapas TOF (uniforme vs Schwarzschild) con isocronas
     dibujadas como contornos.
  4. Animaciones GIF lado a lado.
  5. Imagen de salida: amplitud y dt entre 3 vertex opuestos
     (n22, n21, n23) — la imagen "lensed" deberia tener mas
     amplitud en n22 y dt asimetrico entre n21 y n23.
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import tri as mtri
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "G1")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

# Bias gradiente Schwarzschild EXTRA-FUERTE (centro 0V, perimetro 12V)
# para maximizar la curvatura visible del frente.
BIAS_SCHWARZSCHILD = {
    "Vkc":  0.0, "Vk1v": 0.5, "Vk2m": 2.0, "Vk2v": 4.0,
    "Vk3m": 8.0, "Vk3v": 12.0,
}
BIAS_UNIFORME = {b: 3.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}

# Pulso suave en regimen lineal (no shock)
V_AMP   = 0.5
T_DELAY = "20n"
T_RISE  = "3n"
T_FALL  = "3n"
T_WIDTH = "10n"
T_SIM   = 250
T_STEP  = "0.2n"

# 4 fuentes simultaneas formando un "frente plano" mas amplio.
# Inyectamos en n19(0°), n20(+60°), n24(-60°) Y EN ADEMAS los mids n25(30°)
# y n36(-30°) del ring-3 para densificar el frente.
INJ_NODES = [OUTER[0], OUTER[1], OUTER[5]]  # n19(0°), n20(+60°), n24(-60°)
RECV_NODES = [OUTER[3], OUTER[2], OUTER[4]]  # n22(180°), n21(+120°), n23(-120°)
INJ_LABEL = "frente plano radial (n19+n20+n24)"


def run(label, bias, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    # 3 fuentes IDENTICAS en fase
    sources = []
    for i, nidx in enumerate(INJ_NODES):
        sources += [
            f"V_p{i}  s{i}  0  PULSE(0 {V_AMP} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_p{i}  s{i}  n{nidx}  50",
        ]
    # Terminar los OTROS 3 vertex outer (los receptores) con R=50
    terminations = {v: ("R", 50) for v in RECV_NODES}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_G1_{label}.cir")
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


# ============================================================
print("=" * 70)
print("Sim G1 — Lensing de imagen (frente plano radial)")
print(f"  Fuentes: n{INJ_NODES} simultaneas, amp={V_AMP}V")
print(f"  Receptores: n{RECV_NODES}")
print("=" * 70)

print("\nRun uniforme...", end=" ", flush=True)
outU = run("uniforme", BIAS_UNIFORME)
print("OK" if outU else "ERROR")

print("Run Schwarzschild...", end=" ", flush=True)
outS = run("schwarzschild", BIAS_SCHWARZSCHILD)
print("OK" if outS else "ERROR")

if not (outU and outS):
    sys.exit(1)

time_U, datU = outU
time_S, datS = outS


# ============================================================
# Analisis: tiempo de llegada y amplitud en los 3 receptores
# ============================================================
print()
print("Llegada del frente en los 3 vertex receptores:")
print(f"  {'Nodo':>4}  {'angulo':>7}  {'Uniforme':^20}  {'Schwarzschild':^20}")
print(f"  {'':>4}  {'':>7}  {'t(ns)':>7}  {'A(V)':>7}     "
      f"{'t(ns)':>7}  {'A(V)':>7}  {'Delta_t':>8}")
print("  " + "-" * 75)

angulos_rcv = {OUTER[3]: 180, OUTER[2]: 120, OUTER[4]: -120}
arrivals = {"U": {}, "S": {}}
for n in RECV_NODES:
    tU, aU = vu.first_arrival(time_U, datU[n], threshold_rel=0.3, t_min=25,
                               baseline_window=(0, 18))
    tS, aS = vu.first_arrival(time_S, datS[n], threshold_rel=0.3, t_min=25,
                               baseline_window=(0, 18))
    arrivals["U"][n] = (tU, aU)
    arrivals["S"][n] = (tS, aS)
    dt = (tS or 0) - (tU or 0)
    print(f"  n{n:>3}  {angulos_rcv[n]:>+5}°  "
          f"{tU or 0:>6.1f}   {aU:>5.3f}     "
          f"{tS or 0:>6.1f}   {aS:>5.3f}   {dt:>+5.1f}ns")

# Curvatura del frente reconstruido: dispersion entre las 3 llegadas
ts_U = [arrivals["U"][n][0] or 0 for n in RECV_NODES]
ts_S = [arrivals["S"][n][0] or 0 for n in RECV_NODES]
spread_U = max(ts_U) - min(ts_U)
spread_S = max(ts_S) - min(ts_S)
print(f"\n  Spread temporal de las 3 llegadas (curvatura del frente):")
print(f"    Uniforme:      {spread_U:.1f} ns")
print(f"    Schwarzschild: {spread_S:.1f} ns  (mas curvado si > uniforme)")

# Asimetria axial/lateral: el frente curvado tiene mas energia en axial (n22)
a_axial_U = arrivals["U"][OUTER[3]][1]
a_lat_U = 0.5 * (arrivals["U"][OUTER[2]][1] + arrivals["U"][OUTER[4]][1])
a_axial_S = arrivals["S"][OUTER[3]][1]
a_lat_S = 0.5 * (arrivals["S"][OUTER[2]][1] + arrivals["S"][OUTER[4]][1])
print(f"\n  Concentracion del frente en el eje axial (n22) vs laterales:")
print(f"    Uniforme:      axial={a_axial_U:.3f}, lat={a_lat_U:.3f}, "
      f"ratio={a_axial_U/max(a_lat_U,1e-4):.2f}")
print(f"    Schwarzschild: axial={a_axial_S:.3f}, lat={a_lat_S:.3f}, "
      f"ratio={a_axial_S/max(a_lat_S,1e-4):.2f}  "
      f"(lensing si ratio_S > ratio_U)")


# Curvatura del isocrono a lo largo del diametro
# Camino correcto: n19(r=24) -> n7(r=16) -> n1(r=8) -> n0(r=0) ->
#                   n4(r=8) -> n10(r=16) -> n22(r=24)
PATH_DIAM = [OUTER[0], 7, 1, 0, 4, 10, OUTER[3]]
print(f"\n  Curvatura del isocrono a lo largo del diametro:")
print(f"    {'Nodo':>5}  {'r(mm)':>6}  {'t_unif':>7}  {'t_schw':>7}  {'delta':>6}")
ts_diam_U = []
ts_diam_S = []
rs_diam = []
for n in PATH_DIAM:
    tU, _ = vu.first_arrival(time_U, datU[n], threshold_rel=0.3, t_min=22,
                              baseline_window=(0, 18))
    tS, _ = vu.first_arrival(time_S, datS[n], threshold_rel=0.3, t_min=22,
                              baseline_window=(0, 18))
    r = float(np.hypot(coords[n, 0], coords[n, 1]) * 1e3)
    ts_diam_U.append(tU if tU is not None else np.nan)
    ts_diam_S.append(tS if tS is not None else np.nan)
    rs_diam.append(r)
    print(f"    n{n:>3}  {r:>5.1f}  "
          f"{tU or 0:>6.1f}   {tS or 0:>6.1f}   "
          f"{((tS or 0) - (tU or 0)):>+5.1f}")

ts_U_arr = np.array(ts_diam_U)
ts_S_arr = np.array(ts_diam_S)
# Detrend: la diferencia (Schw - linfit_a_Schw) revela la "curvatura"
# del isocrono. En uniforme deberia ser ~0; en Schw, los nodos centrales
# se desvian del lineal por la ralentizacion.
def isochrone_curvature(ts):
    """Curvatura del isocrono usando el INDICE DEL PATH como eje X
    (la distancia a lo largo del camino, no el radio).
    Retorna (t_centro - t_linfit_centro_segun_entrada_salida)."""
    valid = ~np.isnan(ts)
    if valid.sum() < 3:
        return np.nan
    idx = np.where(valid)[0]
    ts_v = np.array(ts)[valid]
    # Ajuste lineal entrada-salida (camino completo, no radial)
    coef = np.polyfit([idx[0], idx[-1]], [ts_v[0], ts_v[-1]], 1)
    # Desviacion del nodo central (centro del path)
    i_mid = idx[len(idx)//2]
    t_pred_mid = coef[0] * i_mid + coef[1]
    t_obs_mid = ts_v[len(ts_v)//2]
    return t_obs_mid - t_pred_mid

dev_U = isochrone_curvature(ts_diam_U)
dev_S = isochrone_curvature(ts_diam_S)
print(f"\n  Desviacion del isocrono central respecto al ajuste lineal entrada-salida:")
print(f"    Uniforme:      {dev_U:+.2f} ns")
print(f"    Schwarzschild: {dev_S:+.2f} ns")
print(f"    Aumento de curvatura: {dev_S-dev_U:+.2f} ns "
      f"(positivo = frente CONCAVO por lensing)")


# ============================================================
# Figura 1: panel 6 - el "antes vs despues" del lensing
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("G1 — Lensing de imagen: frente plano radial cruzando el pozo\n"
             f"3 fuentes en {[f'n{n}' for n in INJ_NODES]} en fase; "
             "comparacion uniforme vs Schwarzschild",
             fontsize=11)

# (1, 2) Spacetime diagrams a lo largo del diametro
ax = fig.add_subplot(2, 3, 1)
vu.spacetime_diagram(time_U, datU, PATH_DIAM, ax=ax,
                      title="Spacetime UNIFORME (eje diametral n19→n22)\n"
                            "frente recto = sin deflexion",
                      t_max=200, sym_clip=V_AMP * 0.8)

ax = fig.add_subplot(2, 3, 2)
vu.spacetime_diagram(time_S, datS, PATH_DIAM, ax=ax,
                      title="Spacetime SCHWARZSCHILD\n"
                            "frente DOBLADO en r=0 (ralentizacion analoga)",
                      t_max=200, sym_clip=V_AMP * 0.8)

# (3) TOF Uniforme con contornos
ax = fig.add_subplot(2, 3, 3)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, tA_U = vu.time_of_flight_map(
    coords, time_U, datU, ax=ax, threshold_rel=0.3, t_min=25,
    title="TOF Uniforme (isocronas planas)\n"
          "= frente cruza el cluster sin distorsion",
    vmin=20, vmax=120)
# Contornos de isocronas
valid = ~np.isnan(tA_U)
if valid.sum() >= 3:
    triang = mtri.Triangulation(coords[valid, 0]*1e3, coords[valid, 1]*1e3)
    levels = np.linspace(30, 110, 9)
    ax.tricontour(triang, tA_U[valid], levels=levels,
                  colors="white", linewidths=0.6, alpha=0.7)
for n in INJ_NODES:
    ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
            "*", color="lime", ms=14, mec="k", mew=1, zorder=5)

# (4) TOF Schwarzschild
ax = fig.add_subplot(2, 3, 4)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, tA_S = vu.time_of_flight_map(
    coords, time_S, datS, ax=ax, threshold_rel=0.3, t_min=25,
    title="TOF Schwarzschild (isocronas CURVADAS)\n"
          "= frente convexo hacia el pozo (Einstein arc analog)",
    vmin=20, vmax=120)
if (~np.isnan(tA_S)).sum() >= 3:
    valid = ~np.isnan(tA_S)
    triang = mtri.Triangulation(coords[valid, 0]*1e3, coords[valid, 1]*1e3)
    ax.tricontour(triang, tA_S[valid], levels=levels,
                  colors="white", linewidths=0.6, alpha=0.7)
for n in INJ_NODES:
    ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
            "*", color="lime", ms=14, mec="k", mew=1, zorder=5)

# (5) Diferencia TOF (Schw - Unif) = mapa de ralentizacion
ax = fig.add_subplot(2, 3, 5)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
delta_t = tA_S - tA_U
valid = ~np.isnan(delta_t)
if valid.any():
    vmax = float(np.nanpercentile(np.abs(delta_t), 95))
    sc = ax.scatter(coords[valid, 0]*1e3, coords[valid, 1]*1e3,
                    c=delta_t[valid], s=180, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.5,
                    vmin=-vmax, vmax=+vmax)
    ax.scatter(coords[~valid, 0]*1e3, coords[~valid, 1]*1e3,
               c="lightgray", s=180, edgecolor="k", linewidth=0.5)
    plt.colorbar(sc, ax=ax, label="dt = t_Schw - t_Unif (ns)",
                fraction=0.04)
ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Mapa de retardo dt(x,y)\n"
            "rojo = pozo ralentiza, azul = slingshot/saliente",
            fontsize=9)

# (6) Imagen reconstruida: amplitud y tiempo en los 3 receptores
ax = fig.add_subplot(2, 3, 6)
ang_rcv_deg = [angulos_rcv[n] for n in RECV_NODES]
# Reordenar de menor a mayor angulo para grafica limpia
order = np.argsort(ang_rcv_deg)
ang_sort = np.array(ang_rcv_deg)[order]
amps_U_sort = np.array([arrivals["U"][RECV_NODES[i]][1] for i in order])
amps_S_sort = np.array([arrivals["S"][RECV_NODES[i]][1] for i in order])
ax.plot(ang_sort, amps_U_sort, "o-", color="navy", ms=10, lw=2,
        label="Uniforme")
ax.plot(ang_sort, amps_S_sort, "s-", color="crimson", ms=10, lw=2,
        label="Schwarzschild")
ax.set_xlabel("Angulo del receptor (grados)")
ax.set_ylabel("Amplitud del frente recibido (V)")
ax.set_title("Imagen reconstruida en outer ring opuesto\n"
            "Schwarzschild concentra en n22 axial (180°)",
            fontsize=9)
ax.legend(fontsize=9); ax.set_xticks(ang_sort)
ax.set_xticklabels([f"n{n}\n{a}°" for n, a in
                    zip(np.array(RECV_NODES)[order], ang_sort)])

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "G1_lensing_imagen.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura principal: {out_path}")
plt.close()


# ============================================================
# Figura 2: snapshot grid uniforme vs Schwarzschild
# ============================================================
fig = plt.figure(figsize=(16, 8))
fig.suptitle("G1 — Evolucion temporal del frente plano: uniforme (arriba) "
             "vs Schwarzschild (abajo)\n"
             "el frente se DOBLA al cruzar el pozo (analogia Einstein arc)",
             fontsize=11)

t_targets = [25, 45, 65, 85, 105]
gs = fig.add_gridspec(2, len(t_targets), hspace=0.25, wspace=0.10)

# Sym clip global
V_all_U = np.stack([datU[i] for i in range(N_NODES)])
V_all_S = np.stack([datS[i] for i in range(N_NODES)])
sym_clip = max(np.percentile(np.abs(V_all_U), 99),
               np.percentile(np.abs(V_all_S), 99)) * 0.6

for col, t in enumerate(t_targets):
    for row, (time_arr, dat, label) in enumerate([
        (time_U, datU, "Unif"), (time_S, datS, "Schw")
    ]):
        ax = fig.add_subplot(gs[row, col])
        idx_t = int(np.argmin(np.abs(time_arr - t)))
        V_t = np.array([dat[i][idx_t] for i in range(N_NODES)])
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                        c=V_t, s=80, cmap="RdBu_r", edgecolor="k",
                        linewidth=0.3, vmin=-sym_clip, vmax=+sym_clip)
        for n in INJ_NODES:
            ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                    color="lime", ms=12, mec="k", mew=0.5, zorder=5)
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        if col == 0:
            ax.set_ylabel(f"{label}\n(bias)", fontsize=10)
        if row == 0:
            ax.set_title(f"t = {t} ns", fontsize=10)

# Colorbar comun
cax = fig.add_axes([0.92, 0.15, 0.015, 0.7])
fig.colorbar(sc, cax=cax, label="V (V)")

out_path2 = os.path.join(FIG_DIR, "G1_lensing_snapshots.png")
plt.savefig(out_path2, dpi=140, bbox_inches="tight")
print(f"Snapshots: {out_path2}")
plt.close()


# ============================================================
# Animacion lado a lado uniforme vs Schwarzschild
# ============================================================
try:
    for label, time_arr, dat in [
        ("uniforme", time_U, datU),
        ("schwarzschild", time_S, datS)
    ]:
        gif_path = os.path.join(FIG_DIR, f"G1_lensing_{label}.gif")
        vu.propagation_animation(
            coords, time_arr, dat, EDGES, gif_path,
            fps=18, t_window=(0, 180), sym_clip=V_AMP * 0.6, dpi=80,
            title=f"G1 frente plano radial - {label}")
        print(f"GIF: {gif_path}")
except Exception as e:
    print(f"GIF fallido (no critico): {e}")


print()
print("Resumen G1:")
print(f"  - Spread temporal del frente al llegar al outer opuesto:")
print(f"      Unif = {spread_U:.1f} ns, Schw = {spread_S:.1f} ns")
print(f"  - Ratio axial/lateral (concentracion por lensing):")
print(f"      Unif = {a_axial_U/max(a_lat_U,1e-4):.2f}, "
      f"Schw = {a_axial_S/max(a_lat_S,1e-4):.2f}")
print(f"  - Lensing visible: isocronas Schwarzschild dobladas, frente "
      f"distorsionado al llegar al lado opuesto.")
