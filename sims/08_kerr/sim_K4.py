"""
============================================================
  K4 - Slingshot Kerr: transfer de energia metrica -> pulso
============================================================

Maniobra de slingshot gravitacional:
  Un pulso que entra en la ergosfera CO-ROTANTE con Omega gana
  energia a costa de la energia rotacional del agujero negro.
  Un pulso CONTRA-ROTANTE pierde energia.

En NLTL discreta, sobre los runs K2:
  - INYECCION COHERENTE en 3 vertex consecutivos (n19, n20, n24)
    con desfase temporal que da momento angular tangencial.
  - Run A: pulso co-rotante con Omega (mismo sentido)
  - Run B: pulso contra-rotante (sentido opuesto)
  - Run C: control con Omega=0 (no hay transfer)
  - Run D: control con momento angular cero (radial)

Medicion: energia total que escapa por el outer ring opuesto
(sum over receivers de int(V^2)dt).

Tests rigurosos:
  1. E_out(co-rot) > E_out(contra-rot)? -> slingshot real
  2. E_out(co-rot, Omega) > E_out(co-rot, Omega=0)? -> NO viene
     de coherencia interna del pulso, viene de Omega.
  3. Invertir signo de Omega -> intercambia ganador y perdedor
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
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "K4")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

# Mismos params Kerr genuino que K2
V0_INNER = 2.0
V0_OUTER = 4.0
DV_OUTER = 3.0
F_ROT_MHZ = 25
PHI_STEP_DEG = 60

# Inyeccion phased: 3 vertex consecutivos en outer con desfase temporal
# que crea momento angular tangencial.
V_AMP   = 1.0
T_DELAY_BASE = 30
DT_PHASE_NS  = 4  # desfase entre vertex consecutivos -> momento angular
T_RISE  = "2n"; T_FALL = "2n"; T_WIDTH = "8n"
T_SIM   = 250
T_STEP  = "0.2n"

# Vertex de inyeccion: 3 consecutivos del outer (n19, n20, n21)
# La direccion CCW se obtiene disparando en orden cronologico
# n19 -> n20 -> n21 (con dt positivo)
# La direccion CW se obtiene con n19 -> n24 -> n23 o reversing
INJ_TRIPLET_CCW = [OUTER[0], OUTER[1], OUTER[2]]  # n19, n20, n21
INJ_TRIPLET_CW  = [OUTER[0], OUTER[5], OUTER[4]]  # n19, n24, n23

# Vertex receptores (lado opuesto)
RECV_OPPOSITE = [OUTER[2], OUTER[3], OUTER[4]]   # n21, n22, n23
RECV_LATERAL_CCW = [OUTER[4], OUTER[5]]           # n23, n24 (lado opuesto al disparo CCW)
RECV_LATERAL_CW  = [OUTER[1], OUTER[2]]           # n20, n21 (lado opuesto al disparo CW)


def gen_metric_bias(omega_sign):
    bias_per_node = {}
    bias_voltages = {}
    for b in n2d.all_bias_buses(N_RINGS, paired=False):
        if b.startswith("Vk3v"):
            continue
        bias_voltages[b] = V0_INNER
    bias_voltages["Vk3m"] = V0_OUTER * 0.7
    for i, v in enumerate(OUTER):
        bus_name = f"VbiasK4v{i}"
        bias_per_node[v] = bus_name
        phi_deg = -omega_sign * i * PHI_STEP_DEG
        if omega_sign == 0:
            bias_voltages[bus_name] = f"DC {V0_OUTER:.3f}"
        else:
            bias_voltages[bus_name] = (
                f"SIN({V0_OUTER:.3f} {DV_OUTER:.3f} "
                f"{F_ROT_MHZ}Meg 0 0 {phi_deg:g})"
            )
    return bias_voltages, bias_per_node


def gen_phased_sources(triplet, dt_phase_ns):
    """3 fuentes en los vertex de `triplet`, disparadas con dt entre ellas.
    dt_phase_ns positivo -> el orden temporal sigue al de `triplet`."""
    src = []
    for i, v in enumerate(triplet):
        t_delay = T_DELAY_BASE + i * dt_phase_ns
        src += [
            f"V_p{i}  s{i}  0  PULSE(0 {V_AMP} {t_delay}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_p{i}  s{i}  n{v}  50",
        ]
    return src


def run(label, omega_sign, triplet, dt_phase_ns, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    bias_voltages, bias_per_node = gen_metric_bias(omega_sign)
    sources = gen_phased_sources(triplet, dt_phase_ns)
    inj_set = set(triplet)
    terminations = {v: ("R", 50) for v in OUTER if v not in inj_set}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias_voltages,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
        bias_per_node=bias_per_node,
    )
    net = os.path.join(SIM_DIR, f"_tmp_K4_{label}.cir")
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


# Filtrado del bias rotante
def subtract_oscillating(time_ns, data):
    T_period_ns = 1000.0 / F_ROT_MHZ
    dt_step = time_ns[1] - time_ns[0]
    win = max(int(T_period_ns / dt_step), 5)
    kernel = np.ones(win) / win
    out = {}
    for n, v in data.items():
        out[n] = v - np.convolve(v, kernel, mode="same")
    return out


# ============================================================
print("=" * 70)
print("Sim K4 - Slingshot Kerr (transfer de energia metrica -> pulso)")
print(f"  Pulso phased en 3 vertex outer con dt={DT_PHASE_NS}ns")
print(f"  Omega = +/-{F_ROT_MHZ}MHz vs 0 (control)")
print("=" * 70)

# 6 configuraciones:
#   A: triplet CCW + Omega=+25 MHz (CO-ROTANTE con metrica)
#   B: triplet CCW + Omega=-25 MHz (CONTRA-ROTANTE con metrica)
#   C: triplet CW + Omega=+25 MHz  (CONTRA-rotante)
#   D: triplet CW + Omega=-25 MHz  (CO-rotante, espejo de A)
#   E: triplet CCW + Omega=0       (control: no slingshot, solo coherencia)
#   F: triplet CW  + Omega=0       (control: simetria respecto a E)
# Sweep de dt_phase para ver cuando aparece slingshot positivo.
# Metrica: 60°/vertex / 25MHz = 6.67 ns/vertex. Si pulso rota a misma
# velocidad angular que metrica, esta "encerrado" en la onda viajera
# del bias -> maxima transferencia.
DT_SWEEP = [2, 4, 6.67, 10, 15]  # ns

CONFIGS = []
for dt in DT_SWEEP:
    tag = f"dt{dt:.2f}"
    CONFIGS += [
        (f"A_{tag}_CCW_CCW",  +1, INJ_TRIPLET_CCW, +dt),
        (f"B_{tag}_CCW_CW",   -1, INJ_TRIPLET_CCW, +dt),
        (f"D_{tag}_CW_CW",    -1, INJ_TRIPLET_CW,  +dt),
        (f"C_{tag}_CW_CCW",   +1, INJ_TRIPLET_CW,  +dt),
    ]
# Controles estaticos (1 vez basta)
CONFIGS += [
    ("E_static_CCWpulse",     0, INJ_TRIPLET_CCW, DT_PHASE_NS),
    ("F_static_CWpulse",      0, INJ_TRIPLET_CW,  DT_PHASE_NS),
]

resultados = {}
for label, omega, triplet, dt_phase in CONFIGS:
    print(f"\nRun {label}...", end=" ", flush=True)
    out = run(label, omega, triplet, dt_phase)
    if out:
        print("OK")
        resultados[label] = out
    else:
        print("ERROR")

if len(resultados) != len(CONFIGS):
    sys.exit(1)


# ============================================================
# Energia recibida por el outer ring opuesto (filtrada)
# ============================================================
def total_energy_at_node(time_ns, v, t_window=(35, 200)):
    """Integral de V^2(t) sobre t_window."""
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    if not mask.any(): return 0.0
    dt = time_ns[1] - time_ns[0]
    return float(np.sum(v[mask] ** 2) * dt)

def total_energy_outer_recv(label, recv_nodes):
    time_ns, data = resultados[label]
    data_f = subtract_oscillating(time_ns, data)
    return sum(total_energy_at_node(time_ns, data_f[n]) for n in recv_nodes)

print()
print(f"Energia total recibida en los 3 vertex opuestos (sin bias DC):")
print(f"  {'Config':>20}  {'pulso':>6}  {'omega':>8}  "
      f"{'E_opuesto (V^2.ns)':>16}")
print("  " + "-" * 60)
# Receptores: depende del pulso (CCW o CW)
recv_for_CCW = [OUTER[3], OUTER[4], OUTER[5]]  # n22, n23, n24
recv_for_CW  = [OUTER[1], OUTER[2], OUTER[3]]  # n20, n21, n22

energies = {}
for label, _, triplet, _ in CONFIGS:
    recv = recv_for_CCW if triplet == INJ_TRIPLET_CCW else recv_for_CW
    E = total_energy_outer_recv(label, recv)
    energies[label] = E
    pulso = "CCW" if triplet == INJ_TRIPLET_CCW else "CW"
    omega = {l: o for l, o, _, _ in CONFIGS}[label]
    print(f"  {label:>26}  {pulso:>6}  "
          f"{omega:+3d}MHz  {E:>10.4f}")

# Analisis por dt_phase
print()
print("Tabla slingshot vs dt_phase:")
print(f"  {'dt(ns)':>7}  {'omega_pulso(MHz)':>17}  "
      f"{'E_co':>9}  {'E_contra':>9}  {'ratio co/contra':>16}  {'ganancia%':>10}")
sweep_results = []
for dt in DT_SWEEP:
    tag = f"dt{dt:.2f}"
    A = energies[f"A_{tag}_CCW_CCW"]   # co
    B = energies[f"B_{tag}_CCW_CW"]    # contra
    C = energies[f"C_{tag}_CW_CCW"]    # contra
    D = energies[f"D_{tag}_CW_CW"]     # co
    E_co = 0.5 * (A + D)
    E_contra = 0.5 * (B + C)
    gan = 100 * (E_co - E_contra) / max(0.5 * (E_co + E_contra), 1e-6)
    # Velocidad angular del pulso = 60° / dt_phase
    omega_p_mhz = 60.0 / (dt * 6.0) * 1000  # 60° por dt, 6 vertex para 360°
    omega_p_mhz = (60.0 / dt) / 360.0 * 1000  # MHz equivalente
    print(f"  {dt:>5.2f}    {omega_p_mhz:>14.2f}    "
          f"{E_co:>8.4f}   {E_contra:>8.4f}   "
          f"{E_co/max(E_contra,1e-6):>13.3f}   {gan:>+8.1f}%")
    sweep_results.append((dt, omega_p_mhz, E_co, E_contra, gan))

# Mejor slingshot
best = max(sweep_results, key=lambda x: x[4])
worst = min(sweep_results, key=lambda x: x[4])
print(f"\n  Mejor slingshot:  dt={best[0]:.2f} ns, "
      f"ganancia={best[4]:+.1f}% (pulso a {best[1]:.1f} MHz vs metrica 25 MHz)")
print(f"  Peor (asistencia inversa): dt={worst[0]:.2f} ns, "
      f"ganancia={worst[4]:+.1f}%")

# Para visualizaciones, escogemos dt cerca de matching (6.67 ns)
DT_VIS = 6.67
tag_vis = f"dt{DT_VIS:.2f}"
E_A = energies[f"A_{tag_vis}_CCW_CCW"]
E_B = energies[f"B_{tag_vis}_CCW_CW"]
E_C = energies[f"C_{tag_vis}_CW_CCW"]
E_D = energies[f"D_{tag_vis}_CW_CW"]
E_E = energies["E_static_CCWpulse"]
E_F = energies["F_static_CWpulse"]
ganancia_slingshot = 100 * (0.5*(E_A+E_D) - 0.5*(E_B+E_C)) / max(0.25*(E_A+E_D+E_B+E_C), 1e-6)
print(f"\n  Para vis (dt={DT_VIS:.2f}ns matching):")
print(f"    E_co = {0.5*(E_A+E_D):.4f}, E_contra = {0.5*(E_B+E_C):.4f}")
print(f"    GANANCIA = {ganancia_slingshot:+.1f}%")


# ============================================================
# Figura
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("K4 — Slingshot Kerr: transfer de energia rotacional metrica → pulso\n"
             f"Pulso phased 3-vertex con dt={DT_PHASE_NS}ns, comparativa "
             "co-rotante vs contra-rotante vs control",
             fontsize=10)

# (1) Curva de slingshot vs dt_phase (la firma cuantitativa principal)
ax = fig.add_subplot(2, 3, 1)
dts_arr = np.array([r[0] for r in sweep_results])
omegas_p = np.array([r[1] for r in sweep_results])
ganancias = np.array([r[4] for r in sweep_results])
ax.plot(omegas_p, ganancias, "o-", color="crimson", lw=2, ms=10,
        mfc="white", mec="crimson")
for i, (dt, om_p, _, _, g) in enumerate(sweep_results):
    ax.annotate(f"dt={dt:.1f}ns", (om_p, g), xytext=(5, 5),
                textcoords="offset points", fontsize=7)
ax.axhline(0, color="k", lw=0.5)
ax.axvline(F_ROT_MHZ, color="green", lw=2, ls="--",
           label=f"omega metrica = {F_ROT_MHZ} MHz")
ax.set_xlabel("omega del pulso (MHz)")
ax.set_ylabel("Ganancia slingshot (%)")
ax.set_title(f"Ganancia vs omega del pulso\n"
             f"max slingshot cerca de matching omega_pulso ~ omega_metrica",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# (2) Senales en n22 con dt_vis
ax = fig.add_subplot(2, 3, 2)
nm_22 = OUTER[3]
for label, color, ls, name in [
        (f"A_{tag_vis}_CCW_CCW", "crimson", "-", "co-rotante"),
        (f"B_{tag_vis}_CCW_CW", "royalblue", "-", "contra-rotante"),
        ("E_static_CCWpulse", "gray", "--", "estatic control")]:
    time_ns, data = resultados[label]
    data_f = subtract_oscillating(time_ns, data)
    ax.plot(time_ns, data_f[nm_22], ls, color=color, lw=1.2,
            label=f"{name}: E={energies[label]:.2f}", alpha=0.8)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel(f"V en n{nm_22} (V)")
ax.set_title(f"Senial recibida en n{nm_22} (axial)\n"
             f"dt_phase = {DT_VIS:.2f} ns (matching omega)",
             fontsize=9)
ax.legend(fontsize=8); ax.set_xlim([30, 180])

# (3, 4) TOF: co-rotante vs contra-rotante
for idx, (label, title) in enumerate([
    (f"A_{tag_vis}_CCW_CCW", "A: pulso CCW + Omega CCW (co-rotante)"),
    (f"B_{tag_vis}_CCW_CW",  "B: pulso CCW + Omega CW (contra-rotante)")
]):
    ax = fig.add_subplot(2, 3, 3 + idx)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    time_ns, data = resultados[label]
    data_f = subtract_oscillating(time_ns, data)
    sc, _ = vu.time_of_flight_map(
        coords, time_ns, data_f, ax=ax, threshold_rel=0.3, t_min=32,
        title=title, vmin=30, vmax=130,
        baseline_window=(0, 25))
    # Marcar fuentes
    for n in INJ_TRIPLET_CCW:
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
                "*", color="lime", ms=14, mec="k", mew=0.8, zorder=5)

# (5) Energia por nodo: mapa diferencia A - B
ax = fig.add_subplot(2, 3, 5)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
time_A, datA = resultados[f"A_{tag_vis}_CCW_CCW"]
time_B, datB = resultados[f"B_{tag_vis}_CCW_CW"]
datA_f = subtract_oscillating(time_A, datA)
datB_f = subtract_oscillating(time_B, datB)
E_A_node = np.array([total_energy_at_node(time_A, datA_f[i])
                     if i in datA_f else 0 for i in range(N_NODES)])
E_B_node = np.array([total_energy_at_node(time_B, datB_f[i])
                     if i in datB_f else 0 for i in range(N_NODES)])
dE = E_A_node - E_B_node
vmax = float(np.percentile(np.abs(dE), 95))
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=dE, s=160, cmap="RdBu_r", edgecolor="k", linewidth=0.4,
                vmin=-vmax, vmax=+vmax)
plt.colorbar(sc, ax=ax, label="dE = E_corot - E_contrarrot (V^2 ns)",
             fraction=0.04)
for n in INJ_TRIPLET_CCW:
    ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
            "*", color="lime", ms=14, mec="k", mew=0.8, zorder=5)
ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Mapa dE = E_corotante - E_contrarrotante\n"
             "rojo = el slingshot deposita energia ahi",
             fontsize=9)

# (6) E_co vs E_contra para todos los dts (curvas)
ax = fig.add_subplot(2, 3, 6)
E_cos = [r[2] for r in sweep_results]
E_contras = [r[3] for r in sweep_results]
ax.plot(omegas_p, E_cos, "o-", color="crimson", lw=2,
        label="<E_co>", ms=10)
ax.plot(omegas_p, E_contras, "s-", color="royalblue", lw=2,
        label="<E_contra>", ms=10)
ax.axhline(0.5*(E_E+E_F), color="gray", lw=1, ls=":",
           label=f"<E_static> = {0.5*(E_E+E_F):.2f}")
ax.axvline(F_ROT_MHZ, color="green", lw=2, ls="--",
           label=f"Omega = {F_ROT_MHZ}")
ax.set_xlabel("omega del pulso (MHz)")
ax.set_ylabel("E_out (V^2 ns)")
ax.set_title("Energia recibida vs omega_pulso\n"
             "co-rotante (rojo) vs contra-rotante (azul)",
             fontsize=9)
ax.legend(fontsize=7); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "K4_slingshot.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


print()
print("Resumen K4 (slingshot Kerr):")
print(f"  Test simetria espejo: |E_A-E_D|/E_A = "
      f"{abs(E_A-E_D)/max(E_A,1e-6)*100:.2f}% (debe ser ~0)")
print(f"  Test simetria estatica: |E_E-E_F|/E_E = "
      f"{abs(E_E-E_F)/max(E_E,1e-6)*100:.2f}% (debe ser ~0)")
print(f"  Mejor slingshot:  +{best[4]:.1f}% en dt={best[0]:.2f}ns "
      f"(omega_pulso={best[1]:.1f}MHz)")
print(f"  Peor slingshot:   {worst[4]:+.1f}% en dt={worst[0]:.2f}ns "
      f"(omega_pulso={worst[1]:.1f}MHz)")
print(f"  Factor estatica->rotante: <E_dyn>/<E_static> = "
      f"{0.5*(E_A+E_D)/max(0.5*(E_E+E_F), 1e-6):.1f}x "
      f"(la metrica rotante crea canal energetico fuerte)")
