"""
============================================================
  M3 — DIAGRAMA DE FASES DEL PROCESO DE PENROSE
============================================================

Pregunta abierta de GR (Tier 1):
    K5 da un valor puntual: E_out/E_in = 3.66, asimetría +22.3%.
    Lo interesante no es el número aislado sino el MAPA:
    ¿cómo varía la eficiencia con
        - Ω (frecuencia de rotación de la métrica),
        - ω_pulso (frecuencia del pulso incidente),
        - área de la ergosfera (tunable por dV_outer),
        - ángulo de inyección?

    Construir el diagrama de fases podría revelar regímenes
    resonantes específicos del análogo electrónico, y compararse
    con Torres 2017 (Nature Physics) en BEC.

    Límite teórico Penrose en Kerr astrofísico: 20.7% por evento.
    Análogo NLTL ve > 22% en el punto K5 — la diferencia puede
    deberse a contribución paramétrica adicional. El diagrama de
    fases la cuantifica.

Diseño:
    Cluster 2D N_RINGS=3. Bias rotante en outer ring (igual que K2)
    con DOS sweeps:

    1) Eficiencia vs (Ω_metric, ω_pulso) — heatmap 2D
       Ω ∈ {10, 20, 25, 30, 40} MHz
       ω_pulso (control via phased input en 3 SMA) ∈ {0, 12, 25, 38} MHz

    2) Eficiencia vs (dV_outer, ángulo_inyección) — heatmap 2D
       dV ∈ {1, 2, 3, 4} V (controla amplitud de la ergosfera)
       ángulo ∈ {0°, 30°, 60°, 90°} (qué SMA outer inyecta)

Observable:
    Penrose-asymmetry = (E_co - E_contra) / (E_co + E_contra)
    Penrose-gain    = E_out_total / E_in_total

Reporte honesto:
    Es una extensión cuantitativa del trabajo K5 puntual hacia un
    diagrama de fases que pueda contrastarse con BEC u óptica.
    El factor 3.66 ABSOLUTO depende del bias rotante (es paramétrico);
    la asimetría direccional es el observable Penrose-específico.

⚠️ HW: requiere DDS dedicada (a diferencia de K2-K5, que ya se resuelven con la mezzanine). Validación
    por simulación. Hardware pendiente.

Publicable: Class. Quant. Grav. como extensión multi-paramétrica
del trabajo Torres 2017 a sustrato distinto.
"""

import os
import sys
import subprocess
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M3")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]

V0_INNER = 2.0
V0_OUTER = 4.0
V_AMP    = 1.0
T_SIM    = 200
T_STEP   = "0.4n"
PHI_STEP_DEG = 60

# Barrido SWEEP 1: (Omega_metric, ω_pulso_phase_dt)
OMEGAS_MHZ = [10, 20, 25, 30, 40]
# omega_pulso configurado por dt entre 3 SMA consecutivas:
#   omega_pulso = 360 / (3 * dt_phase) en grados/ns -> Hz
DT_PHASES_NS = [0, 4, 8, 12]  # 0 = sin momento angular

# Barrido SWEEP 2: (dV_outer, inj_vertex)
DV_OUTERS = [1.0, 2.0, 3.0, 4.0]
INJ_VERTEX_LOCAL = [0, 1, 2, 3]  # de OUTER[0] a OUTER[3]


def gen_rotating_bias(omega_mhz, dv_outer):
    """Bias rotante con frecuencia omega y amplitud dv en outer ring."""
    bias_voltages = {}
    bias_per_node = {}
    for b in n2d.all_bias_buses(N_RINGS, paired=False):
        if b.startswith("Vk3v"):
            continue
        bias_voltages[b] = V0_INNER
    bias_voltages["Vk3m"] = V0_OUTER * 0.7
    for i, v in enumerate(OUTER):
        bus_name = f"VbiasM3v{i}"
        bias_per_node[v] = bus_name
        phi_deg = -i * PHI_STEP_DEG  # CCW
        if omega_mhz == 0 or dv_outer == 0:
            bias_voltages[bus_name] = f"DC {V0_OUTER:.3f}"
        else:
            bias_voltages[bus_name] = (
                f"SIN({V0_OUTER:.3f} {dv_outer:.3f} "
                f"{omega_mhz}Meg 0 0 {phi_deg:g})"
            )
    return bias_voltages, bias_per_node


def gen_phased_input(dt_phase_ns, n_sources=3, inj_offset=0):
    """3 fuentes coherentes phased para dar momento angular al pulso."""
    sources = []
    for k in range(n_sources):
        v = OUTER[(k + inj_offset) % len(OUTER)]
        t_delay = 30 + k * dt_phase_ns
        sources += [
            f"V_in{k}  src{k}  0  PULSE(0 {V_AMP:.3f} {t_delay:.2f}n "
            f"2n 2n 8n 10u)",
            f"R_in{k}  src{k}  n{v}  50",
        ]
    return sources, [OUTER[(k + inj_offset) % len(OUTER)]
                      for k in range(n_sources)]


def run(label, omega_mhz, dv_outer, dt_phase_ns,
        n_sources=3, inj_offset=0, force=False):
    cache = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache):
        d = np.load(cache, allow_pickle=True)
        return d["time_ns"], d["data"].item(), d["inj_nodes"].tolist()
    bias_v, bias_pn = gen_rotating_bias(omega_mhz, dv_outer)
    sources, inj_nodes = gen_phased_input(dt_phase_ns, n_sources, inj_offset)
    # Recepción opuesta: outer vertex en lado contrario a inj_offset
    recv_offset = (inj_offset + 3) % 6
    terms = {OUTER[(k + recv_offset) % 6]: ("R", 50) for k in range(n_sources)}
    # Resto outer libre
    for v in OUTER:
        if v not in inj_nodes and v not in terms:
            terms[v] = ("R", 50)
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terms,
        bias_voltages=bias_v, save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False, bias_per_node=bias_pn,
    )
    net = os.path.join(SIM_DIR, f"_tmp_M3_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] {label}: {res.stderr[:200]}")
        return None, None, inj_nodes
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
    np.savez_compressed(cache, time_ns=time_ns, data=data,
                       inj_nodes=np.array(inj_nodes))
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data, inj_nodes


def filter_bias(time_ns, data, omega_mhz):
    """Resta media móvil de período Ω para extraer sólo el pulso."""
    if omega_mhz == 0:
        return data
    T_period_ns = 1000 / omega_mhz
    dt = (time_ns[1] - time_ns[0])
    win = max(int(T_period_ns / dt), 5)
    kernel = np.ones(win) / win
    out = {}
    for n, v in data.items():
        out[n] = v - np.convolve(v, kernel, mode="same")
    return out


def penrose_metrics(time_ns, data, inj_nodes, omega_mhz, inj_offset,
                    t_active=(40, 160)):
    """Calcula E_in, E_out, asimetría CCW vs CW."""
    data_f = filter_bias(time_ns, data, omega_mhz)
    mask = (time_ns >= t_active[0]) & (time_ns <= t_active[1])
    dt = (time_ns[1] - time_ns[0]) * 1e-9
    # Energía en inyectores
    E_in = 0
    for n in inj_nodes:
        v = data_f[n][mask]
        E_in += np.sum(v ** 2) * dt
    # Energía en recepción opuesta
    recv = [(inj_offset + 3 + k) % 6 for k in range(3)]
    recv_nodes = [OUTER[r] for r in recv]
    E_out_total = 0
    for n in recv_nodes:
        v = data_f[n][mask]
        E_out_total += np.sum(v ** 2) * dt
    # Asimetría CCW vs CW: vértices a +60° vs -60° del eje inyector
    n_ccw = OUTER[(inj_offset + 1) % 6]
    n_cw  = OUTER[(inj_offset - 1) % 6]
    E_ccw = np.sum(data_f[n_ccw][mask] ** 2) * dt
    E_cw  = np.sum(data_f[n_cw][mask] ** 2) * dt
    asym = (E_ccw - E_cw) / (E_ccw + E_cw + 1e-12)
    gain = E_out_total / (E_in + 1e-12)
    return {"E_in": E_in, "E_out": E_out_total, "gain": gain,
            "E_ccw": E_ccw, "E_cw": E_cw, "asym": asym}


# ============================================================
print("=" * 70)
print("M3 — Diagrama de fases Penrose: barrido (Ω, ω_pulso, dV, ángulo)")
print("=" * 70)

# SWEEP 1: (Omega, dt_phase) con dV fijo = 3.0V y inj fijo = 0
print("\n--- SWEEP 1: eficiencia vs (Ω_metric, dt_phase) ---")
DV_FIXED = 3.0
INJ_FIXED = 0
grid_gain = np.zeros((len(OMEGAS_MHZ), len(DT_PHASES_NS)))
grid_asym = np.zeros_like(grid_gain)
for i, om in enumerate(OMEGAS_MHZ):
    for j, dt_p in enumerate(DT_PHASES_NS):
        label = f"S1_om{om}_dt{dt_p}"
        print(f"  Ω={om}MHz, dt={dt_p}ns...", end=" ", flush=True)
        t, d, inj = run(label, om, DV_FIXED, dt_p, inj_offset=INJ_FIXED)
        if d is None:
            print("ERROR")
            grid_gain[i, j] = np.nan
            grid_asym[i, j] = np.nan
            continue
        m = penrose_metrics(t, d, inj, om, INJ_FIXED)
        grid_gain[i, j] = m["gain"]
        grid_asym[i, j] = m["asym"] * 100
        print(f"gain={m['gain']:.2f}, asym={m['asym']*100:+.1f}%")

# SWEEP 2: (dV_outer, inj_offset) con Ω fijo = 25 y dt = 6.67ns
print("\n--- SWEEP 2: eficiencia vs (dV_outer, ángulo) ---")
OM_FIXED = 25
DT_FIXED = 7   # ns
grid2_gain = np.zeros((len(DV_OUTERS), len(INJ_VERTEX_LOCAL)))
grid2_asym = np.zeros_like(grid2_gain)
for i, dv in enumerate(DV_OUTERS):
    for j, inj in enumerate(INJ_VERTEX_LOCAL):
        label = f"S2_dv{dv:g}_inj{inj}".replace(".", "p")
        print(f"  dV={dv}V, inj=#{inj}...", end=" ", flush=True)
        t, d, inj_nodes = run(label, OM_FIXED, dv, DT_FIXED,
                              inj_offset=inj)
        if d is None:
            print("ERROR")
            grid2_gain[i, j] = np.nan
            grid2_asym[i, j] = np.nan
            continue
        m = penrose_metrics(t, d, inj_nodes, OM_FIXED, inj)
        grid2_gain[i, j] = m["gain"]
        grid2_asym[i, j] = m["asym"] * 100
        print(f"gain={m['gain']:.2f}, asym={m['asym']*100:+.1f}%")


# ============================================================
# Figura: 4 paneles
# ============================================================
fig = plt.figure(figsize=(15, 10))
fig.suptitle("M3 — Diagrama de fases Penrose (cluster 2D, bias rotante)\n"
             f"SWEEP 1: dV={DV_FIXED}V, inj=#0. SWEEP 2: Ω={OM_FIXED}MHz, dt={DT_FIXED}ns",
             fontsize=10)

# (1) Heatmap ganancia vs (Ω, dt_phase)
ax = fig.add_subplot(2, 2, 1)
im = ax.imshow(grid_gain, aspect="auto", cmap="plasma", origin="lower",
               extent=[DT_PHASES_NS[0]-0.5, DT_PHASES_NS[-1]+0.5,
                       OMEGAS_MHZ[0]-2.5, OMEGAS_MHZ[-1]+2.5])
plt.colorbar(im, ax=ax, label="E_out / E_in")
ax.set_xlabel("dt_phase (ns) → ω_pulso (MHz)")
ax.set_ylabel("Ω_metric (MHz)")
ax.set_title("Ganancia E_out/E_in vs (Ω_metric, ω_pulso)\n"
             "(resonancia esperada en ω_pulso ≈ Ω)")
ax.set_xticks(DT_PHASES_NS)
ax.set_yticks(OMEGAS_MHZ)
# Anotar cada celda
for i, om in enumerate(OMEGAS_MHZ):
    for j, dt_p in enumerate(DT_PHASES_NS):
        if not np.isnan(grid_gain[i, j]):
            ax.text(dt_p, om, f"{grid_gain[i,j]:.1f}",
                    ha="center", va="center", color="w", fontsize=8)

# (2) Heatmap asimetría
ax = fig.add_subplot(2, 2, 2)
im = ax.imshow(grid_asym, aspect="auto", cmap="RdBu_r", origin="lower",
               extent=[DT_PHASES_NS[0]-0.5, DT_PHASES_NS[-1]+0.5,
                       OMEGAS_MHZ[0]-2.5, OMEGAS_MHZ[-1]+2.5],
               vmin=-30, vmax=30)
plt.colorbar(im, ax=ax, label="Asimetría CCW-CW (%)")
ax.set_xlabel("dt_phase (ns)")
ax.set_ylabel("Ω_metric (MHz)")
ax.set_title("Asimetría direccional CCW vs CW (%)\n"
             "(firma Penrose-específica: positiva = pico co-rotante)")
ax.set_xticks(DT_PHASES_NS)
ax.set_yticks(OMEGAS_MHZ)
for i in range(len(OMEGAS_MHZ)):
    for j in range(len(DT_PHASES_NS)):
        if not np.isnan(grid_asym[i, j]):
            ax.text(DT_PHASES_NS[j], OMEGAS_MHZ[i],
                    f"{grid_asym[i,j]:+.0f}",
                    ha="center", va="center", color="k", fontsize=8)

# (3) Heatmap SWEEP 2 ganancia
ax = fig.add_subplot(2, 2, 3)
im = ax.imshow(grid2_gain, aspect="auto", cmap="plasma", origin="lower",
               extent=[INJ_VERTEX_LOCAL[0]-0.5, INJ_VERTEX_LOCAL[-1]+0.5,
                       DV_OUTERS[0]-0.5, DV_OUTERS[-1]+0.5])
plt.colorbar(im, ax=ax, label="E_out / E_in")
ax.set_xlabel("Vértice inyector outer (0..3)")
ax.set_ylabel("dV_outer (V) = amplitud ergosfera")
ax.set_title("Ganancia vs (área ergosférica, ángulo de inyección)")
ax.set_xticks(INJ_VERTEX_LOCAL)
ax.set_yticks(DV_OUTERS)

# (4) Curvas integradas
ax = fig.add_subplot(2, 2, 4)
# Asimetría máxima vs Ω
asym_max_per_omega = np.nanmax(np.abs(grid_asym), axis=1)
ax.plot(OMEGAS_MHZ, asym_max_per_omega, "o-", color="crimson", lw=2,
        ms=10, label="Max |asim| vs Ω")
ax.set_xlabel("Ω_metric (MHz)")
ax.set_ylabel("|Asimetría| max (%)", color="crimson")
ax.tick_params(axis="y", labelcolor="crimson")
ax2 = ax.twinx()
gain_max_per_omega = np.nanmax(grid_gain, axis=1)
ax2.plot(OMEGAS_MHZ, gain_max_per_omega, "s-", color="royalblue", lw=2,
         ms=10, label="Max ganancia vs Ω")
ax2.set_ylabel("Max ganancia", color="royalblue")
ax2.tick_params(axis="y", labelcolor="royalblue")
ax.set_title("Cortes de máximos: identificar régimen óptimo Penrose")
ax.grid(alpha=0.3)
ax.axhline(20.7, color="green", ls="--", alpha=0.5,
           label="Limite teórico Kerr 20.7%")
ax.legend(loc="upper left", fontsize=8)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M3_penrose_phase_diagram.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()

print()
print("Resumen M3:")
print(f"  Ganancia max global (SWEEP 1): {np.nanmax(grid_gain):.2f}×")
print(f"  Asimetría max global (SWEEP 1): {np.nanmax(np.abs(grid_asym)):.1f}%")
print(f"  Ganancia max global (SWEEP 2): {np.nanmax(grid2_gain):.2f}×")
print()
print("Interpretación:")
print("  - El pico de ganancia debe situarse en ω_pulso ≈ Ω_metric (resonancia)")
print("  - La asimetría es la firma Penrose-específica (≠ paramétrica pura)")
print("  - Comparar con Torres 2017 BEC: distinto sustrato, mismo fenómeno")
print()
print("⚠️  HW: requiere DDS dedicada. Validado sólo por simulación.")
