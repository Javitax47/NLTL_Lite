"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento B3 — White Hole 1D
============================================================

Sim B3: White Hole 1D — inverso temporal del Black Hole
En el BH (B2): la sonda viaja DENTRO del soliton y queda atrapada (retardada).
En el WH (B3): la sonda viaja DELANTE del soliton y el soliton la alcanza,
               creando la situacion inversa: la sonda es EMPUJADA hacia adelante.

Asimetria temporal: el retardo del BH vs el adelanto del WH confirman
la rotura de simetria temporal (signature del horizonte causal).
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

PROJECT_ROOT = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..")
)
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH

SIM_DIR  = os.path.join(PROJECT_ROOT, "sims", "03_horizon")
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
os.makedirs(SIM_DIR,  exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

models_path = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

N       = 30
C0G     = "47p"
V_BIAS  = 6.0
V_SOL   = 5.0
V_SONDA = 0.1
F_SONDA = 20e6
d_m     = 4.5e-3
L_H     = 330e-9

T_RISE_SOL  = "30n"
T_FALL_SOL  = "30n"
T_WIDTH_SOL = "100n"

T_SIM   = "1500n"
T_STEP  = "0.5n"

NODOS = [0, 5, 10, 15, 20, 25, 30]

def gen_netlist(N, c0g, v_bias, v_sol, v_sonda, f_sonda,
                t_delay_sol_ns, t_delay_sonda_ns,
                models_path, modo="BH"):
    """
    modo='BH': sonda inyectada justo despues del soliton (dentro)
    modo='WH': sonda inyectada justo antes del soliton (delante)
    modo='ref': solo sonda, sin soliton
    """
    lines = [
        f"* Sim B3: {modo}",
        f".lib {models_path}",
        f"V_bias  Vk  0  DC {v_bias}",
        "",
    ]

    if modo in ("BH", "WH"):
        # Soliton desde n0 hacia la derecha
        t_sol = f"{t_delay_sol_ns}n"
        lines += [
            f"* Soliton",
            f"V_sol   src_s  0  PULSE(0 {v_sol} {t_sol} {T_RISE_SOL}"
            f" {T_FALL_SOL} {T_WIDTH_SOL} 10u)",
            f"V_sonda src_p  src_s  SIN(0 {v_sonda} {f_sonda:.0f}"
            f" {t_delay_sonda_ns}n)",
            "R_in    src_p  n0  50",
        ]
    else:
        # Solo sonda
        lines += [
            f"V_sonda  src_p  0  SIN(0 {v_sonda} {f_sonda:.0f}"
            f" {t_delay_sonda_ns}n)",
            "R_in  src_p  n0  50",
        ]

    lines += [f"R_term  n{N}  0  50", ""]

    for i in range(1, N + 1):
        prev, curr = f"n{i-1}", f"n{i}"
        lines += [
            f"L{i} {prev} ti{i} 330n",
            f"R{i} ti{i} {curr} 0.8",
            f"Cp{i} {prev} {curr} 0.28p",
            f"Ccog{i} {curr} 0 {c0g}",
            f"Xbb{i} {curr} nc{i} Vk BB814",
            f"Rnc{i} nc{i} 0 1Meg",
        ]

    save_str = " ".join([f"V(n{n})" for n in NODOS])
    lines += ["", f".save {save_str}", f".tran {T_STEP} {T_SIM}", ".end"]
    return "\n".join(lines)


def run_sim(label, netlist, sim_dir):
    net = os.path.join(sim_dir, f"_tmp_{label}.cir")
    raw = os.path.join(sim_dir, f"_tmp_{label}.raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run(
        [LTSPICE_PATH, "-b", "-Run", net],
        capture_output=True, text=True, timeout=600
    )
    if res.returncode != 0 or not os.path.exists(raw):
        return None, None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    
    t_max = float(T_SIM.replace("n", ""))
    t_step = float(T_STEP.replace("n", ""))
    t = np.arange(0, t_max + t_step/2, t_step)
    
    d = {}
    for n in NODOS:
        try:
            v_raw = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            d[n] = np.interp(t, t_raw, v_raw)
        except Exception:
            pass
    for ext in [".cir", ".raw", ".log", ".op.raw"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return t, d


print("=" * 60)
print("Sim B3 - White Hole: asimetria temporal BH vs WH")
print(f"Soliton {V_SOL}V | Sonda {V_SONDA}V @ {F_SONDA/1e6:.0f} MHz | C0G={C0G}")
print("=" * 60)

# Configuracion temporal
T_SOL_NS    = 50    # soliton empieza en t=50 ns

# BH: sonda DENTRO del soliton (10ns despues del soliton = dentro del cuerpo)
T_SONDA_BH  = T_SOL_NS + 10  # ns — sonda justo dentro

# WH: sonda DELANTE del soliton (10ns antes → sonda esta adelante cuando el soliton llega)
# La sonda viaja a ~1024 km/s, el soliton a ~1001 km/s
# Para que la sonda este 5 celdas por delante del soliton cuando se "encuentren":
# Inyectar sonda 10 ns ANTES del soliton
T_SONDA_WH  = T_SOL_NS - 10  # ns

# REF: solo sonda
T_SONDA_REF = T_SOL_NS

# Soliton solo (para sustraccion)
print("Run A (solo soliton)...", end=" ", flush=True)
tA, dA = run_sim("B3_A", gen_netlist(
    N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
    T_SOL_NS, T_SONDA_REF, models_path, modo="BH"), SIM_DIR)
print("OK" if dA else "ERROR")

# Referencia: solo sonda
print("Run REF (solo sonda)...", end=" ", flush=True)
tR, dR = run_sim("B3_R", gen_netlist(
    N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
    T_SOL_NS, T_SONDA_REF, models_path, modo="ref"), SIM_DIR)
print("OK" if dR else "ERROR")

# BH: sonda dentro del soliton
print("Run BH (sonda dentro)...", end=" ", flush=True)
tBH, dBH = run_sim("B3_BH", gen_netlist(
    N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
    T_SOL_NS, T_SONDA_BH, models_path, modo="BH"), SIM_DIR)
print("OK" if dBH else "ERROR")

# WH: sonda delante del soliton
print("Run WH (sonda delante)...", end=" ", flush=True)
tWH, dWH = run_sim("B3_WH", gen_netlist(
    N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
    T_SOL_NS, T_SONDA_WH, models_path, modo="WH"), SIM_DIR)
print("OK" if dWH else "ERROR")

# Extraer sonda pura
def sonda_pura(d_total, d_sol, nodos):
    if not d_total or not d_sol:
        return {}
    return {n: d_total[n] - d_sol[n]
            for n in nodos if n in d_total and n in d_sol}

sp_BH  = sonda_pura(dBH, dA, NODOS)
sp_WH  = sonda_pura(dWH, dA, NODOS)

# Medir retardos en nodo 30
def medir_retardo(time_ns, v_ref, v_test, t_ini, t_fin):
    """Retardo = diferencia en tiempo del primer pico principal."""
    mask = (time_ns >= t_ini) & (time_ns <= t_fin)
    t_w  = time_ns[mask]
    if not np.any(mask) or len(t_w) == 0:
        return float("nan"), float("nan"), float("nan")

    v_r  = v_ref[mask]
    v_t  = v_test[mask]

    # Encontrar primer pico local de la envolvente (pico principal de la sonda)
    from scipy.signal import hilbert
    env_r  = np.abs(hilbert(v_r))
    env_t  = np.abs(hilbert(v_t))

    idx_r  = np.argmax(env_r)
    idx_t  = np.argmax(env_t)

    t_r  = float(t_w[idx_r])
    t_t  = float(t_w[idx_t])
    return t_r, t_t, t_t - t_r


print()
print("  Analisis de retardo en nodo 30 (envolvente, ventana 100-500 ns):")
print()

if tR is not None and sp_BH and sp_WH and 30 in dR and 30 in sp_BH and 30 in sp_WH:
    t_ref_n30, t_BH_n30, dt_BH = medir_retardo(
        tR, dR[30], sp_BH[30], 100, 500)
    t_ref_n30, t_WH_n30, dt_WH = medir_retardo(
        tR, dR[30], sp_WH[30], 100, 500)

    print(f"  Sonda libre (ref):    t_pico @ n30 = {t_ref_n30:.1f} ns")
    print(f"  Sonda BH (dentro):    t_pico @ n30 = {t_BH_n30:.1f} ns")
    print(f"  Sonda WH (delante):   t_pico @ n30 = {t_WH_n30:.1f} ns")
    print()
    print(f"  Retardo BH (atrapamiento):   dt_BH = {dt_BH:+.1f} ns")
    print(f"  Retardo WH (adelantamiento): dt_WH = {dt_WH:+.1f} ns")
    print()
    print(f"  Asimetria temporal: dt_BH - dt_WH = {dt_BH - dt_WH:+.1f} ns")
    print()

    if dt_BH > 5 and dt_WH < -5:
        print("  -> ASIMETRIA TEMPORAL CONFIRMADA:")
        print("    BH: sonda retardada (atrapada dentro del soliton)")
        print("    WH: sonda adelantada (empujada por el frente del soliton)")
        print("    Esta asimetria es la signatura de la estructura causal del horizonte OK")
    elif dt_BH > 5:
        print("  -> BH confirmado, WH debil - aumentar diferencia temporal de inyeccion")
    else:
        print("  -> Ajustar tiempos de inyeccion")

# ── Graficas ──────────────────────────────────────────────────
colores_n = {0:"k", 5:"#e41a1c", 10:"#ff7f00",
             15:"#4daf4a", 20:"#377eb8", 25:"#984ea3", 30:"#a65628"}

fig, axes = plt.subplots(2, 2, figsize=(15, 10))
fig.suptitle(
    "Sim B3 — White Hole: Asimetría temporal BH vs WH\n"
    f"Soliton {V_SOL}V | Sonda {V_SONDA}V@{F_SONDA/1e6:.0f}MHz | C0G={C0G}",
    fontsize=12)

# Graf 1: Waterfall BH (sonda dentro del soliton)
ax = axes[0][0]
if sp_BH:
    off = V_SONDA * 4
    for i, n in enumerate(sorted(sp_BH.keys())):
        if sp_BH[n] is not None:
            ax.plot(tR if tR is not None else np.zeros(1),
                    sp_BH[n] + i * off,
                    color=colores_n.get(n, "gray"), lw=1.5, label=f"n{n}")
ax.set_title("Sonda BH (dentro del soliton)\n← retardada respecto a libre")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("V + offset")
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)
ax.set_xlim([50, 500])

# Graf 2: Waterfall WH (sonda delante del soliton)
ax = axes[0][1]
if sp_WH:
    off = V_SONDA * 4
    for i, n in enumerate(sorted(sp_WH.keys())):
        if sp_WH[n] is not None:
            ax.plot(tR if tR is not None else np.zeros(1),
                    sp_WH[n] + i * off,
                    color=colores_n.get(n, "gray"), lw=1.5, label=f"n{n}")
ax.set_title("Sonda WH (delante del soliton)\n← adelantada respecto a libre")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("V + offset")
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)
ax.set_xlim([50, 500])

# Graf 3: Comparacion BH vs WH vs libre en nodo 30
ax = axes[1][0]
t_plot = tR if tR is not None else np.zeros(1)
if dR and 30 in dR:
    ax.plot(t_plot, dR[30], "g-", lw=2, alpha=0.8, label="Libre (ref)")
if sp_BH and 30 in sp_BH:
    ax.plot(t_plot, sp_BH[30], "b-", lw=2, label="BH (dentro)")
if sp_WH and 30 in sp_WH:
    ax.plot(t_plot, sp_WH[30], "r-", lw=2, label="WH (delante)")

ax.set_title("Sonda en nodo 30\n(BH retarda, WH adelanta)")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("Tension (V)")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim([100, 500])
ax.set_ylim([-V_SONDA * 2, V_SONDA * 2])

# Graf 4: Diagrama de la asimetria temporal
ax = axes[1][1]
ax.set_facecolor("#f8f8f8")

# Ilustracion esquematica del BH y WH
t_sketch = np.linspace(0, 300, 1000)
# Soliton
sol_x = 150
sol_w = 60
sol_shape = np.exp(-((t_sketch - sol_x) / sol_w) ** 2) * V_SOL

# Sonda libre (velocidad constante)
f_khz = F_SONDA / 1e3
sonda_lib = V_SONDA * np.sin(2 * np.pi * (t_sketch - 50) / 50) * \
            np.exp(-((t_sketch - 150) / 80) ** 2)
sonda_BH  = V_SONDA * np.sin(2 * np.pi * (t_sketch - 50 - 30) / 55) * \
            np.exp(-((t_sketch - 180) / 80) ** 2)  # retardada, frec menor
sonda_WH  = V_SONDA * np.sin(2 * np.pi * (t_sketch - 50 + 15) / 47) * \
            np.exp(-((t_sketch - 135) / 80) ** 2)  # adelantada, frec mayor

ax.fill_between(t_sketch, 0, sol_shape, alpha=0.2, color="orange",
                label="Soliton (perfil)")
ax.plot(t_sketch, sol_shape, "orange", lw=1.5)
ax.plot(t_sketch, sonda_lib + 0.15, "g-", lw=2, label="Sonda libre (ref)")
ax.plot(t_sketch, sonda_BH - 0.15, "b-", lw=2, label="Sonda BH (retardada)")
ax.plot(t_sketch, sonda_WH - 0.45, "r-", lw=2, label="Sonda WH (adelantada)")

ax.axvline(sol_x - sol_w, color="blue", ls="--", alpha=0.4, lw=1)
ax.axvline(sol_x + sol_w, color="red",  ls="--", alpha=0.4, lw=1)
ax.text(sol_x - sol_w, V_SOL * 0.3, "WH\nhorizonte", ha="center",
        fontsize=8, color="red")
ax.text(sol_x + sol_w, V_SOL * 0.3, "BH\nhorizonte", ha="center",
        fontsize=8, color="blue")

ax.set_title("Esquema de asimetria temporal\n(BH atrapa, WH empuja)")
ax.set_xlabel("Tiempo (u.a.)")
ax.set_ylabel("Tension (V)")
ax.legend(fontsize=8, loc="upper right")
ax.grid(True, alpha=0.2)
ax.set_xlim([0, 300])

plt.tight_layout()
ruta = os.path.join(DATA_DIR, "B3_whitehole.png")
plt.savefig(ruta, dpi=150, bbox_inches="tight")
print(f"\nGrafica guardada: {ruta}")
plt.show()
