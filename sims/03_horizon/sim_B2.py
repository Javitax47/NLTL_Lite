"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento B2 — Horizonte BH 1D
============================================================

Sim B2 CORREGIDO: Horizonte cinematico 1D
La sonda viaja en la MISMA direccion que el soliton.
El horizonte se observa como un retardo de la sonda cuando viaja dentro del soliton.

3 ejecuciones:
  Run A: solo soliton
  Run B: solo sonda (referencia lineal)
  Run C: soliton + sonda (co-propagantes)

Signatura del horizonte: la sonda en Run C llega a n30 con retardo vs Run B.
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

# Parametros
N       = 30
C0G     = "47p"
V_BIAS  = 6.0
V_SOL   = 5.0    # amplitud soliton
V_SONDA = 0.1    # amplitud sonda (lineal, < 0.1*V_SOL)
F_SONDA = 20e6   # Hz - frecuencia sonda (lambda < ancho soliton)
d_m     = 4.5e-3
L_H     = 330e-9

# Pulso soliton
T_RISE_SOL  = "30n"
T_FALL_SOL  = "30n"
T_WIDTH_SOL = "100n"
T_DELAY_SOL = "50n"   # inicia el soliton

# La sonda inicia 10ns DESPUES del soliton (para quedar dentro del cuerpo)
T_DELAY_SONDA_C = 60   # ns — sonda en Run C (dentro del soliton)
T_DELAY_SONDA_B = 60   # ns — sonda en Run B (sin soliton, misma referencia)

T_SIM   = "1500n"
T_STEP  = "0.5n"   # paso fino para capturar diferencias de 24 ns

NODOS = [0, 5, 10, 15, 20, 25, 30]

def gen_netlist(N, c0g, v_bias, v_sol_amp, v_sonda_amp, f_sonda,
                t_delay_sol_ns, t_rise_sol, t_fall_sol, t_width_sol,
                t_delay_sonda_ns, models_path,
                incluir_soliton=True, incluir_sonda=True):
    """
    Genera el netlist para las 3 ejecuciones.
    """
    t_delay_sol_str   = f"{t_delay_sol_ns}n"
    t_delay_sonda_str = f"{t_delay_sonda_ns}n"

    lineas = [
        f"* Sim B2 corr: horizonte co-propagante",
        f"* Soliton={'SI' if incluir_soliton else 'NO'}, "
        f"Sonda={'SI' if incluir_sonda else 'NO'}",
        f".lib {models_path}",
        "",
        "* ── Inyeccion en n0 (izquierda) ────────────────────────",
    ]

    if incluir_soliton and incluir_sonda:
        # Run C: ambos — dos fuentes en serie
        lineas += [
            "* Fuente combinada: soliton + sonda en serie",
            f"V_sol    src_s  0     PULSE(0 {v_sol_amp} {t_delay_sol_str}"
            f" {t_rise_sol} {t_fall_sol} {t_width_sol} 10u)",
            f"V_sonda  src_p  src_s SIN(0 {v_sonda_amp} {f_sonda:.0f}"
            f" {t_delay_sonda_str})",
            "R_in  src_p  n0  50",
        ]
    elif incluir_soliton:
        # Run A: solo soliton
        lineas += [
            f"V_sol  src_s  0  PULSE(0 {v_sol_amp} {t_delay_sol_str}"
            f" {t_rise_sol} {t_fall_sol} {t_width_sol} 10u)",
            "R_in  src_s  n0  50",
        ]
    else:
        # Run B: solo sonda
        lineas += [
            f"V_sonda  src_p  0  SIN(0 {v_sonda_amp} {f_sonda:.0f}"
            f" {t_delay_sonda_str})",
            "R_in  src_p  n0  50",
        ]

    lineas += [
        "",
        "* Terminacion derecha",
        f"R_term  n{N}  0  50",
        "",
        f"V_bias  Vk  0  DC {v_bias}",
        "",
    ]

    for i in range(1, N + 1):
        prev, curr = f"n{i-1}", f"n{i}"
        lineas += [
            f"L{i}  {prev}  ti{i}  330n",
            f"R{i}  ti{i}  {curr}  0.8",
            f"Cp{i} {prev}  {curr}  0.28p",
            f"Ccog{i} {curr}  0  {c0g}",
            f"Xbb{i}  {curr}  nc{i}  Vk  BB814",
            f"Rnc{i}  nc{i}  0  1Meg",
        ]

    save_str = " ".join([f"V(n{n})" for n in NODOS])
    lineas += [
        "",
        f".save {save_str}",
        f".tran {T_STEP} {T_SIM}",
        ".end",
    ]
    return "\n".join(lineas)


def run_sim(nombre, netlist_str, sim_dir):
    net = os.path.join(sim_dir, f"_tmp_{nombre}.cir")
    raw = os.path.join(sim_dir, f"_tmp_{nombre}.raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist_str)
    res = subprocess.run(
        [LTSPICE_PATH, "-b", "-Run", net],
        capture_output=True, text=True, timeout=600
    )
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  ERROR {nombre}: {res.stderr[:80]}")
        return None, None
    r = RawRead(raw)
    time_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    
    t_max = float(T_SIM.replace("n", ""))
    t_step = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, t_max + t_step/2, t_step)
    
    datos = {}
    for n in NODOS:
        try:
            v_raw = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            datos[n] = np.interp(time_ns, time_raw, v_raw)
        except Exception:
            pass
    for ext in [".cir", ".raw", ".log", ".op.raw"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, datos


print("=" * 65)
print("Sim B2 CORREGIDO - Horizonte co-propagante (sonda en mismo sentido)")
print(f"Soliton {V_SOL}V + Sonda {V_SONDA}V @ {F_SONDA/1e6:.0f} MHz | C0G={C0G}")
print("=" * 65)

# Run A: solo soliton
print("\nRun A: solo soliton...", end=" ", flush=True)
netA = gen_netlist(N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
                   50, T_RISE_SOL, T_FALL_SOL, T_WIDTH_SOL,
                   T_DELAY_SONDA_B, models_path,
                   incluir_soliton=True, incluir_sonda=False)
time_ns, datA = run_sim("runA", netA, SIM_DIR)
print("OK" if datA else "ERROR")

# Run B: solo sonda (referencia lineal)
print("Run B: solo sonda (referencia)...", end=" ", flush=True)
netB = gen_netlist(N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
                   50, T_RISE_SOL, T_FALL_SOL, T_WIDTH_SOL,
                   T_DELAY_SONDA_B, models_path,
                   incluir_soliton=False, incluir_sonda=True)
_, datB = run_sim("runB", netB, SIM_DIR)
print("OK" if datB else "ERROR")

# Run C: soliton + sonda co-propagantes
print("Run C: soliton + sonda...", end=" ", flush=True)
netC = gen_netlist(N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA,
                   50, T_RISE_SOL, T_FALL_SOL, T_WIDTH_SOL,
                   T_DELAY_SONDA_C, models_path,
                   incluir_soliton=True, incluir_sonda=True)
_, datC = run_sim("runC", netC, SIM_DIR)
print("OK" if datC else "ERROR")

# ── Extraer la sonda pura de Run C: V_sonda_C = V_C - V_A ────
if datA and datC:
    dat_sonda_pura = {}
    for n in NODOS:
        if n in datA and n in datC:
            dat_sonda_pura[n] = datC[n] - datA[n]
else:
    dat_sonda_pura = {}

# ── Medir retardo de la sonda en n30 ─────────────────────────
print()
if datB and dat_sonda_pura and 30 in datB and 30 in dat_sonda_pura:
    # Filtrar ventana relevante: 50ns a 400ns
    mask = (time_ns >= 50) & (time_ns <= 400)
    t_win  = time_ns[mask]
    vB_n30 = datB[30][mask]
    vC_n30 = dat_sonda_pura[30][mask]

    # Encontrar el pico principal de la sonda en cada run
    def t_pico(t, v):
        idx = np.argmax(np.abs(v))
        return float(t[idx])

    t_pico_B = t_pico(t_win, vB_n30)
    t_pico_C = t_pico(t_win, vC_n30)
    retardo   = t_pico_C - t_pico_B

    # Velocidad efectiva de la sonda en cada caso
    dist_mm = N * d_m * 1e3  # mm
    T_inyeccion = T_DELAY_SONDA_B  # ns
    v_B = dist_mm / (t_pico_B - T_inyeccion) * 1e3  # km/s (dist_mm/ns * 1e6 = m/s...)

    # dist_mm en mm, t en ns → v = dist_mm×10^-3 / t×10^-9 = dist_mm/t × 10^6 m/s
    v_B_kms = (dist_mm * 1e-3) / ((t_pico_B - T_inyeccion) * 1e-9) / 1e3
    v_C_kms = (dist_mm * 1e-3) / ((t_pico_C - T_inyeccion) * 1e-9) / 1e3

    # Velocidades teoricas
    CJO_v, VJ_v, M_v = 56e-12, 2.0, 1.14
    C0G_F = 47e-12
    C_bb814_0V = CJO_v / (1.0 + V_BIAS / VJ_v) ** M_v
    C_bb814_5V = CJO_v / (1.0 + (V_BIAS - V_SOL) / VJ_v) ** M_v
    v_teorica_libre   = d_m / np.sqrt(L_H * (C0G_F + C_bb814_0V)) / 1e3
    v_teorica_interna = d_m / np.sqrt(L_H * (C0G_F + C_bb814_5V)) / 1e3

    print("  RESULTADOS DEL HORIZONTE:")
    print(f"  {'':30s}  {'Medida':>12}  {'Teorica':>10}")
    print("  " + "-" * 58)
    print(f"  {'v_sonda sin soliton (Run B)':30s}  "
          f"{v_B_kms:>10.0f}km/s  {v_teorica_libre:>8.0f}km/s")
    print(f"  {'v_sonda con soliton (Run C)':30s}  "
          f"{v_C_kms:>10.0f}km/s  {v_teorica_interna:>8.0f}km/s")
    print(f"  {'Retardo medido':30s}  {retardo:>+10.1f} ns")

    retardo_teorico = ((dist_mm*1e-3)/v_teorica_interna/1e3 -
                       (dist_mm*1e-3)/v_teorica_libre/1e3) * 1e9
    print(f"  {'Retardo teorico':30s}  {retardo_teorico:>+10.1f} ns")
    print()

    if retardo > 5:
        print("  -> HORIZONTE CONFIRMADO: la sonda se retarda dentro del soliton")
        print(f"    Retardo = {retardo:.1f} ns (signatura del 'atrapamiento')")
    elif retardo > 1:
        print("  -> Retardo debil detectado (horizonte parcial)")
    else:
        print("  -> Retardo no detectable - revisar parametros")

# ── Graficas ──────────────────────────────────────────────────
fig, axes = plt.subplots(2, 2, figsize=(15, 10))
fig.suptitle("Sim B2 CORREGIDO — Horizonte co-propagante\n"
             f"Soliton {V_SOL}V + Sonda {V_SONDA}V@{F_SONDA/1e6:.0f}MHz "
             f"| C0G={C0G} | V_bias={V_BIAS}V | N={N} celdas",
             fontsize=11)

colores_n = {0:"k", 5:"#e41a1c", 10:"#ff7f00",
             15:"#4daf4a", 20:"#377eb8", 25:"#984ea3", 30:"#a65628"}

# Graf 1: Waterfall Run C (soliton + sonda)
ax = axes[0][0]
if datC:
    off = V_SOL * 0.4
    for i, n in enumerate(NODOS):
        if n in datC:
            ax.plot(time_ns, datC[n] + i*off,
                    color=colores_n[n], lw=1.2, label=f"n{n}")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("V + offset")
ax.set_title("Run C: soliton + sonda co-propagantes\n(sonda visible sobre el soliton)")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim([0, 600])

# Graf 2: Sonda pura extraida (Run C - Run A) vs Run B
ax = axes[0][1]
if datB and dat_sonda_pura:
    for n in [0, 10, 20, 30]:
        if n in dat_sonda_pura and n in datB:
            # Normalizar para comparar formas
            vC = dat_sonda_pura[n]
            vB = datB[n]
            Anorm = max(np.max(np.abs(vC)), np.max(np.abs(vB)), 1e-10)
            ax.plot(time_ns, vC/Anorm + n/N*2,
                    color=colores_n[n], lw=1.5, ls="-",  label=f"n{n}: c/sol")
            ax.plot(time_ns, vB/Anorm + n/N*2,
                    color=colores_n[n], lw=1.5, ls="--", alpha=0.6, label=f"n{n}: libre")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("Sonda normalizada + offset")
ax.set_title("Sonda pura: C/soliton (solido) vs libre (--)\nRetardo = desplazamiento horizontal")
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)
ax.set_xlim([50, 400])

# Graf 3: Sonda en n30 — comparacion directa
ax = axes[1][0]
if datB and dat_sonda_pura and 30 in datB and 30 in dat_sonda_pura:
    ax.plot(time_ns, dat_sonda_pura[30], "b-", lw=2,
            label="Run C − A (sonda dentro soliton)")
    ax.plot(time_ns, datB[30], "r--", lw=2,
            label="Run B (sonda libre)")
    if retardo != 0:
        ax.annotate(f"Δt = {retardo:.1f} ns",
                    xy=(t_pico_C, 0),
                    xytext=(t_pico_C + 20, V_SONDA * 0.5),
                    arrowprops=dict(arrowstyle="->"),
                    fontsize=9, color="blue")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("Tension (V)")
ax.set_title("Sonda en nodo 30 (salida de la linea)\nRetardo = signatura del horizonte")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim([50, 400])
ax.set_ylim([-V_SONDA*1.5, V_SONDA*1.5])

# Graf 4: Velocidad de la sonda vs posicion dentro del soliton
ax = axes[1][1]
v_amp_arr  = np.linspace(0, V_SOL, 200)
CJO_v, VJ_v, M_v = 56e-12, 2.0, 1.14
C0G_F = 47e-12
C_bb_arr   = CJO_v / (1 + np.maximum(V_BIAS - v_amp_arr, 0.01) / VJ_v) ** M_v
C_tot_arr  = C0G_F + C_bb_arr
v_arr_kms  = (d_m / np.sqrt(L_H * C_tot_arr)) / 1e3

ax.plot(v_amp_arr, v_arr_kms, "b-", lw=2.5, label="v_sonda vs amplitud local")
v_sol_medida = 1001  # km/s (de B1b)
ax.axhline(v_sol_medida, color="green", lw=2,
           label=f"V_soliton = {v_sol_medida} km/s")
ax.fill_between(v_amp_arr, v_arr_kms, v_sol_medida,
                where=(v_arr_kms < v_sol_medida),
                alpha=0.25, color="red", label="Zona BH: v_sonda < V_sol")
ax.fill_between(v_amp_arr, v_arr_kms, v_sol_medida,
                where=(v_arr_kms > v_sol_medida),
                alpha=0.1, color="blue", label="Zona libre: v_sonda > V_sol")

# Marcar el punto de cruce (horizonte)
idx_hz = np.argmin(np.abs(v_arr_kms - v_sol_medida))
v_hz   = float(v_amp_arr[idx_hz])
ax.axvline(v_hz, color="red", ls="--", alpha=0.7,
           label=f"Horizonte @ V_amp = {v_hz:.1f}V")
ax.set_xlabel("Amplitud local del soliton (V)")
ax.set_ylabel("v_sonda local (km/s)")
ax.set_title(f"Velocidad de la sonda dentro del soliton\n"
             f"Horizonte a V_amp ≈ {v_hz:.1f}V")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.set_xlim([0, V_SOL * 1.05])

plt.tight_layout()
ruta = os.path.join(DATA_DIR, "B2_horizonte_corregido.png")
plt.savefig(ruta, dpi=150, bbox_inches="tight")
print(f"\nGrafica guardada: {ruta}")
plt.show()
