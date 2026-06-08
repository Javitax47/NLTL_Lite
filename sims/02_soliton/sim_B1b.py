"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento B1b — Velocidad solitón
============================================================

Sim B1b: Analisis de velocidad vs amplitud para confirmar no-linealidad.
Usa pulso mas ancho (Tr=50ns, Tw=150ns) para quedar dentro de la banda operativa
y maximizar la activacion del varactor.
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

SIM_DIR  = os.path.join(PROJECT_ROOT, "sims", "02_soliton")
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
os.makedirs(SIM_DIR,  exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

models_path = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

N_CELLS  = 20
V_BIAS   = 6.0
d_m      = 4.5e-3
L_H      = 330e-9

# Pulso largo: espectro bien dentro de la banda operativa (< 44 MHz)
# Tr=50ns → f_rise = 0.35/50ns = 7 MHz << f_c=44 MHz
# Tw=150ns → f_fund = 1/300ns = 3.3 MHz << f_c
T_RISE  = "50n"
T_FALL  = "50n"
T_WIDTH = "150n"
T_DELAY = "50n"
T_SIM   = "2000n"
T_STEP  = "1n"

NODOS_MEDIDA = [0, 4, 8, 12, 16, 20]

# Amplitudes: de lineal a fuertemente no-lineal
AMPLITUDES_V = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0]

def gen_netlist(v_amp, v_bias, N, models_path):
    lines = [
        f"* Sim B1b: pulso largo V_amp={v_amp}V",
        f".lib {models_path}",
        f"V_in  src  0  PULSE(0 {v_amp} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        "R_src  src  n0  50",
        f"V_bias  Vk  0  DC {v_bias}",
        "",
    ]
    for i in range(1, N + 1):
        prev, curr = f"n{i-1}", f"n{i}"
        lines += [
            f"L{i} {prev} ti{i} 330n",
            f"R{i} ti{i} {curr} 0.8",
            f"Cp{i} {prev} {curr} 0.28p",
            f"Ccog{i} {curr} 0 47p",
            f"Xbb{i} {curr} nc{i} Vk BB814",
            f"Rnc{i} nc{i} 0 1Meg",
        ]
    lines += [
        f"Rload n{N} 0 50",
        f".save " + " ".join([f"V(n{n})" for n in NODOS_MEDIDA]),
        f".tran {T_STEP} {T_SIM}",
        ".end",
    ]
    return "\n".join(lines)

print("=" * 60)
print("Sim B1b — Velocidad vs amplitud (pulso largo en banda)")
print(f"Pulso: Tr={T_RISE}, Tw={T_WIDTH} | f_fund ~ 3 MHz << f_c=44 MHz")
print("=" * 60)

resultados = {}
for v_amp in AMPLITUDES_V:
    net_file = os.path.join(SIM_DIR, f"_tmp_B1b_{v_amp:.1f}V.cir")
    raw_file = os.path.join(SIM_DIR, f"_tmp_B1b_{v_amp:.1f}V.raw")

    with open(net_file, "w", encoding="utf-8") as f:
        f.write(gen_netlist(v_amp, V_BIAS, N_CELLS, models_path))

    print(f"  V_amp={v_amp:.1f}V ...", end=" ", flush=True)
    res = subprocess.run(
        [LTSPICE_PATH, "-b", "-Run", net_file],
        capture_output=True, text=True, timeout=300
    )

    if res.returncode != 0 or not os.path.exists(raw_file):
        print(f"ERROR")
        continue

    try:
        raw  = RawRead(raw_file)
        time = np.array(raw.get_trace("time").get_wave()).real

        nodos = {}
        for n in NODOS_MEDIDA:
            try:
                nodos[n] = np.array(raw.get_trace(f"V(n{n})").get_wave()).real
            except Exception:
                pass

        resultados[v_amp] = {"time": time, "nodos": nodos}
        print("OK")
    except Exception as e:
        print(f"ERROR: {e}")

    for ext in [".cir", ".raw", ".log", ".op.raw"]:
        fp = net_file.replace(".cir", ext)
        if os.path.exists(fp): 
            try: os.remove(fp)
            except: pass

# ── Extraer t_pico en cada nodo y calcular velocidad ─────────
print()
print("  Tiempo de llegada (cruce 50%) (ns) y velocidad entre nodos:")
print()
print(f"  {'V_amp':>6}  " +
      "  ".join([f"{'t_n'+str(n):>8}" for n in NODOS_MEDIDA]) +
      f"  {'v_media(km/s)':>15}  {'V_pico_n20':>12}")
print("  " + "-" * 90)

tabla_vel = {}
for v_amp, datos in sorted(resultados.items()):
    time  = datos["time"] * 1e9   # ns
    nodos = datos["nodos"]

    t_picos = {}
    v_picos = {}
    for n in NODOS_MEDIDA:
        if n in nodos:
            # Para un pulso largo, la posicion del pico maximo varia por el rizado
            # Es mas robusto medir la velocidad rastreando el cruce por el 50% de amplitud
            t_arr = datos["time"]
            v_arr = nodos[n]
            mask  = (t_arr >= 50e-9) & (t_arr <= 1500e-9)
            if np.any(mask):
                t_mask = t_arr[mask]
                v_mask = v_arr[mask]
                v_max  = np.max(v_mask)
                threshold = 0.5 * v_max
                
                idx_50 = np.argmax(v_mask >= threshold)
                
                if idx_50 > 0 and (v_mask[idx_50] - v_mask[idx_50 - 1]) != 0:
                    t1, t2 = t_mask[idx_50 - 1], t_mask[idx_50]
                    v1, v2 = v_mask[idx_50 - 1], v_mask[idx_50]
                    t_cross = t1 + (threshold - v1) / (v2 - v1) * (t2 - t1)
                else:
                    t_cross = t_mask[idx_50]
                    
                t_picos[n]   = float(t_cross) * 1e9
                v_picos[n]   = float(v_max)

    # Velocidad media: distancia n0->n20 / tiempo n0->n20
    if 0 in t_picos and 20 in t_picos:
        dist_total = 20 * d_m             # m (20 celdas x 4.5mm)
        dt_total   = (t_picos[20] - t_picos[0]) * 1e-9  # s
        v_media_kms = (dist_total / dt_total) / 1e3 if dt_total > 0 else 0
    else:
        v_media_kms = 0

    # Velocidad lineal esperada a ese bias
    CJO, VJ, M_exp = 56e-12, 2.0, 1.14
    C_bb814 = CJO / (1.0 + V_BIAS / VJ) ** M_exp
    C_total = 100e-12 + C_bb814
    v_lineal = d_m / np.sqrt(L_H * C_total)   # m/s

    v_pico_n20 = v_picos.get(20, float("nan"))

    t_str = "  ".join([f"{t_picos.get(n, float('nan')):>8.1f}"
                        for n in NODOS_MEDIDA])
    print(f"  {v_amp:>6.1f}V  {t_str}  {v_media_kms:>13.0f}  {v_pico_n20:>12.3f}")

    tabla_vel[v_amp] = {
        "t_picos":   t_picos,
        "v_picos":   v_picos,
        "v_media":   v_media_kms,
        "v_lineal":  v_lineal / 1e3,   # km/s
    }

# Velocidad lineal de referencia
v_lin_ref = list(tabla_vel.values())[0]["v_lineal"] if tabla_vel else 0
print()
print(f"  Velocidad lineal esperada (formula): {v_lin_ref:.0f} km/s = {v_lin_ref/1e3:.3f} Mm/s")
print()

# Diagnostico de no-linealidad: ¿varia la velocidad con la amplitud?
velocidades = [(v_amp, info["v_media"])
               for v_amp, info in sorted(tabla_vel.items())
               if info["v_media"] > 0]

if len(velocidades) >= 2:
    v_min = min(v for _, v in velocidades)
    v_max = max(v for _, v in velocidades)
    variacion = (v_max - v_min) / v_min * 100 if v_min > 0 else 0

    print(f"  Variacion de velocidad con amplitud: {variacion:.1f}%")
    if variacion > 5:
        print("  -> NO-LINEALIDAD ACTIVA: el soliton tiene velocidad dependiente de amplitud")
        print("  -> Experimento de horizonte viable con esta configuracion")
    elif variacion > 1:
        print("  -> No-linealidad debil pero presente (variacion < 5%)")
        print("  -> Horizonte sera poco pronunciado; considerar reducir C0G a 47pF en PCB")
    else:
        print("  -> No-linealidad no detectable: regimen lineal")
        print("  -> Cambiar C0G a 47pF en BOM del PCB")

# ── Graficas ──────────────────────────────────────────────────
colores = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]

fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle("Sim B1b — Pulso largo: diagnostico de no-linealidad", fontsize=13)

# Graf 1: Waterfall para V_amp=5V (maximo no-lineal)
ax = axes[0][0]
if 5.0 in resultados:
    datos  = resultados[5.0]
    time   = datos["time"] * 1e9
    nodos  = datos["nodos"]
    offset = 5.0 * 0.4
    col_n  = {0:"k", 4:"r", 8:"orange", 12:"g", 16:"b", 20:"purple"}
    for i, n in enumerate(NODOS_MEDIDA):
        if n in nodos:
            ax.plot(time, nodos[n] + i*offset,
                    color=col_n[n], lw=1.5, label=f"n{n}")
            if n in tabla_vel.get(5.0, {}).get("t_picos", {}):
                tp = tabla_vel[5.0]["t_picos"][n]
                ax.axvline(tp, color=col_n[n], ls=":", alpha=0.5, lw=1)
    ax.set_xlabel("Tiempo (ns)")
    ax.set_ylabel("V + offset")
    ax.set_title("Waterfall V_amp=5V (pulso largo)\nLineas punteadas = t_50%")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_xlim([0, 1500])

# Graf 2: Comparacion baja vs alta amplitud (nodo 20)
ax = axes[0][1]
for v_amp, color in zip([0.5, 2.0, 5.0], ["blue", "green", "red"]):
    if v_amp in resultados:
        time  = resultados[v_amp]["time"] * 1e9
        nodos = resultados[v_amp]["nodos"]
        if 20 in nodos:
            # Normalizar al pico para comparar formas
            v = nodos[20]
            v_max = np.max(v[resultados[v_amp]["time"] > 50e-9])
            if v_max > 0:
                ax.plot(time, v / v_max,
                        color=color, lw=2, label=f"V_amp={v_amp:.1f}V")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("Amplitud normalizada")
ax.set_title("Forma del pulso en nodo 20 (normalizado)\n¿Se estrecha a mayor amplitud?")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim([0, 1500])

# Graf 3: Velocidad del pico vs amplitud
ax = axes[1][0]
amps_plot = [v_amp for v_amp, info in sorted(tabla_vel.items())
             if info["v_media"] > 0]
vels_plot = [tabla_vel[v_amp]["v_media"] for v_amp in amps_plot]

if amps_plot:
    ax.plot(amps_plot, vels_plot, "ko-", lw=2, ms=8, label="v_frente medida")
    ax.axhline(v_lin_ref, color="blue", ls="--", lw=1.5,
               label=f"v_lineal = {v_lin_ref:.0f} km/s")
    ax.fill_between([0, 6],
                    [v_lin_ref * 0.95] * 2,
                    [v_lin_ref * 1.05] * 2,
                    alpha=0.1, color="blue", label="±5% de v_lineal")
ax.set_xlabel("Amplitud del pulso (V)")
ax.set_ylabel("Velocidad del frente (km/s)")
ax.set_title("Velocidad vs amplitud\n(clave: ¿depende de amplitud?)")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim([0, 5.5])

# Graf 4: Amplitud del pico en nodo 20 vs nodo 0 (atenuacion)
ax = axes[1][1]
amps_in  = []
amps_n20 = []
for v_amp, info in sorted(tabla_vel.items()):
    vp0  = info["v_picos"].get(0,  float("nan"))
    vp20 = info["v_picos"].get(20, float("nan"))
    if not (np.isnan(vp0) or np.isnan(vp20)):
        amps_in.append(v_amp)
        amps_n20.append(vp20 / vp0 if vp0 > 0 else 0)

if amps_in:
    ax.plot(amps_in, amps_n20, "rs-", lw=2, ms=8)
    ax.axhline(1.0, color="gray",   ls=":", alpha=0.5)
    ax.axhline(0.5, color="orange", ls="--", alpha=0.7, label="50% amplitud")
    ax.set_xlabel("Amplitud inicial (V)")
    ax.set_ylabel("V_pico(n20) / V_pico(n0)")
    ax.set_title("Atenuacion del pico n0 -> n20\n(perdidas en 20 celdas)")
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)
    ax.set_xlim([0, 5.5])
    ax.set_ylim([0, 1.2])

plt.tight_layout()
ruta = os.path.join(DATA_DIR, "B1b_velocidad_soliton.png")
plt.savefig(ruta, dpi=150, bbox_inches="tight")
print(f"\nGrafica guardada: {ruta}")
plt.show()
