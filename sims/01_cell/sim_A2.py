"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento A2 — Varactor BB814
============================================================

Sim A2 CORREGIDA: Verificacion curva C-V del varactor BB814
Metodo: una simulacion separada por punto de bias.
Circuito limpio: V_dc en catodo, V_ac directo en anodo (sin R_serie).
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

# -- config
PROJECT_ROOT = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..")
)
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH

SIM_DIR  = os.path.join(PROJECT_ROOT, "sims", "01_cell")
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
os.makedirs(DATA_DIR, exist_ok=True)

models_path = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

# Puntos de medida
V_BIAS_LIST = [0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8]
F_TEST    = 10e6    # Hz — frecuencia de medida AC
V_AC_AMP  = 0.001  # V  — amplitud AC (1 mV, senal pequena)

# Referencia del datasheet Infineon BB814
REF_V   = [0,    1,    2,    4,    6,    8  ]
REF_C   = [56.0, 39.0, 26.0, 16.0, 11.0, 9.0]  # pF

print("=" * 55)
print("Sim A2 — Curva C-V del varactor BB814")
print("=" * 55)
print(f"  Frecuencia de medida : {F_TEST/1e6:.0f} MHz")
print(f"  Amplitud AC          : {V_AC_AMP*1000:.0f} mV")
print(f"  Puntos de bias       : {len(V_BIAS_LIST)}")
print()

# ── Medir C para cada punto de bias ──────────────────────────
C_valores = []

for i, v_b in enumerate(V_BIAS_LIST):
    net_file = os.path.join(SIM_DIR, f"_tmp_cv_{i:02d}.cir")
    raw_file = os.path.join(SIM_DIR, f"_tmp_cv_{i:02d}.raw")

    netlist = f"""\
* BB814 C-V en V_bias = {v_b} V
* Catodo K a +{v_b}V DC → polarizacion INVERSA correcta
* Anodo A1 a V_ac (1mV AC, 0V DC)
.lib {models_path}

V_dc_k   Vk  0  DC {v_b}
V_ac_a   Va  0  AC {V_AC_AMP}

* BB814: A1=Va, A2=nc, K=Vk
X_BB814  Va  nc  Vk  BB814
R_nc     nc  0   1Meg

.ac lin 1 10Meg 10Meg
.end
"""
    with open(net_file, "w", encoding="utf-8") as f:
        f.write(netlist)

    res = subprocess.run(
        [LTSPICE_PATH, "-b", "-Run", net_file],
        capture_output=True, text=True, timeout=30
    )

    C_pF = np.nan
    if res.returncode == 0 and os.path.exists(raw_file):
        try:
            raw = RawRead(raw_file)
            # Buscar el nombre correcto de la traza (puede variar en mayusculas)
            nombres = [str(t) for t in raw.get_trace_names()]
            nombre_I = next((n for n in nombres if "v_ac_a" in n.lower()
                             and n.lower().startswith("i(")), None)
            if nombre_I is None:
                # Intentar nombre alternativo
                nombre_I = next((n for n in nombres
                                 if "v_ac" in n.lower()), None)

            if nombre_I:
                I_ac = np.array(raw.get_trace(nombre_I).get_wave())
                Im_I = float(np.imag(I_ac[0]))
                # C = |Im(I)| / (V_ac * 2*pi*f)
                C_pF = abs(Im_I) / (V_AC_AMP * 2.0 * np.pi * F_TEST) * 1e12
            else:
                print(f"  V={v_b}V: traza no encontrada. Trazas: {nombres}")
        except Exception as e:
            print(f"  V={v_b}V: error lectura — {e}")

    C_valores.append(C_pF)
    if not np.isnan(C_pF):
        print(f"  V_bias = {v_b:4.1f} V  →  C = {C_pF:6.2f} pF")
    else:
        print(f"  V_bias = {v_b:4.1f} V  →  ERROR")

    # Limpiar archivos temporales de este paso
    for ext in [".cir", ".raw", ".log", ".op.raw"]:
        fp = net_file.replace(".cir", ext)
        if os.path.exists(fp):
            try:
                os.remove(fp)
            except Exception:
                pass

C_valores = np.array(C_valores)

# ── Criterios de paso ─────────────────────────────────────────
print()
print(f"  {'V_bias':>7}  {'C_sim':>10}  {'C_ref':>10}  {'Error':>8}  {'OK?':>5}")
print("  " + "-" * 50)

TOLERANCIA = 0.25  # +-25%
todos_ok = True
for v_ref, c_ref in zip(REF_V, REF_C):
    idx = np.argmin(np.abs(np.array(V_BIAS_LIST) - v_ref))
    c_sim = C_valores[idx]
    if np.isnan(c_sim):
        print(f"  {v_ref:>7.1f}V  {'ERROR':>10}  {c_ref:>10.1f}  {'---':>8}  FALLA")
        todos_ok = False
        continue
    err = (c_sim - c_ref) / c_ref
    ok  = abs(err) <= TOLERANCIA
    todos_ok = todos_ok and ok
    print(f"  {v_ref:>7.1f}V  {c_sim:>10.2f}  {c_ref:>10.1f}  "
          f"  {err:>+6.1%}  {'OK' if ok else 'FALLA'}")

# Verificar monotonia
vals_validos = C_valores[~np.isnan(C_valores)]
monotona = bool(np.all(np.diff(vals_validos) <= 0.5))  # permite fluctuacion de 0.5pF

print()
print(f"  Curva monotona decreciente : {'SI' if monotona else 'NO'}")

print()
print(f"  Criterio C-V (error < 25%) : {'PASA' if todos_ok  else 'FALLA'}")
print(f"  Criterio monotonia         : {'PASA' if monotona  else 'FALLA'}")

if todos_ok and monotona:
    print("\n  → MODELO BB814 VALIDO. Continuar con Sim A3.")
else:
    print("\n  → Revisar modelo BB814.")

# ── Lookup table: V_bias → C_total → Z0 → v_fase ─────────────
L_H  = 330e-9   # inductancia por celda (LQW18)
C0_F = 100e-12  # condensador C0G fijo
d_m  = 4.5e-3   # pitch linea 1D (metros)

C_total_pF = C0_F * 1e12 + C_valores          # pF
C_total_F  = C_total_pF * 1e-12
Z0_ohm     = np.sqrt(L_H / C_total_F)
v_fase_ms  = d_m / np.sqrt(L_H * C_total_F)   # m/s

print()
print("  Lookup table operativa (con C0G=100pF en paralelo):")
print(f"  {'V_bias':>7}  {'C_BB814':>9}  {'C_total':>9}  "
      f"{'Z0':>8}  {'v_fase':>12}")
print("  " + "-" * 60)
for i, v_b in enumerate(V_BIAS_LIST[::2]):  # cada 2 puntos para brevedad
    j = i * 2
    if j < len(C_valores) and not np.isnan(C_valores[j]):
        print(f"  {v_b:>7.1f}V  {C_valores[j]:>8.1f}p  "
              f"{C_total_pF[j]:>8.1f}p  "
              f"{Z0_ohm[j]:>7.1f}Ω  "
              f"{v_fase_ms[j]/1e6:>10.3f} Mm/s")

v_min = float(np.nanmin(v_fase_ms))
v_max = float(np.nanmax(v_fase_ms))
z_min = float(np.nanmin(Z0_ohm))
z_max = float(np.nanmax(Z0_ohm))

print()
print(f"  Rango de velocidad de fase : {v_min/1e6:.3f} – {v_max/1e6:.3f} Mm/s "
      f"(ratio {v_max/v_min:.2f}x)")
print(f"  Rango de Z0                : {z_min:.1f} – {z_max:.1f} ohm")

# ── Graficas ──────────────────────────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
fig.suptitle("Sim A2 — Verificacion Varactor BB814", fontsize=13)

# Graf 1: Curva C-V
ax = axes[0]
mask = ~np.isnan(C_valores)
ax.plot(np.array(V_BIAS_LIST)[mask], C_valores[mask],
        "b-o", lw=2, ms=5, label="C simulada")
ax.plot(REF_V, REF_C, "r--s", lw=1.5, ms=7, label="C datasheet")
ref_arr = np.array(REF_C)
ax.fill_between(REF_V, ref_arr * 0.75, ref_arr * 1.25,
                alpha=0.15, color="red", label="Tolerancia +-25%")
ax.set_xlabel("V_bias (V)  [catodo, polarizacion inversa]")
ax.set_ylabel("Capacidad (pF)")
ax.set_title("Curva C-V")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim([-0.3, 8.5])
ax.set_ylim([0, 75])

for v_r, c_r in zip([0, 4, 8], [REF_C[0], REF_C[3], REF_C[5]]):
    idx = np.argmin(np.abs(np.array(V_BIAS_LIST) - v_r))
    c_s = C_valores[idx]
    if not np.isnan(c_s):
        ax.annotate(f"{c_s:.1f}p", xy=(v_r, c_s),
                    xytext=(v_r + 0.4, c_s + 3), fontsize=8, color="blue")

# Graf 2: Z0 vs bias
ax = axes[1]
ax.plot(np.array(V_BIAS_LIST)[mask], Z0_ohm[mask],
        "g-o", lw=2, ms=5, label="Z0 con C0G=100pF")
ax.axhline(50, color="red", ls="--", alpha=0.8, label="50 Ω objetivo")
ax.set_xlabel("V_bias (V)")
ax.set_ylabel("Z0 (Ω)")
ax.set_title("Impedancia caracteristica Z0")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim([-0.3, 8.5])
ax.annotate(f"Z0 = {z_min:.0f}–{z_max:.0f} Ω",
            xy=(4, (z_min + z_max) / 2),
            fontsize=9,
            bbox=dict(boxstyle="round", fc="lightgreen", alpha=0.7))

# Graf 3: Velocidad de fase vs bias
ax = axes[2]
ax.plot(np.array(V_BIAS_LIST)[mask], v_fase_ms[mask] / 1e6,
        "m-o", lw=2, ms=5)
ax.set_xlabel("V_bias (V)")
ax.set_ylabel("Velocidad de fase (Mm/s)")
ax.set_title(f"Velocidad de fase\n(rango {v_max/v_min:.2f}x con C0G=100pF)")
ax.grid(True, alpha=0.3)
ax.set_xlim([-0.3, 8.5])

v_low_idx  = np.nanargmin(v_fase_ms)
v_high_idx = np.nanargmax(v_fase_ms)
ax.annotate(f"v_min={v_min/1e6:.3f}",
            xy=(V_BIAS_LIST[v_low_idx],  v_min / 1e6),
            xytext=(1, v_min / 1e6 + 0.01), fontsize=8)
ax.annotate(f"v_max={v_max/1e6:.3f}",
            xy=(V_BIAS_LIST[v_high_idx], v_max / 1e6),
            xytext=(1, v_max / 1e6 - 0.02), fontsize=8)

plt.tight_layout()
ruta = os.path.join(DATA_DIR, "A2_varactor_BB814.png")
plt.savefig(ruta, dpi=150, bbox_inches="tight")
print(f"\nGrafica guardada: {ruta}")
plt.show()
