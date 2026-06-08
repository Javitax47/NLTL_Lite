"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento B1 — Soliton 1D
============================================================

Sim B1: Formacion del soliton en la linea NLTL 1D de 20 celdas.
Inyecta pulsos de distintas amplitudes y mide si el pulso se comprime
(forma soliton) o se ensancha (dispersion lineal).

Parametros operativos corregidos:
  - Banda operativa: 1-30 MHz
  - Pulso: ancho 20-50 ns, rise time 3-5 ns
  - Amplitud: 0.5 a 5 V (barrido)

PCB final v31: usar modo SMA 50ohm matched para este experimento.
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

# ── Parametros del NLTL ───────────────────────────────────────
N_CELLS  = 20       # numero de celdas en la linea
V_BIAS   = 6.0      # V — bias en el catodo (nodo a ~0V DC)
d_m      = 4.5e-3   # m — pitch
L_H      = 330e-9   # H
C0G_F    = 100e-12  # F

# Nodos donde medimos la senal (indices de celda)
NODOS_MEDIDA = [0, 4, 8, 12, 16, 20]

# Amplitudes del pulso a simular (una sim por amplitud)
AMPLITUDES_V = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0]

# Forma del pulso de entrada (aproxima un soliton KdV inicial)
# PULSE: retardo, rise, fall, ancho, periodo
# Ancho espectral principal: ~1/(2*Tr) ~ 1/(2*3ns) = 167 MHz... muy alto
# Usamos Tr mas grande para quedar en banda: Tr=5ns -> ~100 MHz de espectral
# Para centrar en banda operativa: ancho=30ns -> f_fund=1/60ns=17 MHz (bien)
T_DELAY  = "30n"   # retardo inicial para estabilizacion del circuito
T_RISE   = "5n"    # tiempo de subida (ns) — controla contenido espectral alto
T_FALL   = "5n"    # tiempo de bajada
T_WIDTH  = "20n"   # ancho del pulso (20 ns → frecuencia fundamental ~16 MHz)
T_SIM    = "600n"  # duracion total de la simulacion
T_STEP   = "0.2n"  # paso maximo de integracion (suficiente para 5 ns rise)

def gen_netlist_soliton(v_amp, v_bias, N, models_path):
    """
    Genera netlist SPICE para la linea NLTL de N celdas.
    Topologia: Port(50ohm) -> [L->nodo(C+BB814)] x N -> Port(50ohm)
    Mide V en nodos n0, n4, n8, n12, n16, n20.
    """
    lines = [
        f"* Sim B1: NLTL soliton — V_amp={v_amp}V, V_bias={v_bias}V",
        f".lib {models_path}",
        "",
        "* ── Fuente de pulso ────────────────────────────────────",
        "* PULSE(V1 V2 Td Tr Tf Pw Per)",
        f"V_in  src  0  PULSE(0 {v_amp} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        "R_src  src  n0  50",
        "",
        "* ── Bus de bias (catodo de todos los BB814) ─────────────",
        f"V_bias  Vk  0  DC {v_bias}",
        "",
    ]

    # N celdas: L(serie) + C0G(shunt) + BB814(shunt)
    for i in range(1, N + 1):
        prev = f"n{i-1}"
        curr = f"n{i}"
        lines += [
            f"* Celda {i}",
            f"L{i}    {prev}  ti{i}   330n",
            f"R{i}    ti{i}   {curr}  0.8",
            f"Cp{i}   {prev}  {curr}  0.28p",
            f"Ccog{i} {curr}  0       100p",
            f"Xbb{i}  {curr}  nc{i}   Vk   BB814",
            f"Rnc{i}  nc{i}   0       1Meg",
            "",
        ]

    lines += [
        f"* Carga de 50 ohm en el nodo de salida",
        f"Rload  n{N}  0  50",
        "",
        f"* Simulacion transitoria",
        f".tran {T_STEP} {T_SIM}",
        "",
        f"* Guardar solo los nodos de medida (ahorra memoria)",
        f".save V(n0) V(n4) V(n8) V(n12) V(n16) V(n{N})",
        ".end",
    ]
    return "\n".join(lines)


# ── Ejecutar simulaciones ─────────────────────────────────────
print("=" * 60)
print("Sim B1 — Formacion del soliton 1D (20 celdas)")
print(f"V_bias = {V_BIAS}V | Pulso: Tr={T_RISE}, Pw={T_WIDTH}")
print("=" * 60)

resultados = {}

for v_amp in AMPLITUDES_V:
    net_file = os.path.join(SIM_DIR, f"_tmp_B1_{v_amp:.1f}V.cir")
    raw_file = os.path.join(SIM_DIR, f"_tmp_B1_{v_amp:.1f}V.raw")

    with open(net_file, "w", encoding="utf-8") as f:
        f.write(gen_netlist_soliton(v_amp, V_BIAS, N_CELLS, models_path))

    print(f"  Simulando V_amp={v_amp:.1f}V ...", end=" ", flush=True)
    res = subprocess.run(
        [LTSPICE_PATH, "-b", "-Run", net_file],
        capture_output=True, text=True, timeout=300
    )

    if res.returncode != 0 or not os.path.exists(raw_file):
        print(f"ERROR: {res.stderr[:80]}")
        continue

    try:
        raw  = RawRead(raw_file)
        time = np.array(raw.get_trace("time").get_wave()).real

        datos_nodos = {}
        for nodo_idx in NODOS_MEDIDA:
            nombre = f"V(n{nodo_idx})"
            try:
                v = np.array(raw.get_trace(nombre).get_wave()).real
                datos_nodos[nodo_idx] = v
            except Exception:
                pass

        resultados[v_amp] = {"time": time, "nodos": datos_nodos}
        print(f"OK ({len(time)} puntos)")

    except Exception as e:
        print(f"ERROR lectura: {e}")

    for ext in [".cir", ".raw", ".log", ".op.raw"]:
        fp = net_file.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass


# ── Analisis: medir ancho del pulso en cada nodo ──────────────
def medir_ancho_pulso(time, voltage, umbral_rel=0.5):
    """
    Mide el ancho del pulso en el nivel umbral_rel * pico.
    Devuelve (t_subida, t_bajada, ancho) en ns.
    Devuelve None si no encuentra el pulso.
    """
    V_pico = np.max(voltage)
    if V_pico < 0.05:
        return None
    V_umbral = umbral_rel * V_pico

    # Encontrar cruces del umbral (subida y bajada)
    por_encima = voltage > V_umbral
    cambios = np.diff(por_encima.astype(int))
    idx_subida = np.where(cambios == 1)[0]
    idx_bajada = np.where(cambios == -1)[0]

    if len(idx_subida) == 0 or len(idx_bajada) == 0:
        return None

    # Primer cruce de subida y primer cruce de bajada despues de el
    i_sub = idx_subida[0]
    # Bajada despues de la subida
    i_baj_validos = idx_bajada[idx_bajada > i_sub]
    if len(i_baj_validos) == 0:
        return None
    i_baj = i_baj_validos[0]

    t_sub = float(time[i_sub]) * 1e9  # en ns
    t_baj = float(time[i_baj]) * 1e9
    return t_sub, t_baj, t_baj - t_sub


print()
print("Analisis de ancho del pulso (medido al 50% del pico):")
print()

# Cabecera de la tabla
header = f"  {'V_amp':>6}  " + "  ".join(
    [f"{'n'+str(n)+' [ns]':>10}" for n in NODOS_MEDIDA]
)
print(header)
print("  " + "-" * (len(header) - 2))

tabla_anchos = {}
for v_amp, datos in sorted(resultados.items()):
    time   = datos["time"]
    nodos  = datos["nodos"]
    anchos = {}

    fila = f"  {v_amp:>6.1f}V  "
    for nodo_idx in NODOS_MEDIDA:
        if nodo_idx in nodos:
            resultado = medir_ancho_pulso(time, nodos[nodo_idx])
            if resultado:
                _, _, ancho = resultado
                anchos[nodo_idx] = ancho
                fila += f"  {ancho:>9.1f} "
            else:
                fila += f"  {'---':>9} "
        else:
            fila += f"  {'N/A':>9} "
    print(fila)
    tabla_anchos[v_amp] = anchos

# Criterio: ¿se forma soliton?
# Soliton: ancho en nodo 20 no mayor del 130% del ancho en nodo 4
print()
print("  Diagnostico de formacion de soliton:")
for v_amp, anchos in sorted(tabla_anchos.items()):
    if 4 in anchos and 20 in anchos:
        ratio = anchos[20] / anchos[4]
        if ratio <= 1.10:
            diag = "SOLITON ESTABLE"
        elif ratio <= 1.30:
            diag = "SOLITON EN FORMACION"
        elif ratio <= 1.60:
            diag = "DISPERSION PARCIAL"
        else:
            diag = "DISPERSION (no soliton)"
        print(f"    V_amp={v_amp:.1f}V: ancho(n20)/ancho(n4) = {ratio:.2f} → {diag}")


# ── Graficas ──────────────────────────────────────────────────
# Graficas de waterfall: V vs tiempo para cada nodo, para amplitudes
# seleccionadas

amps_graficar = [a for a in AMPLITUDES_V if a in resultados]
n_amps = len(amps_graficar)

if n_amps == 0:
    print("No hay datos para graficar.")
else:
    fig, axes = plt.subplots(
        2, min(n_amps, 3),
        figsize=(5 * min(n_amps, 3), 9),
        squeeze=False
    )
    fig.suptitle("Sim B1 — Propagacion de pulso en NLTL 1D (20 celdas)", fontsize=12)

    colores_nodo = {0: "#1a1a1a", 4: "#e41a1c", 8: "#ff7f00",
                    12: "#4daf4a", 16: "#377eb8", 20: "#984ea3"}

    for col, v_amp in enumerate(amps_graficar[:3]):
        datos = resultados[v_amp]
        time  = datos["time"] * 1e9  # en ns
        nodos = datos["nodos"]

        # Fila superior: todas las trazas superpuestas
        ax = axes[0][col]
        for nodo_idx in NODOS_MEDIDA:
            if nodo_idx in nodos:
                ax.plot(time, nodos[nodo_idx],
                        color=colores_nodo[nodo_idx],
                        lw=1.5, alpha=0.9,
                        label=f"nodo {nodo_idx}")

        ax.set_xlabel("Tiempo (ns)")
        ax.set_ylabel("Tension (V)")
        ax.set_title(f"V_amp = {v_amp:.1f} V\n(superpuesto, todos los nodos)")
        ax.legend(fontsize=7, loc="upper right")
        ax.grid(True, alpha=0.3)
        # Zoom en la zona del pulso
        ax.set_xlim([0, 400])
        ax.set_ylim([-0.2, v_amp * 1.3])

        # Fila inferior: waterfall desplazado
        ax = axes[1][col]
        offset = v_amp * 0.5  # desplazamiento vertical entre trazas
        for i, nodo_idx in enumerate(NODOS_MEDIDA):
            if nodo_idx in nodos:
                v_offset = nodos[nodo_idx] + i * offset
                ax.plot(time, v_offset,
                        color=colores_nodo[nodo_idx],
                        lw=1.5, alpha=0.9,
                        label=f"n{nodo_idx}")
                # Marcar el pico
                idx_pico = np.argmax(nodos[nodo_idx])
                t_pico   = float(time[idx_pico])
                ax.axvline(t_pico, color=colores_nodo[nodo_idx],
                           ls=":", alpha=0.5, lw=0.8)

        ax.set_xlabel("Tiempo (ns)")
        ax.set_ylabel("Tension + offset (V)")
        ax.set_title(f"V_amp = {v_amp:.1f} V — Waterfall\n(offset vertical por nodo)")
        ax.legend(fontsize=7, loc="upper right")
        ax.grid(True, alpha=0.3)
        ax.set_xlim([0, 400])

    plt.tight_layout()
    ruta = os.path.join(DATA_DIR, "B1_soliton_1D.png")
    plt.savefig(ruta, dpi=150, bbox_inches="tight")
    print(f"\nGrafica guardada: {ruta}")
    plt.show()
