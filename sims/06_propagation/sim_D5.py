"""
============================================================
  D5 v2 — Redshift gravitatorio (metodologia corregida)
============================================================

ANALOGO BUSCADO:
  En GR, la metrica Schwarzschild g_tt = (1 - rs/r) hace que el
  tiempo propio local fluya mas lento cerca del horizonte. Una
  onda con frecuencia coordinada omega aparece localmente como
  omega_local = omega / sqrt(g_tt).

  En NLTL discreta, la 'metrica' viene dada por la velocidad
  local v(r) = 1/sqrt(L*C(V_bias(r))). En la zona de bajo bias
  (alto C), v es baja y k_local = omega/v es alto -> longitud
  de onda LOCAL es CORTA (analogo de blueshift gravitacional
  visto desde el infinito).

PROBLEMAS DE LA VERSION ORIGINAL (que se arreglan aqui):
  1. Terminacion 50 Ohm en outer (Z_0 cluster ~ 114 Ohm) -> ecos
     fuertes que contaminan k_local via interferencia con
     standing wave.
  2. extract_phase con fit en ventana muy larga incluye la
     onda reflejada -> fase ambigua.
  3. Diferencia finita simple entre nodos adyacentes amplifica
     ruido cuando el wavefield es semi-estacionario.

CORRECCIONES:
  1. R_term = 114 Ohm (matched aproximado a Z_0_cluster outer).
  2. Ventana de medida = solo despues del transitorio inicial
     y antes del primer eco (t in [400, 600] ns con T_SIM=800).
  3. Fase computada por demodulacion IQ local + UNWRAP a lo
     largo del camino (no diferencias finitas).
  4. k_local por ajuste de regresion lineal phi(r) sobre 3
     nodos consecutivos.
  5. Comparar 2 caminos: radial inward Y tangencial a r=12mm
     -> el radial debe mostrar variacion de k, el tangencial no.

PREDICCION:
  Schwarzschild: lambda_local(r=0) < lambda_local(r=outer)
                 ratio lambda(outer)/lambda(centro) > 1
                 = factor de redshift gravitacional analogo.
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "D5")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
COORDS = topo["coords"]
EDGES = topo["edges"]

INJ = OUTER[0]                    # n19 (0 deg)
# NOTA: F_SONDA bajada de 30MHz a 10MHz para garantizar
# lambda >> diametro_cluster (48mm). A 30MHz lambda~67mm
# era comparable al diametro -> phase wrapping ambiguo.
# A 10MHz, lambda ~ 200mm -> phase mucho mas lineal en r.
F_SONDA = 10e6                    # 10 MHz
V_AC = 0.1
T_STEP = "0.5n"
T_SIM = 1500                       # 1.5us, ventana mas larga para 10MHz
# Ventana de medida: despues de 5 periodos transitorio (= 500 ns a 10MHz)
T_WIN_ANALYSIS = (700.0, 1300.0)

# Z_0 matched aproximado al impedancia del cluster outer.
# Z_0_outer = sqrt(L_eff / C_eff) con bias outer 8V (Schwarzschild) -> C=9pF
# o bias 2V (uniforme) -> C=25pF. L_efectivo per-nodo ~ 330nH/2 = 165nH
# (compartido entre 2 ramas). Z_0_8V ~ sqrt(165n/9p) = 135 Ohm
# Z_0_2V ~ sqrt(165n/25p) = 81 Ohm. Compromiso: 100 Ohm es razonable.
R_TERM = 100

BIAS_SCHWARZSCHILD = {
    "Vkc":  0.0, "Vk1v": 1.0, "Vk2m": 2.0, "Vk2v": 3.0,
    "Vk3m": 6.0, "Vk3v": 8.0,
}
BIAS_UNIFORME = {b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}


def run_cw(label, bias, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    sources = [
        f"V_in  src  0  SIN(0 {V_AC} {F_SONDA:.6e})",
        f"R_in  src  n{INJ}  50",
    ]
    # Terminacion matched aproximado en los otros 5 vertex outer
    terminations = {v: ("R", R_TERM) for v in OUTER if v != INJ}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias, save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_D5_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=1200)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  ERROR {label}: {res.stderr[:200]}")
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
    vu.save_run(cache_path, time_ns, data, meta={"label": label, "f": F_SONDA})
    return time_ns, data


def iq_demod(time_ns, signal, freq_hz, t_window):
    """Demodulacion IQ de la componente a freq_hz en ventana especifica."""
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    t = time_ns[mask] * 1e-9
    y = signal[mask]
    omega = 2 * np.pi * freq_hz
    # IQ
    I = 2 * np.mean(y * np.cos(omega * t))
    Q = -2 * np.mean(y * np.sin(omega * t))
    A = np.hypot(I, Q)
    phi = np.arctan2(Q, I)
    return A, phi


# ============================================================
print("=" * 76)
print("Sim D5 v2 — Redshift (metodologia corregida)")
print(f"  F_sonda = {F_SONDA/1e6:.0f} MHz, V_AC = {V_AC} V")
print(f"  Inyeccion: n{INJ} (ring-3 vertex 0°)")
print(f"  R_term outer = {R_TERM} Ohm (matched aprox)")
print(f"  Ventana medida: t in {T_WIN_ANALYSIS} ns (post-transitorio, pre-eco)")
print("=" * 76)

resultados = {}
for nombre, bias in [("uniforme", BIAS_UNIFORME),
                     ("schwarzschild", BIAS_SCHWARZSCHILD)]:
    print(f"\nRun {nombre}...", end=" ", flush=True)
    out = run_cw(nombre, bias)
    if out:
        print("OK")
        resultados[nombre] = out
    else:
        print("ERROR")
if len(resultados) != 2:
    sys.exit(1)

time_U, datU = resultados["uniforme"]
time_S, datS = resultados["schwarzschild"]

# Caminos radial inward (diametro) + tangencial a r~13mm
CAMINO_DIAM = [INJ, 7, 1, 0, 4, 10, 22]  # 0->24mm->0->24mm
# Tangencial: 6 nodos a r~14mm (mid-ring2) que son n13..n18
CAMINO_TANG = [13, 14, 15, 16, 17, 18]   # angulos 30,90,150,210,270,330

print(f"\nFase y amplitud por nodo:")
print(f"{'Path':>6} {'Nodo':>5} {'r(mm)':>6} "
      f"{'A_U(mV)':>9} {'phi_U(deg)':>11} "
      f"{'A_S(mV)':>9} {'phi_S(deg)':>11}")

def extract_path(path, name):
    A_U, P_U, A_S, P_S = {}, {}, {}, {}
    for n in path:
        aU, pU = iq_demod(time_U, datU[n], F_SONDA, T_WIN_ANALYSIS)
        aS, pS = iq_demod(time_S, datS[n], F_SONDA, T_WIN_ANALYSIS)
        A_U[n] = aU; P_U[n] = pU; A_S[n] = aS; P_S[n] = pS
        r = np.hypot(COORDS[n][0], COORDS[n][1]) * 1e3
        print(f"{name:>6} n{n:<4} {r:>5.1f} {aU*1000:>7.2f}  "
              f"{np.degrees(pU):>+9.1f}  {aS*1000:>7.2f}  "
              f"{np.degrees(pS):>+9.1f}")
    return A_U, P_U, A_S, P_S

A_U_d, P_U_d, A_S_d, P_S_d = extract_path(CAMINO_DIAM, "diam")
print()
A_U_t, P_U_t, A_S_t, P_S_t = extract_path(CAMINO_TANG, "tang")

# Fase desenvuelta a lo largo del camino diametral
# Convencion: orientamos por el orden del path (de outer hacia opuesto)
phi_U_diam = np.unwrap(np.array([P_U_d[n] for n in CAMINO_DIAM]))
phi_S_diam = np.unwrap(np.array([P_S_d[n] for n in CAMINO_DIAM]))
r_diam = np.array([np.hypot(COORDS[n][0], COORDS[n][1])*1e3 for n in CAMINO_DIAM])
# Coordenada longitudinal (path-length): n19 (0) -> n22 (final)
# Vamos sumando |Delta r| pero como pasamos por centro, usamos x signado
# El camino va por el eje x, asi que x_path = COORDS[n, 0]
x_path = np.array([COORDS[n, 0]*1e3 for n in CAMINO_DIAM])
# Reindexamos en orden crecimiento: pero el camino diametral es por
# x = +24 -> 0 -> -24. Phi decreciente con x decreciente (wave travels
# in -x direction first). Para evitar ambiguedades, usaremos
# coordenada path-length s = |x_path - x_path[0]| que va 0, 8, 16, 24,
# 32, 40, 48.
s_path = np.abs(x_path - x_path[0])

# k_local por regresion linear en cada 3 puntos consecutivos
def k_local_regression(s_path, phi):
    """k_local en cada nodo via slope de 3-pt linear fit."""
    n = len(s_path)
    k = np.zeros(n)
    for i in range(n):
        i0 = max(0, i-1); i1 = min(n, i+2)
        if i1 - i0 < 2:
            k[i] = np.nan
            continue
        slope, _ = np.polyfit(s_path[i0:i1], phi[i0:i1], 1)
        k[i] = abs(slope)   # rad/mm
    return k

k_U_diam = k_local_regression(s_path, phi_U_diam)
k_S_diam = k_local_regression(s_path, phi_S_diam)
lam_U_diam = 2*np.pi / np.maximum(k_U_diam, 1e-6)
lam_S_diam = 2*np.pi / np.maximum(k_S_diam, 1e-6)

print(f"\nk_local (rad/mm) y lambda local (mm) a lo largo del diametro:")
print(f"  {'Nodo':>5} {'s(mm)':>6} {'r(mm)':>6} "
      f"{'k_U':>7} {'lam_U':>8} {'k_S':>7} {'lam_S':>8} {'ratio_S/U':>10}")
for i, n in enumerate(CAMINO_DIAM):
    rat = lam_S_diam[i] / max(lam_U_diam[i], 1e-3)
    print(f"  n{n:<4} {s_path[i]:>5.1f} {r_diam[i]:>5.1f} "
          f"{k_U_diam[i]:>6.3f}  {lam_U_diam[i]:>7.2f}  "
          f"{k_S_diam[i]:>6.3f}  {lam_S_diam[i]:>7.2f}  {rat:>+8.3f}")

# Factor de redshift global: lambda_centro / lambda_outer
# centro = n0 (index 3), outer-entry = n7 (index 1, primer salto desde inyeccion)
idx_outer = 1; idx_centro = 3
if not (np.isnan(lam_S_diam[idx_outer]) or np.isnan(lam_S_diam[idx_centro])):
    rs_S = lam_S_diam[idx_centro] / lam_S_diam[idx_outer]
    rs_U = lam_U_diam[idx_centro] / lam_U_diam[idx_outer]
    print(f"\nLambda(centro)/Lambda(outer):")
    print(f"  Uniforme:      {rs_U:.3f}  (deberia ~1.00 si lattice homogeneo)")
    print(f"  Schwarzschild: {rs_S:.3f}  (debe ser <1: blueshift local en pozo)")
    if rs_S < rs_U:
        print(f"  -> BLUESHIFT local en pozo (factor {rs_U/rs_S:.2f}x)")
        print(f"     Equivale a redshift GRAVITACIONAL visto desde el infinito")
    else:
        print(f"  -> sin efecto claro o sentido invertido (verificar)")


# ============================================================
# Figuras
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim D5 v2 — Redshift gravitatorio analogo (metodologia corregida)\n"
             f"Sonda CW {F_SONDA/1e6:.0f} MHz, R_term={R_TERM}Ohm matched, "
             f"ventana medida {T_WIN_ANALYSIS[0]:.0f}-{T_WIN_ANALYSIS[1]:.0f}ns",
             fontsize=11)

# (1) Trazas temporales en 3 nodos clave dentro de la ventana
ax = fig.add_subplot(2, 3, 1)
for n, c in [(INJ, "navy"), (0, "crimson"), (22, "darkgreen")]:
    ax.plot(time_S, datS[n]*1000, color=c, lw=0.8, alpha=0.8,
            label=f"n{n} (r={np.hypot(*COORDS[n])*1e3:.0f}mm)")
ax.axvspan(*T_WIN_ANALYSIS, alpha=0.15, color="gold", label="ventana medida")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V (mV)")
ax.set_title("CW Schwarzschild en 3 nodos clave\n(transitorio fuera de ventana)",
            fontsize=9)
ax.legend(fontsize=7); ax.set_xlim([200, 900])

# (2) Amplitud vs radio
ax = fig.add_subplot(2, 3, 2)
ax.plot(r_diam, [A_U_d[n]*1000 for n in CAMINO_DIAM], "o-",
        color="navy", lw=2, label="Uniforme")
ax.plot(r_diam, [A_S_d[n]*1000 for n in CAMINO_DIAM], "s-",
        color="crimson", lw=2, label="Schwarzschild")
ax.set_xlabel("Radio (mm)"); ax.set_ylabel("Amplitud CW (mV)")
ax.set_title("Amplitud a lo largo del diametro\n(focusing si Schw>Unif en r=0)",
             fontsize=9)
ax.legend(fontsize=8)

# (3) Fase desenvuelta vs s_path
ax = fig.add_subplot(2, 3, 3)
ax.plot(s_path, np.degrees(phi_U_diam - phi_U_diam[0]), "o-",
        color="navy", lw=2, label="Uniforme")
ax.plot(s_path, np.degrees(phi_S_diam - phi_S_diam[0]), "s-",
        color="crimson", lw=2, label="Schwarzschild")
ax.set_xlabel("Posicion en camino diametral (mm)")
ax.set_ylabel("Fase desenvuelta (deg) - phi(outer)")
ax.set_title("Fase de la sonda CW a lo largo del diametro\n"
            "slope mayor = k mayor = lambda menor", fontsize=9)
ax.legend(fontsize=8)
# Anotar nodos
for i, n in enumerate(CAMINO_DIAM):
    ax.annotate(f"n{n}", (s_path[i], np.degrees(phi_S_diam[i]-phi_S_diam[0])),
                fontsize=7, xytext=(2, 5), textcoords="offset points")

# (4) lambda local vs radio (diametro)
ax = fig.add_subplot(2, 3, 4)
# El camino diametral va de outer -> centro -> outer-opuesto. Para
# clarificar, usamos la coordenada radial signada: x_path
ax.plot(x_path, lam_U_diam, "o-", color="navy", lw=2, label="Uniforme")
ax.plot(x_path, lam_S_diam, "s-", color="crimson", lw=2, label="Schwarzschild")
ax.axvline(0, color="k", ls="--", lw=0.6, label="centro (r=0)")
ax.set_xlabel("Posicion radial signada (mm)")
ax.set_ylabel("lambda local (mm)")
ax.set_title("Lambda local extraida via fase + 3-pt regression\n"
            "blueshift = lambda MENOR cerca de r=0 en Schwarzschild",
            fontsize=9)
ax.legend(fontsize=8)
for i, n in enumerate(CAMINO_DIAM):
    ax.annotate(f"n{n}", (x_path[i], lam_S_diam[i]),
                fontsize=7, xytext=(0, 8), textcoords="offset points")

# (5) Validacion: camino tangencial (a r constante) NO debe mostrar
# variacion de lambda si la simetria angular es perfecta
ax = fig.add_subplot(2, 3, 5)
angles_t = np.array([n2d.np.arctan2(COORDS[n, 1], COORDS[n, 0])
                     for n in CAMINO_TANG])
angles_t = (np.degrees(angles_t) + 360) % 360
ax.plot(angles_t, [A_U_t[n]*1000 for n in CAMINO_TANG], "o-",
        color="navy", lw=2, label="Uniforme")
ax.plot(angles_t, [A_S_t[n]*1000 for n in CAMINO_TANG], "s-",
        color="crimson", lw=2, label="Schwarzschild")
ax.set_xlabel("Angulo del nodo (deg)")
ax.set_ylabel("Amplitud CW (mV)")
ax.set_title("Test de simetria angular (camino tangencial r=14mm)\n"
            "lambda local debe ser CONSTANTE en r=cte (test isotropia)",
            fontsize=9)
ax.legend(fontsize=8)

# (6) Mapa amplitud Schwarzschild
ax = fig.add_subplot(2, 3, 6)
for a, b in EDGES:
    ax.plot([COORDS[a, 0]*1e3, COORDS[b, 0]*1e3],
            [COORDS[a, 1]*1e3, COORDS[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
amps_n = np.zeros(N_NODES)
for n in range(N_NODES):
    aS, _ = iq_demod(time_S, datS[n], F_SONDA, T_WIN_ANALYSIS)
    amps_n[n] = aS
vu.peak_amplitude_map(COORDS, time_S, datS, ax=ax,
                     title="Mapa amplitud CW Schwarzschild\n"
                           "(percentil 95, sin saturacion)",
                     clip_percentile=92, t_window=T_WIN_ANALYSIS)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "D5_redshift.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()
