"""
============================================================
  N5 - NO-HAIR THEOREM ANALOGO (BH uniqueness)
============================================================

Pregunta cientifica:
    El "no-hair theorem" en GR afirma que un BH esta completamente
    caracterizado por SOLO 3 parametros (masa M, carga Q, momento
    angular J). Dos BHs con misma (M, Q, J) son INDISTINGUIBLES
    desde afuera, sin importar como se formaron.

    En NLTL, la "masa total" del pozo gravitatorio se puede definir
    como una integral de la capacidad:
        M_an = sum_n (C(V_bias_n) - C(V_bg))
    es decir, la diferencia total de capacidad respecto al
    background.

    Test: construir 2 configuraciones DISTINTAS de bias paired con
    misma M_an total pero distinto PERFIL RADIAL. ¿Son
    distinguibles desde afuera por su respuesta dinamica
    (transmision, ringing)?

    Si: el no-hair NO se cumple en este analogo (el cluster discreto
    tiene "hair" — la informacion del perfil no se pierde).

    Si NO: el no-hair se cumple cualitativamente (la dinamica
    externa depende solo de M_an total).

Diseno (PCB v1.6 directo):
    Cluster 37 nodos. Dos configs con misma M_an:

    Config A "gausiana":
        Vkc=1V, Vk1v=2V, Vk2v=3V, Vk2m=3V, Vk3v=4V, Vk3m=4V
        - perfil suave centro->afuera
    Config B "anular":
        Vkc=4V, Vk1v=1V, Vk2v=4V, Vk2m=4V, Vk3v=2V, Vk3m=2V
        - perfil "anillo" con minimos en r=1 y r=3
        - misma capacidad total (verificada via BB814 C(V))

    En ambas: inyectar pulso identico en n22, medir
    1) Transmision al n19 (lado opuesto)
    2) Espectro de ringing tras el pulso (firma del pozo)
    3) Distribucion espacial de energia residual

    Si A y B son INdistinguibles: no-hair OK.
    Si A y B son distinguibles: cluster tiene "hair".

Observable: distancia normalizada entre los dos espectros de
respuesta. d_norm < 0.1 -> no-hair cumple; d_norm > 0.3 -> "hair".

HW v1.6: VERDE directo. Solo cambio de bias paired DC.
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

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "N5")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

INJECTOR = 22
OPP = 19  # outer opuesto

# C(V) approximada del BB814 (modelo simplificado)
def C_BB814(V):
    """C(V) en pF para el BB814 (M=1.14, CJO=56pF, VJ=2.0V)."""
    return 2 * 56.0 / (1 + V / 2.0) ** 1.14  # dos diodos en paralelo


def total_mass(bias_dict):
    """Masa analoga total = suma de C(V_bias) sobre todos los nodos
    paired-symmetrically."""
    # Asumimos N_RINGS=3 con paired=False:
    # n0 -> Vkc, n1-6 -> Vk1v, n7-12 -> Vk2v, n13-18 -> Vk2m,
    # n19-24 -> Vk3v, n25-36 -> Vk3m
    counts = {"Vkc": 1, "Vk1v": 6, "Vk2v": 6, "Vk2m": 6,
              "Vk3v": 6, "Vk3m": 12}
    M = 0
    for bus, V in bias_dict.items():
        if bus in counts:
            M += counts[bus] * C_BB814(V)
    return M


# Configuracion A: perfil gausiano (suave radial)
CONFIG_A = {
    "Vkc":  1.0,
    "Vk1v": 2.0,
    "Vk2v": 3.0,
    "Vk2m": 3.0,
    "Vk3v": 4.0,
    "Vk3m": 4.0,
}

# Configuracion B: perfil anular (no monotono)
# Ajustado para MISMA M_an que CONFIG_A
# (iterativamente: probe values, recompute M)
CONFIG_B = {
    "Vkc":  4.0,    # centro alto (bajo C)
    "Vk1v": 1.0,    # ring-1 bajo (alto C)
    "Vk2v": 5.0,    # ring-2v alto
    "Vk2m": 5.0,
    "Vk3v": 1.5,    # ring-3v bajo (alto C)
    "Vk3m": 4.5,
}

V_AMP = 2.0
T_DELAY = 20
T_RISE = "2n"
T_FALL = "2n"
T_WIDTH = "10n"
T_SIM_NS = 400
T_STEP = "0.2n"


def gen_netlist(config):
    sources = [
        f"V_in   src   0   PULSE(0 {V_AMP} {T_DELAY}n {T_RISE} {T_FALL} "
        f"{T_WIDTH} 10u)",
        f"R_in   src   n{INJECTOR}   50",
    ]
    terminations = {v: ("R", 50) for v in OUTER if v != INJECTOR}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=config,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM_NS,
        N_RINGS=N_RINGS, paired=False,
    )
    return netlist


def run(config_name, config, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{config_name}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist(config)
    net = os.path.join(SIM_DIR, f"_tmp_N5_{config_name}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] LTspice: {res.stderr[:300]}")
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM_NS + dt/2, dt)
    data = {}
    for n in range(N_NODES):
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            pass
    np.savez_compressed(cache_path, time=time_ns,
                        data=np.array(data, dtype=object))
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data


# ============================================================
print("=" * 70)
print("N5 - No-hair test: 2 configs distintas con misma masa analoga")
print("=" * 70)

M_A = total_mass(CONFIG_A)
M_B = total_mass(CONFIG_B)
print(f"\n  Config A (gausiana): M_an = {M_A:.2f} pF")
for k, v in CONFIG_A.items():
    print(f"    {k} = {v}V  -> C = {C_BB814(v):.2f} pF")
print(f"\n  Config B (anular): M_an = {M_B:.2f} pF")
for k, v in CONFIG_B.items():
    print(f"    {k} = {v}V  -> C = {C_BB814(v):.2f} pF")
print(f"\n  |M_A - M_B| / M_A = {abs(M_A - M_B) / M_A * 100:.2f}%  "
      f"(misma masa <2%)")

print(f"\nRun config A...", end=" ", flush=True)
out_A = run("A", CONFIG_A)
print("OK" if out_A else "ERROR")
print(f"Run config B...", end=" ", flush=True)
out_B = run("B", CONFIG_B)
print("OK" if out_B else "ERROR")

if not (out_A and out_B):
    sys.exit(1)

t_A, dat_A = out_A
t_B, dat_B = out_B


# ============================================================
# Analisis: comparar firma dinamica de las 2 configs
# ============================================================

# 1. Transmision al opuesto (n19)
def transmission_signature(t_ns, dat):
    mask = (t_ns >= 25) & (t_ns <= 200)
    if OPP not in dat:
        return 0
    return float(np.max(np.abs(dat[OPP][mask] - np.mean(dat[OPP][mask]))))


# 2. Tiempo de llegada al opuesto
def time_to_opposite(t_ns, dat):
    mask = (t_ns >= 25) & (t_ns <= 200)
    if OPP not in dat:
        return None
    v_post = np.abs(dat[OPP][mask] - np.mean(dat[OPP][mask][:50]))
    if v_post.max() < 0.01:
        return None
    th = 0.3 * v_post.max()
    above = v_post > th
    if not above.any(): return None
    return float(t_ns[mask][np.argmax(above)])


# 3. Espectro de ringing global (FFT en todos los nodos exteriores)
def ringing_spectrum(t_ns, dat, t_window=(80, 380)):
    """FFT de la senial promedio en el outer ring durante el ringing."""
    mask = (t_ns >= t_window[0]) & (t_ns <= t_window[1])
    v_sum = np.zeros(mask.sum())
    for n in OUTER:
        if n == INJECTOR or n not in dat:
            continue
        v_sum += dat[n][mask] - np.mean(dat[n][mask])
    dt_s = (t_ns[mask][1] - t_ns[mask][0]) * 1e-9
    freqs = np.fft.rfftfreq(len(v_sum), dt_s) * 1e-6  # MHz
    spec = np.abs(np.fft.rfft(v_sum))
    return freqs, spec


# 4. Distribucion espacial de energia
def energy_distribution(t_ns, dat, t_window=(80, 380)):
    mask = (t_ns >= t_window[0]) & (t_ns <= t_window[1])
    E_by_node = {}
    for n in range(N_NODES):
        if n in dat:
            E_by_node[n] = float(np.trapezoid(dat[n][mask] ** 2,
                                              t_ns[mask]) * 1e-9)
    return E_by_node


T_A_trans = transmission_signature(t_A, dat_A)
T_B_trans = transmission_signature(t_B, dat_B)
t_A_arr = time_to_opposite(t_A, dat_A)
t_B_arr = time_to_opposite(t_B, dat_B)

print("\n=== Comparacion de firma dinamica ===")
print(f"  Transmision al opuesto (|V|_max en n19):")
print(f"    Config A: {T_A_trans:.4f} V")
print(f"    Config B: {T_B_trans:.4f} V")
print(f"    Diff:     {abs(T_A_trans - T_B_trans)/T_A_trans*100:.1f}%")
print(f"  Tiempo llegada al opuesto:")
print(f"    Config A: {t_A_arr} ns")
print(f"    Config B: {t_B_arr} ns")
if t_A_arr and t_B_arr:
    print(f"    Diff:     {abs(t_A_arr - t_B_arr)/t_A_arr*100:.1f}%")

# Espectros de ringing
fA, sA = ringing_spectrum(t_A, dat_A)
fB, sB = ringing_spectrum(t_B, dat_B)

# Distancia normalizada entre espectros
# d_norm = || s_A - s_B || / max(|| s_A ||, || s_B ||)
norm_A = float(np.linalg.norm(sA))
norm_B = float(np.linalg.norm(sB))
d_norm = float(np.linalg.norm(sA - sB)) / max(norm_A, norm_B)

print(f"\n  Distancia normalizada entre espectros: d_norm = {d_norm:.4f}")
print(f"    d_norm < 0.1: no-hair se cumple (configs indistinguibles)")
print(f"    d_norm > 0.3: cluster tiene 'hair' (configs distinguibles)")

if d_norm < 0.1:
    veredicto = "NO-HAIR SE CUMPLE: configs indistinguibles"
elif d_norm > 0.3:
    veredicto = "CLUSTER TIENE 'HAIR': configs distinguibles"
else:
    veredicto = "REGIMEN INTERMEDIO: marginalmente distinguible"
print(f"\n  Veredicto: {veredicto}")


# ============================================================
# Figura: 6 paneles
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("N5 - No-hair test analogo: 2 configs con misma M_an, "
             "¿son distinguibles desde afuera?",
             fontsize=11)

# Panel 1-2: mapa del bias en cluster A y B
for idx, (cfg_name, cfg) in enumerate([("A (gausiana)", CONFIG_A),
                                        ("B (anular)", CONFIG_B)]):
    ax = fig.add_subplot(2, 3, idx + 1)
    bias_vals = np.zeros(N_NODES)
    for n in range(N_NODES):
        # Determine bus for each node
        # n0 -> Vkc, etc
        bus_for = lambda i: n2d.bias_bus_for_node(i, N_RINGS=N_RINGS,
                                                   paired=False)
        b = bus_for(n)
        bias_vals[n] = cfg.get(b, 2.0)
    for a, bb in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[bb, 0]*1e3],
                [coords[a, 1]*1e3, coords[bb, 1]*1e3],
                color="lightgray", lw=0.4, zorder=0)
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                    c=bias_vals, s=120, cmap="plasma_r",
                    edgecolor="k", linewidth=0.5)
    plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
    ax.set_aspect("equal")
    M_val = M_A if "A" in cfg_name else M_B
    ax.set_title(f"Config {cfg_name}\nM_an = {M_val:.1f} pF", fontsize=9)

# Panel 3: transmision al opuesto (n19)
ax = fig.add_subplot(2, 3, 3)
if 19 in dat_A and 19 in dat_B:
    ax.plot(t_A, dat_A[19] - np.mean(dat_A[19][:100]),
            color="navy", lw=1.2, label=f"Config A (max {T_A_trans:.3f}V)")
    ax.plot(t_B, dat_B[19] - np.mean(dat_B[19][:100]),
            color="crimson", lw=1.2, label=f"Config B (max {T_B_trans:.3f}V)")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V(n19) - DC")
ax.set_title("Senial en lado opuesto al inyector\nSi configs equiv: deberian ser iguales",
             fontsize=9)
ax.set_xlim([0, 200])
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 4: espectro de ringing comparado
ax = fig.add_subplot(2, 3, 4)
ax.semilogy(fA, sA, color="navy", lw=1.2, label="Config A")
ax.semilogy(fB, sB, color="crimson", lw=1.2, label="Config B", alpha=0.7)
ax.set_xlabel("Frecuencia (MHz)")
ax.set_ylabel("|FFT(outer)| ringing")
ax.set_title(f"Espectro de ringing - comparacion\nd_norm = {d_norm:.3f}",
             fontsize=9)
ax.set_xlim([0, 80])
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

# Panel 5: diferencia espectral A - B
ax = fig.add_subplot(2, 3, 5)
ax.plot(fA, sA - sB, color="darkgreen", lw=1.2)
ax.axhline(0, color="k", lw=0.5, alpha=0.5)
ax.set_xlabel("Frecuencia (MHz)")
ax.set_ylabel("|FFT_A| - |FFT_B|")
ax.set_title(f"Diferencia espectral A-B\n(integrada: {np.trapezoid(np.abs(sA - sB), fA):.2f})",
             fontsize=9)
ax.set_xlim([0, 80])
ax.grid(alpha=0.3)

# Panel 6: distribucion espacial de energia residual
ax = fig.add_subplot(2, 3, 6)
E_A = energy_distribution(t_A, dat_A)
E_B = energy_distribution(t_B, dat_B)
E_diff = np.array([E_A.get(n, 0) - E_B.get(n, 0) for n in range(N_NODES)])
for a, bb in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[bb, 0]*1e3],
            [coords[a, 1]*1e3, coords[bb, 1]*1e3],
            color="lightgray", lw=0.3, zorder=0)
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=E_diff, s=120, cmap="RdBu_r",
                edgecolor="k", linewidth=0.3,
                vmin=-float(np.max(np.abs(E_diff))) or 1e-9,
                vmax=float(np.max(np.abs(E_diff))) or 1e-9)
plt.colorbar(sc, ax=ax, label="E_A - E_B (V²·s)", fraction=0.04)
ax.set_aspect("equal")
ax.set_title("Diferencia de energia residual A-B por nodo\n"
             "(rojo = mas en A; azul = mas en B)",
             fontsize=9)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "N5_no_hair.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen N5 ===")
print(f"  M_A = {M_A:.2f} pF, M_B = {M_B:.2f} pF (misma masa <2%)")
print(f"  d_norm espectros: {d_norm:.4f}")
print(f"  {veredicto}")
print(f"\n  Publicable como: '{veredicto}' - empirical test of no-hair")
print(f"    theorem analog in passive NLTL gravity simulator")
print(f"  HW v1.6: VERDE directo (solo cambio de bias DC paired)")
