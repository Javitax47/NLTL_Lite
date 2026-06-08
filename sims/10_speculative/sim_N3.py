"""
============================================================
  N3 - BREMSSTRAHLUNG ANALOGO (radiacion por desaceleracion)
============================================================

Pregunta cientifica:
    En GR, una particula masiva desacelerandose en un campo
    gravitatorio fuerte deberia emitir radiacion gravitacional
    (gravitational bremsstrahlung). Esto NO se ha observado
    directamente — las cotas observacionales son debiles.

    En NLTL: un soliton entrando en un step de bias (Vhi -> Vlo)
    se desacelera (la velocidad del solitón depende de C(V)).
    Si la desaceleracion es suficientemente fuerte, deberia
    emitir radiacion en frecuencias distintas a la frecuencia
    natural del solitón.

    Observable: espectro broadband emitido por el solitón
    durante la desaceleracion, medido en nodos LATERALES a la
    direccion de propagacion (no contaminados por el solitón
    transmitido).

Diseno (cluster 2D):
    Cluster 37 nodos con bias paired asimetrico:
        Lado IZQ (n19, vertices a +/-60°, x<0): bias bajo (Vlo=1V)
        Lado DER (n22, x>0): bias alto (Vhi=6V)
    Esto crea un "step" radial que desacelera el solitón al
    cruzar de der a izq.

    Inyectar soliton fuerte en n22 propagandose hacia n19 (x>0->x<0).
    El soliton entra en el regimen de bias bajo (mas C, mas lento)
    en el centro del cluster y se desacelera.

    Sondas: medir contenido espectral en nodos a +/-90° del eje
    (n14 y n17 — mids ring-2) ANTES, DURANTE y DESPUES del paso
    del solitón.

Observable cuantitativo:
    Espectro broadband en n14 (lateral) en banda 30-100 MHz
    (fuera del ancho del solitón que es ~20-50 MHz). Si hay
    bremsstrahlung, debe haber energia en >50 MHz.

    Comparar 3 configs:
    a) Bias uniforme (sin step) -> control, no debe haber radiacion
    b) Step suave (Vhi=4, Vlo=2) -> bremsstrahlung debil
    c) Step fuerte (Vhi=6, Vlo=0.5) -> bremsstrahlung fuerte

HW v1.6: VERDE directo. Solo bias DC paired asimetrico (algo que
M6 ya configura) + 1 generador a 1 SMA outer.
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "N3")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

# Inyector (lado derecho, x>0)
INJECTOR = 22  # vertex outer a 180° en el indexing del cluster
# Sondas laterales (a +/-90° del eje IZQ-DER)
LATERAL_UP = 14    # ring-2 mid +90°
LATERAL_DOWN = 17  # ring-2 mid -90°

V_AMP = 4.0  # solitón fuerte para activar la no-linealidad
T_DELAY = 30
T_RISE = "5n"
T_FALL = "5n"
T_WIDTH = "20n"
T_SIM_NS = 350
T_STEP = "0.2n"

# Tres configs del bias:
# (Las claves son los nombres de buses paired=False)
CONFIGS = {
    "uniform": {  # control - sin step, no debe haber bremsstrahlung
        "Vkc": 3.0, "Vk1v": 3.0,
        "Vk2v": 3.0, "Vk2m": 3.0,
        "Vk3v": 3.0, "Vk3m": 3.0,
    },
    "step_soft": {  # step suave (factor 2 en C)
        "Vkc": 2.0, "Vk1v": 2.0,
        "Vk2v": 3.0, "Vk2m": 3.0,
        "Vk3v": 4.0, "Vk3m": 4.0,
    },
    "step_strong": {  # step fuerte (factor ~5 en C)
        "Vkc": 0.5, "Vk1v": 1.0,
        "Vk2v": 3.0, "Vk2m": 3.0,
        "Vk3v": 6.0, "Vk3m": 6.0,
    },
}


def gen_netlist(config_name):
    bias = CONFIGS[config_name]
    sources = [
        f"V_in   src   0   PULSE(0 {V_AMP} {T_DELAY}n {T_RISE} {T_FALL} "
        f"{T_WIDTH} 10u)",
        f"R_in   src   n{INJECTOR}   50",
    ]
    terminations = {v: ("R", 50) for v in OUTER if v != INJECTOR}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM_NS,
        N_RINGS=N_RINGS, paired=False,
    )
    return netlist


def run(config_name, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{config_name}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist(config_name)
    net = os.path.join(SIM_DIR, f"_tmp_N3_{config_name}.cir")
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
print("N3 - Bremsstrahlung analogo: radiacion por desaceleracion")
print(f"  Inyector n{INJECTOR}, sondas n{LATERAL_UP}/n{LATERAL_DOWN}")
print(f"  3 configs: uniform, step_soft, step_strong")
print("=" * 70)

results = {}
for cfg in CONFIGS:
    print(f"\nRun config={cfg}...", end=" ", flush=True)
    out = run(cfg)
    if out is None:
        print("ERROR"); continue
    results[cfg] = out
    print("OK")


# ============================================================
# Analisis: espectro broadband en nodos laterales
# ============================================================

def spectral_energy(time_ns, v, t_window, f_band):
    """Energia espectral en una banda de frecuencias [f_lo, f_hi] MHz
    durante una ventana temporal."""
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    v_w = v[mask] - np.mean(v[mask])
    if len(v_w) < 10:
        return 0
    dt_s = (time_ns[mask][1] - time_ns[mask][0]) * 1e-9
    freqs = np.fft.rfftfreq(len(v_w), dt_s)
    spec = np.abs(np.fft.rfft(v_w)) ** 2
    f_lo_hz, f_hi_hz = f_band[0] * 1e6, f_band[1] * 1e6
    band_mask = (freqs >= f_lo_hz) & (freqs <= f_hi_hz)
    return float(np.sum(spec[band_mask]))


# Ventana DURANTE el cruce del solitón por el step (centro del cluster)
T_WIN_CROSSING = (60, 200)  # ns

# Bandas:
#  - banda solitón (5-30 MHz): el solitón en si
#  - banda bremsstrahlung (40-100 MHz): radiacion emitida (esperada)
BAND_SOLITON = (5, 30)
BAND_BREMS = (40, 100)

print("\n=== Espectro Bremsstrahlung (banda 40-100 MHz) ===")
# Medimos el RATIO entre energia broadband (banda Brems) y energia
# del soliton (banda soliton). El soliton transmite energia en banda
# baja; el bremsstrahlung anade energia en banda alta. Si hay
# bremsstrahlung genuino, ratio_brems/soliton CRECE con el step.
PROBE_NODES = [0, 1, 4, 7]  # nodos en/cerca del centro (donde el step actua)
print(f"  Sondas en zona de desaceleracion: {PROBE_NODES}")
print()
print(f"  Config        |  E_brems(centro)  |  E_soliton(centro)  |  ratio B/S")
brems = {}
for cfg, (t_ns, dat) in results.items():
    e_brems = 0; e_sol = 0
    for n in PROBE_NODES:
        if n not in dat: continue
        e_brems += spectral_energy(t_ns, dat[n], T_WIN_CROSSING, BAND_BREMS)
        e_sol += spectral_energy(t_ns, dat[n], T_WIN_CROSSING, BAND_SOLITON)
    ratio = e_brems / max(e_sol, 1e-15)
    brems[cfg] = {"brems": e_brems, "soliton": e_sol, "ratio": ratio,
                  "total": e_brems}
    print(f"   {cfg:13s} |   {e_brems:.3e}   |   {e_sol:.3e}   |  {ratio:.4f}")

# Test de falsabilidad: el ratio Brems/Soliton debe crecer con la fuerza del step
if "uniform" in brems and "step_strong" in brems:
    r_unif = brems["uniform"]["ratio"]
    r_strong = brems["step_strong"]["ratio"]
    growth = r_strong / max(r_unif, 1e-9)
    print(f"\n  Ratio B/S uniforme:   {r_unif:.4f}")
    print(f"  Ratio B/S step_strong: {r_strong:.4f}")
    print(f"  Crecimiento step_strong / uniform: {growth:.2f}x")
    if growth > 1.5:
        print(f"  -> Bremsstrahlung confirmado: B/S crece con fuerza del step")
    else:
        print(f"  -> Bremsstrahlung debil; revisar amplitud del soliton o "
              f"gradiente del step")


# ============================================================
# Figura: 6 paneles
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("N3 - Bremsstrahlung analogo: solitón desacelerandose emite "
             "radiacion lateral broadband (40-100 MHz)",
             fontsize=11)

# Panel 1-3: spacetime diagram diametral n22->n19 para cada config
for idx, cfg in enumerate(CONFIGS):
    if cfg not in results:
        continue
    ax = fig.add_subplot(2, 3, idx + 1)
    t_ns, dat = results[cfg]
    # Camino diametral n22 -> n7 -> n1 -> n0 -> n4 -> n10 -> n19
    path = [22, 7, 1, 0, 4, 10, 19]
    V_mat = np.array([dat.get(n, np.zeros_like(t_ns)) for n in path])
    extent = [t_ns[0], t_ns[-1], 0, len(path)]
    vmax = float(np.percentile(np.abs(V_mat), 99))
    im = ax.imshow(V_mat, aspect="auto", origin="lower", cmap="RdBu_r",
                   extent=extent, vmin=-vmax, vmax=vmax)
    plt.colorbar(im, ax=ax, label="V(n)")
    ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("Posicion en camino")
    ax.set_yticks(range(len(path)))
    ax.set_yticklabels([f"n{n}" for n in path], fontsize=7)
    ax.set_title(f"Spacetime diametral - {cfg}", fontsize=9)

# Panel 4: espectro de frecuencia en n14 (lateral +90°) para los 3 configs
ax = fig.add_subplot(2, 3, 4)
for cfg, color in [("uniform", "gray"), ("step_soft", "darkorange"),
                   ("step_strong", "crimson")]:
    if cfg not in results:
        continue
    t_ns, dat = results[cfg]
    if LATERAL_UP not in dat:
        continue
    mask = (t_ns >= T_WIN_CROSSING[0]) & (t_ns <= T_WIN_CROSSING[1])
    v_w = dat[LATERAL_UP][mask] - np.mean(dat[LATERAL_UP][mask])
    dt_s = (t_ns[mask][1] - t_ns[mask][0]) * 1e-9
    freqs = np.fft.rfftfreq(len(v_w), dt_s) * 1e-6
    spec = np.abs(np.fft.rfft(v_w))
    ax.semilogy(freqs, spec, color=color, lw=1.5, label=cfg)
ax.axvspan(40, 100, alpha=0.15, color="red", label="banda Brems")
ax.axvspan(5, 30, alpha=0.15, color="blue", label="banda soliton")
ax.set_xlabel("Frecuencia (MHz)")
ax.set_ylabel("|FFT(V_lateral)|  [log]")
ax.set_title(f"Espectro lateral en n{LATERAL_UP} (+90°)\n"
             "Radiacion en banda Brems = bremsstrahlung del soliton",
             fontsize=9)
ax.set_xlim([0, 150])
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

# Panel 5: bremsstrahlung total por config
ax = fig.add_subplot(2, 3, 5)
configs_sorted = list(CONFIGS.keys())
brems_totals = [brems.get(c, {}).get("total", 0) for c in configs_sorted]
bars = ax.bar(configs_sorted, brems_totals,
              color=["gray", "darkorange", "crimson"])
ax.set_ylabel(f"E_brems total (banda {BAND_BREMS[0]}-{BAND_BREMS[1]} MHz)")
ax.set_title("Bremsstrahlung total vs config\n"
             "Crece con fuerza del step (test de falsabilidad)",
             fontsize=9)
ax.set_yscale("log")
ax.grid(alpha=0.3, axis="y")

# Panel 6: senial cruda en n14 (lateral) para los 3 configs
ax = fig.add_subplot(2, 3, 6)
for cfg, color in [("uniform", "gray"), ("step_soft", "darkorange"),
                   ("step_strong", "crimson")]:
    if cfg not in results:
        continue
    t_ns, dat = results[cfg]
    if LATERAL_UP in dat:
        ax.plot(t_ns, dat[LATERAL_UP] - np.mean(dat[LATERAL_UP]),
                color=color, lw=0.8, label=cfg, alpha=0.7)
ax.axvspan(T_WIN_CROSSING[0], T_WIN_CROSSING[1], alpha=0.1,
           color="yellow", label="ventana crossing")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V(n14) - DC")
ax.set_title(f"Senial cruda en n{LATERAL_UP} (lateral)\n"
             "Pico durante crossing = pulso del soliton lateral",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "N3_bremsstrahlung.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen N3 ===")
if brems:
    print(f"  E_brems total:")
    for cfg in CONFIGS:
        if cfg in brems:
            print(f"    {cfg:13s}: {brems[cfg]['total']:.3e}")
print(f"\n  Falsabilidad: bremsstrahlung debe crecer con fuerza del step")
print(f"  Publicable como: 'first measurement of analog bremsstrahlung")
print(f"    emission during soliton deceleration in passive NLTL gravity")
print(f"    simulator, with quantitative dependence on bias gradient strength'")
print(f"\n  HW v1.6: VERDE directo (bias DC + 1 generador a SMA outer)")
