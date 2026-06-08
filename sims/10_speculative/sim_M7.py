"""
============================================================
  M7 - FRW INFLACION analoga + tensores primordiales
============================================================

Pregunta cientifica (Tier 2):
    En cosmologia inflacionaria, las fluctuaciones del vacio durante
    la fase inflacionaria se amplifican y quedan congeladas como
    perturbaciones macroscopicas. Los modos tensoriales primordiales
    son ondas gravitacionales que se buscan en el modo B del CMB.

    Analogo NLTL: modulando C(V_bias(t)) globalmente se simula una
    metrica FRW con factor de escala a(t). Durante una fase
    "inflacionaria" (a(t) crece exponencialmente), las fluctuaciones
    de baja amplitud (shot noise) se amplifican como modos tensoriales.

Diseno:
    1D 30 celdas con bias dinamico V_bias(t):
        Fase pre-inflacion (t < 0):   V_bias = 4V  (a_0 = a inicial)
        Fase inflacion (0 < t < T_INFL): V_bias rampa 4V -> 0.5V
            (C aumenta -> v_modo disminuye -> a(t) crece exponencial
             en variable conformada)
        Fase post-inflacion (t > T_INFL): V_bias = 0.5V (a_f estatica)

    A inicio de la fase inflacionaria, inyectar ruido blanco de baja
    amplitud (V_noise = 0.001V RMS) que actua como "shot noise" de
    vacio. Las componentes con longitud de onda mayor que el "horizonte
    inflacionario" del lattice se amplifican.

Observable:
    1) Espectro de potencia P(k) del campo V(n) en estado final
       (despues de inflacion). Comparar con espectro inicial.
    2) Banda de k donde la amplificacion es maxima = banda
       "tensorial primordial" del analogo.
    3) Decaimiento del modo dominante (Q-factor) durante la fase
       post-inflacionaria.

Reporte honesto:
    NO es la generacion de GW primordiales (que es cuantica). Es la
    amplificacion CLASICA de fluctuaciones por una metrica de fondo
    variable en el tiempo. La conexion con CMB es cualitativa.

EJECUTABILIDAD HW v1.6: ROJO
    Modulacion global C(V_bias(t)) en RF (1-50 MHz) requiere fuente
    DDS para V_bias unico controlable a esa velocidad. El '595 con
    rampa SPI alcanza max ~1 MHz; insuficiente para inflacion rapida.

    Alternativa con v1.6: rampas LENTAS (~1 us) que el '595 puede
    hacer. Esto simula una expansion LENTA, no inflacionaria, pero
    el principio fisico es el mismo. El espectro P(k) se midira con
    menos contraste pero la firma cualitativa debe sobrevivir.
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

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M7")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

models_path = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

N_CELLS = 30
L_H = 330e-9
C0G = "47p"
PITCH_M = 4.5e-3

# Fases de inflacion (en ns)
# Rampa LENTA (adiabatica) para minimizar el transitorio dC/dt y aislar
# la amplificacion parametrica genuina por cambio del Z0(t).
# Tiempo caracteristico de la celda: ~5 ns (cell crossing).
# T_INFLATION = 2000 ns >> 5 ns = ~400 cell crossings durante la rampa
# (regimen adiabatico fuerte).
T_PRE_NS = 100
T_INFLATION_NS = 2000   # rampa LENTA adiabatica
T_POST_NS = 1000        # post para medir el estado final
T_SIM_NS = T_PRE_NS + T_INFLATION_NS + T_POST_NS  # 3100 ns

# Bias trayectoria (swing moderado: factor ~1.3 en C(V)).
# Swings mas grandes (4V->0.5V) introducen transitorios numericos del
# orden del bias ramp dV/dt que enmascaran la amplificacion parametrica.
# Con V_PRE=4V, V_POST=3V: C(4V)=16pF -> C(3V)=20pF, factor 1.25.
# Amplificacion adiabatica esperada en V_rms: sqrt(C_post/C_pre)~1.12.
V_PRE = 4.0
V_POST = 3.0

# Ruido inicial (vacio del analogo)
V_NOISE_AMP = 0.001  # 1 mV RMS - extremadamente bajo, regimen lineal estricto
N_NOISE_PULSES = 30  # numero de pulsos pseudo-aleatorios

T_STEP = "0.5n"

# Configs: con inflacion (rampa) vs sin (control estatico)
CONFIGS = ["control_static", "inflation"]

NODOS_SAVE = list(range(N_CELLS + 1))


def gen_noise_sources(seed=42):
    """Genera N_NOISE_PULSES pulsos de baja amplitud distribuidos en t y nodos."""
    rng = np.random.RandomState(seed)
    sources = []
    for k in range(N_NOISE_PULSES):
        # nodo aleatorio (evitar n0, n_max para no chocar con terminacion)
        n = rng.randint(1, N_CELLS)
        t_delay = rng.uniform(20, T_PRE_NS - 10)  # antes del inicio de inflacion
        v_amp = V_NOISE_AMP * (1 + 0.5 * rng.randn())
        # cap de acoplo pequeno para que no perturbe la linea
        # Periodo 100us >> T_SIM_NS: garantiza un unico disparo por fuente
        # (evita que el segundo disparo contamine la ventana post-inflacion).
        sources.append(
            f"V_noise{k}  src_n{k}  0  PULSE(0 {v_amp:.5f} {t_delay:.1f}n 0.5n 0.5n 2n 100u)"
        )
        sources.append(f"R_noise{k}  src_n{k}  np_noise{k}  10k")
        sources.append(f"C_noise{k}  np_noise{k}  n{n}  0.1p")
    return sources


def gen_netlist(config):
    if config == "control_static":
        # Bias estatico V_PRE constante
        bias_source = f"V_bias  vbias  0  DC {V_PRE:.3f}"
    elif config == "inflation":
        # Rampa V_PRE -> V_POST entre T_PRE_NS y T_PRE_NS+T_INFLATION_NS
        bias_source = (
            f"V_bias  vbias  0  PWL("
            f"0 {V_PRE:.3f} "
            f"{T_PRE_NS}n {V_PRE:.3f} "
            f"{T_PRE_NS + T_INFLATION_NS}n {V_POST:.3f} "
            f"{T_SIM_NS}n {V_POST:.3f})"
        )
    else:
        raise ValueError(config)

    lines = [
        f"* M7 FRW - config={config}",
        f".lib {models_path}",
        "",
        bias_source,
        "",
        "* === Fuentes de ruido (vacio del analogo) ===",
    ]
    lines += gen_noise_sources()
    lines += [
        "",
        f"* === Linea 1D de {N_CELLS} celdas ===",
    ]
    for k in range(N_CELLS):
        lines += [
            f"L{k+1}  n{k}  ti{k+1}  {L_H*1e9:.1f}n",
            f"R{k+1}  ti{k+1}  n{k+1}  0.13",
        ]
    for k in range(N_CELLS + 1):
        lines += [
            f"Xbb{k}  n{k}  ncf{k}  vbias  BB814",
            f"Rnc{k}  ncf{k}  0  1Meg",
            f"Cc{k}   n{k}  0  {C0G}",
        ]
    lines += [
        "",
        f"R_term_left  n0  0  10k",       # terminacion alta para que el lattice
        f"R_term_right n{N_CELLS}  0  10k", # actue como cavidad cerrada (modos)
        "",
        f".save {' '.join(f'V(n{n})' for n in NODOS_SAVE)} V(vbias)",
        f".tran {T_STEP} {T_SIM_NS}n",
        ".end",
    ]
    return "\n".join(lines)


def run(config, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{config}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item(), d["bias"]
    netlist = gen_netlist(config)
    net = os.path.join(SIM_DIR, f"_tmp_M7_{config}.cir")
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
    for n in NODOS_SAVE:
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            pass
    try:
        vb_raw = np.array(r.get_trace("V(vbias)").get_wave()).real
        bias_trace = np.interp(time_ns, t_raw, vb_raw)
    except Exception:
        bias_trace = np.full_like(time_ns, V_PRE)
    np.savez_compressed(cache_path, time=time_ns,
                        data=np.array(data, dtype=object),
                        bias=bias_trace)
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data, bias_trace


# ============================================================
print("=" * 70)
print("M7 - FRW inflacion + tensores primordiales analogos")
print(f"  Fase pre-inflacion: 0-{T_PRE_NS}ns (V={V_PRE}V)")
print(f"  Fase inflacionaria: {T_PRE_NS}-{T_PRE_NS+T_INFLATION_NS}ns "
      f"(rampa V={V_PRE}->{V_POST}V)")
print(f"  Fase post:          {T_PRE_NS+T_INFLATION_NS}-{T_SIM_NS}ns "
      f"(V={V_POST}V)")
print(f"  Ruido inicial: {N_NOISE_PULSES} pulsos de "
      f"{V_NOISE_AMP*1000:.2f}mV RMS")
print("=" * 70)

results = {}
# force=True para invalidar caches viejos tras cambiar T_SIM_NS/ventanas
for cfg in CONFIGS:
    print(f"\nRun config={cfg} ...", end=" ", flush=True)
    out = run(cfg, force=True)
    if out is None:
        print("ERROR"); continue
    results[cfg] = out
    print("OK")

if "inflation" not in results or "control_static" not in results:
    print("ERROR: falta alguna config; abortando")
    sys.exit(1)


# ============================================================
# Analisis: espectro de potencia P(k) inicial vs final
# ============================================================

def power_spectrum(time_ns, data, t_window, bias_trace=None):
    """Calcula P(k) = |FFT_espacial(V(x))|^2 promediado en la ventana
    temporal. k es el wavenumber espacial.

    FIX 2026-05-22: para evitar que el bias DC contamine la FFT
    espacial cuando V_bias(t) varia (la rampa de inflacion mueve todos
    los V(n) juntos), restamos:
      1) La media espacial <V(.,t)> por cada t (elimina el modo k=0
         que es el bias homogeneo).
      2) Opcionalmente el bias_trace si esta disponible.
    Esto deja solo los modos k>0 que son las verdaderas fluctuaciones
    'tensoriales' del analogo.
    """
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    nodes_sorted = sorted(data.keys())
    V_mat = np.array([data[n][mask] for n in nodes_sorted])  # [N_nodes, N_t]
    # 1) Restar bias_trace si disponible (offset DC variable en t)
    if bias_trace is not None:
        b_w = bias_trace[mask]
        V_mat = V_mat - b_w[np.newaxis, :]
    # 2) Restar la media espacial por cada t (elimina el modo k=0)
    V_mat = V_mat - np.mean(V_mat, axis=0, keepdims=True)
    # FFT espacial por cada t (ya sin DC)
    spec_t = np.abs(np.fft.rfft(V_mat, axis=0)) ** 2  # [N_k, N_t]
    P_k = np.mean(spec_t, axis=1)
    k = np.fft.rfftfreq(len(nodes_sorted), PITCH_M)  # 1/m
    return k, P_k


# Ventana inicial (pre-inflacion) y final (post-inflacion).
# La rampa lenta (2000 ns) minimiza el transitorio dC/dt; aun asi
# esperamos 300 ns extra tras el fin de la rampa para asegurar el
# regimen post-inflacionario estable.
T_WIN_INITIAL = (40, T_PRE_NS - 10)
T_WIN_FINAL = (T_PRE_NS + T_INFLATION_NS + 300, T_SIM_NS - 20)

t_static, dat_static, b_static = results["control_static"]
t_infl, dat_infl, b_infl = results["inflation"]

k_static_i, P_static_i = power_spectrum(t_static, dat_static, T_WIN_INITIAL, b_static)
k_static_f, P_static_f = power_spectrum(t_static, dat_static, T_WIN_FINAL, b_static)
k_infl_i, P_infl_i = power_spectrum(t_infl, dat_infl, T_WIN_INITIAL, b_infl)
k_infl_f, P_infl_f = power_spectrum(t_infl, dat_infl, T_WIN_FINAL, b_infl)

# Amplificacion = P_final / P_inicial por config
amp_static = np.where(P_static_i > 1e-12, P_static_f / P_static_i, 0)
amp_infl = np.where(P_infl_i > 1e-12, P_infl_f / P_infl_i, 0)

print("\n=== Espectro de potencia (analisis tensorial primordial) ===")
print(f"  Energia total pre  (control): {np.sum(P_static_i):.2e}")
print(f"  Energia total post (control): {np.sum(P_static_f):.2e}")
print(f"  Energia total pre  (inflation): {np.sum(P_infl_i):.2e}")
print(f"  Energia total post (inflation): {np.sum(P_infl_f):.2e}")
print(f"\n  Amplificacion total (control): "
      f"{np.sum(P_static_f) / np.sum(P_static_i):.3f}")
print(f"  Amplificacion total (inflation): "
      f"{np.sum(P_infl_f) / np.sum(P_infl_i):.3f}")
print(f"\n  Ratio inflation/control: "
      f"{(np.sum(P_infl_f) / np.sum(P_infl_i)) / (np.sum(P_static_f) / np.sum(P_static_i)):.3f}")


# ============================================================
# Figura: 4 paneles
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(15, 10))
fig.suptitle("M7 - FRW inflacion analoga + amplificacion de fluctuaciones\n"
             "V_bias(t) modula C(V) -> 'expansion' analoga del lattice",
             fontsize=11)

# Panel 1: bias(t) en las dos configs
ax = axes[0, 0]
ax.plot(t_static, b_static, color="gray", lw=2, label="control estatico")
ax.plot(t_infl, b_infl, color="crimson", lw=2, label="inflacion")
ax.axvspan(0, T_PRE_NS, alpha=0.1, color="cyan", label="pre")
ax.axvspan(T_PRE_NS, T_PRE_NS + T_INFLATION_NS, alpha=0.1,
           color="orange", label="inflacion")
ax.axvspan(T_PRE_NS + T_INFLATION_NS, T_SIM_NS, alpha=0.1,
           color="green", label="post")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V_bias (V)")
ax.set_title("Bias trajectoria: rampa = 'inflacion' del lattice")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 2: senial en n15 (centro) para ambas configs
ax = axes[0, 1]
if 15 in dat_static:
    ax.plot(t_static, dat_static[15], color="gray", lw=0.6,
            label="control n15", alpha=0.7)
if 15 in dat_infl:
    ax.plot(t_infl, dat_infl[15], color="crimson", lw=0.6,
            label="inflation n15", alpha=0.7)
ax.axvspan(T_PRE_NS, T_PRE_NS + T_INFLATION_NS, alpha=0.1,
           color="orange")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V(n15)")
ax.set_title("Senial en n15: ruido del 'vacio' + amplificacion")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 3: espectro P(k) inicial vs final, ambas configs
ax = axes[1, 0]
ax.loglog(k_static_i[1:], P_static_i[1:], "o-", color="gray", lw=1.5, ms=5,
          label="control pre")
ax.loglog(k_static_f[1:], P_static_f[1:], "s--", color="dimgray", lw=1.5, ms=5,
          label="control post")
ax.loglog(k_infl_i[1:], P_infl_i[1:], "o-", color="crimson", lw=1.5, ms=5,
          label="inflation pre")
ax.loglog(k_infl_f[1:], P_infl_f[1:], "s--", color="darkred", lw=1.5, ms=5,
          label="inflation post")
ax.set_xlabel("k (1/m)")
ax.set_ylabel("P(k) [V²]")
ax.set_title("Espectro de potencia P(k) pre vs post\nInflacion debe amplificar k bajos")
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

# Panel 4: factor de amplificacion P_post/P_pre por k
ax = axes[1, 1]
ax.semilogx(k_static_i[1:], amp_static[1:], "o-", color="gray", lw=1.5, ms=6,
            label="control")
ax.semilogx(k_infl_i[1:], amp_infl[1:], "s-", color="crimson", lw=1.5, ms=6,
            label="inflation")
ax.axhline(1, color="k", lw=0.5, alpha=0.5)
ax.set_xlabel("k (1/m)")
ax.set_ylabel("Amplificacion P_post / P_pre")
ax.set_title("Factor de amplificacion por k\nBanda inflacionaria = inflation > control")
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M7_FRW_inflacion.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen M7 ===")
ratio = (np.sum(P_infl_f) / np.sum(P_infl_i)) / (np.sum(P_static_f) / np.sum(P_static_i))
print(f"  Amplificacion neta inflation vs control: x{ratio:.2f}")
if ratio > 1.5:
    print(f"  -> Signal cleara de amplificacion paramétrica por 'expansion' analoga")
elif ratio > 1.1:
    print(f"  -> Signal moderada; revisar T_INFLATION y V_PRE/V_POST")
else:
    print(f"  -> Sin signal clara; posiblemente la rampa es demasiado lenta")
print(f"\n  Caveat: NO es generacion cuantica de GW primordiales.")
print(f"    Es amplificacion CLASICA por metrica variable C(V_bias(t)).")
print(f"    Conexion con CMB B-mode es analogia cualitativa.")
print(f"\n  HW v1.6: la version SPICE con T_INFLATION_NS=300 requiere")
print(f"    modulacion del bias en ~MHz -> 74HC595 limitado.")
print(f"    Implementable en banco con T_INFLATION ~10us (1000x mas lento)")
print(f"    a expensas de menor contraste; firma cualitativa esperable.")
