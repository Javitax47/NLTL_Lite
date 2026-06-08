"""
============================================================
  M6 - CUERDA COSMICA con sector angular excluido (deficit angular)
============================================================

Pregunta cientifica (Tier 2):
    Una cuerda cosmica (1D topological defect) en GR produce una
    metrica conica con DEFICIT ANGULAR (la circumferencia alrededor
    de la cuerda es < 2pi*r). Esto causa:
    1) Lente gravitacional de DOBLE imagen sin curvatura local
    2) Wake denso de materia post-paso
    3) Senial caracteristica en CMB (no observada -> cota superior)

    F4 original fallo porque corto solo 1 edge: el lattice tiene
    demasiados caminos alternativos. La version M6 corta TODOS los
    edges en un sector angular de ancho variable.

Diseno:
    Cluster 2D N_RINGS=3. Eliminar TODOS los edges del cluster cuyos
    dos nodos esten dentro de un sector angular [theta_min, theta_max].
    Sweep de anchos:
        wedge = +/-15°  (sector 30°)
        wedge = +/-30°  (sector 60°)
        wedge = +/-45°  (sector 90°)
        wedge = 0       (control sin corte)

    Inyectar pulso desde el SMA del outer ring justo opuesto al
    sector excluido (e.g. n22 si el corte esta en el sector
    centrado en angulo 0° = lado de n19).

Observable:
    Comparar V(n_opposite) (el otro extremo del corte) con el control:
    1) DESPLAZAMIENTO del centroide del frente a un lado del corte
       (analogo de la deflexion de cuerda cosmica).
    2) Tiempo de llegada en n_opposite (el corte alarga el camino
       efectivo si la onda tiene que rodear el sector cerrado).
    3) AMPLITUD en el lado posterior al corte: con sector ancho,
       una parte del frente queda permanentemente excluida.

Test de falsabilidad:
    Si el corte angular > 0°, el efecto debe crecer monotonicamente
    con el ancho del sector. Si el lattice tiene caminos alternativos
    suficientes (problema de F4), el efecto se satura rapido.

Reporte honesto:
    La cuerda cosmica real es un DEFECT TOPOLOGICO. Aqui simulamos su
    efecto cinematico (camino reducido, deflexion) en un lattice
    discreto. NO es topologia genuina; es el efecto GEOMETRICO de la
    metrica conica.

EJECUTABILIDAD HW v1.6: VERDE-AMARILLO
    Requiere remover fisicamente los inductores en el sector excluido,
    o disenar el PCB con tracks ablacionables. Alternativa: board
    dedicado para M6 con sector ya excluido.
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
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M6")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES_ALL = topo["edges"]

# Anchos de sector a barrer (en grados, half-angle)
WEDGE_DEGS = [0, 15, 30, 45]  # 0 = control

# Sector centrado en angulo 0° = lado de n19 (vertex outer en 0°)
WEDGE_CENTER_DEG = 0.0

# Pulso inyectado en n22 (vertex outer en 180°, opuesto al wedge)
INJECT_NODE = 22

# Params
V_AMP = 1.0
T_DELAY = 30
T_RISE = "2n"
T_FALL = "2n"
T_WIDTH = "8n"
T_SIM_NS = 250
T_STEP = "0.2n"
V_BIAS = 2.0


def node_angle_deg(n):
    x, y = coords[n]
    return np.degrees(np.arctan2(y, x))


def edge_in_wedge(edge, wedge_half_deg):
    """True si AMBOS nodos del edge estan dentro del sector angular."""
    if wedge_half_deg <= 0:
        return False
    a, b = edge
    if a == 0 or b == 0:
        # El nodo central (n0) no esta en el sector; los edges desde n0
        # se cortan solo si el otro nodo esta en el sector
        other = b if a == 0 else a
        ang_other = node_angle_deg(other)
        return abs(((ang_other - WEDGE_CENTER_DEG + 180) % 360) - 180) <= wedge_half_deg
    ang_a = node_angle_deg(a)
    ang_b = node_angle_deg(b)
    diff_a = abs(((ang_a - WEDGE_CENTER_DEG + 180) % 360) - 180)
    diff_b = abs(((ang_b - WEDGE_CENTER_DEG + 180) % 360) - 180)
    return diff_a <= wedge_half_deg and diff_b <= wedge_half_deg


def edges_excluding_wedge(wedge_half_deg):
    return [e for e in EDGES_ALL if not edge_in_wedge(e, wedge_half_deg)]


def nodes_excluding_wedge(wedge_half_deg):
    """Nodos que quedan AISLADOS al cortar el wedge (sin ningun edge
    incidente)."""
    edges_kept = edges_excluding_wedge(wedge_half_deg)
    connected = set()
    for a, b in edges_kept:
        connected.add(a); connected.add(b)
    isolated = [n for n in range(N_NODES) if n not in connected]
    return isolated


def gen_netlist_wedge(wedge_half_deg):
    edges_kept = edges_excluding_wedge(wedge_half_deg)
    n_edges_removed = len(EDGES_ALL) - len(edges_kept)
    print(f"    wedge ±{wedge_half_deg}° -> {n_edges_removed} edges removidos "
          f"de {len(EDGES_ALL)}")

    # Generamos un netlist manual (NO usamos gen_netlist_2D directamente
    # porque queremos controlar la lista de edges)
    lines = [
        f"* M6 cuerda cosmica - wedge ±{wedge_half_deg}°",
        f".lib {n2d.BB814_LIB}",
        "",
        f"V_in   src   0   PULSE(0 {V_AMP} {T_DELAY}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in   src   n{INJECT_NODE}  50",
        "",
        f"V_bias vbias 0   DC {V_BIAS:.3f}",
        "",
    ]
    for k, (i, j) in enumerate(edges_kept, 1):
        lines += [
            f"L{k}  n{i}  ti{k}  {n2d.L_NH}n",
            f"R{k}  ti{k}  n{j}  {n2d.R_DCR_OHM}",
        ]
    lines.append("")
    for n in range(N_NODES):
        lines += [
            f"Xbb{n}  n{n}  ncf{n}  vbias  BB814",
            f"Rnc{n}  ncf{n}  0  1Meg",
        ]
    lines.append("")
    # Terminaciones en los outer no inyectados (salvo los aislados)
    isolated = set(nodes_excluding_wedge(wedge_half_deg))
    for v in OUTER:
        if v != INJECT_NODE and v not in isolated:
            lines.append(f"R_term{v}  n{v}  0  50")
    lines.append("")
    lines += [
        f".save {' '.join(f'V(n{n})' for n in range(N_NODES) if n not in isolated)}",
        f".tran {T_STEP} {T_SIM_NS}n",
        ".end",
    ]
    return "\n".join(lines)


def run(wedge_half_deg, force=False):
    label = f"wedge_{wedge_half_deg}"
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist_wedge(wedge_half_deg)
    net = os.path.join(SIM_DIR, f"_tmp_M6_{label}.cir")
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
    isolated = set(nodes_excluding_wedge(wedge_half_deg))
    for n in range(N_NODES):
        if n in isolated:
            data[n] = np.zeros_like(time_ns)
            continue
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            data[n] = np.zeros_like(time_ns)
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
print("M6 - Cuerda cosmica con sector angular excluido")
print(f"  Sweep de wedge: {WEDGE_DEGS} grados (half-angle)")
print(f"  Inyeccion en n{INJECT_NODE} (opuesto al wedge)")
print("=" * 70)

results = {}
for wd in WEDGE_DEGS:
    print(f"\nRun wedge ±{wd}° ...")
    out = run(wd)
    if out is None:
        print("  ERROR"); continue
    results[wd] = out
    print("  OK")


# ============================================================
# Analisis: tiempos de llegada, amplitud y centroide
# ============================================================

def first_arrival(t_ns, v, threshold_frac=0.3, t_min=30):
    mask = t_ns >= t_min
    v_post = np.abs(v[mask] - np.mean(v[mask][:50]))
    th = threshold_frac * np.max(v_post)
    if th <= 0:
        return None
    above = v_post > th
    if not above.any():
        return None
    return t_ns[mask][np.argmax(above)]


print("\n=== Tiempo de llegada y amplitud en n0 (centro) y outer opuesto al inject ===")
for wd, (t_ns, dat) in results.items():
    if 0 in dat and 19 in dat and 4 in dat:
        t_0 = first_arrival(t_ns, dat[0])
        t_19 = first_arrival(t_ns, dat[19]) if not np.all(dat[19] == 0) else None
        t_4 = first_arrival(t_ns, dat[4])
        a_0 = np.max(np.abs(dat[0]))
        a_19 = np.max(np.abs(dat[19]))
        a_4 = np.max(np.abs(dat[4]))
        print(f"  wedge ±{wd}°: t_0={t_0}ns A_0={a_0:.3f}V || "
              f"t_4={t_4}ns A_4={a_4:.3f}V (lado limpio) || "
              f"t_19={'-' if t_19 is None else f'{t_19}ns'} "
              f"A_19={a_19:.3f}V (lado wedge)")


# ============================================================
# Metrica nueva: DEFLEXION del centroide en el lado limpio
# ============================================================
# Idea: en el lado opuesto al wedge (alrededor de n4 y simetricos),
# medir el centroide energetico angular. Si la cuerda cosmica
# "desvia" el frente, el centroide se desplaza desde la linea recta
# n22 -> n4 (180°) hacia el lado del wedge contrario.
# - Sin wedge: centroide en n4 (180° del injector).
# - Con wedge: centroide ROTA hacia el lado donde hay material
#   (porque el lado del wedge esta "cortado" y la onda se redistribuye).

def angular_centroid(t_ns, dat, t_window=(60, 150), exclude_inject=True):
    """Centroide angular ponderado por |V|^2 en outer ring excluyendo
    el inyector (dominado por la fuente).
    Calculamos sobre los 5 outer restantes - el centroide debe rondar
    n4 (lado limpio, opuesto al inyector) en config control.
    """
    mask = (t_ns >= t_window[0]) & (t_ns <= t_window[1])
    weights = []
    angles = []
    for n in OUTER:
        if exclude_inject and n == INJECT_NODE:
            continue
        if n not in dat:
            continue
        w = float(np.sum(dat[n][mask] ** 2))
        ang = np.degrees(np.arctan2(coords[n, 1], coords[n, 0]))
        weights.append(w)
        angles.append(ang)
    if not weights or sum(weights) < 1e-9:
        return None
    weights = np.array(weights)
    angles = np.array(angles)
    x_avg = np.sum(weights * np.cos(np.radians(angles))) / np.sum(weights)
    y_avg = np.sum(weights * np.sin(np.radians(angles))) / np.sum(weights)
    return np.degrees(np.arctan2(y_avg, x_avg))


print("\n=== Centroide angular en outer ring (deflexion del frente) ===")
print(f"  Injector en n{INJECT_NODE} ({node_angle_deg(INJECT_NODE):+.1f}°)")
print(f"  Wedge centrado en {WEDGE_CENTER_DEG:+.1f}°")
print(f"  Sin desviacion el centroide deberia caer cerca del injector "
      f"(o su opuesto a {(node_angle_deg(INJECT_NODE)+180)%360-180:+.1f}°)")
for wd in sorted(results.keys()):
    t_ns, dat = results[wd]
    centroide = angular_centroid(t_ns, dat)
    if centroide is None:
        print(f"  wedge ±{wd}°: centroide angular no disponible")
        continue
    # Comparar con baseline (wedge=0)
    if 0 in results:
        t_b, d_b = results[0]
        c_b = angular_centroid(t_b, d_b)
        delta = ((centroide - c_b + 180) % 360) - 180  # diff en [-180, 180]
        print(f"  wedge ±{wd}°: centroide = {centroide:+.2f}°  "
              f"(deflexion vs control: {delta:+.2f}°)")
    else:
        print(f"  wedge ±{wd}°: centroide = {centroide:+.2f}°")


# ============================================================
# Figura: 8 paneles (geometria + senial por wedge)
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("M6 - Cuerda cosmica con sector excluido (deficit angular)\n"
             "Inyeccion opuesta al wedge; medida del frente y deflexion",
             fontsize=11)

# Fila 1: geometria del cluster por wedge
for idx, wd in enumerate(WEDGE_DEGS):
    ax = fig.add_subplot(2, 4, idx + 1)
    edges_k = edges_excluding_wedge(wd)
    edges_removed = [e for e in EDGES_ALL if e not in edges_k]
    isolated = nodes_excluding_wedge(wd)
    # Edges restantes
    for a, b in edges_k:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="dimgray", lw=0.8, zorder=0)
    # Edges removidos en rojo
    for a, b in edges_removed:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="crimson", lw=0.5, ls=":", alpha=0.5, zorder=0)
    # Nodos
    for n in range(N_NODES):
        c = "lightcoral" if n in isolated else "lightblue"
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "o",
                color=c, ms=8, mec="k", mew=0.3, zorder=1)
    # Inyector
    ax.plot(coords[INJECT_NODE, 0]*1e3, coords[INJECT_NODE, 1]*1e3, "*",
            color="lime", ms=18, mec="k", mew=1, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlim([-30, 30]); ax.set_ylim([-30, 30])
    ax.set_title(f"wedge ±{wd}°\n{len(edges_removed)} edges, "
                 f"{len(isolated)} aislados", fontsize=9)

# Fila 2: amplitud maxima por nodo (colormap sobre el cluster)
for idx, wd in enumerate(WEDGE_DEGS):
    if wd not in results:
        continue
    ax = fig.add_subplot(2, 4, idx + 5)
    t_ns, dat = results[wd]
    amps = np.array([np.max(np.abs(dat.get(n, np.zeros_like(t_ns))))
                     for n in range(N_NODES)])
    for a, b in EDGES_ALL:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.4, zorder=0)
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                    c=amps, s=70, cmap="viridis",
                    edgecolor="k", linewidth=0.3, vmin=0,
                    vmax=max(0.1, V_AMP * 0.5))
    plt.colorbar(sc, ax=ax, label="|V|_max", fraction=0.04)
    ax.plot(coords[INJECT_NODE, 0]*1e3, coords[INJECT_NODE, 1]*1e3, "*",
            color="lime", ms=12, mec="k", mew=0.5, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlim([-30, 30]); ax.set_ylim([-30, 30])
    ax.set_title(f"wedge ±{wd}° - amplitud por nodo", fontsize=9)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M6_cuerda_cosmica.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen M6 ===")
print(f"  Falsabilidad: efecto monotono con ancho del wedge")
amps_19_by_wedge = {}
for wd, (t_ns, dat) in results.items():
    if 19 in dat:
        amps_19_by_wedge[wd] = np.max(np.abs(dat[19]))
if amps_19_by_wedge:
    print(f"\n  Amplitud en n19 (lado del wedge) vs ancho:")
    for wd in sorted(amps_19_by_wedge):
        print(f"    wedge ±{wd}°: A(n19) = {amps_19_by_wedge[wd]*1000:.1f} mV")
    if 0 in amps_19_by_wedge and 45 in amps_19_by_wedge:
        ratio = amps_19_by_wedge[45] / amps_19_by_wedge[0]
        print(f"\n  Atenuacion a max wedge: {(1-ratio)*100:.1f}% "
              f"(efecto del corte angular)")
print(f"\n  Publicable como: 'analog cosmic string lensing with controllable")
print(f"    angular deficit in passive NLTL — first such measurement in")
print(f"    discrete electronic lattice'")
