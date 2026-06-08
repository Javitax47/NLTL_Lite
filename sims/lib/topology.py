"""
============================================================
  Libreria NLTL 2D — Cluster hexagonal parametrizado
============================================================

Soporta cluster triangular hexagonal de N_RINGS anillos:
  N_RINGS = 2 -> 19 nodos, 42 edges   (v1, plan compacto EUR100)
  N_RINGS = 3 -> 37 nodos, 90 edges   (v1.5, +EUR30)
  N_RINGS = 4 -> 61 nodos, 156 edges  (v2-min, +EUR130)
  N_RINGS = 5 -> 91 nodos, 240 edges  (v2 plan, +EUR180)

Indexacion canonica (independiente de N_RINGS):
  n0                     = centro (1 nodo)
  n1..n6                 = ring-1 (6 vertex)
  n7..n12                = ring-2 vertex (6)
  n13..n18               = ring-2 mid   (6)
  n19..n24               = ring-3 vertex (6) [solo N>=3]
  n25..n36               = ring-3 mid   (12) [solo N>=3]
  n37..n42               = ring-4 vertex (6) [solo N>=4]
  n43..n60               = ring-4 mid   (18) [solo N>=4]
  ...

SMA edge-launch: en los 6 vertex del anillo exterior.
  N=2: n7..n12
  N=3: n19..n24
  N=4: n37..n42

Bias por defecto: 1 bus por anillo (modo simetrico radial).
  N=2: 4 buses [Vkc, Vk1, Vk2v, Vk2m]
  N=3: 6 buses [Vkc, Vk1, Vk2v, Vk2m, Vk3v, Vk3m]
Modo extendido (pareado opuesto, ver bias_bus_for_node con paired=True):
  N=2: 10 buses, N=3: 16 buses (saturando 3x74HC595).
"""
import os
import sys
import numpy as np

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)

BB814_LIB = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

# Parametros nominales de la celda (v18b/v31 final)
L_NH        = 330
R_DCR_OHM   = 0.13
C0G_F       = 0.0
V_BIAS_NOM  = 2.0
PITCH_M     = 8e-3

# Numero de anillos del cluster (cambiar para v1, v1.5, v2)
N_RINGS_DEFAULT = 3   # v1.5

# Cache de geometria por N_RINGS
_CACHE = {}


def _build_topology(N_RINGS):
    """Construye coords, edges, e indices canonicos para N_RINGS."""
    coords = [(0.0, 0.0)]
    # Anillo k de 1 a N_RINGS:
    #   primero los 6 vertex, despues los (k-1)*6 mids
    # Para mantener el orden canonico vertex-first por anillo:
    for k in range(1, N_RINGS + 1):
        # Vertex del anillo k
        for j in range(6):
            a = j * np.pi / 3
            coords.append((k * PITCH_M * np.cos(a), k * PITCH_M * np.sin(a)))
        # Mids del anillo k (solo si k >= 2)
        if k >= 2:
            for j in range(6):
                for m in range(1, k):
                    a1 = j * np.pi / 3
                    a2 = ((j + 1) % 6) * np.pi / 3
                    p1 = np.array([k*PITCH_M*np.cos(a1), k*PITCH_M*np.sin(a1)])
                    p2 = np.array([k*PITCH_M*np.cos(a2), k*PITCH_M*np.sin(a2)])
                    p = p1 + (p2 - p1) * (m / k)
                    coords.append(tuple(p))
    coords = np.array(coords)

    # Edges: pares a distancia ~pitch
    edges = []
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            d = np.hypot(coords[i, 0] - coords[j, 0],
                         coords[i, 1] - coords[j, 1])
            if abs(d - PITCH_M) < PITCH_M * 0.02:
                edges.append((i, j))

    # Indices por tipo
    idx_center = 0
    idx_rings = []
    idx_ring_vertex = []
    idx_ring_mid    = []
    cursor = 1
    for k in range(1, N_RINGS + 1):
        v_start = cursor
        v_end   = cursor + 6
        idx_ring_vertex.append(list(range(v_start, v_end)))
        cursor = v_end
        if k >= 2:
            m_start = cursor
            m_end   = cursor + (k - 1) * 6
            idx_ring_mid.append(list(range(m_start, m_end)))
            cursor = m_end
        else:
            idx_ring_mid.append([])
        idx_rings.append(idx_ring_vertex[-1] + idx_ring_mid[-1])

    # SMA en vertex del anillo exterior
    idx_outer_vertex = idx_ring_vertex[N_RINGS - 1]

    return {
        "N_RINGS": N_RINGS,
        "coords": coords,
        "edges": edges,
        "N_NODES": len(coords),
        "IDX_CENTER": idx_center,
        "IDX_RING_VERTEX": idx_ring_vertex,   # list of lists, por k
        "IDX_RING_MID":    idx_ring_mid,      # list of lists, por k
        "IDX_RINGS":       idx_rings,         # list of lists, k completo
        "IDX_OUTER_VERTEX": idx_outer_vertex,
    }


def get_topology(N_RINGS=N_RINGS_DEFAULT):
    if N_RINGS not in _CACHE:
        _CACHE[N_RINGS] = _build_topology(N_RINGS)
    return _CACHE[N_RINGS]


# Para compatibilidad con scripts anteriores (N_RINGS=2):
_DEFAULT = get_topology(2)
N_NODES          = _DEFAULT["N_NODES"]
IDX_CENTER       = _DEFAULT["IDX_CENTER"]
IDX_RING1        = _DEFAULT["IDX_RING_VERTEX"][0]
IDX_RING2_VERTEX = _DEFAULT["IDX_RING_VERTEX"][1]
IDX_RING2_MID    = _DEFAULT["IDX_RING_MID"][1]
IDX_RING2        = IDX_RING2_VERTEX + IDX_RING2_MID

PAIRS_RING1        = [(1, 4), (2, 5), (3, 6)]
PAIRS_RING2_VERTEX = [(7, 10), (8, 11), (9, 12)]
PAIRS_RING2_MID    = [(13, 16), (14, 17), (15, 18)]


def hex_coords(d=None, N_RINGS=2):
    """Coordenadas para N_RINGS (default 2 = compat). Si d se pasa, se ignora
    (se usa PITCH_M global)."""
    return get_topology(N_RINGS)["coords"]


def hex_edges(coords_unused=None, d=None, tol=1e-6, N_RINGS=2):
    """Edges nearest-neighbor para N_RINGS (default 2 = compat)."""
    return get_topology(N_RINGS)["edges"]


def outer_vertex(N_RINGS):
    """Indices de los 6 SMA edge-launch en el anillo exterior."""
    return get_topology(N_RINGS)["IDX_OUTER_VERTEX"]


def node_radius(coords):
    return np.hypot(coords[:, 0], coords[:, 1])


def bias_bus_for_node(node_idx, N_RINGS=N_RINGS_DEFAULT, paired=False):
    """
    Bus de bias asignado al nodo.
    paired=False: 1 bus por (anillo, vertex/mid) - modo simetrico radial.
      6 buses para N=3: Vkc, Vk1, Vk2v, Vk2m, Vk3v, Vk3m
    paired=True: pareado por radio + posicion (mas buses, permite asimetria).
    """
    topo = get_topology(N_RINGS)
    if node_idx == 0:
        return "Vkc"
    for k in range(1, N_RINGS + 1):
        if node_idx in topo["IDX_RING_VERTEX"][k-1]:
            if not paired:
                return f"Vk{k}v"
            # Paired: cada par diametralmente opuesto comparte bus
            # vertex en anillo k: 6 vertex en angulos 0,60,...
            # Posicion local en el anillo
            local = topo["IDX_RING_VERTEX"][k-1].index(node_idx)
            pair = local % 3  # 0&3 -> a, 1&4 -> b, 2&5 -> c
            return f"Vk{k}v{'abc'[pair]}"
        if node_idx in topo["IDX_RING_MID"][k-1]:
            if not paired:
                return f"Vk{k}m"
            local = topo["IDX_RING_MID"][k-1].index(node_idx)
            n_mids = len(topo["IDX_RING_MID"][k-1])
            # Pareado opuesto: nodo local n y n + n_mids/2 -> mismo bus
            half = n_mids // 2
            pair = local % half
            return f"Vk{k}m{chr(ord('a') + pair)}"
    raise ValueError(f"Nodo {node_idx} fuera de rango para N_RINGS={N_RINGS}")


def all_bias_buses(N_RINGS=N_RINGS_DEFAULT, paired=False):
    """Lista canonica de buses. Cuenta:
      simetrico (paired=False): 1 + 2*N_RINGS - 1 = 2*N_RINGS buses
        wait: centro + (ring1 vertex) + (ring k vertex + ring k mid para k>=2)
        = 1 + 1 + 2*(N_RINGS-1) = 2*N_RINGS para N_RINGS>=1
      Para N=2: 4 buses [Vkc, Vk1v, Vk2v, Vk2m]
      Para N=3: 6 buses
    """
    buses = ["Vkc"]
    if paired:
        # Pareado: mismo formato que antes pero con sub-indices abc
        topo = get_topology(N_RINGS)
        for k in range(1, N_RINGS + 1):
            n_vtx = len(topo["IDX_RING_VERTEX"][k-1])
            buses += [f"Vk{k}v{'abc'[i]}" for i in range(min(3, n_vtx // 2))]
            n_mid = len(topo["IDX_RING_MID"][k-1])
            if n_mid:
                half = n_mid // 2
                buses += [f"Vk{k}m{chr(ord('a')+i)}" for i in range(half)]
    else:
        # Simetrico: 1 bus por anillo-tipo
        for k in range(1, N_RINGS + 1):
            buses.append(f"Vk{k}v")
            if k >= 2:
                buses.append(f"Vk{k}m")
    return buses


# Mantener compatibilidad con scripts viejos que usan all_bias_buses() sin args
# y bias_bus_for_node() sin args (asumen N=2 paired):
_OLD_BUSES = ["Vkc",
              "Vk1a", "Vk1b", "Vk1c",
              "Vk2va", "Vk2vb", "Vk2vc",
              "Vk2ma", "Vk2mb", "Vk2mc"]
_OLD_PAIRS_RING1        = PAIRS_RING1
_OLD_PAIRS_RING2_VERTEX = PAIRS_RING2_VERTEX
_OLD_PAIRS_RING2_MID    = PAIRS_RING2_MID


def _bias_bus_legacy_N2_paired(node_idx):
    if node_idx == 0: return "Vkc"
    for tag, pairs in [("Vk1", _OLD_PAIRS_RING1),
                       ("Vk2v", _OLD_PAIRS_RING2_VERTEX),
                       ("Vk2m", _OLD_PAIRS_RING2_MID)]:
        for k, (a, b) in enumerate(pairs):
            if node_idx in (a, b):
                return f"{tag}{'abc'[k]}"
    raise ValueError(f"Nodo {node_idx} fuera de rango v1")


def r_dcr_str(r):
    if r <= 0:
        return "1m"
    return f"{r:g}"


def gen_netlist_2D(
    sources,
    terminations,
    bias_voltages,
    save_nodes,
    t_step="0.5n",
    t_sim_ns=600,
    L_nh=L_NH,
    R_dcr=R_DCR_OHM,
    C0G_f=C0G_F,
    extra_lines=None,
    N_RINGS=2,  # default v1 para compatibilidad
    paired=None,  # None = autodetect por las claves de bias_voltages
    bias_per_node=None,  # dict opcional {node_idx: bus_name}
                         # cuando se da, ese nodo usa el bus indicado en vez
                         # de bus_for(n). El caller debe definir el bus_name
                         # como fuente SPICE (DC, SIN, B-source) via
                         # extra_lines o bias_voltages.
):
    """
    Genera el netlist SPICE para el cluster 2D (N_RINGS anillos).

    paired:
      None (default): autodetect — si bias_voltages contiene claves como
        'Vk1a' (legacy v1) usa paired=True con esquema v1, sino simetrico.
      True: usa esquema pareado opuesto (bias_bus_for_node con paired=True)
      False: usa esquema simetrico (1 bus por anillo)

    bias_per_node:
      dict opcional {node_idx: bus_name} para overrides por nodo. El bus_name
      debe estar definido como fuente SPICE separada (via extra_lines). Sirve
      para experimentos K2-K5 con bias rotante o per-vertex independiente.

    bias_voltages:
      dict {bus_name: float_o_str}. Si el valor es float, se emite como
      "DC {value}". Si es string, se emite tal cual (permite SIN/PULSE/B).
    """
    topo = get_topology(N_RINGS)
    coords = topo["coords"]
    edges = topo["edges"]
    n_nodes = topo["N_NODES"]

    # Detectar esquema usado segun las claves disponibles
    if paired is None:
        if any(k in ("Vk1a", "Vk2va", "Vk2ma") for k in bias_voltages.keys()):
            paired = True
            legacy_v1 = True
        else:
            paired = False
            legacy_v1 = False
    else:
        legacy_v1 = (N_RINGS == 2 and paired and "Vk1a" in bias_voltages)

    if legacy_v1:
        bus_for = _bias_bus_legacy_N2_paired
        bus_list = _OLD_BUSES
    else:
        bus_for = lambda n: bias_bus_for_node(n, N_RINGS=N_RINGS, paired=paired)
        bus_list = all_bias_buses(N_RINGS=N_RINGS, paired=paired)

    lines = [
        f"* NLTL 2D hexagonal — N_RINGS={N_RINGS}, {n_nodes} nodos, "
        f"{len(edges)} edges",
        f".lib {BB814_LIB}",
        "",
        "* === Fuentes ===",
    ]
    lines += list(sources)
    lines.append("")

    # Buses de bias (DC por defecto, o expresion SPICE si es string)
    lines.append("* === Buses de bias ===")
    for bus in bus_list:
        v = bias_voltages.get(bus, V_BIAS_NOM)
        if isinstance(v, str):
            # Permite SIN(...), PULSE(...), B-source expression, etc.
            lines.append(f"V_{bus}  {bus}  0  {v}")
        else:
            lines.append(f"V_{bus}  {bus}  0  DC {v:.3f}")
    # Buses extra definidos por bias_voltages pero NO en bus_list
    # (p.ej. buses privados para bias_per_node con SIN rotante)
    for bus, v in bias_voltages.items():
        if bus in bus_list:
            continue
        if isinstance(v, str):
            lines.append(f"V_{bus}  {bus}  0  {v}")
        else:
            lines.append(f"V_{bus}  {bus}  0  DC {v:.3f}")
    lines.append("")

    # Inductores
    lines.append(f"* === {len(edges)} inductores nearest-neighbor "
                 f"(L={L_nh}nH, R_DCR={R_dcr} Ohm) ===")
    for k, (i, j) in enumerate(edges, 1):
        lines += [
            f"L{k}  n{i}  ti{k}  {L_nh}n",
            f"R{k}  ti{k}  n{j}  {r_dcr_str(R_dcr)}",
        ]
    lines.append("")

    # Varactores
    lines.append("* === BB814 en cada nodo (1 diodo efectivo) ===")
    for n in range(n_nodes):
        if bias_per_node and n in bias_per_node:
            bus = bias_per_node[n]
        else:
            bus = bus_for(n)
        lines += [
            f"Xbb{n}  n{n}  ncf{n}  {bus}  BB814",
            f"Rnc{n}  ncf{n}  0  1Meg",
        ]
        if C0G_f > 0:
            lines.append(f"Cc{n}  n{n}  0  {C0G_f*1e12:.3f}p")
    lines.append("")

    # Terminaciones
    if terminations:
        lines.append("* === Terminaciones SMA ===")
        for n_idx, term in terminations.items():
            kind, val = term
            if kind == "R":
                lines.append(f"R_term{n_idx}  n{n_idx}  0  {val}")
        lines.append("")

    if extra_lines:
        lines += ["* === Extras ==="] + list(extra_lines) + [""]

    save_str = " ".join(f"V(n{n})" for n in save_nodes)
    lines += [
        f".save {save_str}",
        f".tran {t_step} {t_sim_ns}n",
        ".end",
    ]
    return "\n".join(lines)


# ------------------------------------------------------------
# Utilidades
# ------------------------------------------------------------

def nodes_by_radius(coords, tol=1e-6):
    r = node_radius(coords)
    groups = {}
    for i, ri in enumerate(r):
        key = round(ri / tol) * tol
        found = None
        for k in groups:
            if abs(k - key) < tol * 10:
                found = k
                break
        if found is None:
            groups[key] = [i]
        else:
            groups[found].append(i)
    return groups


def opposite_vertex(vertex_idx, N_RINGS=N_RINGS_DEFAULT):
    """Indice del vertex opuesto (180°) en el mismo anillo."""
    topo = get_topology(N_RINGS)
    for k in range(1, N_RINGS + 1):
        ring_v = topo["IDX_RING_VERTEX"][k-1]
        if vertex_idx in ring_v:
            local = ring_v.index(vertex_idx)
            return ring_v[(local + 3) % 6]
    raise ValueError(f"{vertex_idx} no es un vertex")


if __name__ == "__main__":
    for N in [2, 3, 4, 5]:
        topo = get_topology(N)
        coords = topo["coords"]
        print(f"\n--- N_RINGS = {N} ---")
        print(f"  Nodos: {topo['N_NODES']}")
        print(f"  Edges: {len(topo['edges'])}")
        print(f"  Diametro: {2 * N * PITCH_M * 1e3:.1f} mm")
        print(f"  SMA en outer vertex: {topo['IDX_OUTER_VERTEX']}")
        print(f"  Buses simetricos:  {all_bias_buses(N, paired=False)}")
        if N <= 3:
            print(f"  Buses pareados:    "
                  f"{all_bias_buses(N, paired=True)}")
        radios = nodes_by_radius(coords)
        for r in sorted(radios.keys()):
            print(f"    r = {r*1e3:>5.2f} mm: {len(radios[r])} nodos")
