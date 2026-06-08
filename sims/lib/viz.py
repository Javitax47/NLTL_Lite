"""
============================================================
  viz_utils.py — Helpers de visualizacion rigurosa NLTL
============================================================

Reemplaza los plots "mapa max|V| por nodo" (que aplanan la dinamica)
por herramientas que respetan la fisica del fenomeno:

  - spacetime_diagram(): tiempo (eje Y) vs posicion (eje X), heatmap V(x,t)
  - time_of_flight_map(): mapa 2D con color = tiempo de primera llegada
  - peak_amplitude_map(): mapa max|V| pero con vmax = percentil, no saturado
  - snapshot_grid(): grid de N paneles con V(x,y) en distintos instantes
  - propagation_animation(): GIF temporal del frente
  - bias_overlay(): visualizacion separada del bias / metrica
  - energy_centroid_trajectory(): (t, x_cen, y_cen) para trazar trayectorias
  - phase_unwrap_k_local(): k_local(r) por nodo para redshift sin sesgo

Tambien:
  - save_run() / load_run(): persistencia NPZ para regenerar figs sin LTspice
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.colors import TwoSlopeNorm
import matplotlib.patheffects as pe
from scipy.signal import hilbert


# ============================================================
#   Persistencia
# ============================================================

def save_run(path, time_ns, data, meta=None):
    """
    Guarda un resultado LTspice en NPZ para no tener que re-correr.

    data: dict {node_idx: np.ndarray} - traza V por nodo
    meta: dict con params del experimento (bias, V_amp, etc)
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    nodes = sorted(data.keys())
    V = np.stack([data[n] for n in nodes])    # (N_nodes, N_t)
    np.savez_compressed(
        path,
        time_ns=time_ns,
        nodes=np.array(nodes, dtype=np.int32),
        V=V,
        meta=np.array([str(meta or {})], dtype=object),
    )


def load_run(path):
    """
    Loads a cached NPZ. Accepts two formats for backward compatibility:
      - new: {time_ns, nodes, V, meta} — save_run writes this
      - old: {time, data} where data is a pickled dict {node_idx: array}
    Returns (time_ns, data_dict).
    """
    z = np.load(path, allow_pickle=True)
    keys = list(z.keys())
    if "time_ns" in keys and "nodes" in keys and "V" in keys:
        time_ns = z["time_ns"]
        nodes = list(z["nodes"])
        V = z["V"]
        data = {int(n): V[i] for i, n in enumerate(nodes)}
        return time_ns, data
    if "time" in keys and "data" in keys:
        time_ns = z["time"]
        d_obj = z["data"]
        if d_obj.dtype == object:
            data = d_obj.item()
        else:
            data = dict(enumerate(d_obj))
        data = {int(k): np.asarray(v) for k, v in data.items()}
        return time_ns, data
    if "time_ns" in keys and "data" in keys:
        time_ns = z["time_ns"]
        d_obj = z["data"]
        if d_obj.dtype == object:
            data = d_obj.item()
        else:
            data = dict(enumerate(d_obj))
        data = {int(k): np.asarray(v) for k, v in data.items()}
        return time_ns, data
    raise KeyError(f"Unrecognized NPZ format in {path}. Keys: {keys}")


# ============================================================
#   Spacetime diagram (tiempo vs posicion)
# ============================================================

def spacetime_diagram(time_ns, data, path_nodes, ax=None,
                      title="", t_max=None, sym_clip=None,
                      labels=None, show_cbar=True):
    """
    Heatmap V(x,t): eje X = posicion (indice del nodo en path_nodes),
    eje Y = tiempo. Diverging colormap centrado en 0.

    path_nodes: lista de indices de nodo ordenados a lo largo de un camino
                (p.ej. [n19, n7, n1, n0, n4, n10, n22] = diametro).
    sym_clip: limita |V| a este valor para evitar saturacion (auto si None)
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 6))
    V = np.stack([data[n] for n in path_nodes])  # (Npath, Nt)
    if t_max is not None:
        mask = time_ns <= t_max
        V = V[:, mask]
        time = time_ns[mask]
    else:
        time = time_ns
    if sym_clip is None:
        sym_clip = np.percentile(np.abs(V), 99)
    im = ax.imshow(
        V.T, aspect="auto", origin="lower", cmap="RdBu_r",
        extent=[0, V.shape[0], time.min(), time.max()],
        vmin=-sym_clip, vmax=+sym_clip, interpolation="bilinear",
    )
    ax.set_ylabel("Tiempo (ns)")
    ax.set_xlabel("Posicion en camino")
    xt = np.arange(V.shape[0]) + 0.5
    ax.set_xticks(xt)
    if labels is None:
        labels = [f"n{n}" for n in path_nodes]
    ax.set_xticklabels(labels, fontsize=8, rotation=30, ha="right")
    ax.set_title(title, fontsize=10)
    if show_cbar:
        plt.colorbar(im, ax=ax, label="V (V)", fraction=0.04)
    return im


# ============================================================
#   Time-of-flight map
# ============================================================

def first_arrival(time_ns, v, threshold_rel=0.3, t_min=0.0,
                  threshold_abs=None, baseline_window=None):
    """
    Tiempo de primera llegada del frente usando la senial CRUDA |V|
    (no Hilbert, que es no-causal y 've el futuro').

    threshold_rel: fraccion del |V|_max LOCAL usada como umbral
    threshold_abs: umbral absoluto en V (overrides threshold_rel).
    baseline_window: (t0, t1) ns para calcular baseline DC. Si es None,
        usa la primera 1/20 parte del tiempo total disponible.

    Retorna (t_arrival, V_peak_local) o (NaN, V_peak_local) si no cruza.
    """
    # Computar baseline DC ANTES de la senial de interes
    if baseline_window is None:
        n_bl = max(1, len(v) // 20)
        baseline = float(np.mean(v[:n_bl]))
    else:
        m_bl = (time_ns >= baseline_window[0]) & (time_ns < baseline_window[1])
        baseline = float(np.mean(v[m_bl])) if m_bl.any() else 0.0

    mask = time_ns >= t_min
    t = time_ns[mask]
    sub = v[mask] - baseline
    v_peak = float(np.max(np.abs(sub)))
    if v_peak < 1e-4:
        return np.nan, 0.0
    if threshold_abs is not None:
        thr = threshold_abs
    else:
        thr = threshold_rel * v_peak
    above = np.where(np.abs(sub) >= thr)[0]
    if len(above) == 0:
        return np.nan, v_peak
    return float(t[above[0]]), v_peak


def time_of_flight_map(coords, time_ns, data, ax=None, threshold_rel=0.3,
                      t_min=0.0, title="", vmin=None, vmax=None,
                      cmap="viridis", show_cbar=True, annotate=False,
                      min_signal_frac=0.02, baseline_window=None):
    """
    Mapa 2D color = tiempo de primera llegada. Mucho mas informativo que
    max|V| porque muestra la dinamica espacial del frente.

    Algoritmo:
      1. Calcula envelope max global sobre todos los nodos.
      2. Para cada nodo, si env_max_local < min_signal_frac * env_max_global,
         se considera 'sin senial' y se marca NaN (gris en el plot).
      3. Para nodos con senial, calcula primera llegada usando
         threshold_rel * env_max_LOCAL (asi la grafica refleja la
         estructura del frente, no la magnitud absoluta de la senial).
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 6))
    N = coords.shape[0]
    t_arr = np.full(N, np.nan)
    a_arr = np.zeros(N)

    # Auto baseline window: antes de t_min menos un margen pequeno
    if baseline_window is None and t_min > 5:
        baseline_window = (0, max(1.0, t_min - 5))

    # Pre-computar V_peak local (con baseline DC removido)
    v_peaks = {}
    for i in range(N):
        if i in data:
            _, vp = first_arrival(time_ns, data[i], threshold_rel, t_min,
                                  baseline_window=baseline_window)
            v_peaks[i] = vp
    v_peak_global = max(v_peaks.values()) if v_peaks else 1.0
    floor = min_signal_frac * v_peak_global

    for i in range(N):
        if i in data and v_peaks.get(i, 0) >= floor:
            t_arr[i], a_arr[i] = first_arrival(
                time_ns, data[i], threshold_rel, t_min,
                baseline_window=baseline_window)
    valid = ~np.isnan(t_arr)
    if not valid.any():
        return None, t_arr
    if vmin is None: vmin = np.nanpercentile(t_arr, 5)
    if vmax is None: vmax = np.nanpercentile(t_arr, 95)
    sc = ax.scatter(
        coords[:, 0]*1e3, coords[:, 1]*1e3,
        c=t_arr, s=180, cmap=cmap, edgecolor="k", linewidth=0.7,
        vmin=vmin, vmax=vmax,
    )
    # Nodos sin llegada: gris
    if (~valid).any():
        ax.scatter(coords[~valid, 0]*1e3, coords[~valid, 1]*1e3,
                   c="lightgray", s=180, edgecolor="k", linewidth=0.7)
    if annotate:
        for i in range(N):
            if valid[i]:
                ax.annotate(f"{t_arr[i]:.0f}",
                            coords[i]*1e3, ha="center", va="center",
                            fontsize=6, color="white")
    ax.set_aspect("equal")
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(title, fontsize=10)
    if show_cbar:
        plt.colorbar(sc, ax=ax, label="t llegada (ns)", fraction=0.04)
    return sc, t_arr


# ============================================================
#   Peak amplitude map sin saturacion
# ============================================================

def peak_amplitude_map(coords, time_ns, data, ax=None,
                      title="", clip_percentile=95, cmap="hot",
                      show_cbar=True, t_window=None):
    """
    max|V| por nodo pero con vmax = percentil 95 (no satura).
    t_window: (t0, t1) opcional para limitar la ventana de medida.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 6))
    N = coords.shape[0]
    amps = np.zeros(N)
    if t_window:
        mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    else:
        mask = slice(None)
    for i in range(N):
        if i in data:
            amps[i] = float(np.max(np.abs(data[i][mask])))
    vmax = np.percentile(amps[amps > 0], clip_percentile) if (amps > 0).any() \
           else 1.0
    sc = ax.scatter(
        coords[:, 0]*1e3, coords[:, 1]*1e3,
        c=amps, s=180, cmap=cmap, edgecolor="k", linewidth=0.7,
        vmin=0, vmax=vmax,
    )
    ax.set_aspect("equal")
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(title, fontsize=10)
    if show_cbar:
        plt.colorbar(sc, ax=ax, label="max |V| (V)", fraction=0.04)
    return sc, amps


# ============================================================
#   Snapshot grid (V(x,y) en N instantes)
# ============================================================

def snapshot_grid(coords, time_ns, data, t_targets, edges=None,
                  fig=None, sym_clip=None, suptitle=""):
    """
    Grid de paneles con V(x,y) en cada t en t_targets.
    Diverging colormap centrado en 0 para distinguir +/- coherentemente.
    """
    n = len(t_targets)
    cols = min(5, n)
    rows = (n + cols - 1) // cols
    if fig is None:
        fig, axes = plt.subplots(rows, cols, figsize=(3.2*cols, 3.4*rows))
    else:
        axes = fig.subplots(rows, cols)
    axes = np.array(axes).reshape(-1)
    N = coords.shape[0]
    V_all = np.stack([data[i] if i in data else np.zeros_like(time_ns)
                      for i in range(N)])
    if sym_clip is None:
        sym_clip = np.percentile(np.abs(V_all), 99) * 0.6
    for ax, t in zip(axes, t_targets):
        idx_t = int(np.argmin(np.abs(time_ns - t)))
        V_t = V_all[:, idx_t]
        if edges is not None:
            for a, b in edges:
                ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                        [coords[a, 1]*1e3, coords[b, 1]*1e3],
                        color="lightgray", lw=0.6, zorder=0)
        sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                        c=V_t, s=80, cmap="RdBu_r", edgecolor="k",
                        linewidth=0.4, vmin=-sym_clip, vmax=+sym_clip)
        ax.set_aspect("equal")
        ax.set_title(f"t = {t:.0f} ns", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
    for ax in axes[n:]:
        ax.axis("off")
    cbar = fig.colorbar(sc, ax=axes[:n], fraction=0.02, pad=0.02)
    cbar.set_label("V (V)")
    if suptitle:
        fig.suptitle(suptitle, fontsize=11)
    return fig


# ============================================================
#   Animacion GIF (propagacion temporal)
# ============================================================

def propagation_animation(coords, time_ns, data, edges, out_path,
                          fps=20, t_window=None, sym_clip=None,
                          dpi=80, title=""):
    """
    GIF de la propagacion del campo V(x,y,t).
    """
    N = coords.shape[0]
    V_all = np.stack([data[i] if i in data else np.zeros_like(time_ns)
                      for i in range(N)])
    if t_window:
        mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
        time_anim = time_ns[mask]
        V_all = V_all[:, mask]
    else:
        time_anim = time_ns
    # Submuestreo a ~80 frames
    n_frames = min(80, len(time_anim))
    step = max(1, len(time_anim) // n_frames)
    idx_frames = np.arange(0, len(time_anim), step)
    if sym_clip is None:
        sym_clip = np.percentile(np.abs(V_all), 99) * 0.6

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.set_aspect("equal")
    if edges is not None:
        for a, b in edges:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.6, zorder=0)
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                    c=V_all[:, 0], s=140, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.4,
                    vmin=-sym_clip, vmax=+sym_clip)
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    txt = ax.text(0.02, 0.98, "", transform=ax.transAxes,
                  va="top", fontsize=10, color="black",
                  bbox=dict(boxstyle="round", fc="white", ec="gray"))
    fig.colorbar(sc, ax=ax, label="V (V)", fraction=0.04)
    if title: ax.set_title(title, fontsize=10)

    def update(i):
        sc.set_array(V_all[:, idx_frames[i]])
        txt.set_text(f"t = {time_anim[idx_frames[i]]:.1f} ns")
        return sc, txt

    ani = animation.FuncAnimation(
        fig, update, frames=len(idx_frames), interval=1000/fps, blit=False)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ani.save(out_path, writer="pillow", fps=fps, dpi=dpi)
    try:
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"], check=False)
    except:
        pass
    plt.close(fig)


# ============================================================
#   Bias overlay (visualizacion separada de la metrica)
# ============================================================

def bias_overlay_map(coords, bias_per_node, ax=None, title="Bias / metrica",
                    cmap="plasma", show_cbar=True, annotate=True):
    """
    Mapa 2D del bias (V_bias por nodo). Util para mostrar el 'pozo'
    Schwarzschild como capa de fondo SEPARADA del campo dinamico.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 6))
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                    c=bias_per_node, s=300, cmap=cmap,
                    edgecolor="k", linewidth=0.5)
    if annotate:
        for i, b in enumerate(bias_per_node):
            ax.annotate(f"{b:.1f}V", coords[i]*1e3, ha="center", va="center",
                        fontsize=6,
                        color="white" if b < np.median(bias_per_node) else "k")
    ax.set_aspect("equal")
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(title, fontsize=10)
    if show_cbar:
        plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
    return sc


# ============================================================
#   Trayectoria del centroide energetico (para S3 orbitas)
# ============================================================

def energy_centroid_trajectory(coords, time_ns, data, n_steps=30,
                              t_window=None, threshold_rel=0.05):
    """
    Para cada instante t en una grid uniforme, calcula el centroide
    energetico ponderado por V^2 sobre todos los nodos. Devuelve
    array (n_steps, 3) con (t, x_cen, y_cen).
    """
    if t_window is None:
        t_window = (time_ns.min(), time_ns.max())
    N = coords.shape[0]
    V_all = np.stack([data[i] if i in data else np.zeros_like(time_ns)
                      for i in range(N)])
    t_samples = np.linspace(t_window[0], t_window[1], n_steps)
    traj = []
    E_max = np.max(V_all ** 2)
    thr = threshold_rel * E_max
    for t in t_samples:
        idx = int(np.argmin(np.abs(time_ns - t)))
        E = V_all[:, idx] ** 2
        if E.sum() < thr:
            traj.append((t, np.nan, np.nan, 0.0))
            continue
        x_cen = (E * coords[:, 0]).sum() / E.sum()
        y_cen = (E * coords[:, 1]).sum() / E.sum()
        traj.append((t, x_cen, y_cen, float(E.sum())))
    return np.array(traj)


def plot_trajectory(coords, traj, ax=None, edges=None, color_by_time=True,
                    label="", **kwargs):
    """Dibuja la trayectoria del centroide. traj: array de (t,x,y,E)."""
    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 6))
    if edges is not None:
        for a, b in edges:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
    ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
               c="lightgray", s=40, edgecolor="k", linewidth=0.3, zorder=1)
    valid = ~np.isnan(traj[:, 1])
    if valid.any():
        x = traj[valid, 1] * 1e3
        y = traj[valid, 2] * 1e3
        if color_by_time:
            sc = ax.scatter(x, y, c=traj[valid, 0], cmap="plasma",
                          s=30, zorder=3, **kwargs)
            ax.plot(x, y, "-", color="black", lw=0.8, alpha=0.5, zorder=2)
            return sc
        else:
            ax.plot(x, y, "-o", lw=1.5, ms=4, zorder=3, label=label,
                    **kwargs)
    ax.set_aspect("equal")
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")


# ============================================================
#   k_local(r) sin sesgo por reflexiones (para D5 redshift)
# ============================================================

def phase_unwrap_k_local(time_ns, data, path_nodes, coords, f_probe_hz,
                        t_window):
    """
    Calcula k_local en cada nodo del path mediante:
      1) ventana temporal pre-eco (t_window evita reflexiones del borde)
      2) fft local centrada en f_probe
      3) fase compleja unwrap a lo largo del path
      4) k = -d(phase)/dr (signo del fase aumenta con r si onda propaga hacia r)

    Devuelve: r_path (m), phase_unwrapped (rad), k_local (1/m), lambda_local (m)
    """
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    t = time_ns[mask] * 1e-9
    # Coordenada radial a lo largo del path
    r_path = np.array([np.hypot(coords[n, 0], coords[n, 1])
                       for n in path_nodes])
    # FFT local en cada nodo
    omega = 2 * np.pi * f_probe_hz
    cos_w = np.cos(omega * t)
    sin_w = np.sin(omega * t)
    phases = []
    for n in path_nodes:
        v = data[n][mask]
        # Demodulacion IQ
        I = np.trapz(v * cos_w, t)
        Q = np.trapz(v * sin_w, t)
        phases.append(np.arctan2(Q, I))
    phases = np.unwrap(np.array(phases))
    # k = -d(phi)/dr a lo largo del path
    # Pero ojo con el signo: vamos a tomar |k|.
    if len(r_path) >= 2:
        k = np.gradient(phases, r_path)
        k = np.abs(k)
    else:
        k = np.array([0.0])
    lam = 2 * np.pi / np.maximum(k, 1e-6)
    return r_path, phases, k, lam


# ============================================================
#   Helper: configurar matplotlib de manera consistente
# ============================================================

def setup_plot_style():
    """Estilo consistente para todas las figs."""
    plt.rcParams.update({
        "figure.dpi": 100,
        "savefig.dpi": 140,
        "savefig.bbox": "tight",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "grid.linewidth": 0.4,
    })


# ============================================================
#   i18n: strings comunes ES/EN para el overhaul pedagógico
# ============================================================

STRINGS_COMMON = {
    "es": {
        "time": "Tiempo",
        "time_unit": "ns",
        "energy": "Energía",
        "energy_unit": "V²·ns",
        "rotation": "rotación",
        "diff": "DIFERENCIA",
        "verdict_label": "VEREDICTO",
        "viz_amp_prefix": "viz ×",
        "real_label": "velocidad real",
        "amp_label": "velocidad amplificada",
        # Marker legend
        "well_center": "pozo (centro 0V)",
        "source": "fuente",
        "receiver": "receptor",
        "absorber": "absorbedor",
        # Axis & sub-panel titles
        "time_axis": "Tiempo (ns)",
        "timeline": "Línea temporal",
        "e_at_receivers": "Energía acumulada en RECEPTORES (n{nodes})",
        "e_total": "Energía total acumulada en el cluster",
        "diff_cumulative": "DIFERENCIA acumulada (CO − CONTRA)",
        "gain_pct_label": "Ganancia slingshot (%)",
        "co_gt_contra_area": "área CO > CONTRA (slingshot)",
        "e_cumulative_label": "E acumulada (V² · ns)",
    },
    "en": {
        "time": "Time",
        "time_unit": "ns",
        "energy": "Energy",
        "energy_unit": "V²·ns",
        "rotation": "rotation",
        "diff": "DIFFERENCE",
        "verdict_label": "VERDICT",
        "viz_amp_prefix": "viz ×",
        "real_label": "real velocity",
        "amp_label": "amplified velocity",
        # Marker legend
        "well_center": "well (center 0V)",
        "source": "source",
        "receiver": "receiver",
        "absorber": "absorber",
        # Axis & sub-panel titles
        "time_axis": "Time (ns)",
        "timeline": "Timeline",
        "e_at_receivers": "Cumulative energy at RECEIVERS (n{nodes})",
        "e_total": "Total cumulative energy in the cluster",
        "diff_cumulative": "Cumulative DIFFERENCE (CO − CONTRA)",
        "gain_pct_label": "Slingshot gain (%)",
        "co_gt_contra_area": "area CO > CONTRA (slingshot)",
        "e_cumulative_label": "Cumulative E (V² · ns)",
    },
}


def get_strings(lang="es"):
    """Devuelve dict de strings comunes (i18n). Default ES."""
    return STRINGS_COMMON.get(lang, STRINGS_COMMON["es"])


# ============================================================
#   Pedagogical helpers: verdict frame + amp badge
# ============================================================

def render_verdict_text(fig, text, fontsize=18, color="white",
                        bg_color="#0a1828", bg_alpha=0.92,
                        y=0.50, xy_relative=True, max_chars_per_line=None):
    """
    Añade un texto VERDICTO grande sobre la figura — caja semi-translúcida
    centrada con auto-wrap para evitar overflow horizontal.

    max_chars_per_line: si None, se calcula del ancho de la figura.
    El fontsize también se reduce si el texto sigue siendo muy largo.
    """
    import textwrap

    # Auto-determine wrap width based on figure size (in inches)
    if max_chars_per_line is None:
        fig_w_in = fig.get_size_inches()[0]
        # Heurística: ~6 chars por inch a fontsize 18, escalado por fontsize
        max_chars_per_line = max(20, int(fig_w_in * 6 * (18 / fontsize) * 0.9))

    # Wrap por líneas existentes (respeta \n del usuario)
    wrapped_lines = []
    for line in text.split("\n"):
        if len(line) <= max_chars_per_line:
            wrapped_lines.append(line)
        else:
            wrapped_lines.extend(textwrap.wrap(line, width=max_chars_per_line,
                                                break_long_words=False))
    wrapped = "\n".join(wrapped_lines)

    # Reducir fontsize si hay muchas líneas (>4)
    n_lines = len(wrapped_lines)
    if n_lines > 4:
        fontsize = max(10, int(fontsize * 0.75))

    txt = fig.text(
        0.5, y, wrapped,
        ha="center", va="center",
        fontsize=fontsize, fontweight="bold",
        color=color,
        bbox=dict(
            boxstyle="round,pad=0.6",
            facecolor=bg_color, edgecolor="white",
            linewidth=1.5, alpha=bg_alpha,
        ),
        zorder=100,
        transform=fig.transFigure if xy_relative else None,
    )
    txt.set_visible(False)
    return txt


def render_amp_badge(fig, badge_text, x=0.985, y=0.965,
                     fontsize=10, color="white", bg_color="#aa1133"):
    """
    Badge pequeño esquina superior derecha tipo "viz × 3". Indica que la
    visualización amplifica algún aspecto (clip, velocidad, tail).
    """
    return fig.text(
        x, y, badge_text,
        ha="right", va="top",
        fontsize=fontsize, fontweight="bold",
        color=color,
        bbox=dict(
            boxstyle="round,pad=0.35",
            facecolor=bg_color, edgecolor="white",
            linewidth=0.8, alpha=0.95,
        ),
        zorder=99,
        transform=fig.transFigure,
    )


# ============================================================
#   3D visualizations (animated surface + trajectory)
# ============================================================

def render_3d_surface_1d(out_path, V, time_ns, title, verdict,
                         x_label="celda n", t_label="Tiempo (ns)",
                         v_label="V (V)", n_frames=60, dpi=72,
                         cmap="viridis", elev=28, azim_start=-60,
                         azim_sweep=60, amp_badge=None):
    """Surface 3D animada para experimentos 1D: ejes (cell, t, V).
    La cámara gira `azim_sweep` grados durante la animación.

    V: array (N_cells, N_t)
    time_ns: array (N_t,)
    """
    from mpl_toolkits.mplot3d import Axes3D  # noqa
    from matplotlib import animation

    fig = plt.figure(figsize=(11, 8))
    fig.suptitle(title, fontsize=13, fontweight="bold")
    if amp_badge:
        render_amp_badge(fig, amp_badge)
    verdict_artist = render_verdict_text(fig, verdict, fontsize=13)

    ax = fig.add_subplot(111, projection="3d")
    N_x, N_t = V.shape
    x_arr = np.arange(N_x)
    # Submuestreo temporal para que el plot sea manejable
    n_t_show = min(80, N_t)
    t_idx = np.linspace(0, N_t - 1, n_t_show).astype(int)
    X_grid, T_grid = np.meshgrid(x_arr, time_ns[t_idx], indexing="ij")
    V_sub = V[:, t_idx]
    vmax = float(np.percentile(np.abs(V), 99))

    surf = [ax.plot_surface(X_grid, T_grid, np.zeros_like(V_sub),
                              cmap=cmap, vmin=-vmax, vmax=+vmax,
                              edgecolor="none", alpha=0.85)]
    ax.set_xlabel(x_label); ax.set_ylabel(t_label); ax.set_zlabel(v_label)
    ax.set_zlim([-vmax, +vmax])
    ax.view_init(elev=elev, azim=azim_start)

    verdict_hold = 15
    total = n_frames + verdict_hold

    def update(fi):
        if fi < n_frames:
            frac = (fi + 1) / n_frames
            if verdict_artist.get_visible():
                verdict_artist.set_visible(False)
        else:
            frac = 1.0
            if not verdict_artist.get_visible():
                verdict_artist.set_visible(True)
        # Reveal progresivo + rotación de cámara
        n_t_keep = max(2, int(n_t_show * frac))
        V_show = V_sub.copy()
        V_show[:, n_t_keep:] = 0  # esconder futuro
        surf[0].remove()
        surf[0] = ax.plot_surface(X_grid, T_grid, V_show,
                                    cmap=cmap, vmin=-vmax, vmax=+vmax,
                                    edgecolor="none", alpha=0.85)
        ax.view_init(elev=elev, azim=azim_start + azim_sweep * frac)
        return []

    ani = animation.FuncAnimation(fig, update, frames=total,
                                    interval=120, blit=False)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ani.save(out_path, writer="pillow", fps=10, dpi=dpi)
    plt.close(fig)
    try:
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"],
                            check=False, capture_output=True)
    except Exception:
        pass


def render_3d_surface_2d(out_path, coords, V_per_node, time_ns,
                         title, verdict, n_frames=60, dpi=72,
                         cmap="viridis", elev=30, azim_start=-60,
                         azim_sweep=80, amp_badge=None, edges=None):
    """Surface 3D para clusters 2D: ejes (x_mm, y_mm, V) con triangulación.
    Cámara gira durante la animación.

    coords: (N, 2) en m
    V_per_node: array (N_t, N_nodes) o dict {node: array(N_t)}
    time_ns: array (N_t,)
    """
    from mpl_toolkits.mplot3d import Axes3D  # noqa
    from matplotlib import animation
    from matplotlib.tri import Triangulation

    fig = plt.figure(figsize=(11, 8))
    fig.suptitle(title, fontsize=13, fontweight="bold")
    if amp_badge:
        render_amp_badge(fig, amp_badge)
    verdict_artist = render_verdict_text(fig, verdict, fontsize=13)

    ax = fig.add_subplot(111, projection="3d")
    xs = coords[:, 0] * 1e3
    ys = coords[:, 1] * 1e3
    N_nodes = coords.shape[0]

    if isinstance(V_per_node, dict):
        V_arr = np.stack([V_per_node[i] if i in V_per_node
                           else np.zeros_like(time_ns)
                           for i in range(N_nodes)])
    else:
        V_arr = V_per_node

    vmax = float(np.percentile(np.abs(V_arr), 99))
    tri = Triangulation(xs, ys)

    n_t_show = min(80, len(time_ns))
    t_idx = np.linspace(0, len(time_ns) - 1, n_t_show).astype(int)

    surf = [None]
    initial_V = V_arr[:, t_idx[0]]
    surf[0] = ax.plot_trisurf(tri, initial_V, cmap=cmap,
                                vmin=-vmax, vmax=+vmax,
                                edgecolor="none", alpha=0.92)
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)"); ax.set_zlabel("V (V)")
    ax.set_zlim([-vmax, +vmax])
    ax.view_init(elev=elev, azim=azim_start)
    txt = fig.text(0.02, 0.95, "", fontsize=10,
                    color="black", bbox=dict(facecolor="white", alpha=0.7))

    verdict_hold = 15
    total = n_t_show + verdict_hold

    def update(fi):
        if fi < n_t_show:
            idx = t_idx[fi]
            if verdict_artist.get_visible():
                verdict_artist.set_visible(False)
        else:
            idx = t_idx[-1]
            if not verdict_artist.get_visible():
                verdict_artist.set_visible(True)
        V_now = V_arr[:, idx]
        surf[0].remove()
        surf[0] = ax.plot_trisurf(tri, V_now, cmap=cmap,
                                    vmin=-vmax, vmax=+vmax,
                                    edgecolor="none", alpha=0.92)
        ax.view_init(elev=elev,
                      azim=azim_start + azim_sweep * (fi / max(total - 1, 1)))
        txt.set_text(f"t = {time_ns[idx]:.1f} ns")
        return []

    ani = animation.FuncAnimation(fig, update, frames=total,
                                    interval=130, blit=False)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ani.save(out_path, writer="pillow", fps=10, dpi=dpi)
    plt.close(fig)
    try:
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"],
                            check=False, capture_output=True)
    except Exception:
        pass


def render_3d_trajectory(out_path, trajectory_xyz, title, verdict,
                         well_xy_mm=(0, 0), n_frames=60, dpi=72,
                         elev=25, azim_start=-60, azim_sweep=80,
                         amp_badge=None):
    """Trayectoria 3D en (x_mm, y_mm, t_ns) animada con reveal progresivo.

    trajectory_xyz: array (N_t, 3) con columnas [x_mm, y_mm, t_ns]
    well_xy_mm: posición del pozo central (para marcar el atractor).
    """
    from mpl_toolkits.mplot3d import Axes3D  # noqa
    from matplotlib import animation

    fig = plt.figure(figsize=(10, 8))
    fig.suptitle(title, fontsize=13, fontweight="bold")
    if amp_badge:
        render_amp_badge(fig, amp_badge)
    verdict_artist = render_verdict_text(fig, verdict, fontsize=13)

    ax = fig.add_subplot(111, projection="3d")
    valid = ~np.isnan(trajectory_xyz[:, 0])
    if not valid.any():
        plt.close(fig); return
    xyz = trajectory_xyz[valid]

    # Marcar el pozo como línea vertical
    t_min, t_max = xyz[:, 2].min(), xyz[:, 2].max()
    ax.plot([well_xy_mm[0]] * 2, [well_xy_mm[1]] * 2, [t_min, t_max],
             "k--", lw=1.5, alpha=0.6, label="pozo")

    line, = ax.plot([], [], [], "-", color="crimson", lw=2.8, alpha=0.9)
    dot = ax.scatter([], [], [], s=180, c="gold",
                      edgecolors="black", linewidths=1.5)
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)"); ax.set_zlabel("t (ns)")
    ax.set_xlim([xyz[:, 0].min() - 5, xyz[:, 0].max() + 5])
    ax.set_ylim([xyz[:, 1].min() - 5, xyz[:, 1].max() + 5])
    ax.set_zlim([t_min, t_max])
    ax.view_init(elev=elev, azim=azim_start)
    ax.legend(fontsize=8)

    verdict_hold = 15
    total = n_frames + verdict_hold

    def update(fi):
        if fi < n_frames:
            frac = (fi + 1) / n_frames
            if verdict_artist.get_visible():
                verdict_artist.set_visible(False)
        else:
            frac = 1.0
            if not verdict_artist.get_visible():
                verdict_artist.set_visible(True)
        n_show = max(2, int(len(xyz) * frac))
        line.set_data(xyz[:n_show, 0], xyz[:n_show, 1])
        line.set_3d_properties(xyz[:n_show, 2])
        cur = xyz[n_show - 1]
        dot._offsets3d = ([cur[0]], [cur[1]], [cur[2]])
        ax.view_init(elev=elev,
                      azim=azim_start + azim_sweep * (fi / max(total - 1, 1)))
        return []

    ani = animation.FuncAnimation(fig, update, frames=total,
                                    interval=130, blit=False)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ani.save(out_path, writer="pillow", fps=10, dpi=dpi)
    plt.close(fig)
    try:
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"],
                            check=False, capture_output=True)
    except Exception:
        pass


def dramatic_pulse_overlay(ax, centroid_xy_mm, head_color="lime",
                           tail_color="lime", tail_length=0,
                           head_size=240, tail_lw=2.5, tail_alpha=0.55):
    """
    Dibuja un "cometa pedagógico" clásico: dot brillante + cola fija.
    centroid_xy_mm: array (N_history, 2) con la trayectoria.
    tail_length: cuántos puntos hacia atrás incluir como cola. 0 = ninguno.

    Devuelve (head_scatter, tail_line) artists.
    """
    if tail_length > 0 and len(centroid_xy_mm) > 1:
        tail = centroid_xy_mm[-tail_length:]
        tail_valid = ~np.isnan(tail[:, 0])
        tail_pts = tail[tail_valid]
        if len(tail_pts) >= 2:
            ln, = ax.plot(tail_pts[:, 0], tail_pts[:, 1],
                          color=tail_color, lw=tail_lw,
                          alpha=tail_alpha, zorder=9,
                          path_effects=[pe.Stroke(linewidth=tail_lw + 1.5,
                                                   foreground="black",
                                                   alpha=0.4),
                                        pe.Normal()])
        else:
            ln = None
    else:
        ln = None
    if not np.isnan(centroid_xy_mm[-1, 0]):
        head = ax.scatter(
            [centroid_xy_mm[-1, 0]], [centroid_xy_mm[-1, 1]],
            c=head_color, s=head_size,
            edgecolor="black", linewidth=1.5, zorder=10,
        )
    else:
        head = None
    return head, ln


# ============================================================
#   Cinematic animation: GIF side-by-side con narrativa
# ============================================================

def _compute_particle_tracks(V_sub, coords, n_particles=3,
                             trail_length=10, smooth_sigma=0.0,
                             nms_radius_mm=8.0, min_amp_frac=0.10):
    """
    Detecta N particulas representativas en cada frame mediante peak detection
    con non-maximum suppression espacial. Cada particula = pico local del |V|
    en su vecindad de radio `nms_radius_mm`. Asocia frames consecutivos por
    nearest-neighbor con histeresis para que las trazas no salten.

    V_sub: (N_nodes, N_t)  campo a cada nodo en cada tiempo (ya recortado)
    Retorna:
        tracks: (N_t, n_particles, 2)  coordenadas (x, y) en mm
        track_amp: (N_t, n_particles)  amplitud del pico
        track_valid: (N_t, n_particles) bool
    """
    N_nodes, N_t = V_sub.shape
    xy = coords * 1e3  # mm
    tracks = np.full((N_t, n_particles, 2), np.nan)
    track_amp = np.zeros((N_t, n_particles))
    track_valid = np.zeros((N_t, n_particles), dtype=bool)

    # Amplitud absoluta del campo
    amp = np.abs(V_sub)
    amp_global_max = amp.max() if amp.size else 1.0
    floor = min_amp_frac * amp_global_max

    prev_pts = None
    for t_idx in range(N_t):
        a = amp[:, t_idx].copy()
        if a.max() < floor:
            prev_pts = None
            continue
        # NMS espacial: extraer top-K picos
        picks = []
        a_work = a.copy()
        for _ in range(n_particles):
            if a_work.max() < floor:
                break
            i = int(np.argmax(a_work))
            picks.append((xy[i, 0], xy[i, 1], float(a[i])))
            # suprimir vecindad
            dists = np.hypot(xy[:, 0] - xy[i, 0], xy[:, 1] - xy[i, 1])
            a_work[dists < nms_radius_mm] = 0.0
        if not picks:
            prev_pts = None
            continue
        # Asociacion temporal por nearest-neighbor a prev_pts
        cur_pts = np.array([[p[0], p[1]] for p in picks])
        cur_amp = np.array([p[2] for p in picks])
        if prev_pts is not None and len(prev_pts) > 0:
            # asociar cada particula previa con peak mas cercano
            assigned = [-1] * len(prev_pts)
            used = set()
            for pi, pp in enumerate(prev_pts):
                d = np.hypot(cur_pts[:, 0] - pp[0], cur_pts[:, 1] - pp[1])
                # ignorar ya usados
                for u in used:
                    d[u] = 1e9
                if len(d) and d.min() < 25.0:  # mm threshold
                    j = int(np.argmin(d))
                    assigned[pi] = j
                    used.add(j)
            # rellenar particulas adicionales con peaks no usados
            new_order = []
            new_amps = []
            for pi in range(len(prev_pts)):
                j = assigned[pi]
                if j >= 0:
                    new_order.append(cur_pts[j])
                    new_amps.append(cur_amp[j])
                else:
                    new_order.append([np.nan, np.nan])
                    new_amps.append(0.0)
            # asignar peaks restantes a slots vacios
            free_slots = [pi for pi in range(n_particles)
                          if pi >= len(prev_pts) or assigned[pi] < 0]
            remaining = [j for j in range(len(cur_pts)) if j not in used]
            for pi, j in zip(free_slots, remaining):
                if pi < n_particles:
                    new_order[pi] = cur_pts[j] if pi < len(new_order) \
                                    else cur_pts[j]
                    if pi >= len(new_order):
                        new_order.append(cur_pts[j])
                        new_amps.append(cur_amp[j])
                    else:
                        new_order[pi] = cur_pts[j]
                        new_amps[pi] = cur_amp[j]
            cur_pts_ordered = np.array(new_order[:n_particles])
            cur_amp_ordered = np.array(new_amps[:n_particles])
        else:
            cur_pts_ordered = np.full((n_particles, 2), np.nan)
            cur_amp_ordered = np.zeros(n_particles)
            for j in range(min(len(cur_pts), n_particles)):
                cur_pts_ordered[j] = cur_pts[j]
                cur_amp_ordered[j] = cur_amp[j]
        tracks[t_idx] = cur_pts_ordered
        track_amp[t_idx] = cur_amp_ordered
        track_valid[t_idx] = ~np.isnan(cur_pts_ordered[:, 0])
        prev_pts = cur_pts_ordered

    return tracks, track_amp, track_valid


def cinematic_animation(
    coords, edges, time_ns, runs, out_path,
    titles=None, fig_title="", fps=20, t_window=None, sym_clip=None,
    dpi=90, source_nodes=None, receiver_nodes=None,
    absorber_node=None, well_node=None, bias_overlay_funcs=None,
    annotations=None, event_marks=None, energy_trace=True,
    coord_unit_mm=True,
    show_particles=True, n_particles=3, particle_filter_data=None,
    particle_trail=12, particle_nms_mm=8.0, particle_min_amp_frac=0.12,
    particle_trail_mode="full",  # "full" | "comet" | "fade" | "orbit"
    particle_motion_arrow=False,
    n_frames=None,           # override del numero total de frames
    slow_mo=None,            # [(t0, t1, factor)] gasta mas frames en [t0,t1]
    zoom_xy_mm=None,         # (xmin, xmax, ymin, ymax) en mm
    field_alpha=1.0,         # transparencia del campo (para ver trayectorias)
    show_field=True,         # opcional: ocultar el heatmap del campo
    trajectory_mode="centroid",  # "centroid" | "peaks" | "per_source"
    ghost_path=True,             # dibuja la trayectoria completa como linea fantasma
    ghost_alpha=0.30,            # alpha del ghost path
    ghost_lw=2.2,                # ancho del ghost path
    preview_hold=8,              # repetir el primer frame N veces antes de empezar
    trail_threshold=0.04,        # umbral para considerar centroide valido
    per_source_nodes=None,       # lista de nodos fuente (solo per_source)
    per_source_fire_times=None,  # lista de t_fire en ns por fuente (None = 0)
    per_source_sigma_mm=8.0,     # radio Gaussian inicial por fuente (mm)
    per_source_growth_mm_per_ns=0.7,  # crecimiento del radio (mm/ns)
    wave_envelope=False,         # mostrar |envelope(V)| en lugar de V signed
    wave_envelope_thresh=0.35,   # umbral relativo |V|/|V|_max global
    wave_focus_field=False,      # nodos mas grandes, alta saturacion (sin particulas)
    diff_run=False,              # ultimo run en runs es la diferencia
    rotation_arrows=None,        # lista por run: +1, -1, 0 (sin) o None
    run_display_modes=None,      # lista por run: "envelope" | "signed" (None=auto)
    energy_trace_nodes=None,     # nodos sobre los que sumar E_t (None=todos)
    energy_trace_runs=None,      # indices de runs a graficar (None=todos)
    energy_trace_labels=None,    # etiquetas custom para las trazas
    energy_trace_diff=False,     # si True, agregar curva DIFERENCIA = run0 - run1
    energy_trace_emphasis=False, # chart mas grande y bold
    run_sym_clips=None,          # lista por run: sym_clip override
    # --- Pedagogical overhaul extensions (2026-05) ---
    verdict_text=None,           # texto del veredicto final
    verdict_hold_frames=0,       # frames extra al final con verdict visible
    amp_badge=None,              # "viz × 3" badge corner superior derecho
    fig_title_fontsize=14,       # tamaño del banner superior
    lang="es",                   # "es" | "en" — i18n de las UI labels
    panel_skip_particles=None,   # list[bool] por run: True = no draw particles/ghost
):
    """
    Crea un GIF side-by-side de N runs con anotaciones cinematograficas:
      - Titulo grande del fenomeno
      - Time bar abajo
      - Fuentes (estrellas verdes), receptores (cuadrados azules),
        absorbedor (X cyan)
      - Overlay del bias por debajo (si bias_overlay_funcs)
      - Traza energetica acumulada abajo
      - Anotaciones de eventos (e.g., "pulso entra ergosfera")

    Parametros:
      coords: (N, 2) coordenadas de los nodos
      edges: lista de pares (i, j)
      time_ns: array temporal compartido entre runs
      runs: lista de dicts {label, data}  donde data es {node_idx: V_array}
      titles: lista de titulos por panel (uno por run)
      fig_title: titulo global del fenomeno
      t_window: (t0, t1) para limitar la animacion
      sym_clip: limite |V| (auto = percentil 99 si None)
      source_nodes, receiver_nodes, absorber_node: para marcadores
      bias_overlay_funcs: lista de funciones bias(t_ns) -> array por nodo,
                         si se da, dibuja un mapa de bias subyacente
      annotations: lista [(t_ns, text), ...] eventos a mostrar
      event_marks: lista [(t_ns, label), ...] marcas en la time bar
      energy_trace: si True, dibuja energy(t) acumulada abajo

    Estructura de la figura:
      Fila 1: paneles de campo V(x,y,t)  (1 por run)
      Fila 2: time bar + anotaciones (todo el ancho)
      Fila 3 (opcional): trazas energeticas (todo el ancho)
    """
    n_runs = len(runs)
    if titles is None:
        titles = [run.get("label", f"run {i}") for i, run in enumerate(runs)]

    if t_window:
        mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
        time_anim = time_ns[mask]
    else:
        mask = slice(None)
        time_anim = time_ns

    N = coords.shape[0]
    V_all_runs = []
    for run in runs:
        V = np.stack([run["data"][i] if i in run["data"]
                      else np.zeros_like(time_ns) for i in range(N)])
        V_all_runs.append(V[:, mask] if isinstance(mask, np.ndarray) else V)

    # ---- Modo envelope: |hilbert(V)| en lugar de V signed ----
    # Quita la oscilacion rapida (la onda parpadea rojo<->azul a MHz)
    # y deja solo el SOBRE del paquete - se ve un blob brillante que viaja.
    # Si run_display_modes esta dado, cada run se trata distinto:
    #   "envelope" -> |hilbert(V)| con cmap positivo (hot/inferno)
    #   "signed"   -> V directo con RdBu_r (util para paneles diferencia)
    if run_display_modes is None:
        if wave_envelope:
            display_modes = ["envelope"] * n_runs
        else:
            display_modes = ["signed"] * n_runs
    else:
        display_modes = list(run_display_modes) + ["envelope"] * \
            max(0, n_runs - len(run_display_modes))
    # Pre-computar envelopes para runs marcados como "envelope"
    V_display_runs = []
    for i_run, V_run in enumerate(V_all_runs):
        if display_modes[i_run] == "envelope":
            try:
                from scipy.signal import hilbert
                env = np.abs(hilbert(V_run, axis=1)).astype(np.float32)
            except Exception:
                env = np.abs(V_run).astype(np.float32)
            V_display_runs.append(env)
        else:
            V_display_runs.append(V_run.astype(np.float32))

    # Campo usado SOLO para detectar particulas (puede pasar versiones
    # filtradas para sustraer bias rotante). Si no, usa V_all_runs.
    if particle_filter_data is not None:
        V_for_particles = []
        for run_filt in particle_filter_data:
            V = np.stack([run_filt[i] if i in run_filt
                          else np.zeros_like(time_ns) for i in range(N)])
            V_for_particles.append(V[:, mask] if isinstance(mask, np.ndarray)
                                   else V)
    else:
        V_for_particles = V_all_runs

    # Submuestreo a n_frames (~100 por defecto). slow_mo permite gastar mas
    # frames en intervalos clave: cada (t0, t1, factor) re-muestrea esa
    # ventana con un factor extra.
    if n_frames is None:
        n_frames = min(120, len(time_anim))
    if slow_mo:
        # Construir lista de indices con densidad variable
        base_n = n_frames
        # densidad base 1.0; en cada slow_mo ventana, densidad = factor
        weight = np.ones(len(time_anim))
        for (t0_sm, t1_sm, fac) in slow_mo:
            m_sm = (time_anim >= t0_sm) & (time_anim <= t1_sm)
            weight[m_sm] = fac
        # CDF de pesos -> elegir n_frames muestras equiespaciadas en CDF
        cdf = np.cumsum(weight)
        cdf /= cdf[-1]
        u = np.linspace(0, 1, base_n)
        idx_frames = np.searchsorted(cdf, u)
        idx_frames = np.clip(idx_frames, 0, len(time_anim) - 1)
        idx_frames = np.unique(idx_frames)
    else:
        step = max(1, len(time_anim) // n_frames)
        idx_frames = np.arange(0, len(time_anim), step)

    # Preview hold: repetir el primer frame para que el espectador
    # asimile el contexto (fuentes, pozo, trayectoria fantasma) antes
    # de que la accion empiece.
    if preview_hold and preview_hold > 0:
        pre = np.full(preview_hold, idx_frames[0])
        idx_frames = np.concatenate([pre, idx_frames])

    # Verdict hold: repetir el último frame al final con texto VERDICTO
    # superpuesto. Se vuelve visible al entrar en esta fase.
    _verdict_start = None
    if verdict_text and verdict_hold_frames > 0:
        post = np.full(verdict_hold_frames, idx_frames[-1])
        _verdict_start = len(idx_frames)
        idx_frames = np.concatenate([idx_frames, post])

    if sym_clip is None:
        sym_clip = max(np.percentile(np.abs(V), 99) for V in V_all_runs) * 0.6

    # Pre-computar tracks de particulas
    # En modo "centroid" (recomendado), la trayectoria activa es el centroide
    # energetico ponderado por V^2 sobre todos los nodos => suave y monotono.
    # En modo "peaks" se usan los top-K picos locales con NMS espacial.
    tracks_runs = []
    ghost_paths_runs = []   # lista por run: array (Nframes_anim, 2) en mm
    coord_scale = 1e3 if coord_unit_mm else 1.0
    if show_particles:
        if trajectory_mode == "centroid":
            # Para "centroid" forzamos n_particles=1 (la trayectoria es unica).
            # Si el usuario pidio mas particulas, se ignora.
            effective_n_parts = 1
            for Vf in V_for_particles:
                # Vf: (N_nodes, N_t_anim). Computar centroide ponderado por V^2.
                E = Vf ** 2
                E_total = E.sum(axis=0)
                # Threshold relativo al maximo de E_total en la ventana
                E_max = E_total.max() if E_total.size else 1.0
                thr = max(trail_threshold * E_max, 1e-12)
                valid = E_total > thr
                x_cen = np.full(Vf.shape[1], np.nan)
                y_cen = np.full(Vf.shape[1], np.nan)
                xs = coords[:, 0]
                ys = coords[:, 1]
                # vectorizado: para cada t, x_cen = sum(E * x) / sum(E)
                Ex = (E.T @ xs)   # shape (N_t,)
                Ey = (E.T @ ys)
                with np.errstate(invalid="ignore", divide="ignore"):
                    x_full = Ex / np.maximum(E_total, 1e-30)
                    y_full = Ey / np.maximum(E_total, 1e-30)
                x_cen[valid] = x_full[valid]
                y_cen[valid] = y_full[valid]
                # Suavizado temporal corto (ventana ~3 muestras) para limpiar
                # micro-jitter sin desplazar el frente.
                def _smooth(a, win=3):
                    out = a.copy()
                    if win < 2:
                        return out
                    pad = win // 2
                    # convolucion solo en zonas validas
                    valid_m = ~np.isnan(a)
                    if valid_m.sum() < win:
                        return out
                    kernel = np.ones(win) / win
                    a_pad = np.where(valid_m, a, 0.0)
                    n_pad = np.where(valid_m, 1.0, 0.0)
                    num = np.convolve(a_pad, kernel, mode="same")
                    den = np.convolve(n_pad, kernel, mode="same")
                    with np.errstate(invalid="ignore", divide="ignore"):
                        s = num / np.maximum(den, 1e-9)
                    out[valid_m] = s[valid_m]
                    return out
                x_cen = _smooth(x_cen, win=5)
                y_cen = _smooth(y_cen, win=5)
                # tracks shape: (N_t, n_parts, 2) en unidades de plot
                tr = np.full((Vf.shape[1], 1, 2), np.nan)
                tr[:, 0, 0] = x_cen * coord_scale
                tr[:, 0, 1] = y_cen * coord_scale
                tracks_runs.append(tr)
                # ghost path = la misma trayectoria completa
                ghost = np.column_stack([x_cen * coord_scale,
                                         y_cen * coord_scale])
                ghost_paths_runs.append(ghost)
            # Actualizamos n_particles para el resto del codigo
            n_particles = effective_n_parts
        elif trajectory_mode == "per_source":
            # Una particula por fuente. Para cada fuente s_i, usamos una
            # ventana Gaussiana centrada en s_i con radio creciente con el
            # tiempo desde t_fire_i. Dentro de la ventana, el "centroide
            # local" es la posicion ponderada por V^2 * w(distancia).
            # Esto fuerza a cada particula a empezar en su fuente y seguir
            # SU PROPIO frente conforme se expande, sin mezclarse con los
            # frentes de las otras fuentes.
            if per_source_nodes is None or len(per_source_nodes) == 0:
                raise ValueError("per_source mode requiere per_source_nodes")
            # Permitir list-of-lists (1 por run) o lista plana (compartida)
            psn = per_source_nodes
            if isinstance(psn[0], (list, tuple, np.ndarray)):
                psn_per_run = [list(x) for x in psn]
            else:
                psn_per_run = [list(psn) for _ in range(n_runs)]
            psft = per_source_fire_times
            if psft is not None and len(psft) and isinstance(
                    psft[0], (list, tuple, np.ndarray)):
                psft_per_run = [list(x) for x in psft]
            elif psft is not None:
                psft_per_run = [list(psft) for _ in range(n_runs)]
            else:
                psft_per_run = [[0.0] * len(s) for s in psn_per_run]
            # max # sources determina el tamano del eje "particula"
            effective_n_parts = max(len(s) for s in psn_per_run)
            xs = coords[:, 0] * coord_scale  # (N,)
            ys = coords[:, 1] * coord_scale
            for run_idx, Vf in enumerate(V_for_particles):
                srcs = psn_per_run[run_idx]
                fires = psft_per_run[run_idx]
                n_src = len(srcs)
                src_coords_mm = coords[srcs] * coord_scale  # (n_src, 2)
                E = Vf ** 2  # (N_nodes, N_t_anim)
                E_max_global = E.max() if E.size else 1.0
                E_floor = max(trail_threshold * E_max_global, 1e-12)
                tr = np.full((Vf.shape[1], effective_n_parts, 2), np.nan)
                ghosts_for_run = []
                for si in range(n_src):
                    sx, sy = src_coords_mm[si]
                    t_fire = float(fires[si])
                    # Distancia de cada nodo a la fuente si (mm)
                    d_to_src = np.hypot(xs - sx, ys - sy)
                    # Para cada t, sigma(t) crece desde sigma_min
                    x_track = np.full(Vf.shape[1], np.nan)
                    y_track = np.full(Vf.shape[1], np.nan)
                    for ti in range(Vf.shape[1]):
                        t_now = time_anim[ti]
                        dt_fire = max(0.0, t_now - t_fire)
                        # Suprimir antes de que la fuente dispare
                        if t_now < t_fire - 1.0:
                            continue
                        sigma = per_source_sigma_mm + \
                                per_source_growth_mm_per_ns * dt_fire
                        # Peso Gaussian: enfasis en la vecindad de la fuente
                        # que se expande con t. Acotado para no abarcar todo
                        # el cluster (max ~ 1.5 x radio del cluster).
                        sigma = min(sigma, 35.0)
                        w_geo = np.exp(-(d_to_src ** 2) / (2 * sigma ** 2))
                        w_total = E[:, ti] * w_geo
                        wsum = w_total.sum()
                        if wsum < E_floor * 0.1:
                            # Antes de que llegue energia significativa,
                            # fijar particula en la fuente
                            if t_now <= t_fire + 1.5:
                                x_track[ti] = sx
                                y_track[ti] = sy
                            continue
                        x_track[ti] = (w_total * xs).sum() / wsum
                        y_track[ti] = (w_total * ys).sum() / wsum
                    # Suavizado temporal
                    def _smooth_arr(a, win=5):
                        out = a.copy()
                        valid_m = ~np.isnan(a)
                        if valid_m.sum() < win:
                            return out
                        kernel = np.ones(win) / win
                        a_pad = np.where(valid_m, a, 0.0)
                        n_pad = np.where(valid_m, 1.0, 0.0)
                        num = np.convolve(a_pad, kernel, mode="same")
                        den = np.convolve(n_pad, kernel, mode="same")
                        with np.errstate(invalid="ignore", divide="ignore"):
                            s = num / np.maximum(den, 1e-9)
                        out[valid_m] = s[valid_m]
                        return out
                    x_track = _smooth_arr(x_track, win=5)
                    y_track = _smooth_arr(y_track, win=5)
                    tr[:, si, 0] = x_track
                    tr[:, si, 1] = y_track
                    ghosts_for_run.append(np.column_stack([x_track, y_track]))
                # Si este run tiene menos fuentes que effective_n_parts,
                # los slots restantes quedan en NaN (no se dibujan).
                tracks_runs.append(tr)
                ghost_paths_runs.append(ghosts_for_run)
            n_particles = effective_n_parts
        else:
            for Vf in V_for_particles:
                tr, _, _ = _compute_particle_tracks(
                    Vf, coords, n_particles=n_particles,
                    trail_length=particle_trail,
                    nms_radius_mm=particle_nms_mm,
                    min_amp_frac=particle_min_amp_frac,
                )
                tracks_runs.append(tr)
                ghost_paths_runs.append(None)  # peaks no tiene ghost por defecto
    else:
        tracks_runs = [None] * n_runs
        ghost_paths_runs = [None] * n_runs

    # Per-panel particle suppression (e.g., DIFF panel where centroid
    # is not physically meaningful). For each run flagged True, replace
    # tracks/ghosts with None so the update loop renders nothing.
    if panel_skip_particles is not None:
        for i in range(min(n_runs, len(panel_skip_particles))):
            if panel_skip_particles[i]:
                tracks_runs[i] = None
                ghost_paths_runs[i] = None

    # Pre-computar interpolacion sobre rejilla regular para campo continuo.
    # En modo wave_focus_field, en lugar de circulos por nodo, se renderiza
    # un mapa interpolado (cubico) sobre una rejilla, recortado al hexagono
    # del cluster. Esto da apariencia de "onda continua" en lugar de "puntos".
    field_grid = None
    if wave_focus_field:
        try:
            from scipy.interpolate import griddata
            from scipy.spatial import ConvexHull
            from matplotlib.path import Path as MplPath
        except ImportError:
            griddata = None
        if griddata is not None:
            xs_mm = coords[:, 0] * coord_scale
            ys_mm = coords[:, 1] * coord_scale
            xmin, xmax = xs_mm.min(), xs_mm.max()
            ymin, ymax = ys_mm.min(), ys_mm.max()
            pad = 0.06 * max(xmax - xmin, ymax - ymin)
            nx, ny = 180, 180
            gx = np.linspace(xmin - pad, xmax + pad, nx)
            gy = np.linspace(ymin - pad, ymax + pad, ny)
            grid_x, grid_y = np.meshgrid(gx, gy)
            pts = np.column_stack([xs_mm, ys_mm])
            try:
                hull = ConvexHull(pts)
                hex_path = MplPath(pts[hull.vertices])
                inside_mask = hex_path.contains_points(
                    np.column_stack([grid_x.ravel(), grid_y.ravel()])
                ).reshape(grid_x.shape)
            except Exception:
                inside_mask = np.ones_like(grid_x, dtype=bool)
            # Pre-interpolar campo a mostrar en idx_frames. Si display_mode=
            # "envelope" se usa el envelope precomputado (V_display_runs).
            V_grid_runs = []
            for V in V_display_runs:
                stacks = []
                for fi_local in range(len(idx_frames)):
                    idx_local = idx_frames[fi_local]
                    Vt = V[:, idx_local]
                    Vg = griddata(pts, Vt, (grid_x, grid_y),
                                  method="cubic", fill_value=0.0)
                    Vg = np.where(inside_mask, Vg, np.nan)
                    stacks.append(Vg.astype(np.float32))
                V_grid_runs.append(np.stack(stacks))
            field_grid = {
                "grid_x": grid_x, "grid_y": grid_y,
                "inside_mask": inside_mask,
                "V_grid_runs": V_grid_runs,
                "extent": [gx[0], gx[-1], gy[0], gy[-1]],
            }
            # Tambien pre-interpolar bias overlay si existe
            if bias_overlay_funcs is not None:
                bias_grid_runs = []
                for fi_local in range(n_runs):
                    if bias_overlay_funcs[fi_local] is None:
                        bias_grid_runs.append(None)
                        continue
                    stacks = []
                    for fl in range(len(idx_frames)):
                        idx_local = idx_frames[fl]
                        bias_t = bias_overlay_funcs[fi_local](time_anim[idx_local])
                        Bg = griddata(pts, bias_t, (grid_x, grid_y),
                                      method="cubic", fill_value=0.0)
                        Bg = np.where(inside_mask, Bg, np.nan)
                        stacks.append(Bg.astype(np.float32))
                    bias_grid_runs.append(np.stack(stacks))
                field_grid["bias_grid_runs"] = bias_grid_runs

    # Layout: 2 rows (fields + timeline). Energy adds 1 more row.
    n_extra_rows = 1 + (1 if energy_trace else 0)
    # En modo emphasis, el chart de E es ALTO para que las curvas y la
    # firma sean inmediatamente legibles.
    fig_h = 6 + 1.5 * n_extra_rows
    if energy_trace and energy_trace_emphasis:
        fig_h += 1.8  # mas alto para incluir el chart de % gain
    fig = plt.figure(figsize=(5.5 * n_runs, fig_h))
    if energy_trace and energy_trace_emphasis:
        height_ratios = [4, 0.6, 2.6]
    else:
        height_ratios = [4] + [1] * n_extra_rows
    gs = fig.add_gridspec(
        1 + n_extra_rows, n_runs, height_ratios=height_ratios,
        hspace=0.30, wspace=0.10
    )

    # i18n lookup table
    S_UI = STRINGS_COMMON.get(lang, STRINGS_COMMON["es"])

    if fig_title:
        fig.suptitle(fig_title, fontsize=fig_title_fontsize,
                     fontweight="bold", y=0.99)

    # Pedagogical extensions: amp badge (siempre visible) + verdict text
    # (oculto hasta los últimos N frames).
    _amp_badge_artist = None
    if amp_badge:
        _amp_badge_artist = render_amp_badge(fig, amp_badge)
    _verdict_artist = None
    if verdict_text and verdict_hold_frames > 0:
        _verdict_artist = render_verdict_text(fig, verdict_text,
                                              fontsize=16)

    # Eje campos
    ax_fields = []
    scs = []           # artistas del campo (V): scatter o imshow
    scs_bias = []      # artistas del bias overlay (None si no aplica)
    is_imshow = (field_grid is not None)
    txts_t = []
    for i in range(n_runs):
        ax = fig.add_subplot(gs[0, i])
        ax_fields.append(ax)
        # ---- Capa BIAS (capa de fondo, fondo "espaciotiempo") ----
        bias_artist = None
        if bias_overlay_funcs and bias_overlay_funcs[i] is not None:
            if is_imshow and field_grid.get("bias_grid_runs") is not None:
                B_all = field_grid["bias_grid_runs"][i]
                # Rango global para que la oscilacion del bias sea visible
                B_finite = B_all[np.isfinite(B_all)]
                bmean = float(np.nanmean(B_finite)) if B_finite.size else 0.0
                bspan = float(np.nanmax(np.abs(B_finite - bmean))) \
                    if B_finite.size else 1.0
                bspan = max(bspan, 1.0)
                bias_artist = ax.imshow(
                    B_all[0], extent=field_grid["extent"], origin="lower",
                    cmap="copper", alpha=0.85,
                    vmin=bmean - bspan, vmax=bmean + bspan,
                    aspect="equal", interpolation="bilinear", zorder=0,
                )
            else:
                bias0 = bias_overlay_funcs[i](time_anim[0])
                bias_artist = ax.scatter(
                    coords[:, 0]*1e3 if coord_unit_mm else coords[:, 0],
                    coords[:, 1]*1e3 if coord_unit_mm else coords[:, 1],
                    c=bias0, s=420, cmap="copper",
                    alpha=0.35, zorder=0,
                    vmin=np.min(bias0)-1, vmax=np.max(bias0)+1)
        scs_bias.append(bias_artist)
        # ---- Edges (lattice) ----
        for a, b in edges:
            x = [coords[a, 0]*1e3, coords[b, 0]*1e3] if coord_unit_mm else \
                [coords[a, 0], coords[b, 0]]
            y = [coords[a, 1]*1e3, coords[b, 1]*1e3] if coord_unit_mm else \
                [coords[a, 1], coords[b, 1]]
            ax.plot(x, y, color="lightgray", lw=0.4, zorder=1, alpha=0.4)
        # ---- Capa onda (V, campo dinamico filtrado) ----
        if is_imshow:
            from matplotlib.colors import LinearSegmentedColormap
            mode_i = display_modes[i] if i < len(display_modes) else "signed"
            # Colormap distinto segun el modo:
            #  - "envelope" -> hot single-color (lima->amarillo->blanco) con
            #    fondo transparente. La onda aparece como un BLOB brillante
            #    que VIAJA sin parpadear.
            #  - "signed" -> RdBu_r con centro transparente (para paneles
            #    diferencia donde el signo importa).
            # Override sym_clip por run si esta dado
            sym_clip_i = sym_clip
            if run_sym_clips is not None and i < len(run_sym_clips):
                sym_clip_i = run_sym_clips[i]
            if mode_i == "envelope":
                env_cmap = LinearSegmentedColormap.from_list(
                    "wave_env", [
                        (0.00, (0.00, 0.00, 0.00, 0.00)),
                        (0.08, (0.10, 0.05, 0.30, 0.30)),
                        (0.25, (0.30, 0.10, 0.50, 0.65)),
                        (0.45, (0.85, 0.30, 0.20, 0.85)),
                        (0.70, (0.99, 0.75, 0.10, 0.95)),
                        (1.00, (1.00, 1.00, 0.95, 1.00)),
                    ], N=256)
                V0_grid = field_grid["V_grid_runs"][i][0]
                env_max = float(np.nanpercentile(
                    field_grid["V_grid_runs"][i], 98))
                vmax_use = max(sym_clip_i * 1.5, env_max * 0.7)
                sc = ax.imshow(
                    V0_grid, extent=field_grid["extent"], origin="lower",
                    cmap=env_cmap,
                    vmin=0, vmax=vmax_use,
                    aspect="equal", interpolation="bilinear",
                    zorder=2,
                )
            else:
                wave_cmap = LinearSegmentedColormap.from_list(
                    "wave_transp_mid", [
                        (0.00, (0.08, 0.20, 0.55, 1.00)),
                        (0.20, (0.25, 0.50, 0.85, 0.90)),
                        (0.38, (0.65, 0.80, 0.95, 0.25)),
                        (0.46, (0.95, 0.95, 0.97, 0.00)),
                        (0.54, (0.97, 0.95, 0.95, 0.00)),
                        (0.62, (0.95, 0.75, 0.65, 0.25)),
                        (0.80, (0.92, 0.40, 0.30, 0.90)),
                        (1.00, (0.55, 0.05, 0.08, 1.00)),
                    ], N=256)
                V0_grid = field_grid["V_grid_runs"][i][0]
                sc = ax.imshow(
                    V0_grid, extent=field_grid["extent"], origin="lower",
                    cmap=wave_cmap,
                    vmin=-sym_clip_i, vmax=+sym_clip_i,
                    aspect="equal", interpolation="bilinear",
                    zorder=2,
                )
        else:
            # Fallback: discreto por nodo (modo anterior)
            node_size = 200
            node_alpha = field_alpha if show_field else 0.18
            if wave_focus_field:
                node_size = 320
                node_alpha = 1.0
            sc = ax.scatter(
                coords[:, 0]*1e3 if coord_unit_mm else coords[:, 0],
                coords[:, 1]*1e3 if coord_unit_mm else coords[:, 1],
                c=V_all_runs[i][:, 0],
                s=node_size if show_field else 60,
                cmap="RdBu_r",
                edgecolor="k", linewidth=0.4 if wave_focus_field else 0.3,
                vmin=-sym_clip, vmax=+sym_clip,
                alpha=node_alpha,
                zorder=2,
            )
        scs.append(sc)
        # ---- Puntos de nodo (pequenos, contorno) ----
        # Solo cuando hay campo interpolado, dibujar pequenos circulos vacios
        # marcando posiciones de los nodos sin tapar la onda.
        if is_imshow and show_field:
            ax.scatter(
                coords[:, 0]*1e3 if coord_unit_mm else coords[:, 0],
                coords[:, 1]*1e3 if coord_unit_mm else coords[:, 1],
                s=14, facecolor="none", edgecolor="black",
                linewidth=0.5, alpha=0.5, zorder=3,
            )
        # ---- Flechas de rotacion (Kerr) ----
        # Indica visualmente "este panel tiene metrica rotando CCW/CW".
        # Distinta familia visual que la onda (no es un campo de color):
        # se trata de marcas iconicas alrededor del pozo.
        if rotation_arrows is not None and i < len(rotation_arrows):
            sign = rotation_arrows[i]
            if sign and well_node is not None:
                wx = coords[well_node, 0] * coord_scale
                wy = coords[well_node, 1] * coord_scale
                # 4 flechas equidistantes alrededor del pozo a radio ~9mm
                r_arr = 9.0 if coord_unit_mm else 9e-3
                arrow_len = 5.0 if coord_unit_mm else 5e-3
                arrow_color = "#1AA8A8"  # cyan oscuro: distinto a wave/bias
                for k in range(6):
                    theta = k * np.pi / 3 + np.pi / 6
                    px = wx + r_arr * np.cos(theta)
                    py = wy + r_arr * np.sin(theta)
                    # tangencial: perpendicular al radio, sentido = sign
                    tx = -np.sin(theta) * sign
                    ty = np.cos(theta) * sign
                    ax.annotate(
                        "", xy=(px + arrow_len * tx, py + arrow_len * ty),
                        xytext=(px, py),
                        arrowprops=dict(
                            arrowstyle="->", color=arrow_color,
                            lw=2.2, alpha=0.85,
                            mutation_scale=14,
                        ),
                        zorder=4,
                    )
        # Pozo gravitatorio marker (estrella negra grande)
        if well_node is not None:
            wx = coords[well_node, 0]*1e3 if coord_unit_mm else coords[well_node, 0]
            wy = coords[well_node, 1]*1e3 if coord_unit_mm else coords[well_node, 1]
            # Circulo concentrico para evocar pozo
            for rr, alpha in [(28, 0.15), (18, 0.25), (10, 0.45)]:
                ax.scatter([wx], [wy], s=rr*rr, c="black",
                           alpha=alpha, edgecolor="none", zorder=3)
            ax.plot([wx], [wy], marker="*", color="white",
                    ms=14, mec="black", mew=1.0, zorder=11,
                    label=S_UI["well_center"] if i == 0 else "")
        # Marcadores
        if source_nodes:
            for n in source_nodes:
                ax.plot(coords[n, 0]*1e3 if coord_unit_mm else coords[n, 0],
                        coords[n, 1]*1e3 if coord_unit_mm else coords[n, 1],
                        "*", color="lime", ms=22, mec="k", mew=1.2,
                        zorder=10, label=S_UI["source"] if n == source_nodes[0] else "")
        if receiver_nodes:
            for n in receiver_nodes:
                ax.plot(coords[n, 0]*1e3 if coord_unit_mm else coords[n, 0],
                        coords[n, 1]*1e3 if coord_unit_mm else coords[n, 1],
                        "s", color="dodgerblue", ms=14, mec="k", mew=1,
                        zorder=10, alpha=0.7,
                        label=S_UI["receiver"] if n == receiver_nodes[0] else "")
        if absorber_node is not None:
            ax.plot(coords[absorber_node, 0]*1e3 if coord_unit_mm
                    else coords[absorber_node, 0],
                    coords[absorber_node, 1]*1e3 if coord_unit_mm
                    else coords[absorber_node, 1],
                    "X", color="cyan", ms=22, mec="k", mew=1.5,
                    zorder=10, label=S_UI["absorber"])
        ax.set_aspect("equal")
        ax.set_title(titles[i], fontsize=11, fontweight="bold")
        ax.set_xlabel("X (mm)" if coord_unit_mm else "X")
        if i == 0:
            ax.set_ylabel("Y (mm)" if coord_unit_mm else "Y")
        if zoom_xy_mm is not None:
            ax.set_xlim(zoom_xy_mm[0], zoom_xy_mm[1])
            ax.set_ylim(zoom_xy_mm[2], zoom_xy_mm[3])
        if i == 0 and (source_nodes or receiver_nodes or absorber_node is not None
                       or well_node is not None):
            ax.legend(loc="upper left", fontsize=8, framealpha=0.85)
        # Texto t (timestamp en el corner)
        txt = ax.text(0.98, 0.98, "", transform=ax.transAxes,
                      ha="right", va="top", fontsize=11, fontweight="bold",
                      color="black",
                      bbox=dict(boxstyle="round,pad=0.4", fc="yellow",
                                ec="black", alpha=0.85))
        txts_t.append(txt)

    # Crear artistas para particulas:
    #   - ghost path: trayectoria COMPLETA visible desde el primer frame (gris)
    #   - cruz roja en posicion inicial
    #   - LineCollection con fade temporal (zonas antiguas mas tenues)
    #   - puntos discretos a lo largo del recorrido (solo modo "full")
    #   - halo grande + nucleo brillante en posicion actual
    from matplotlib.collections import LineCollection
    particle_artists = []  # lista por run: dict
    if show_particles:
        from matplotlib.colors import to_rgba
        # Colores distintos para cada particula (oro, magenta, cyan, verde, naranja)
        part_colors = ["#FFD700", "#FF4FFF", "#00E5FF", "#7CFF00", "#FF8C42"]
        for i in range(n_runs):
            # Skip panels marked to not draw particles (e.g., DIFF panel)
            if tracks_runs[i] is None:
                particle_artists.append(None)
                continue
            ax = ax_fields[i]
            # Ghost path estatico: dibujar AHORA la trayectoria completa
            # (se ve igual en todos los frames; "spoiler" que orienta al
            # espectador antes de que llegue la particula).
            if ghost_path and ghost_paths_runs[i] is not None:
                gp_obj = ghost_paths_runs[i]
                # per_source mode -> lista de paths (1 por fuente).
                # centroid mode -> un solo path (np.array shape (N_t, 2))
                if isinstance(gp_obj, list):
                    ghost_list = gp_obj
                else:
                    ghost_list = [gp_obj]
                # Color por particula (paralelo a part_colors abajo)
                ghost_colors = ["#FFD700", "#FF4FFF", "#00E5FF",
                                "#7CFF00", "#FF8C42"]
                for gi, gp in enumerate(ghost_list):
                    gv = ~np.isnan(gp[:, 0])
                    if not gv.any():
                        continue
                    if len(ghost_list) > 1:
                        # per_source: linea tenue del color de cada particula
                        ghost_col = ghost_colors[gi % len(ghost_colors)]
                        ax.plot(gp[gv, 0], gp[gv, 1],
                                color="white", lw=ghost_lw + 1.2,
                                alpha=ghost_alpha * 0.7, zorder=11,
                                solid_capstyle="round",
                                solid_joinstyle="round")
                        ax.plot(gp[gv, 0], gp[gv, 1],
                                color=ghost_col, lw=ghost_lw,
                                alpha=ghost_alpha * 0.9, zorder=12,
                                linestyle=(0, (2.0, 1.5)))
                    else:
                        # centroid: linea oscura dotted clasica
                        ax.plot(gp[gv, 0], gp[gv, 1],
                                color="white", lw=ghost_lw + 1.6,
                                alpha=ghost_alpha * 0.85, zorder=11,
                                solid_capstyle="round",
                                solid_joinstyle="round")
                        ax.plot(gp[gv, 0], gp[gv, 1],
                                color="#222222", lw=ghost_lw,
                                alpha=ghost_alpha, zorder=12,
                                linestyle=(0, (1.5, 2.0)))
                if i == 0:
                    ax.plot([], [], color="#444444", lw=ghost_lw,
                            linestyle=(0, (1.5, 2.0)), alpha=0.7,
                            label="trayectoria total")
            arts = {"trail_lc": [], "trail_line": [], "trail_base_rgba": [],
                    "dots": [], "halos": [], "cores": [], "starts": []}
            for p in range(n_particles):
                color = part_colors[p % len(part_colors)]
                base_rgba = np.array(to_rgba(color))
                arts["trail_base_rgba"].append(base_rgba)
                # 1a) LineCollection para fade trail
                lc = LineCollection([], colors=color, linewidths=3.5,
                                    zorder=14, capstyle="round")
                ax.add_collection(lc)
                arts["trail_lc"].append(lc)
                # 1b) Linea simple para modo full
                trail_line, = ax.plot([], [], "-", color=color,
                                      lw=3.0, alpha=0.95, zorder=14,
                                      solid_capstyle="round",
                                      solid_joinstyle="round",
                                      path_effects=[
                                          pe.Stroke(linewidth=5.0,
                                                    foreground="black",
                                                    alpha=0.45),
                                          pe.Normal()])
                arts["trail_line"].append(trail_line)
                # 2) Puntos discretos a lo largo de la trayectoria
                dots = ax.scatter([], [], s=46, c=color, alpha=0.85,
                                  edgecolor="black", linewidth=0.6,
                                  zorder=15)
                arts["dots"].append(dots)
                # 3) Halo exterior en posicion ACTUAL
                halo = ax.scatter([], [], s=620, c=color, alpha=0.35,
                                  edgecolor="none", zorder=16)
                arts["halos"].append(halo)
                # 4) Nucleo brillante en posicion ACTUAL
                core = ax.scatter([], [], s=240, c=color,
                                  edgecolor="black", linewidth=1.4,
                                  zorder=17)
                arts["cores"].append(core)
                # 5) Cruz roja para origen (posicion inicial valida)
                start_marker, = ax.plot([], [], marker="+", color="red",
                                        ms=18, mew=3.0, zorder=18,
                                        linestyle="None")
                arts["starts"].append(start_marker)
            particle_artists.append(arts)

    # Colorbar global
    cax = fig.add_axes([0.92, 0.50, 0.012, 0.40])
    cbar = fig.colorbar(scs[0], cax=cax)
    cbar.set_label("V (V)", fontsize=9)

    # Eje time bar (todo el ancho)
    ax_tb = fig.add_subplot(gs[1, :])
    ax_tb.plot([time_anim[0], time_anim[-1]], [0.5, 0.5], "k-", lw=1)
    ax_tb.set_xlim([time_anim[0], time_anim[-1]])
    ax_tb.set_ylim([0, 1])
    ax_tb.set_yticks([])
    ax_tb.set_xlabel(S_UI["time_axis"], fontsize=9)
    ax_tb.set_title(S_UI["timeline"], fontsize=9)
    if event_marks:
        for tm, lbl in event_marks:
            ax_tb.axvline(tm, color="red", lw=1, alpha=0.5)
            ax_tb.annotate(lbl, (tm, 0.85), fontsize=7,
                          ha="center", color="red")
    cursor, = ax_tb.plot([time_anim[0]], [0.5], "o", color="red",
                         ms=18, mec="black", mew=1.5, zorder=10)
    annot_text = ax_tb.text(0.5, 0.15, "", transform=ax_tb.transAxes,
                            fontsize=10, ha="center", va="center",
                            color="navy", style="italic")

    # Eje energy traces (opcional)
    if energy_trace:
        ax_e = fig.add_subplot(gs[2, :])
        E_cumulatives = []
        E_lines = []
        # Indices de runs a graficar
        sel_runs = energy_trace_runs if energy_trace_runs is not None \
            else list(range(n_runs))
        # Nodos sobre los que sumar V^2
        if energy_trace_nodes is not None:
            sum_node_idx = list(energy_trace_nodes)
            e_title = S_UI["e_at_receivers"].format(
                nodes=','.join(map(str, sum_node_idx)))
        else:
            sum_node_idx = list(range(N))
            e_title = S_UI["e_total"]
        # Colores: rojo para CO, azul para CONTRA si hay diff
        if energy_trace_diff:
            run_colors = ["crimson", "royalblue", "gray", "purple", "orange"]
        else:
            run_colors = plt.cm.tab10(np.linspace(0, 1, max(n_runs, 3)))
        for k, i_run in enumerate(sel_runs):
            V = V_all_runs[i_run]
            V_sub = V[sum_node_idx, :]
            E_t = np.sum(V_sub ** 2, axis=0)
            E_cum = np.cumsum(E_t) * (time_anim[1] - time_anim[0])
            E_cumulatives.append(E_cum)
            label_k = energy_trace_labels[k] if (
                energy_trace_labels is not None
                and k < len(energy_trace_labels)) else titles[i_run]
            color_k = run_colors[k] if isinstance(run_colors, list) \
                else run_colors[k]
            lw = 3.0 if energy_trace_emphasis else 2.0
            ln, = ax_e.plot([], [], "-", lw=lw, color=color_k,
                            label=label_k)
            E_lines.append(ln)
        # Curva diferencia + sombreado entre CO y CONTRA
        diff_line = None
        diff_fill = None
        pct_line = None
        ax_pct = None
        if energy_trace_diff and len(E_cumulatives) >= 2:
            diff_line, = ax_e.plot(
                [], [], "-", lw=3.0, color="#00B050",
                label=S_UI["diff_cumulative"])
            E_lines.append(diff_line)
            # En modo emphasis, anadir eje derecho con % gain.
            # El % es la firma cuantitativa adimensional del slingshot:
            # +4.8% se ve mucho mas claro que 1.2 V^2.ns.
            if energy_trace_emphasis:
                ax_pct = ax_e.twinx()
                pct_line, = ax_pct.plot(
                    [], [], "-", lw=3.5, color="#FF7F00",
                    label="Gain (%) = (CO-CONTRA)/avg")
                ax_pct.set_ylabel(S_UI["gain_pct_label"],
                                  fontsize=10, color="#FF7F00",
                                  fontweight="bold")
                ax_pct.tick_params(axis="y", labelcolor="#FF7F00")
                ax_pct.axhline(0, color="#FF7F00", lw=0.5, alpha=0.4)
                E_lines.append(pct_line)
                # rango Y: dejar holgura para que el % se vea bien
                pct_cum = (E_cumulatives[0] - E_cumulatives[1]) / \
                          np.maximum(0.5 * (E_cumulatives[0] +
                                            E_cumulatives[1]), 1e-9) * 100
                pct_max = float(np.nanmax(pct_cum)) if pct_cum.size else 10.0
                pct_min = float(np.nanmin(pct_cum)) if pct_cum.size else -10.0
                margin = max(abs(pct_max), abs(pct_min)) * 0.3 + 2.0
                ax_pct.set_ylim([pct_min - margin, pct_max + margin])
            # Sombrear el area entre CO y CONTRA (visual del gap)
            # Lo "creamos" relleno desde t_anim[0] como un PolyCollection
            # que actualizamos cada frame.
            diff_fill = ax_e.fill_between(
                time_anim, E_cumulatives[0], E_cumulatives[1],
                where=(E_cumulatives[0] >= E_cumulatives[1]),
                color="#90EE90", alpha=0.55,
                interpolate=True, zorder=1,
                label=S_UI["co_gt_contra_area"])
            # NOTA: este fill no se actualiza por frame (matplotlib limitacion),
            # se queda como GHOST PATH mostrando el futuro - util como pista
            # visual estatica del area total del slingshot.
        ax_e.set_xlim([time_anim[0], time_anim[-1]])
        all_vals = [c.max() for c in E_cumulatives]
        if energy_trace_diff and len(E_cumulatives) >= 2:
            diff_max = float(np.max(np.abs(
                E_cumulatives[0] - E_cumulatives[1])))
            all_vals.append(diff_max)
        ymax = max(all_vals) * 1.10 if all_vals else 1.0
        ymin = 0
        if energy_trace_diff and len(E_cumulatives) >= 2:
            diff_min = float(np.min(E_cumulatives[0] - E_cumulatives[1]))
            ymin = min(0, diff_min * 1.10)
        ax_e.set_ylim([ymin, ymax])
        ax_e.axhline(0, color="k", lw=0.6, alpha=0.5)
        ax_e.set_xlabel(S_UI["time_axis"],
                        fontsize=10 if energy_trace_emphasis else 9)
        ax_e.set_ylabel(S_UI["e_cumulative_label"],
                        fontsize=10 if energy_trace_emphasis else 9)
        # Combinar leyenda de ax_e (E cum) + ax_pct (gain%) si existe
        if ax_pct is not None:
            handles1, labels1 = ax_e.get_legend_handles_labels()
            handles2, labels2 = ax_pct.get_legend_handles_labels()
            ax_e.legend(handles1 + handles2, labels1 + labels2,
                        fontsize=9, loc="upper left", framealpha=0.92)
        else:
            ax_e.legend(fontsize=9 if energy_trace_emphasis else 8,
                        loc="upper left")
        ax_e.set_title(e_title,
                       fontsize=11 if energy_trace_emphasis else 9,
                       fontweight="bold" if energy_trace_emphasis else "normal")
        ax_e.grid(alpha=0.3)
        # Texto grande "Slingshot AHORA = +X.X%" en la esquina derecha
        signature_text = None
        if energy_trace_diff and energy_trace_emphasis:
            signature_text = ax_e.text(
                0.99, 0.95, "", transform=ax_e.transAxes,
                ha="right", va="top",
                fontsize=15, fontweight="bold", color="white",
                bbox=dict(boxstyle="round,pad=0.5",
                          fc="#D2691E", ec="black",
                          alpha=0.92, linewidth=1.5),
            )

    def update(frame_idx):
        idx = idx_frames[frame_idx]
        t_now = time_anim[idx]
        artists = []
        # Pedagogical: toggle verdict text visibility
        if _verdict_artist is not None and _verdict_start is not None:
            in_verdict = frame_idx >= _verdict_start
            if _verdict_artist.get_visible() != in_verdict:
                _verdict_artist.set_visible(in_verdict)
            artists.append(_verdict_artist)
        for i in range(n_runs):
            if is_imshow:
                # Frame index relativo a idx_frames (no a time_anim)
                scs[i].set_data(field_grid["V_grid_runs"][i][frame_idx])
                # Actualizar bias si tiene grid
                if (scs_bias[i] is not None
                        and field_grid.get("bias_grid_runs") is not None
                        and field_grid["bias_grid_runs"][i] is not None):
                    scs_bias[i].set_data(
                        field_grid["bias_grid_runs"][i][frame_idx])
                    artists.append(scs_bias[i])
            else:
                scs[i].set_array(V_all_runs[i][:, idx])
                if (scs_bias[i] is not None and bias_overlay_funcs is not None
                        and bias_overlay_funcs[i] is not None):
                    bias_t = bias_overlay_funcs[i](t_now)
                    scs_bias[i].set_array(bias_t)
                    artists.append(scs_bias[i])
            txts_t[i].set_text(f"t = {t_now:.1f} ns")
            artists += [scs[i], txts_t[i]]
        cursor.set_xdata([t_now])
        artists.append(cursor)
        # Anotacion evento en curso
        if annotations:
            current = None
            for t_a, txt_a in annotations:
                if t_a <= t_now:
                    current = txt_a
            annot_text.set_text(current or "")
            artists.append(annot_text)
        # Energy lines
        if energy_trace:
            for k, E_cum in enumerate(E_cumulatives):
                E_lines[k].set_data(time_anim[:idx+1], E_cum[:idx+1])
                artists.append(E_lines[k])
            # Linea diferencia y % gain
            if energy_trace_diff and len(E_cumulatives) >= 2:
                diff_curve = E_cumulatives[0] - E_cumulatives[1]
                # Indice del diff_line: justo despues de los E_cum lineas
                k_diff = len(E_cumulatives)
                E_lines[k_diff].set_data(time_anim[:idx+1],
                                          diff_curve[:idx+1])
                artists.append(E_lines[k_diff])
                # % gain (si existe)
                if energy_trace_emphasis and k_diff + 1 < len(E_lines):
                    pct = (E_cumulatives[0] - E_cumulatives[1]) / \
                          np.maximum(0.5 * (E_cumulatives[0] +
                                            E_cumulatives[1]), 1e-9) * 100
                    E_lines[k_diff + 1].set_data(time_anim[:idx+1],
                                                  pct[:idx+1])
                    artists.append(E_lines[k_diff + 1])
                    # Actualizar text "SLINGSHOT = +X.X%"
                    if signature_text is not None and idx < len(pct):
                        pct_now = float(pct[idx])
                        signature_text.set_text(
                            f"SLINGSHOT = {pct_now:+.1f}%")
                        artists.append(signature_text)
        # Particulas representativas. Modos:
        #   "full"  : path completo solido + dots discretos (S3b-style)
        #   "comet" : ventana movil de los ultimos particle_trail frames
        #   "fade"  : path completo con alpha decay (zonas antiguas mas tenues)
        #   "orbit" : alias de "fade" con cola mas larga, util para K4/S3b
        if show_particles:
            dot_stride = max(2, particle_trail // 3)
            mode = particle_trail_mode
            for i in range(n_runs):
                tr = tracks_runs[i]   # (N_t, n_p, 2)
                arts = particle_artists[i]
                # Skip panels with suppressed particles
                if tr is None or arts is None:
                    continue
                for p in range(n_particles):
                    if mode == "comet":
                        trail_start = max(0, idx - particle_trail + 1)
                        seg = tr[trail_start:idx+1, p, :]
                    else:
                        seg = tr[:idx+1, p, :]
                    valid_mask = ~np.isnan(seg[:, 0])

                    # Resetear ambos artistas (line + LineCollection)
                    if mode in ("fade", "orbit"):
                        arts["trail_line"][p].set_data([], [])
                    if mode in ("full", "comet"):
                        arts["trail_lc"][p].set_segments([])

                    if valid_mask.any():
                        v_pts = seg[valid_mask]
                        if mode in ("fade", "orbit"):
                            # construir segmentos con alpha decay
                            v_idx = np.where(valid_mask)[0]
                            if len(v_idx) >= 2:
                                pts = seg[valid_mask]
                                segs = np.concatenate(
                                    [pts[:-1, None, :], pts[1:, None, :]],
                                    axis=1)
                                n_seg = len(segs)
                                # alpha decay: viejo=0.10, nuevo=1.0
                                t_norm = np.linspace(0, 1, n_seg)
                                alphas = 0.10 + 0.90 * t_norm
                                lc = arts["trail_lc"][p]
                                lc.set_segments(segs)
                                base = arts["trail_base_rgba"][p]
                                cols = np.tile(base, (n_seg, 1))
                                cols[:, 3] = alphas
                                lc.set_color(cols)
                                # En modo orbit dibujamos tambien puntos en cada
                                # vuelta visible para resaltar la trayectoria
                                if mode == "orbit":
                                    sub = v_idx[::max(1, dot_stride)]
                                    arts["dots"][p].set_offsets(seg[sub])
                                else:
                                    arts["dots"][p].set_offsets(np.empty((0, 2)))
                            else:
                                arts["dots"][p].set_offsets(np.empty((0, 2)))
                        elif mode == "full":
                            arts["trail_line"][p].set_data(seg[:, 0], seg[:, 1])
                            valid_idx = np.where(valid_mask)[0]
                            sub = valid_idx[::dot_stride]
                            if len(sub) > 0:
                                arts["dots"][p].set_offsets(seg[sub])
                            else:
                                arts["dots"][p].set_offsets(np.empty((0, 2)))
                        else:  # comet
                            arts["trail_line"][p].set_data(seg[:, 0], seg[:, 1])
                            arts["dots"][p].set_offsets(np.empty((0, 2)))
                        # Cruz roja en posicion inicial absoluta
                        full_seg = tr[:idx+1, p, :]
                        full_valid = ~np.isnan(full_seg[:, 0])
                        if full_valid.any():
                            first = full_seg[full_valid][0]
                            arts["starts"][p].set_data([first[0]], [first[1]])
                        else:
                            arts["starts"][p].set_data([], [])
                    else:
                        arts["dots"][p].set_offsets(np.empty((0, 2)))
                        arts["starts"][p].set_data([], [])
                    # Halo + nucleo en posicion actual
                    cur = tr[idx, p, :]
                    if not np.isnan(cur[0]):
                        arts["halos"][p].set_offsets([[cur[0], cur[1]]])
                        arts["cores"][p].set_offsets([[cur[0], cur[1]]])
                    else:
                        arts["halos"][p].set_offsets(np.empty((0, 2)))
                        arts["cores"][p].set_offsets(np.empty((0, 2)))
                    artists += [arts["trail_lc"][p], arts["trail_line"][p],
                                arts["dots"][p], arts["halos"][p],
                                arts["cores"][p], arts["starts"][p]]
        return artists

    ani = animation.FuncAnimation(
        fig, update, frames=len(idx_frames), interval=1000/fps, blit=False
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ani.save(out_path, writer="pillow", fps=fps, dpi=dpi)
    try:
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"], check=False)
    except:
        pass
    plt.close(fig)


# ============================================================
#   Pulse trace overlay: trazar trayectoria del centroide
# ============================================================

def pulse_trace_overlay(coords, time_ns, data, ax, t_window=None,
                        t_now=None, color="yellow", lw=2,
                        head_size=180, head_color="orange",
                        threshold_rel=0.05):
    """
    Dibuja la trayectoria del centroide energetico SOBRE el ax existente,
    desde t=t_window[0] hasta t=t_now. Util para overlay en snapshots.
    """
    if t_window is None:
        t_window = (time_ns.min(), time_ns.max())
    if t_now is None:
        t_now = t_window[1]
    N = coords.shape[0]
    V_all = np.stack([data[i] if i in data else np.zeros_like(time_ns)
                      for i in range(N)])
    mask = (time_ns >= t_window[0]) & (time_ns <= t_now)
    t_sub = time_ns[mask]
    V_sub = V_all[:, mask]
    E = V_sub ** 2
    E_total = E.sum(axis=0)
    valid = E_total > threshold_rel * E_total.max()
    if valid.sum() < 2:
        return
    x_cen = (E * coords[:, 0:1]).sum(axis=0) / np.maximum(E_total, 1e-12)
    y_cen = (E * coords[:, 1:2]).sum(axis=0) / np.maximum(E_total, 1e-12)
    ax.plot(x_cen[valid] * 1e3, y_cen[valid] * 1e3,
            "-", color=color, lw=lw, alpha=0.6, zorder=8)
    # Cabeza actual
    if valid[-1]:
        ax.scatter(x_cen[-1] * 1e3, y_cen[-1] * 1e3,
                  c=head_color, s=head_size, edgecolor="black",
                  linewidth=1.5, zorder=11, marker="o")


# ============================================================
#   Spacetime 1D animation: tiempo vs posicion con frente movil
# ============================================================

def spacetime_1d_animation(time_ns, data, path_nodes, out_path,
                            title="", fps=20, t_window=None,
                            sym_clip=None, dpi=90,
                            event_marks=None, labels=None):
    """
    Para experimentos 1D: muestra V(x,t) heatmap acumulandose en tiempo
    + traza de cada nodo arriba. Util para B2, B4, etc.
    """
    if t_window:
        mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
        time_anim = time_ns[mask]
    else:
        mask = slice(None)
        time_anim = time_ns
    V = np.stack([data[n] for n in path_nodes])  # (Npath, Nt)
    V = V[:, mask] if isinstance(mask, np.ndarray) else V
    if sym_clip is None:
        sym_clip = np.percentile(np.abs(V), 99)
    if labels is None:
        labels = [f"n{n}" for n in path_nodes]

    n_frames = min(100, len(time_anim))
    step = max(1, len(time_anim) // n_frames)
    idx_frames = np.arange(0, len(time_anim), step)

    fig = plt.figure(figsize=(11, 7))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 2], hspace=0.25)

    # Panel 1: trazas individuales
    ax_tr = fig.add_subplot(gs[0])
    n_path = len(path_nodes)
    colors = plt.cm.viridis(np.linspace(0, 1, n_path))
    lines = []
    for i in range(n_path):
        ln, = ax_tr.plot([], [], "-", color=colors[i], lw=1.2,
                         label=labels[i], alpha=0.85)
        lines.append(ln)
    ax_tr.set_xlim([time_anim[0], time_anim[-1]])
    ax_tr.set_ylim([-sym_clip, +sym_clip])
    ax_tr.set_xlabel("Tiempo (ns)"); ax_tr.set_ylabel("V (V)")
    ax_tr.legend(fontsize=7, loc="upper right", ncol=min(n_path, 5))
    ax_tr.grid(alpha=0.3)
    ax_tr.set_title(f"{title} - trazas por nodo", fontsize=10)
    cursor_top, = ax_tr.plot([time_anim[0], time_anim[0]],
                             [-sym_clip, +sym_clip], "k--", lw=1)

    # Panel 2: spacetime acumulado
    ax_st = fig.add_subplot(gs[1])
    V_acc = np.full_like(V, np.nan, dtype=float)
    im = ax_st.imshow(
        V_acc.T, aspect="auto", origin="lower", cmap="RdBu_r",
        extent=[0, n_path, time_anim[0], time_anim[-1]],
        vmin=-sym_clip, vmax=+sym_clip, interpolation="bilinear",
    )
    ax_st.set_xticks(np.arange(n_path) + 0.5)
    ax_st.set_xticklabels(labels, fontsize=8, rotation=30, ha="right")
    ax_st.set_xlabel("Posicion en camino")
    ax_st.set_ylabel("Tiempo (ns)")
    ax_st.set_title("Diagrama espacio-tiempo (V se llena al avanzar)",
                    fontsize=10)
    if event_marks:
        for tm, lbl in event_marks:
            ax_st.axhline(tm, color="white", lw=1, alpha=0.7)
            ax_st.annotate(lbl, (n_path-0.5, tm), fontsize=8,
                          color="white", ha="right")
    fig.colorbar(im, ax=ax_st, label="V (V)", fraction=0.04)

    def update(fi):
        idx = idx_frames[fi]
        t_now = time_anim[idx]
        # Update top traces (full history until now)
        for i, ln in enumerate(lines):
            ln.set_data(time_anim[:idx+1], V[i, :idx+1])
        cursor_top.set_xdata([t_now, t_now])
        # Update spacetime (reveal up to t_now)
        V_acc = V.copy()
        V_acc[:, idx+1:] = np.nan
        # Cambio: usar mask -> set_array
        im.set_data(V_acc.T)
        return lines + [cursor_top, im]

    ani = animation.FuncAnimation(
        fig, update, frames=len(idx_frames), interval=1000/fps, blit=False
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ani.save(out_path, writer="pillow", fps=fps, dpi=dpi)
    try:
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"], check=False)
    except:
        pass
    plt.close(fig)
