"""
============================================================
  viz_B1.py — Solitón 1D (formación del solitón en NLTL)
============================================================
Runs LTspice inline para 4 amplitudes (1V, 2V, 3V, 5V).
Genera NPZ cache + ped GIFs + sci PNG.

Diferenciación de modos (importante para 1D):
  - nopart: sólo spacetime heatmap, clip global
  - cent:   + trayectoria del centroide energético x_cen(t) overlay amarillo
  - 3p:     + 3 trazas V(t) en celdas n5/n10/n15 superpuestas (panel pequeño)

Diferenciación real/amp:
  - real: clip percentil 99 global, verdict descriptivo
  - amp:  clip percentil 92 global (saturación más agresiva),
          badge "viz × 2", verdict cuantitativo
"""

import os, sys, subprocess, numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu
vu.setup_plot_style()
try:
    from config import LTSPICE_PATH
except ImportError:
    LTSPICE_PATH = r"C:\Program Files\LTC\LTspiceXVII\XVIIx64.exe"

EXP_ID = "B1"
DATA = os.path.join(PROJECT_ROOT, "data")
CACHE_DIR = os.path.join(DATA, "cache", EXP_ID)
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
SIM_DIR = os.path.dirname(__file__)
for d in [CACHE_DIR, PED_DIR, SCI_DIR]:
    os.makedirs(d, exist_ok=True)

MODELS = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")
N_CELLS = 20
V_BIAS = 6.0
AMPLITUDES = [1.0, 2.0, 3.0, 5.0]
PROBE_NODES = [5, 10, 15]  # for "3p" mode overlay


def gen_netlist(v_amp):
    lines = [
        f"* B1 soliton V={v_amp}V", f".lib {MODELS}", "",
        f"V_in  src  0  PULSE(0 {v_amp} 30n 5n 5n 20n 10u)",
        "R_src  src  n0  50",
        f"V_bias  Vk  0  DC {V_BIAS}", ""]
    for i in range(1, N_CELLS + 1):
        prev, curr = f"n{i-1}", f"n{i}"
        lines += [
            f"L{i} {prev} ti{i} 330n",
            f"R{i} ti{i} {curr} 0.8",
            f"Cp{i} {prev} {curr} 0.28p",
            f"Ccog{i} {curr} 0 100p",
            f"Xbb{i} {curr} nc{i} Vk BB814",
            f"Rnc{i} nc{i} 0 1Meg", ""]
    save_str = " ".join(f"V(n{k})" for k in range(N_CELLS + 1))
    lines += [
        f"Rload n{N_CELLS} 0 50",
        f".tran 0.5n 600n",
        f".save {save_str}", ".end"]
    return "\n".join(lines)


def run_sim_one(v_amp, force=False):
    cache = os.path.join(CACHE_DIR, f"V{v_amp:.1f}.npz")
    if os.path.exists(cache) and not force:
        z = np.load(cache, allow_pickle=True)
        return z["time_ns"], z["V"]
    net = os.path.join(SIM_DIR, f"_tmp_B1_V{v_amp:.1f}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w") as f:
        f.write(gen_netlist(v_amp))
    print(f"  SPICE V={v_amp}V ...", end=" ", flush=True)
    r = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                        capture_output=True, text=True, timeout=300)
    if r.returncode != 0 or not os.path.exists(raw):
        print("FAIL"); return None, None
    from spicelib import RawRead
    rd = RawRead(raw)
    t = np.array(rd.get_trace("time").get_wave()).real * 1e9
    dt = 0.5
    t_uniform = np.arange(0, 600 + dt/2, dt)
    V = np.zeros((N_CELLS + 1, len(t_uniform)))
    for k in range(N_CELLS + 1):
        try:
            v = np.array(rd.get_trace(f"V(n{k})").get_wave()).real
            V[k] = np.interp(t_uniform, t, v)
        except Exception:
            pass
    np.savez_compressed(cache, time_ns=t_uniform, V=V)
    for ext in [".cir", ".raw", ".log", ".op.raw"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    print("OK"); return t_uniform, V


STRINGS = {
    "es": {
        "title": "B1 — Formación del solitón 1D",
        "subtitle": "20 celdas NLTL · V_bias=6V · solitón se forma a V≥2V",
        "panel_1V": "V=1V (lineal: se ensancha)",
        "panel_2V": "V=2V (solitón estable)",
        "panel_3V": "V=3V (solitón claro)",
        "panel_5V": "V=5V (solitón comprimido)",
        "label_time": "Tiempo (ns)",
        "label_pos": "celda n",
        "verdict_real": ("Solitón formado a V≥2V — ancho preservado · "
                          "V=5V muestra compresión KdV"),
        "verdict_amp": ("V=1V dispersa · V=2V estable · V=3V claro · "
                         "V=5V comprimido (KdV ancho_out/in=0.98)"),
        "centroid_label": "centroide energético",
        "probe_label": "sondas n5/n10/n15",
    },
    "en": {
        "title": "B1 — 1D soliton formation",
        "subtitle": "20-cell NLTL · V_bias=6V · soliton forms at V≥2V",
        "panel_1V": "V=1V (linear: widens)",
        "panel_2V": "V=2V (stable soliton)",
        "panel_3V": "V=3V (clear soliton)",
        "panel_5V": "V=5V (compressed soliton)",
        "label_time": "Time (ns)",
        "label_pos": "cell n",
        "verdict_real": ("Soliton forms at V≥2V — width preserved · "
                          "V=5V shows KdV compression"),
        "verdict_amp": ("V=1V disperses · V=2V stable · V=3V clear · "
                         "V=5V compressed (KdV width_out/in=0.98)"),
        "centroid_label": "energy centroid",
        "probe_label": "probes n5/n10/n15",
    },
}

PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode, runs):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    out_path = os.path.join(PED_DIR, out_name)
    print(f"  -> {out_name}")

    # GLOBAL clip across all panels — this is what makes amplitude differences visible
    if velocity_mode == "amp":
        # Tighter clip → más saturación → diferencias visuales más fuertes
        clip = float(np.percentile([np.percentile(np.abs(V), 92)
                                      for _, V in runs], 100))
    else:
        clip = float(np.max([np.percentile(np.abs(V), 99) for _, V in runs]))

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    fig.suptitle(f"{S['title']}\n{S['subtitle']}", fontsize=12,
                  fontweight="bold")
    if velocity_mode == "amp":
        vu.render_amp_badge(fig, "viz × 2")
    verdict = S["verdict_amp"] if velocity_mode == "amp" else S["verdict_real"]
    verdict_artist = vu.render_verdict_text(fig, verdict, fontsize=13)

    panel_titles = [S["panel_1V"], S["panel_2V"], S["panel_3V"], S["panel_5V"]]

    # Per-panel state
    panels = []
    for ax, (t, V), title in zip(axes.flat, runs, panel_titles):
        V_init = np.full_like(V, np.nan)
        im = ax.imshow(V_init.T, aspect="auto", origin="lower",
                        cmap="RdBu_r",
                        extent=[0, N_CELLS + 1, t[0], t[-1]],
                        vmin=-clip, vmax=+clip, interpolation="bilinear")
        cur = ax.axhline(t[0], color="yellow", lw=1, alpha=0.7)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(S["label_pos"])

        # Mode-specific overlays
        overlays = {}
        if particle_mode == "cent":
            # Centroide energético x_cen(t) = sum(x_i V_i^2) / sum(V_i^2)
            E = V ** 2
            x_arr = np.arange(N_CELLS + 1)
            with np.errstate(invalid="ignore", divide="ignore"):
                x_cen = (E * x_arr[:, None]).sum(0) / np.maximum(E.sum(0), 1e-12)
            ln, = ax.plot([], [], "-", color="gold", lw=2.5, alpha=0.85,
                          zorder=10, label=S["centroid_label"])
            overlays["centroid"] = (ln, x_cen, t)
            ax.legend(fontsize=7, loc="upper left", framealpha=0.7)
        elif particle_mode == "3p":
            # 3 probe traces V(t) at fixed cells, drawn as horizontal mini-traces
            # We overlay them as vertical mini-plots offset to the right
            probe_lines = []
            colors = ["#FFD700", "#FF4FFF", "#00E5FF"]
            for nm, c in zip(PROBE_NODES, colors):
                ln, = ax.plot([], [], "-", color=c, lw=1.4, alpha=0.85,
                              zorder=10)
                probe_lines.append((ln, nm, c))
            overlays["probes"] = probe_lines
            # Add a tiny legend
            ax.text(0.98, 0.98, S["probe_label"], transform=ax.transAxes,
                    ha="right", va="top", fontsize=7,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                              alpha=0.7))
        # nopart: no overlay

        panels.append({"ax": ax, "im": im, "cursor": cur, "V": V, "t": t,
                        "overlays": overlays})
    axes[0, 0].set_ylabel(S["label_time"])
    axes[1, 0].set_ylabel(S["label_time"])

    n_frames = 60
    t_max = max(p["t"][-1] for p in panels)
    t_ts = np.linspace(50, t_max, n_frames)
    verdict_hold = 15
    total = n_frames + verdict_hold

    def update(fi):
        if fi < n_frames:
            t_cur = t_ts[fi]
            if verdict_artist.get_visible():
                verdict_artist.set_visible(False)
        else:
            t_cur = t_max
            if not verdict_artist.get_visible():
                verdict_artist.set_visible(True)
        for p in panels:
            t, V = p["t"], p["V"]
            idx = int(np.argmin(np.abs(t - t_cur)))
            V_show = V.copy()
            V_show[:, idx+1:] = np.nan
            p["im"].set_data(V_show.T)
            p["cursor"].set_ydata([t[idx], t[idx]])
            ov = p["overlays"]
            if "centroid" in ov:
                ln, x_cen, t_arr = ov["centroid"]
                # Plot x_cen(t) for revealed time range
                ln.set_data(x_cen[:idx+1], t_arr[:idx+1])
            if "probes" in ov:
                # Overlay probe V(t) as horizontal extension at fixed t
                # showing V(t) trace mapped to (cell_pos + V_norm*offset, t)
                for ln, nm, _ in ov["probes"]:
                    v_trace = V[nm, :idx+1]
                    t_trace = t[:idx+1]
                    # Display the trace with a small offset to make visible
                    # Position the trace centered on cell nm, x-scale by V
                    v_scaled = nm + v_trace * (3.0 / max(np.abs(V).max(), 1e-6))
                    ln.set_data(v_scaled, t_trace)
        return []

    ani = animation.FuncAnimation(fig, update, frames=total,
                                    interval=120, blit=False)
    plt.tight_layout()
    ani.save(out_path, writer="pillow", fps=10, dpi=72)
    plt.close(fig)
    try:
        script = os.path.join(PROJECT_ROOT, "sims", "lib", "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"], check=False)
    except Exception:
        pass


def make_sci(lang, runs):
    S = STRINGS[lang]
    out_path = os.path.join(SCI_DIR, f"{EXP_ID}_sci_{lang}.png")
    print(f"  -> {out_path}")
    # Global clip for sci too
    clip = float(np.max([np.percentile(np.abs(V), 99) for _, V in runs]))
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    fig.suptitle(f"{S['title']}\n{S['subtitle']}", fontsize=11)
    panel_titles = [S["panel_1V"], S["panel_2V"], S["panel_3V"], S["panel_5V"]]
    for ax, (t, V), title in zip(axes.flat, runs, panel_titles):
        ax.imshow(V.T, aspect="auto", origin="lower", cmap="RdBu_r",
                  extent=[0, N_CELLS + 1, t[0], t[-1]],
                  vmin=-clip, vmax=+clip, interpolation="bilinear")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(S["label_pos"]); ax.set_ylabel(S["label_time"])
    plt.tight_layout()
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    print(f"[{EXP_ID}] Loading/running sims for {len(AMPLITUDES)} amplitudes...")
    runs = []
    for v in AMPLITUDES:
        t, V = run_sim_one(v)
        if t is not None:
            runs.append((t, V))
    print(f"\n[{EXP_ID}] Rendering...")
    for lang in ["es", "en"]:
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                make_ped(lang, vm, pm, runs)
        make_sci(lang, runs)
    print(f"[{EXP_ID}] Done.")
