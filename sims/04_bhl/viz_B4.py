"""
============================================================
  viz_B4.py — Black Hole Laser 1D (resultado honesto)
============================================================

Anillo coaxial cerrado (delay 38 ns): dos solitones contra-propagantes bombean
la cavidad NLTL. Medido en el centro de cavidad (n20), el envelope de la
perturbacion DECAE con Gamma_anillo ~ -0.58/us. SIN los solitones (control)
decae mas rapido, Gamma_ctl ~ -0.91/us. La diferencia ->

    ganancia BHL neta = Gamma_anillo - Gamma_ctl ~ +0.33/us

es una medida directa (baseline-subtracted) de amplificacion tipo black-hole
laser. PERO con inductores air-core reales (DCR=0.15 ohm) esa ganancia NO vence
la perdida de la cavidad: Gamma_anillo sigue siendo negativo => el sistema queda
POR DEBAJO del umbral de auto-oscilacion. Mecanismo BHL demostrado; laser NO
alcanzado con piezas pasivas realistas (haria falta mayor Q).

Todos los numeros de la figura se CALCULAN en vivo desde la cache (mismo fit
log-envelope sobre [1500,6000] ns que usa la campana), de modo que el grafico
nunca puede contradecir a sus propios datos.

Para 1D no hay 3 particulas / centroide 2D que rastrear: el fenomeno es la
evolucion temporal del envelope en cavidad cerrada. Los 3 modos del overhaul
significan aqui:
  - "3p"    : 3 sondas en n10/n20/n30 superpuestas en el panel de envelope
  - "cent"  : envelope unico en n20 (centro de cavidad)
  - "nopart": solo los heatmaps espaciotemporales
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt
from matplotlib import animation
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import viz as vu
vu.setup_plot_style()

EXP_ID = "B4"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_CELLS = 40           # 40 cells, 41 nodes
N_NODES = N_CELLS + 1
N_CAV = N_CELLS // 2   # n20: cavity center, BHL probe
PROBES = [10, 20, 30]
FIT_T0, FIT_T1 = 1500.0, 6000.0   # ventana de fit del envelope (ns)


# STRINGS: solo texto estatico + plantillas numericas {g_ring}/{g_ctl}/{net}.
# Los valores se inyectan en vivo con .format(...) desde la cache.
STRINGS = {
    "es": {
        "title": "B4 — Black Hole Laser 1D (anillo coaxial)",
        "subtitle": "Solitones contra-propagantes: ganancia BHL neta real, sub-umbral con air-core realista",
        "panel_ctl": "Control SIN solitón (referencia)\nΓ = {g_ctl:+.2f} /µs (decae)",
        "panel_ring": "Anillo RG-316 / delay 38 ns + solitones\nΓ = {g_ring:+.2f} /µs (decae más lento)",
        "verdict_real": ("Γ_anillo = {g_ring:+.2f} /µs     Γ_ctl = {g_ctl:+.2f} /µs\n"
                         "Ganancia BHL neta = {net:+.2f} /µs  —  SUB-UMBRAL (no lasea)"),
        "verdict_amp": ("Ganancia BHL neta = {net:+.2f} /µs   (anillo vs control)\n"
                        "Mecanismo demostrado; Γ_anillo < 0 -> no auto-oscila"),
        "amp_badge": "envelope · escala log",
        "sci_title": "B4 — BHL 1D: ganancia solitónica neta {net:+.2f}/µs (sub-umbral) en anillo coaxial",
        "label_time": "Tiempo (ns)",
        "label_pos": "Posición n (celda)",
        "label_v": "V (V)",
        "label_env": "Envelope |V| (V)",
        "fit_ring": "fit anillo  Γ = {g_ring:+.2f}/µs",
        "fit_ctl": "fit control Γ = {g_ctl:+.2f}/µs",
        "env_lin": "Envelope en n{nc} — lineal",
        "env_log": "Envelope log — pendientes (Γ) y ganancia neta",
        "vt_title": "V(t) en n{nc} (cavidad)",
        "box": (
            "Γ (anillo)  = {g_ring:+.2f} /µs   (decae)\n"
            "Γ (control) = {g_ctl:+.2f} /µs   (decae)\n"
            "Ganancia BHL neta = {net:+.2f} /µs\n"
            "   (baseline-subtracted: anillo − control)\n\n"
            "Topología: anillo coaxial RG-316\n"
            "   delay = 38 ns (ventana de lasing)\n"
            "Inductores: air-core DIY 330 nH\n"
            "   DCR ≈ 0.15 Ω (bobinado a mano)\n"
            "Solitones contra-prop ±18 V\n"
            "   acoplo capacitivo 1 pF\n"
            "V_bias = 2 V uniforme\n\n"
            "VEREDICTO: ganancia BHL real pero\n"
            "SUB-UMBRAL — el láser no se alcanza\n"
            "con air-core realista (Γ_anillo < 0)."
        ),
    },
    "en": {
        "title": "B4 — Black Hole Laser 1D (coaxial ring)",
        "subtitle": "Counter-propagating solitons: real net BHL gain, sub-threshold with realistic air-core",
        "panel_ctl": "Control NO soliton (reference)\nΓ = {g_ctl:+.2f} /µs (decays)",
        "panel_ring": "Ring RG-316 / delay 38 ns + solitons\nΓ = {g_ring:+.2f} /µs (decays slower)",
        "verdict_real": ("Γ_ring = {g_ring:+.2f} /µs     Γ_ctl = {g_ctl:+.2f} /µs\n"
                         "Net BHL gain = {net:+.2f} /µs  —  SUB-THRESHOLD (no lasing)"),
        "verdict_amp": ("Net BHL gain = {net:+.2f} /µs   (ring vs control)\n"
                        "Mechanism shown; Γ_ring < 0 -> no self-oscillation"),
        "amp_badge": "envelope · log scale",
        "sci_title": "B4 — BHL 1D: net soliton gain {net:+.2f}/µs (sub-threshold) in coaxial ring",
        "label_time": "Time (ns)",
        "label_pos": "Position n (cell)",
        "label_v": "V (V)",
        "label_env": "Envelope |V| (V)",
        "fit_ring": "ring fit    Γ = {g_ring:+.2f}/µs",
        "fit_ctl": "control fit Γ = {g_ctl:+.2f}/µs",
        "env_lin": "Envelope at n{nc} — linear",
        "env_log": "Envelope log — slopes (Γ) and net gain",
        "vt_title": "V(t) at n{nc} (cavity)",
        "box": (
            "Γ (ring)    = {g_ring:+.2f} /µs   (decays)\n"
            "Γ (control) = {g_ctl:+.2f} /µs   (decays)\n"
            "Net BHL gain = {net:+.2f} /µs\n"
            "   (baseline-subtracted: ring − control)\n\n"
            "Topology: coaxial ring RG-316\n"
            "   delay = 38 ns (lasing window)\n"
            "Inductors: air-core DIY 330 nH\n"
            "   DCR ≈ 0.15 Ω (hand-wound)\n"
            "Counter-prop solitons ±18 V\n"
            "   capacitive coupling 1 pF\n"
            "V_bias = 2 V uniform\n\n"
            "VERDICT: real BHL gain but\n"
            "SUB-THRESHOLD — lasing not reached\n"
            "with realistic air-core (Γ_ring < 0)."
        ),
    },
}


def load_cache(name):
    """B4 caches stored as raw NPZ {time_ns, V[41,Nt]}."""
    z = np.load(os.path.join(DATA, "cache", "B4_v31", f"{name}.npz"),
                allow_pickle=True)
    return z["time_ns"], z["V"]


def envelope_at_node(time_ns, V, node):
    v = V[node]
    dt = time_ns[1] - time_ns[0]
    wn = max(int(40 / dt), 5)
    vdc = np.convolve(v, np.ones(wn) / wn, mode="same")
    return np.abs(hilbert(v - vdc))


def gamma_fit(time_ns, V, node=N_CAV):
    """Gamma (/µs) por ajuste log del envelope en [FIT_T0, FIT_T1] ns.
    Identico al estimador de la campana (Hilbert sobre grid uniforme)."""
    env = envelope_at_node(time_ns, V, node)
    m = (time_ns >= FIT_T0) & (time_ns <= FIT_T1) & (env > 1e-8)
    if m.sum() < 50:
        return float("nan")
    slope = np.polyfit(time_ns[m], np.log(env[m]), 1)[0]
    return slope * 1000.0


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    t_ctl, V_ctl = load_cache("ctl")
    t_ring, V_ring = load_cache("ring")

    # --- numeros en vivo desde la cache (nunca hardcode) ---
    g_ring = gamma_fit(t_ring, V_ring)
    g_ctl = gamma_fit(t_ctl, V_ctl)
    net = g_ring - g_ctl
    fmt = dict(g_ring=g_ring, g_ctl=g_ctl, net=net)

    # Submuestreo temporal
    t_window = (200, 6500)
    mask_ctl = (t_ctl >= t_window[0]) & (t_ctl <= t_window[1])
    mask_ring = (t_ring >= t_window[0]) & (t_ring <= t_window[1])
    t_ctl_s = t_ctl[mask_ctl]; V_ctl_s = V_ctl[:, mask_ctl]
    t_ring_s = t_ring[mask_ring]; V_ring_s = V_ring[:, mask_ring]

    n_frames = 85
    step = max(1, len(t_ring_s) // n_frames)
    idx_frames = np.arange(0, len(t_ring_s), step)

    # Build figure
    if particle_mode == "nopart":
        fig, axes = plt.subplots(2, 2, figsize=(13, 8),
                                  gridspec_kw={"height_ratios": [3, 1]})
        (ax_ctl, ax_ring), (ax_env_ctl, ax_env_ring) = axes
    else:
        fig, axes = plt.subplots(2, 2, figsize=(13, 8.5),
                                  gridspec_kw={"height_ratios": [3, 1.3]})
        (ax_ctl, ax_ring), (ax_env_ctl, ax_env_ring) = axes

    fig.suptitle(f"{S['title']}\n{S['subtitle']}", fontsize=14,
                  fontweight="bold")
    if velocity_mode == "amp":
        vu.render_amp_badge(fig, S["amp_badge"])

    # Spacetime panels with progressive reveal
    clip = max(np.percentile(np.abs(V_ctl_s), 99),
               np.percentile(np.abs(V_ring_s), 99))
    extent_ctl = [0, N_NODES, t_ctl_s[0], t_ctl_s[-1]]
    extent_ring = [0, N_NODES, t_ring_s[0], t_ring_s[-1]]

    V_ctl_init = np.full_like(V_ctl_s, np.nan)
    V_ring_init = np.full_like(V_ring_s, np.nan)
    im_ctl = ax_ctl.imshow(V_ctl_init.T, aspect="auto", origin="lower",
                            cmap="RdBu_r", extent=extent_ctl,
                            vmin=-clip, vmax=+clip,
                            interpolation="bilinear")
    im_ring = ax_ring.imshow(V_ring_init.T, aspect="auto", origin="lower",
                              cmap="RdBu_r", extent=extent_ring,
                              vmin=-clip, vmax=+clip,
                              interpolation="bilinear")
    ax_ctl.set_title(S["panel_ctl"].format(**fmt), fontsize=11)
    ax_ring.set_title(S["panel_ring"].format(**fmt), fontsize=11)
    ax_ctl.set_xlabel(S["label_pos"]); ax_ring.set_xlabel(S["label_pos"])
    ax_ctl.set_ylabel(S["label_time"])
    fig.colorbar(im_ring, ax=ax_ring, label=S["label_v"], fraction=0.04)

    # Cursor lines
    cursor_ctl = ax_ctl.axhline(t_ctl_s[0], color="yellow", lw=1.2,
                                  alpha=0.85)
    cursor_ring = ax_ring.axhline(t_ring_s[0], color="yellow", lw=1.2,
                                    alpha=0.85)

    # Envelope panels — depend on particle_mode
    env_ctl_full = envelope_at_node(t_ctl, V_ctl, N_CAV)[mask_ctl]
    env_ring_full = envelope_at_node(t_ring, V_ring, N_CAV)[mask_ring]
    if velocity_mode == "amp":
        for ax in (ax_env_ctl, ax_env_ring):
            ax.set_yscale("log")
    ax_env_ctl.set_xlim([t_ctl_s[0], t_ctl_s[-1]])
    ax_env_ring.set_xlim([t_ring_s[0], t_ring_s[-1]])

    if particle_mode == "3p":
        # Multi-probe envelopes
        env_probes_ctl = [envelope_at_node(t_ctl, V_ctl, p)[mask_ctl]
                           for p in PROBES]
        env_probes_ring = [envelope_at_node(t_ring, V_ring, p)[mask_ring]
                            for p in PROBES]
        probe_colors = ["#FFD700", "#FF4FFF", "#00E5FF"]
        env_lines_ctl, env_lines_ring = [], []
        for p, c, ec, er in zip(PROBES, probe_colors,
                                  env_probes_ctl, env_probes_ring):
            l1, = ax_env_ctl.plot([], [], "-", color=c, lw=1.4,
                                   label=f"n{p}")
            l2, = ax_env_ring.plot([], [], "-", color=c, lw=1.4,
                                    label=f"n{p}")
            env_lines_ctl.append((l1, ec))
            env_lines_ring.append((l2, er))
        ax_env_ctl.legend(fontsize=8, ncol=3)
        ax_env_ring.legend(fontsize=8, ncol=3)
    else:
        # Single envelope at n20 (cavity)
        l_env_ctl, = ax_env_ctl.plot([], [], "-", color="gray", lw=1.6,
                                       label=f"|V| en n{N_CAV} (ctl)")
        l_env_ring, = ax_env_ring.plot([], [], "-", color="crimson", lw=1.6,
                                         label=f"|V| en n{N_CAV} (anillo)")
        ax_env_ctl.legend(fontsize=8); ax_env_ring.legend(fontsize=8)

    for ax_env, env in [(ax_env_ctl, env_ctl_full),
                         (ax_env_ring, env_ring_full)]:
        ax_env.set_xlabel(S["label_time"])
        ax_env.set_ylabel(S["label_env"])
        ax_env.grid(alpha=0.3)
        if velocity_mode == "amp":
            ax_env.set_ylim([max(1e-4, env.min()*0.5), env.max()*1.5])
        else:
            ax_env.set_ylim([0, max(env_ctl_full.max(),
                                      env_ring_full.max()) * 1.1])

    # Verdict (texto en vivo)
    verdict_text = (S["verdict_amp"] if velocity_mode == "amp"
                    else S["verdict_real"]).format(**fmt)
    verdict_artist = vu.render_verdict_text(fig, verdict_text, fontsize=14)
    verdict_hold_frames = 18
    idx_frames_full = np.concatenate([idx_frames,
                                       np.full(verdict_hold_frames,
                                                idx_frames[-1])])
    verdict_start = len(idx_frames)

    def update(fi):
        idx = idx_frames_full[fi]
        # Reveal up to current time
        V_ctl_acc = V_ctl_s.copy()
        V_ctl_acc[:, idx+1:] = np.nan
        im_ctl.set_data(V_ctl_acc.T)
        V_ring_acc = V_ring_s.copy()
        V_ring_acc[:, idx+1:] = np.nan
        im_ring.set_data(V_ring_acc.T)
        cursor_ctl.set_ydata([t_ctl_s[idx], t_ctl_s[idx]])
        cursor_ring.set_ydata([t_ring_s[idx], t_ring_s[idx]])

        if particle_mode == "3p":
            for (l, ec) in env_lines_ctl:
                l.set_data(t_ctl_s[:idx+1], ec[:idx+1])
            for (l, er) in env_lines_ring:
                l.set_data(t_ring_s[:idx+1], er[:idx+1])
        else:
            l_env_ctl.set_data(t_ctl_s[:idx+1], env_ctl_full[:idx+1])
            l_env_ring.set_data(t_ring_s[:idx+1], env_ring_full[:idx+1])

        # Verdict visibility
        if verdict_artist is not None:
            in_v = fi >= verdict_start
            if verdict_artist.get_visible() != in_v:
                verdict_artist.set_visible(in_v)
        return [im_ctl, im_ring, cursor_ctl, cursor_ring]

    ani = animation.FuncAnimation(fig, update, frames=len(idx_frames_full),
                                    interval=100, blit=False)
    out_path = os.path.join(PED_DIR, out_name)
    plt.tight_layout()
    ani.save(out_path, writer="pillow", fps=10, dpi=72)
    plt.close(fig)
    try:
        import subprocess
        script = os.path.join(PROJECT_ROOT, "sims", "lib", "compress_gif.py")
        if os.path.exists(script):
            subprocess.run(["python", script, out_path, "3.5"], check=False)
    except Exception:
        pass
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def make_sci(lang):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_sci_{lang}.png"
    print(f"  -> Render {out_name}")
    t_ctl, V_ctl = load_cache("ctl")
    t_ring, V_ring = load_cache("ring")

    env_ctl = envelope_at_node(t_ctl, V_ctl, N_CAV)
    env_ring = envelope_at_node(t_ring, V_ring, N_CAV)
    g_ring = gamma_fit(t_ring, V_ring)
    g_ctl = gamma_fit(t_ctl, V_ctl)
    net = g_ring - g_ctl
    fmt = dict(g_ring=g_ring, g_ctl=g_ctl, net=net)

    fig = plt.figure(figsize=(15, 11))
    fig.suptitle(S["sci_title"].format(**fmt), fontsize=12)

    # 1: Spacetime control
    ax = fig.add_subplot(2, 3, 1)
    clip = np.percentile(np.abs(V_ctl), 99)
    ax.imshow(V_ctl.T, aspect="auto", origin="lower", cmap="RdBu_r",
              extent=[0, N_NODES, t_ctl[0], t_ctl[-1]],
              vmin=-clip, vmax=+clip, interpolation="bilinear")
    ax.set_xlabel(S["label_pos"]); ax.set_ylabel(S["label_time"])
    ax.set_title(S["panel_ctl"].format(**fmt).split("\n")[0], fontsize=10)

    # 2: Spacetime ring
    ax = fig.add_subplot(2, 3, 2)
    clip2 = np.percentile(np.abs(V_ring), 99)
    ax.imshow(V_ring.T, aspect="auto", origin="lower", cmap="RdBu_r",
              extent=[0, N_NODES, t_ring[0], t_ring[-1]],
              vmin=-clip2, vmax=+clip2, interpolation="bilinear")
    ax.set_xlabel(S["label_pos"])
    ax.set_title(S["panel_ring"].format(**fmt).split("\n")[0], fontsize=10)

    # 3: Envelope linear
    ax = fig.add_subplot(2, 3, 3)
    ax.plot(t_ctl, env_ctl, "-", color="gray", lw=1.4, label="ctl")
    ax.plot(t_ring, env_ring, "-", color="crimson", lw=1.4, label="ring")
    ax.set_xlabel(S["label_time"]); ax.set_ylabel(S["label_env"])
    ax.set_xlim([200, 6500]); ax.legend(fontsize=9); ax.grid(alpha=0.3)
    ax.set_title(S["env_lin"].format(nc=N_CAV), fontsize=10)

    # 4: Envelope log + AMBOS fits (anillo y control)
    ax = fig.add_subplot(2, 3, 4)
    mask_ctl = (t_ctl >= FIT_T0) & (t_ctl <= FIT_T1)
    mask_ring = (t_ring >= FIT_T0) & (t_ring <= FIT_T1)
    ax.semilogy(t_ctl[mask_ctl], env_ctl[mask_ctl], "-", color="gray",
                 lw=1.5, label="ctl")
    ax.semilogy(t_ring[mask_ring], env_ring[mask_ring], "-",
                 color="crimson", lw=1.5, label="ring")
    # fit anillo
    sr, ir = np.polyfit(t_ring[mask_ring],
                        np.log(np.maximum(env_ring[mask_ring], 1e-8)), 1)
    ax.semilogy(t_ring[mask_ring], np.exp(ir + sr * t_ring[mask_ring]),
                 "--", color="black", lw=1.0, label=S["fit_ring"].format(**fmt))
    # fit control
    sc, ic = np.polyfit(t_ctl[mask_ctl],
                        np.log(np.maximum(env_ctl[mask_ctl], 1e-8)), 1)
    ax.semilogy(t_ctl[mask_ctl], np.exp(ic + sc * t_ctl[mask_ctl]),
                 ":", color="black", lw=1.0, label=S["fit_ctl"].format(**fmt))
    ax.set_xlabel(S["label_time"]); ax.set_ylabel(S["label_env"])
    ax.legend(fontsize=8, loc="best"); ax.grid(alpha=0.3, which="both")
    ax.set_title(S["env_log"], fontsize=10)

    # 5: V(t) at n20 cavity
    ax = fig.add_subplot(2, 3, 5)
    ax.plot(t_ctl, V_ctl[N_CAV], "-", color="gray", lw=0.8, alpha=0.7,
            label="ctl")
    ax.plot(t_ring, V_ring[N_CAV], "-", color="crimson", lw=0.8,
            alpha=0.7, label="ring")
    ax.set_xlabel(S["label_time"]); ax.set_ylabel(S["label_v"])
    ax.set_xlim([200, 6500]); ax.legend(fontsize=9); ax.grid(alpha=0.3)
    ax.set_title(S["vt_title"].format(nc=N_CAV), fontsize=10)

    # 6: Summary (numeros en vivo)
    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    ax.text(0.05, 0.95, S["box"].format(**fmt), ha="left", va="top",
            family="monospace", fontsize=10,
            transform=ax.transAxes,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fffacd",
                       edgecolor="black"))

    plt.tight_layout()
    out_path = os.path.join(SCI_DIR, out_name)
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    sz = os.path.getsize(out_path) / 1024 if os.path.exists(out_path) else -1
    print(f"     {sz:.1f} KB")


if __name__ == "__main__":
    print(f"[{EXP_ID}] Rendering 12 GIFs + 2 PNGs...\n")
    for lang in ["es", "en"]:
        print(f"\n--- Language: {lang} ---")
        for particle_mode in PARTICLE_MODES:
            for velocity_mode in ["real", "amp"]:
                make_ped(lang, velocity_mode, particle_mode)
        make_sci(lang)
    print(f"\n[{EXP_ID}] Render completed.")
