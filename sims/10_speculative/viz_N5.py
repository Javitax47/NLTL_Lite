"""
============================================================
  viz_N5.py — No-hair test análogo ★★★
============================================================
2 configs con MISMA masa análoga total pero perfil radial distinto.
d_norm = 0.41 → cluster TIENE "hair" (información preservada).
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d; import viz as vu
vu.setup_plot_style()

EXP_ID = "N5"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]; OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]; EDGES = topo["edges"]

INJ = OUTER[3]  # n22


STRINGS = {
    "es": {
        "title": "N5 — Test no-hair análogo ★★★",
        "subtitle": ("Misma masa total (∫C(V)) — distintos perfiles radiales → "
                     "distinguibles externamente"),
        "panel_a": "Config A 'gaussiana'\nM=1424 pF (perfil suave)",
        "panel_b": "Config B 'anular'\nM=1483 pF (perfil no-monótono)",
        "ann_30": "Pulso 2 V inyectado en n22",
        "ann_60": "Atraviesa el cluster",
        "ann_90": "Llega al borde opuesto",
        "ann_140": "Ringing espectral codifica el perfil interno",
        "ev_60": "transmisión", "ev_140": "ringing",
        "energy_a": "Config A", "energy_b": "Config B",
        "verdict_real": ("d_norm espectros A vs B = 0.41 > 0.3\n"
                          "Cluster TIENE 'hair' — falsifica no-hair análogo"),
        "verdict_amp": ("Transmisión A=0.477, B=0.446 (Δ 6.5 %)\n"
                         "Información del perfil radial preservada (viz × 2)"),
        "amp_badge": "viz × 2",
        "sci_title": "N5 — No-hair test: misma masa, ringing distinto (d_norm=0.41)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "N5 — Analog no-hair test ★★★",
        "subtitle": ("Same total mass (∫C(V)) — different radial profiles → "
                     "externally distinguishable"),
        "panel_a": "Config A 'gaussian'\nM=1424 pF (smooth profile)",
        "panel_b": "Config B 'annular'\nM=1483 pF (non-monotonic profile)",
        "ann_30": "Pulse 2 V injected at n22",
        "ann_60": "Crosses cluster",
        "ann_90": "Reaches opposite edge",
        "ann_140": "Spectral ringing encodes inner profile",
        "ev_60": "transmission", "ev_140": "ringing",
        "energy_a": "Config A", "energy_b": "Config B",
        "verdict_real": ("Spectral d_norm A vs B = 0.41 > 0.3\n"
                          "Cluster HAS 'hair' — analog no-hair falsified"),
        "verdict_amp": ("Transmission A=0.477, B=0.446 (Δ 6.5 %)\n"
                         "Radial profile information preserved (viz × 2)"),
        "amp_badge": "viz × 2",
        "sci_title": "N5 — No-hair test: same mass, different ringing (d_norm=0.41)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Time (ns)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    return vu.load_run(p)


def bias_A():
    def f(t_ns):
        bias = np.zeros(N_NODES)
        for i in range(N_NODES):
            r = float(np.hypot(coords[i, 0], coords[i, 1])) * 1e3
            if r < 1: bias[i] = 1
            elif r < 10: bias[i] = 2
            elif r < 17: bias[i] = 3
            else: bias[i] = 4
        return bias
    return f


def bias_B():
    def f(t_ns):
        bias = np.zeros(N_NODES)
        for i in range(N_NODES):
            r = float(np.hypot(coords[i, 0], coords[i, 1])) * 1e3
            if r < 1: bias[i] = 4
            elif r < 10: bias[i] = 1
            elif r < 17: bias[i] = 5
            else:
                bias[i] = 1.5 if i in OUTER else 4.5
        return bias
    return f


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tA, dA = load_cache("A")
    _, dB = load_cache("B")

    if velocity_mode == "amp":
        sym_clip = 0.18; amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]; slow_mo = [(60, 130, 3.0)]
        ghost_alpha = 0.60; ghost_lw = 2.8
        field_alpha = 0.35 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.30; amp_badge = None
        verdict_text = S["verdict_real"]; slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.45; ghost_lw = 2.4
        field_alpha = 0.45 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=[[INJ], [INJ]],
                        per_source_fire_times=[[30.0], [30.0]],
                        per_source_sigma_mm=6.0,
                        per_source_growth_mm_per_ns=0.6)
        show_particles = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid")
        show_particles = True
    else:
        kwargs_p = {}; show_particles = False

    out_path = os.path.join(PED_DIR, out_name)
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tA,
        runs=[{"label": S["panel_a"], "data": dA},
              {"label": S["panel_b"], "data": dB}],
        out_path=out_path, fig_title=title, fig_title_fontsize=15,
        titles=[S["panel_a"], S["panel_b"]],
        source_nodes=[INJ], receiver_nodes=[OUTER[0]],
        well_node=0,
        bias_overlay_funcs=[bias_A(), bias_B()],
        fps=10, t_window=(15, 200), sym_clip=sym_clip, dpi=72,
        n_frames=85, wave_envelope=True,
        annotations=[(30, S["ann_30"]), (60, S["ann_60"]),
                     (90, S["ann_90"]), (140, S["ann_140"])],
        event_marks=[(60, S["ev_60"]), (140, S["ev_140"])],
        slow_mo=slow_mo, field_alpha=field_alpha,
        show_particles=show_particles, ghost_path=show_particles,
        ghost_alpha=ghost_alpha, ghost_lw=ghost_lw,
        particle_trail=14, particle_trail_mode="comet",
        trail_threshold=0.05, wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_a"], S["energy_b"]],
        verdict_text=verdict_text, verdict_hold_frames=18,
        amp_badge=amp_badge, lang=lang, **kwargs_p,
    )
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def make_sci(lang):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_sci_{lang}.png"
    print(f"  -> Render {out_name}")
    tA, dA = load_cache("A")
    _, dB = load_cache("B")

    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(S["sci_title"], fontsize=12)

    # 1: Bias overlay A
    ax = fig.add_subplot(2, 3, 1)
    bA = bias_A()(0)
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3, c=bA,
                    s=180, cmap="copper", edgecolor="k", linewidth=0.4)
    plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
    ax.set_aspect("equal")
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])
    ax.set_title(S["panel_a"].split("\n")[0], fontsize=10)

    # 2: Bias overlay B
    ax = fig.add_subplot(2, 3, 2)
    bB = bias_B()(0)
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3, c=bB,
                    s=180, cmap="copper", edgecolor="k", linewidth=0.4)
    plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
    ax.set_aspect("equal")
    ax.set_xlabel(S["label_xy_mm"][0])
    ax.set_title(S["panel_b"].split("\n")[0], fontsize=10)

    # 3: V(t) at outer ring node (transmission comparison)
    ax = fig.add_subplot(2, 3, 3)
    nm = OUTER[0]
    ax.plot(tA, dA[nm], "-", color="crimson", lw=1.2, label="A", alpha=0.85)
    ax.plot(tA, dB[nm], "-", color="royalblue", lw=1.2, label="B", alpha=0.85)
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel(f"V en n{nm} (V)" if lang == "es" else f"V at n{nm} (V)")
    ax.set_xlim([20, 180]); ax.legend(fontsize=9); ax.grid(alpha=0.3)
    ax.set_title("Transmisión a n19 (lado opuesto)" if lang == "es" else
                 "Transmission at n19 (opposite side)", fontsize=10)

    # 4: FFT comparison
    ax = fig.add_subplot(2, 3, 4)
    dt = tA[1] - tA[0]
    fs = 1.0 / (dt * 1e-9)
    # Use ringing window
    mask = (tA >= 100) & (tA <= 250)
    if mask.any():
        for d, color, lbl in [(dA, "crimson", "A"), (dB, "royalblue", "B")]:
            v = d[nm][mask]
            v = v - np.mean(v)
            freqs = np.fft.rfftfreq(len(v), dt * 1e-9) / 1e6
            spec = np.abs(np.fft.rfft(v))
            ax.plot(freqs, spec, "-", color=color, lw=1.2, label=lbl,
                    alpha=0.85)
    ax.set_xlim([0, 80])
    ax.set_xlabel("f (MHz)")
    ax.set_ylabel("|FFT|")
    ax.legend(fontsize=9); ax.grid(alpha=0.3)
    ax.set_title("Espectro del ringing (firma de hair)" if lang == "es" else
                 "Ringing spectrum (hair signature)", fontsize=10)

    # 5: TOF maps
    ax = fig.add_subplot(2, 3, 5)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tA, dA, ax=ax, title="TOF — A",
                          baseline_window=(0, 25))
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

    ax = fig.add_subplot(2, 3, 6)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tA, dB, ax=ax, title="TOF — B",
                          baseline_window=(0, 25))
    ax.set_xlabel(S["label_xy_mm"][0])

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
