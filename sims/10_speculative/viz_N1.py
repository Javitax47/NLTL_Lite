"""
============================================================
  viz_N1.py — ISCO análogo + Photon Sphere
============================================================
Sweep dt_phase {0, 2, 4, 6, 8, 10, 12, 15, 20} ns. Threshold ISCO en
dt=2 ns; resonancia (photon sphere) en dt=6 ns con ratio mínimo 0.13.
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d; import viz as vu
vu.setup_plot_style()

EXP_ID = "N1"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]; OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]; EDGES = topo["edges"]
INJ_NODES = [19, 20, 21]


STRINGS = {
    "es": {
        "title": "N1 — ISCO análogo + Photon Sphere",
        "subtitle": "Sweep de momento angular: captura → órbita → escape",
        "panel_cap": "dt = 0 ns\nCAPTURA (cae al pozo)\nratio = 1.95",
        "panel_iso": "dt = 6 ns (photon sphere)\nMÁX ESCAPE — ratio = 0.13",
        "panel_esc": "dt = 20 ns\nPASA SIN CAER\nratio = 1.03",
        "ann_30": "3 fuentes phased con dt variable inyectan",
        "ann_60": "El pulso entra al pozo Schwarzschild",
        "ann_90": "Comportamiento depende del momento angular efectivo",
        "ann_140": "Captura (dt<2) / órbita marginal / escape (dt>8)",
        "ev_60": "entra pozo", "ev_100": "decisión", "ev_140": "salida",
        "energy_cap": "dt=0 (captura)",
        "energy_iso": "dt=6 (ISCO/photon)",
        "energy_esc": "dt=20 (escape)",
        "verdict_real": ("ISCO threshold en dt = 2 ns (ratio cruza 1.0)\n"
                          "Photon sphere análoga: min ratio = 0.13 en dt = 6 ns"),
        "verdict_amp": ("dt=0 ratio=1.95 (CAPTURA)   dt=6 ratio=0.13 (ESCAPE)\n"
                         "Diferencia ×15 entre captura y resonancia"),
        "amp_badge": "viz × 2",
        "sci_title": "N1 — ISCO + Photon Sphere: ratio captura/escape vs dt_phase",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "N1 — Analog ISCO + Photon Sphere",
        "subtitle": "Angular momentum sweep: capture → orbit → escape",
        "panel_cap": "dt = 0 ns\nCAPTURE (falls into well)\nratio = 1.95",
        "panel_iso": "dt = 6 ns (photon sphere)\nMAX ESCAPE — ratio = 0.13",
        "panel_esc": "dt = 20 ns\nPASSES WITHOUT FALLING\nratio = 1.03",
        "ann_30": "3 phased sources with variable dt fire",
        "ann_60": "Pulse enters Schwarzschild well",
        "ann_90": "Behavior depends on effective angular momentum",
        "ann_140": "Capture (dt<2) / marginal orbit / escape (dt>8)",
        "ev_60": "enters well", "ev_100": "decision", "ev_140": "exit",
        "energy_cap": "dt=0 (capture)",
        "energy_iso": "dt=6 (ISCO/photon)",
        "energy_esc": "dt=20 (escape)",
        "verdict_real": ("ISCO threshold at dt = 2 ns (ratio crosses 1.0)\n"
                          "Analog photon sphere: min ratio = 0.13 at dt = 6 ns"),
        "verdict_amp": ("dt=0 ratio=1.95 (CAPTURE)   dt=6 ratio=0.13 (ESCAPE)\n"
                         "×15 difference between capture and resonance"),
        "amp_badge": "viz × 2",
        "sci_title": "N1 — ISCO + Photon Sphere: capture/escape ratio vs dt_phase",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Time (ns)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    return vu.load_run(p)


def bias_schw():
    def f(t_ns):
        bias = np.zeros(N_NODES)
        for i in range(N_NODES):
            r = float(np.hypot(coords[i, 0], coords[i, 1])) * 1e3
            if r < 1: bias[i] = 1.5
            elif r < 10: bias[i] = 2.5
            elif r < 17: bias[i] = 4.0
            else: bias[i] = 6.0
        return bias
    return f


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tA, dCap = load_cache("dt_0ns")
    _, dIso = load_cache("dt_6ns")
    _, dEsc = load_cache("dt_20ns")

    if velocity_mode == "amp":
        sym_clip = 0.16; amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]; slow_mo = [(60, 130, 3.0)]
        ghost_alpha = 0.65; ghost_lw = 3.0
        field_alpha = 0.32 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.25; amp_badge = None
        verdict_text = S["verdict_real"]; slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.45; ghost_lw = 2.4
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    # Fire times per panel: dt=0 / 6 / 20
    fires_per_panel = [
        [30.0, 30.0, 30.0],
        [30.0, 36.0, 42.0],
        [30.0, 50.0, 70.0],
    ]
    if particle_mode == "3p":
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=[INJ_NODES]*3,
                        per_source_fire_times=fires_per_panel,
                        per_source_sigma_mm=6.0,
                        per_source_growth_mm_per_ns=0.55)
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
        runs=[{"label": S["panel_cap"], "data": dCap},
              {"label": S["panel_iso"], "data": dIso},
              {"label": S["panel_esc"], "data": dEsc}],
        out_path=out_path, fig_title=title, fig_title_fontsize=15,
        titles=[S["panel_cap"], S["panel_iso"], S["panel_esc"]],
        source_nodes=INJ_NODES, well_node=0,
        bias_overlay_funcs=[bias_schw()]*3,
        fps=10, t_window=(15, 200), sym_clip=sym_clip, dpi=72,
        n_frames=85, wave_envelope=True,
        annotations=[(30, S["ann_30"]), (60, S["ann_60"]),
                     (90, S["ann_90"]), (140, S["ann_140"])],
        event_marks=[(60, S["ev_60"]), (100, S["ev_100"]),
                     (140, S["ev_140"])],
        slow_mo=slow_mo, field_alpha=field_alpha,
        show_particles=show_particles, ghost_path=show_particles,
        ghost_alpha=ghost_alpha, ghost_lw=ghost_lw,
        particle_trail=14, particle_trail_mode="comet",
        trail_threshold=0.05, wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_cap"], S["energy_iso"],
                              S["energy_esc"]],
        verdict_text=verdict_text, verdict_hold_frames=18,
        amp_badge=amp_badge, lang=lang, **kwargs_p,
    )
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def make_sci(lang):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_sci_{lang}.png"
    print(f"  -> Render {out_name}")

    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(S["sci_title"], fontsize=12)

    dt_vals = [0, 2, 4, 6, 8, 10, 12, 15, 20]
    ratios = [1.95, 0.73, 0.40, 0.13, 0.64, 0.61, 0.66, 0.85, 1.03]

    # 1: Ratio vs dt
    ax = fig.add_subplot(2, 3, 1)
    ax.plot(dt_vals, ratios, "o-", color="crimson", lw=2, ms=10,
            mfc="white", mec="crimson")
    ax.axhline(1.0, color="k", lw=0.5, ls="--",
                label="threshold ratio = 1")
    ax.axvline(2.0, color="orange", lw=2, ls="--", label="ISCO")
    ax.axvline(6.0, color="purple", lw=2, ls="--", label="photon sphere")
    ax.set_xlabel("dt_phase (ns)")
    ax.set_ylabel("E_cap / E_esc")
    ax.set_title("Captura/escape vs dt" if lang == "es" else
                 "Capture/escape vs dt", fontsize=10)
    ax.legend(fontsize=9); ax.grid(alpha=0.3)

    # 2-4: Centroid trajectories for 3 key dts
    for idx, name in enumerate(["dt_0ns", "dt_6ns", "dt_20ns"]):
        ax = fig.add_subplot(2, 3, 2+idx)
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        try:
            t, d = load_cache(name)
            traj = vu.energy_centroid_trajectory(coords, t, d, n_steps=60,
                                                  t_window=(30, 180),
                                                  threshold_rel=0.04)
            valid = ~np.isnan(traj[:, 1])
            if valid.any():
                sc = ax.scatter(traj[valid, 1]*1e3, traj[valid, 2]*1e3,
                                c=traj[valid, 0], cmap="plasma", s=30,
                                zorder=4)
        except Exception:
            pass
        for n in INJ_NODES:
            ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                    color="lime", ms=12, mec="k", mew=0.6, zorder=5)
        ax.plot(0, 0, "*", color="black", ms=12, zorder=6)
        ax.set_aspect("equal")
        ax.set_xlabel(S["label_xy_mm"][0])
        if idx == 0:
            ax.set_ylabel(S["label_xy_mm"][1])
        ax.set_title(name.replace("_", " "), fontsize=10)

    # 5: r_min(t) for all 3 dts
    ax = fig.add_subplot(2, 3, 5)
    for name, color in [("dt_0ns", "crimson"),
                          ("dt_6ns", "purple"),
                          ("dt_20ns", "royalblue")]:
        try:
            t, d = load_cache(name)
            traj = vu.energy_centroid_trajectory(coords, t, d, n_steps=80,
                                                  t_window=(30, 180),
                                                  threshold_rel=0.04)
            valid = ~np.isnan(traj[:, 1])
            if valid.any():
                r = np.hypot(traj[valid, 1], traj[valid, 2]) * 1e3
                ax.plot(traj[valid, 0], r, "-", color=color, lw=1.8,
                        label=name.replace("_", " "))
        except Exception:
            pass
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel("r centroide (mm)" if lang == "es" else "Centroid r (mm)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_title("Radio del centroide vs tiempo" if lang == "es" else
                 "Centroid radius vs time", fontsize=10)

    # 6: Summary text
    ax = fig.add_subplot(2, 3, 6)
    ax.axis("off")
    text = (
        "★ ISCO análogo (dt = 2 ns):\n"
        "  ratio captura/escape = 1\n\n"
        "★ Photon Sphere (dt = 6 ns):\n"
        "  min ratio = 0.13 (MAX escape)\n\n"
        "Conexión EHT (M87, Sgr A*):\n"
        "  el photon ring observado\n"
        "  corresponde al ISCO de fotones\n\n"
        "Publicable: caracterización\n"
        "empírica en NLTL benchtop"
    )
    ax.text(0.05, 0.95, text, ha="left", va="top",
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
