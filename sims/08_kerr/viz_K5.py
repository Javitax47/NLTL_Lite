"""
============================================================
  viz_K5.py — Proceso de Penrose análogo
============================================================
4 configs: static/abs vs rotante/abs. E_out/E_in=3.66, asim +22%.
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d
import viz as vu
vu.setup_plot_style()

EXP_ID = "K5"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]; EDGES = topo["edges"]
F_ROT_MHZ = 25; V0_INNER = 2.0; V0_OUTER = 4.0; DV_OUTER = 3.0
ABSORBER_NODE = 6
INJ_NODES = [OUTER[0], OUTER[1], OUTER[2], OUTER[5], OUTER[4]]  # 3 CCW + 2 CW


STRINGS = {
    "es": {
        "title": "K5 — Proceso de Penrose análogo",
        "subtitle": "Partícula J=0 → métrica rotante + absorbedor → extracción +22 % CCW vs CW",
        "panel_a": "A: estático + libre\nE_out/E_in = 1.29 (referencia)",
        "panel_b": "B: estático + absorbedor\n1.27 (pérdida pequeña)",
        "panel_c": "C: rotante + libre\n3.68 (amp. paramétrica)",
        "panel_d": "D: rotante + abs (PENROSE)\n3.66 + asimetría CCW +22 %",
        "ann_30": "Partícula J=0: superposición 3×CCW + 2×CW",
        "ann_60": "C, D: la métrica rotante amplifica (cap. paramétrica)",
        "ann_90": "D: el absorbedor en n6 disipa la rama contra-rotante",
        "ann_140": "Salida asimétrica: la rama CO escapa con MÁS energía",
        "ev_60": "rotante on", "ev_90": "absorbedor", "ev_140": "salida",
        "energy_a": "A (E acumulada)", "energy_b": "B (E acumulada)",
        "energy_c": "C (E acumulada)", "energy_d": "D (E acumulada)",
        "verdict_real": ("E_out_D / E_in_D = 3.66 > 1 — asimetría CCW vs CW = +22.3 %\n"
                          "Penrose análogo confirmado (amp. paramétrica + abs)"),
        "verdict_amp": ("D: 3.66×   /   B: 1.27×   →   factor métrica 2.9×\n"
                         "Asimetría direccional +22.3 % (viz × 2)"),
        "amp_badge": "viz × 2",
        "sci_title": "K5 — Penrose análogo: 4 configs (static/rot × free/abs)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "K5 — Analog Penrose process",
        "subtitle": "Particle J=0 → rotating metric + absorber → +22 % CCW vs CW extraction",
        "panel_a": "A: static + free\nE_out/E_in = 1.29 (reference)",
        "panel_b": "B: static + absorber\n1.27 (small loss)",
        "panel_c": "C: rotating + free\n3.68 (parametric amp.)",
        "panel_d": "D: rotating + abs (PENROSE)\n3.66 + CCW asymmetry +22 %",
        "ann_30": "Particle J=0: superposition 3×CCW + 2×CW",
        "ann_60": "C, D: rotating metric amplifies (parametric)",
        "ann_90": "D: absorber at n6 dissipates contra-rotating branch",
        "ann_140": "Asymmetric output: CO branch escapes with MORE energy",
        "ev_60": "rot on", "ev_90": "absorber", "ev_140": "exit",
        "energy_a": "A (cumul. E)", "energy_b": "B (cumul. E)",
        "energy_c": "C (cumul. E)", "energy_d": "D (cumul. E)",
        "verdict_real": ("E_out_D / E_in_D = 3.66 > 1 — CCW vs CW asymmetry = +22.3 %\n"
                          "Analog Penrose confirmed (parametric amp + abs)"),
        "verdict_amp": ("D: 3.66×   /   B: 1.27×   →   metric factor 2.9×\n"
                         "Directional asymmetry +22.3 % (viz × 2)"),
        "amp_badge": "viz × 2",
        "sci_title": "K5 — Analog Penrose: 4 configs (static/rot × free/abs)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Time (ns)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    return vu.load_run(p)


def subtract_osc(time_ns, data, f_rot=F_ROT_MHZ):
    T = 1000.0 / f_rot
    dt = time_ns[1] - time_ns[0]
    win = max(int(T / dt), 5)
    kernel = np.ones(win) / win
    return {n: v - np.convolve(v, kernel, mode="same")
            for n, v in data.items()}


def bias_overlay(omega_sign):
    def f(t_ns):
        bias = np.full(N_NODES, V0_INNER)
        omega = 2 * np.pi * F_ROT_MHZ * 1e6
        t_s = t_ns * 1e-9
        for i, vn in enumerate(OUTER):
            phi = -omega_sign * i * np.pi / 3
            if omega_sign == 0:
                bias[vn] = V0_OUTER
            else:
                bias[vn] = V0_OUTER + DV_OUTER * np.sin(omega * t_s + phi)
        return bias
    return f


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tA, dA = load_cache("A_static_noabs")
    _, dB = load_cache("B_static_abs")
    _, dC = load_cache("C_rot_noabs")
    _, dD = load_cache("D_rot_abs")
    dA_f = subtract_osc(tA, dA); dB_f = subtract_osc(tA, dB)
    dC_f = subtract_osc(tA, dC); dD_f = subtract_osc(tA, dD)

    if velocity_mode == "amp":
        sym_clip = 0.16; amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]; slow_mo = [(70, 130, 2.5)]
        ghost_alpha = 0.65; ghost_lw = 3.0
        field_alpha = 0.32 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.22; amp_badge = None
        verdict_text = S["verdict_real"]; slow_mo = [(70, 130, 2.0)]
        ghost_alpha = 0.45; ghost_lw = 2.4
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        # 5 fuentes pero limitamos a 3 para legibilidad
        psn = [INJ_NODES[:3]] * 4
        psf = [[30.0, 30.0, 30.0]] * 4
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=psn,
                        per_source_fire_times=psf,
                        per_source_sigma_mm=6.5,
                        per_source_growth_mm_per_ns=0.55)
        show_particles = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid",
                        particle_filter_data=[dA_f, dB_f, dC_f, dD_f])
        show_particles = True
    else:
        kwargs_p = {}; show_particles = False

    out_path = os.path.join(PED_DIR, out_name)
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tA,
        runs=[{"label": S["panel_a"], "data": dA_f},
              {"label": S["panel_b"], "data": dB_f},
              {"label": S["panel_c"], "data": dC_f},
              {"label": S["panel_d"], "data": dD_f}],
        out_path=out_path, fig_title=title, fig_title_fontsize=14,
        titles=[S["panel_a"], S["panel_b"], S["panel_c"], S["panel_d"]],
        source_nodes=INJ_NODES, absorber_node=ABSORBER_NODE,
        well_node=0,
        bias_overlay_funcs=[None, None, bias_overlay(+1), bias_overlay(+1)],
        rotation_arrows=[0, 0, +1, +1],
        fps=10, t_window=(25, 160), sym_clip=sym_clip, dpi=68,
        n_frames=85, wave_envelope=True,
        annotations=[(30, S["ann_30"]), (60, S["ann_60"]),
                     (90, S["ann_90"]), (140, S["ann_140"])],
        event_marks=[(60, S["ev_60"]), (90, S["ev_90"]),
                     (140, S["ev_140"])],
        slow_mo=slow_mo, field_alpha=field_alpha,
        show_particles=show_particles, ghost_path=show_particles,
        ghost_alpha=ghost_alpha, ghost_lw=ghost_lw,
        particle_trail=14, particle_trail_mode="comet",
        trail_threshold=0.05, wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_a"], S["energy_b"],
                              S["energy_c"], S["energy_d"]],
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

    # 4 TOF panels
    runs = [("A_static_noabs", S["panel_a"]),
            ("B_static_abs", S["panel_b"]),
            ("C_rot_noabs", S["panel_c"]),
            ("D_rot_abs", S["panel_d"])]
    for i, (cache_name, title) in enumerate(runs):
        ax = fig.add_subplot(2, 3, i+1)
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        try:
            t, d = load_cache(cache_name)
            d_f = subtract_osc(t, d) if "rot" in cache_name else d
            vu.time_of_flight_map(coords, t, d_f, ax=ax,
                                   title=title.split("\n")[0],
                                   baseline_window=(0, 25))
        except Exception:
            pass
        for n in INJ_NODES:
            ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*", color="lime",
                    ms=11, mec="k", mew=0.5, zorder=5)
        if "abs" in cache_name:
            ax.plot(coords[ABSORBER_NODE, 0]*1e3,
                    coords[ABSORBER_NODE, 1]*1e3, "X",
                    color="red", ms=18, mec="k", mew=1, zorder=6)
        ax.set_xlabel(S["label_xy_mm"][0])
        if i % 3 == 0:
            ax.set_ylabel(S["label_xy_mm"][1])

    # 5: Bar chart of E_out/E_in
    ax = fig.add_subplot(2, 3, 5)
    labels = ["A", "B", "C", "D"]
    ratios = [1.29, 1.27, 3.68, 3.66]
    asyms = [0.0, 1.4, 19.1, 22.3]
    bars = ax.bar(labels, ratios, color=["gray", "darkgray", "crimson",
                                           "darkred"])
    ax.axhline(1.0, color="k", lw=0.5, ls="--")
    ax.set_ylabel("E_out / E_in")
    ax.set_title("Ratio energía out/in" if lang == "es" else "Energy out/in ratio",
                 fontsize=10)
    for bar, r in zip(bars, ratios):
        ax.text(bar.get_x() + bar.get_width()/2, r + 0.1, f"{r:.2f}",
                ha="center", fontsize=9, fontweight="bold")
    ax.grid(alpha=0.3, axis="y")

    # 6: Bar chart of asymmetry CCW-CW
    ax = fig.add_subplot(2, 3, 6)
    bars = ax.bar(labels, asyms, color=["gray", "darkgray", "crimson",
                                          "darkred"])
    ax.axhline(0, color="k", lw=0.5)
    ax.set_ylabel("Asimetría CCW − CW (%)" if lang == "es" else
                  "CCW − CW asymmetry (%)")
    ax.set_title("Firma Penrose: asimetría direccional" if lang == "es"
                 else "Penrose signature: directional asymmetry",
                 fontsize=10)
    for bar, a in zip(bars, asyms):
        ax.text(bar.get_x() + bar.get_width()/2, a + 0.5, f"{a:+.1f}",
                ha="center", fontsize=9, fontweight="bold")
    ax.grid(alpha=0.3, axis="y")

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
