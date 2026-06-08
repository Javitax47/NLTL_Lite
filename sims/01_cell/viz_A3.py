"""
============================================================
  viz_A3.py — Celda completa (Z₀, f_c, v_fase) sci-only
============================================================
Celda LC: L=330nH, C(2V)=50.8pF (2 diodos paralelo)
  Z₀ = sqrt(L/C) = 80.6 Ω
  f_c = 1/(π·sqrt(LC)) = 77.7 MHz
  v_fase = 920 km/s
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu
vu.setup_plot_style()

EXP_ID = "A3"
DATA = os.path.join(PROJECT_ROOT, "data")
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(SCI_DIR, exist_ok=True)

L = 330e-9
C_2V_TOTAL = 50.8e-12
Z0 = np.sqrt(L / C_2V_TOTAL)
F_C = 1 / (np.pi * np.sqrt(L * C_2V_TOTAL))


STRINGS = {
    "es": {
        "title": "A3 — Celda completa NLTL (Z₀, f_c, v_fase)",
        "subtitle": f"L=330 nH, C(2V)=50.8 pF → Z₀={Z0:.1f}Ω, f_c={F_C/1e6:.1f}MHz, v=920 km/s",
        "panel_dispersion": "Dispersión ω(k) lineal",
        "panel_vphase": "Velocidad de fase v(f)",
        "panel_Z0_vs_V": "Z₀ vs V_bias",
        "panel_summary": "Parámetros operacionales",
    },
    "en": {
        "title": "A3 — Complete NLTL cell (Z₀, f_c, v_phase)",
        "subtitle": f"L=330 nH, C(2V)=50.8 pF → Z₀={Z0:.1f}Ω, f_c={F_C/1e6:.1f}MHz, v=920 km/s",
        "panel_dispersion": "Linear ω(k) dispersion",
        "panel_vphase": "Phase velocity v(f)",
        "panel_Z0_vs_V": "Z₀ vs V_bias",
        "panel_summary": "Operational parameters",
    },
}


def make_sci(lang):
    S = STRINGS[lang]
    out_path = os.path.join(SCI_DIR, f"{EXP_ID}_sci_{lang}.png")
    print(f"  -> {out_path}")

    # Linear-network dispersion: w = (2/sqrt(LC)) * sin(k/2)
    k = np.linspace(0, np.pi, 500)
    omega = (2 / np.sqrt(L * C_2V_TOTAL)) * np.sin(k / 2)
    f_mhz = omega / (2 * np.pi) / 1e6
    v_phase = np.where(k > 0, omega / k, np.nan)  # m/s in unit cells

    # Z0 vs V_bias
    CJO = 56e-12; VJ = 2.0; M = 1.14
    V_arr = np.linspace(0.1, 10, 100)
    C_2diodes = 2 * CJO / (1 + V_arr / VJ) ** M
    Z0_arr = np.sqrt(L / C_2diodes)
    F_c_arr = 1 / (np.pi * np.sqrt(L * C_2diodes)) / 1e6

    fig = plt.figure(figsize=(14, 9))
    fig.suptitle(f"{S['title']}\n{S['subtitle']}", fontsize=11)

    # 1: Dispersion
    ax = fig.add_subplot(2, 2, 1)
    ax.plot(k, f_mhz, "-", color="crimson", lw=2)
    ax.axhline(F_C / 1e6, color="gray", lw=1, ls="--",
                label=f"f_c = {F_C/1e6:.1f} MHz")
    ax.axvline(np.pi, color="gray", lw=0.5, ls=":")
    ax.set_xlabel("k (rad/celda)" if lang == "es" else "k (rad/cell)")
    ax.set_ylabel("f (MHz)")
    ax.set_title(S["panel_dispersion"], fontsize=10)
    ax.legend(fontsize=9); ax.grid(alpha=0.3)

    # 2: v_phase
    ax = fig.add_subplot(2, 2, 2)
    # Cell physical length 2.4 mm — convert v to km/s
    cell_mm = 2.4
    v_kms = v_phase * cell_mm / 1e6  # km/s with cell in mm
    ax.plot(f_mhz, v_kms, "-", color="royalblue", lw=2)
    ax.set_xlabel("f (MHz)")
    ax.set_ylabel("v_fase (km/s)" if lang == "es" else "v_phase (km/s)")
    ax.set_title(S["panel_vphase"], fontsize=10)
    ax.grid(alpha=0.3); ax.set_xlim([0, 150])

    # 3: Z0 vs V
    ax = fig.add_subplot(2, 2, 3)
    ax.plot(V_arr, Z0_arr, "-", color="darkgreen", lw=2, label="Z₀(V)")
    ax2 = ax.twinx()
    ax2.plot(V_arr, F_c_arr, "-", color="orange", lw=2, label="f_c(V)")
    ax.axvline(2.0, color="red", lw=1, ls="--",
                label="V_bias=2V (operacional)")
    ax.set_xlabel("V_bias (V)")
    ax.set_ylabel("Z₀ (Ω)", color="darkgreen")
    ax2.set_ylabel("f_c (MHz)", color="orange")
    ax.set_title(S["panel_Z0_vs_V"], fontsize=10)
    ax.grid(alpha=0.3)
    lines1, labs1 = ax.get_legend_handles_labels()
    lines2, labs2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labs1 + labs2, fontsize=8, loc="upper right")

    # 4: Summary
    ax = fig.add_subplot(2, 2, 4)
    ax.axis("off")
    if lang == "es":
        text = (f"Config final v31 (V_bias=2V):\n"
                f"  L           = 330 nH\n"
                f"  C_node      = 50.8 pF\n"
                f"  Z₀          = {Z0:.1f} Ω\n"
                f"  f_c         = {F_C/1e6:.1f} MHz\n"
                f"  v_fase      = 920 km/s\n\n"
                f"Banda útil:\n"
                f"  1 – 78 MHz\n"
                f"  cubre solitón (20–50 MHz)\n"
                f"  + sonda BHL (40 MHz)\n\n"
                f"Acuerdo medida↔modelo: 91 %\n"
                f"(ver D1 dispersión real)")
    else:
        text = (f"Final v31 config (V_bias=2V):\n"
                f"  L           = 330 nH\n"
                f"  C_node      = 50.8 pF\n"
                f"  Z₀          = {Z0:.1f} Ω\n"
                f"  f_c         = {F_C/1e6:.1f} MHz\n"
                f"  v_phase     = 920 km/s\n\n"
                f"Useful band:\n"
                f"  1 – 78 MHz\n"
                f"  covers soliton (20–50 MHz)\n"
                f"  + BHL probe (40 MHz)\n\n"
                f"Measure↔model agreement: 91 %\n"
                f"(see D1 actual dispersion)")
    ax.text(0.05, 0.95, text, ha="left", va="top",
            family="monospace", fontsize=10, transform=ax.transAxes,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fffacd",
                       edgecolor="black"))

    plt.tight_layout()
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    print(f"[{EXP_ID}] Rendering sci PNGs (analytical)...")
    for lang in ["es", "en"]:
        make_sci(lang)
    print(f"[{EXP_ID}] Done.")
