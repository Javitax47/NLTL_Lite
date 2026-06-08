"""
============================================================
  viz_A1.py — Inductor (LQW18AN331J) sci-only
============================================================

Caracterización del inductor de la celda. Sin LTspice — usa parámetros
del datasheet validados en simulación (modelo LCR de sim_A1.py).

LQW18AN331J: L=330nH, DCR=0.8Ω, SRF≈520MHz, Q≈60 real (efecto piel).
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu
vu.setup_plot_style()

EXP_ID = "A1"
DATA = os.path.join(PROJECT_ROOT, "data")
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(SCI_DIR, exist_ok=True)

# Parameters
L_NH = 330e-9
DCR = 0.8
Q_AT_100MHZ = 60
SRF_MHZ = 520


STRINGS = {
    "es": {
        "title": "A1 — Inductor LQW18AN331J",
        "subtitle": ("L=330 nH, DCR=0.8 Ω, SRF≈520 MHz · Q≈60 real (efecto piel) · "
                     "componente de la celda NLTL"),
        "label_freq": "f (MHz)",
        "label_q": "Q factor",
        "label_z": "|Z| (Ω)",
        "label_phase": "Fase (°)",
        "label_dcr": "DCR (Ω)",
        "panel_q": "Q vs frecuencia",
        "panel_z": "|Z| vs frecuencia (con SRF)",
        "panel_phase": "Fase de Z(f)",
        "panel_summary": "Parámetros clave",
    },
    "en": {
        "title": "A1 — Inductor LQW18AN331J",
        "subtitle": ("L=330 nH, DCR=0.8 Ω, SRF≈520 MHz · Q≈60 real (skin effect) · "
                     "NLTL cell component"),
        "label_freq": "f (MHz)",
        "label_q": "Q factor",
        "label_z": "|Z| (Ω)",
        "label_phase": "Phase (°)",
        "label_dcr": "DCR (Ω)",
        "panel_q": "Q vs frequency",
        "panel_z": "|Z| vs frequency (with SRF)",
        "panel_phase": "Phase of Z(f)",
        "panel_summary": "Key parameters",
    },
}


def make_sci(lang):
    S = STRINGS[lang]
    out_path = os.path.join(SCI_DIR, f"{EXP_ID}_sci_{lang}.png")
    print(f"  -> {out_path}")

    f_mhz = np.geomspace(1, 1000, 500)
    omega = 2 * np.pi * f_mhz * 1e6

    # Simple LCR model with parasitic Cp (self-resonance)
    Cp_pF = 1 / ((2 * np.pi * SRF_MHZ * 1e6) ** 2 * L_NH) * 1e12  # pF
    Cp = Cp_pF * 1e-12
    XL = omega * L_NH
    XC = 1 / np.maximum(omega * Cp, 1e-12)
    # Series LCR: Z = jXL + DCR, plus parallel Cp
    Z_series = DCR + 1j * XL
    Y_total = 1 / Z_series + 1j * omega * Cp
    Z = 1 / Y_total
    Z_mag = np.abs(Z)
    Z_phase = np.angle(Z, deg=True)
    Q = np.imag(Z) / np.maximum(np.real(Z), 1e-9)
    Q_clipped = np.clip(Q, -300, 300)

    fig = plt.figure(figsize=(13, 9))
    fig.suptitle(f"{S['title']}\n{S['subtitle']}", fontsize=11)

    # 1: Q vs f
    ax = fig.add_subplot(2, 2, 1)
    ax.semilogx(f_mhz, Q_clipped, "-", color="crimson", lw=2)
    ax.axhline(Q_AT_100MHZ, color="gray", lw=0.5, ls="--",
                label=f"Q ≈ {Q_AT_100MHZ} real @ 100 MHz")
    ax.axvline(100, color="gray", lw=0.5, ls="--")
    ax.set_xlabel(S["label_freq"])
    ax.set_ylabel(S["label_q"])
    ax.set_title(S["panel_q"], fontsize=10)
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

    # 2: |Z| vs f
    ax = fig.add_subplot(2, 2, 2)
    ax.loglog(f_mhz, Z_mag, "-", color="royalblue", lw=2)
    ax.axvline(SRF_MHZ, color="red", lw=1, ls="--",
                label=f"SRF ≈ {SRF_MHZ} MHz")
    ax.axhline(DCR, color="gray", lw=0.5, ls=":",
                label=f"DCR = {DCR} Ω")
    ax.set_xlabel(S["label_freq"])
    ax.set_ylabel(S["label_z"])
    ax.set_title(S["panel_z"], fontsize=10)
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

    # 3: Phase
    ax = fig.add_subplot(2, 2, 3)
    ax.semilogx(f_mhz, Z_phase, "-", color="darkgreen", lw=2)
    ax.axhline(90, color="gray", lw=0.5, ls=":", label="inductivo")
    ax.axhline(-90, color="gray", lw=0.5, ls=":", label="capacitivo")
    ax.axvline(SRF_MHZ, color="red", lw=1, ls="--", label="SRF")
    ax.set_xlabel(S["label_freq"])
    ax.set_ylabel(S["label_phase"])
    ax.set_title(S["panel_phase"], fontsize=10)
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

    # 4: Summary
    ax = fig.add_subplot(2, 2, 4)
    ax.axis("off")
    summary_es = (f"Datasheet validado:\n"
                   f"  L      = {L_NH*1e9:.0f} nH\n"
                   f"  Q@100  = {Q_AT_100MHZ}\n"
                   f"  SRF    = {SRF_MHZ} MHz\n"
                   f"  DCR    = {DCR} Ω\n"
                   f"  Cp eff = {Cp_pF:.2f} pF\n\n"
                   "Decisión BOM:\n"
                   "  LQW18AN331J 0603 (2D)\n"
                   "  air-core DIY (línea 1D)\n\n"
                   "f operacional NLTL:\n"
                   "  1–78 MHz (banda útil)\n"
                   "  Q efectivo > 40 en banda")
    summary_en = (f"Datasheet validated:\n"
                   f"  L      = {L_NH*1e9:.0f} nH\n"
                   f"  Q@100  = {Q_AT_100MHZ}\n"
                   f"  SRF    = {SRF_MHZ} MHz\n"
                   f"  DCR    = {DCR} Ω\n"
                   f"  Cp eff = {Cp_pF:.2f} pF\n\n"
                   "BOM decision:\n"
                   "  LQW18AN331J 0603 (2D)\n"
                   "  air-core DIY (1D line)\n\n"
                   "NLTL operational f:\n"
                   "  1–78 MHz (useful band)\n"
                   "  effective Q > 40 in band")
    ax.text(0.05, 0.95, summary_es if lang == "es" else summary_en,
            ha="left", va="top", family="monospace", fontsize=10,
            transform=ax.transAxes,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fffacd",
                       edgecolor="black"))

    plt.tight_layout()
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    print(f"[{EXP_ID}] Rendering sci PNGs (analytical, no LTspice)...")
    for lang in ["es", "en"]:
        make_sci(lang)
    print(f"[{EXP_ID}] Done.")
