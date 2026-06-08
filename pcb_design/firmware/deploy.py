"""
deploy.py — copia el firmware al Pico 2 W (CPython, se ejecuta desde el PC).

Requiere `mpremote` instalado (pip install mpremote).

Uso:
    python deploy.py [--port COM5]

Sube todos los .py + ui/static/* a la flash interna del Pico, montados como
si fueran el proyecto. Después arranca main.py automáticamente al resetear.
"""
import argparse
import os
import subprocess
import sys


ROOT = os.path.dirname(os.path.abspath(__file__))

# Archivos a subir (relativo a firmware/)
FILES = [
    "main.py", "config.py",
    "hardware/__init__.py",
    "hardware/bias.py", "hardware/mux.py", "hardware/adc.py",
    "hardware/pulse_gen.py", "hardware/pio_programs.py",
    "experiments/__init__.py", "experiments/_base.py",
    "experiments/B1_soliton.py", "experiments/B2_horizonte.py",
    "experiments/B4_BHL.py",
    "experiments/S1_schwarzschild.py", "experiments/S3_orbitas.py",
    "experiments/K1_kerr.py",
    "analysis/__init__.py",
    "analysis/envelope.py", "analysis/fit_expo.py",
    "analysis/crosscorr.py", "analysis/stats.py",
    "storage/__init__.py",
    "storage/flash_log.py", "storage/sd_card.py",
    "ui/__init__.py", "ui/webserver.py", "ui/api.py",
    "ui/static/index.html", "ui/static/style.css", "ui/static/app.js",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", default=None, help="serial port (auto si vacío)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    port_arg = ["connect", args.port] if args.port else []

    # mkdir remoto
    for d in ["hardware", "experiments", "analysis", "storage",
              "ui", "ui/static"]:
        cmd = ["mpremote"] + port_arg + ["fs", "mkdir", ":" + d]
        print("$", " ".join(cmd))
        if not args.dry_run:
            subprocess.run(cmd)    # no falla si ya existe

    # cp archivos
    for rel in FILES:
        local = os.path.join(ROOT, rel.replace("/", os.sep))
        if not os.path.exists(local):
            print(f"WARN: {local} no existe — skip")
            continue
        cmd = ["mpremote"] + port_arg + ["fs", "cp", local,
                                          ":" + rel]
        print("$", " ".join(cmd))
        if not args.dry_run:
            r = subprocess.run(cmd)
            if r.returncode != 0:
                print(f"ERR copying {rel}"); return 1

    if not args.dry_run:
        # soft-reset para que arranque main.py
        subprocess.run(["mpremote"] + port_arg + ["reset"])
    print("OK — desconecta el cable y conéctate a la WiFi 'NLTL_Lite'.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
