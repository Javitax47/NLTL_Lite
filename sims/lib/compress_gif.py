"""Comprime GIFs grandes reduciendo colores y/o dimensiones.

Estrategia:
  1) Cargar todos los frames originales (preservar duration / loop).
  2) Reducir paleta global (Image.quantize con palette=Image.ADAPTIVE).
  3) Si tras paleta sigue >target, escalar 0.85x y reintentar.
  4) Repetir hasta caer por debajo de target o agotar reintentos.

Uso:
  python sims/tools/compress_gif.py <input.gif> [target_mb=4.8]
"""
from __future__ import annotations
import sys
from pathlib import Path
from PIL import Image, ImageSequence


def compress_gif(in_path: Path, target_mb: float = 4.8) -> Path:
    src = Image.open(in_path)
    frames = []
    durations = []
    for f in ImageSequence.Iterator(src):
        frames.append(f.convert("RGBA"))
        durations.append(f.info.get("duration", 80))
    loop = src.info.get("loop", 0)
    print(f"  loaded {len(frames)} frames @ {frames[0].size} (durations avg={sum(durations)/len(durations):.0f}ms)")

    target_bytes = int(target_mb * 1024 * 1024)
    out_path = in_path  # in-place

    # Estrategia incremental
    attempts = [
        # (colors, scale)
        (128, 1.00),
        (96,  1.00),
        (64,  1.00),
        (96,  0.85),
        (64,  0.85),
        (48,  0.85),
        (64,  0.72),
        (48,  0.72),
        (32,  0.72),
        (48,  0.62),
        (32,  0.62),
    ]
    best_path = None
    best_size = 10**12

    for colors, scale in attempts:
        # escalar
        if scale != 1.00:
            new_size = (int(frames[0].width * scale), int(frames[0].height * scale))
            f_scaled = [f.resize(new_size, Image.LANCZOS) for f in frames]
        else:
            f_scaled = frames
        # cuantizar (paleta global usando 1er frame)
        ref = f_scaled[0].convert("RGB").quantize(colors=colors, method=Image.MEDIANCUT)
        pal_frames = [f.convert("RGB").quantize(colors=colors, palette=ref, dither=Image.NONE) for f in f_scaled]
        tmp = in_path.with_suffix(f".tmp_c{colors}_s{int(scale*100)}.gif")
        pal_frames[0].save(
            tmp,
            save_all=True,
            append_images=pal_frames[1:],
            duration=durations,
            loop=loop,
            optimize=True,
            disposal=2,
        )
        sz = tmp.stat().st_size
        print(f"  attempt colors={colors:3d} scale={scale:.2f} -> {sz/1024/1024:.2f} MB", end="")
        if sz < best_size:
            best_size = sz
            if best_path is not None and best_path.exists():
                best_path.unlink()
            best_path = tmp
        else:
            tmp.unlink()
        if sz <= target_bytes:
            print("  OK")
            break
        print()

    if best_path is None or best_size > target_bytes:
        print(f"  WARNING: no se pudo bajar de {target_mb:.1f}MB. Mejor intento = {best_size/1024/1024:.2f}MB")
    # promover el mejor a out_path (in-place, sin .bak: las caches regeneran)
    src.close()
    if best_path is not None:
        # eliminar original sin crear backup — `data/cache/` permite regenerar
        in_path.unlink()
        best_path.replace(out_path)
        print(f"  -> {out_path.name} = {out_path.stat().st_size/1024/1024:.2f} MB")
    return out_path


def main():
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    in_path = Path(sys.argv[1])
    target_mb = float(sys.argv[2]) if len(sys.argv) >= 3 else 3.5
    if target_mb > 3.5:
        print(f"  [INFO] Forzando target_mb de {target_mb} a 3.5 MB para evitar el límite de 5MB en Base64 de la API.")
        target_mb = 3.5
    if not in_path.exists():
        print(f"ERROR: no existe {in_path}"); sys.exit(1)
    print(f"[COMPRESS] {in_path.name}  ({in_path.stat().st_size/1024/1024:.2f} MB) target={target_mb:.1f} MB")
    compress_gif(in_path, target_mb)


if __name__ == "__main__":
    main()
