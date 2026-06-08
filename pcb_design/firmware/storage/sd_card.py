"""
sd_card.py — almacenamiento opcional en microSD (SPI).

Solo si se conecta una breakout SD a SPI1. Usa el driver micropython-sdcard
estándar (sdcard.py debe estar en /lib).
"""
import os
import machine

import config


_mounted = False


def init():
    global _mounted
    try:
        import sdcard
        spi = machine.SPI(1,
                          sck=machine.Pin(config.PIN_SD_SCK),
                          mosi=machine.Pin(config.PIN_SD_MOSI),
                          miso=machine.Pin(config.PIN_SD_MISO),
                          baudrate=1_000_000)
        sd = sdcard.SDCard(spi, machine.Pin(config.PIN_SD_CS))
        os.mount(sd, config.SD_MOUNT_POINT)
        _mounted = True
        print(f"[sd] montada en {config.SD_MOUNT_POINT}")
    except Exception as e:
        print(f"[sd] no disponible: {e}")
        _mounted = False
    return _mounted


def available() -> bool:
    return _mounted


def save_copy(local_fname: str, src_path: str):
    """Copia un run desde flash interna a SD."""
    if not _mounted:
        return False
    dst = f"{config.SD_MOUNT_POINT}/{local_fname}"
    with open(src_path, "r") as fin, open(dst, "w") as fout:
        while True:
            chunk = fin.read(4096)
            if not chunk:
                break
            fout.write(chunk)
    return True
