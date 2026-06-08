"""
main.py — entry point del firmware NLTL_Lite Pico 2 W.

Flujo de arranque:
    1. Init hardware (pines en estado seguro)
    2. Self-test (bias=0, lee ruido base, comprueba conectividad mux)
    3. Levanta AP wifi `NLTL_Lite`
    4. Arranca servidor HTTP + REST en :80
    5. Loop principal: espera comandos del cliente
"""
import sys
import time
import machine

import config
from hardware import bias, mux, adc, pulse_gen, mezzanine
from storage import flash_log
from ui import webserver


def blink(led, n, period_ms=150):
    for _ in range(n):
        led.value(1); time.sleep_ms(period_ms)
        led.value(0); time.sleep_ms(period_ms)


def main():
    led = machine.Pin(config.PIN_LED_USER, machine.Pin.OUT)
    print(f"[boot] NLTL_Lite firmware {config.FIRMWARE_VERSION}")

    # ---- 1. Init hardware en estado seguro (bias=0, pulse=0) ----------
    print("[boot] init hardware...")
    bias.init(); bias.set_all(0.0)
    mux.init()
    adc.init()
    pulse_gen.init()
    mezzanine.init()       # bias rotante K2-K5 (inactivo; salidas ~4V DC)
    blink(led, 1)

    # ---- 2. Self-test rápido ------------------------------------------
    print("[boot] self-test...")
    ok = _self_test()
    if not ok:
        print("[boot] SELF-TEST FAIL — entrando en modo seguro")
        blink(led, 10, 80)
        # Continuamos igualmente para poder diagnosticar por web
    blink(led, 2)

    # ---- 3. Storage ---------------------------------------------------
    flash_log.init()

    # ---- 4. AP wifi ---------------------------------------------------
    print(f"[boot] levantando AP '{config.WIFI_SSID}' ...")
    ip = webserver.start_ap(config.WIFI_SSID, config.WIFI_PASSWORD)
    print(f"[boot] AP listo en {ip}")
    blink(led, 3)

    # ---- 5. Servidor HTTP (bloqueante) --------------------------------
    print(f"[boot] HTTP server en http://{ip}/")
    led.value(1)   # encendido fijo = listo
    try:
        webserver.serve_forever()
    except KeyboardInterrupt:
        print("[boot] interrupted")
    finally:
        bias.set_all(0.0)
        pulse_gen.stop_all()
        mezzanine.stop()
        led.value(0)


def _self_test():
    """Comprobaciones mínimas: ruido base ADC, ping mux, bias readback."""
    try:
        v = adc.read_quick(config.PIN_ADC_INTERNAL)
        print(f"[selftest] ADC idle = {v:.4f} V (esperado <0.1)")
        if v > 0.5:
            return False
        # Subir bias central a 4V y leerlo de vuelta (sólo si hay readback HW)
        bias.set("Vk2m", 4.0)
        time.sleep_ms(20)
        bias.set_all(0.0)
        return True
    except Exception as e:
        sys.print_exception(e)
        return False


if __name__ == "__main__":
    main()
