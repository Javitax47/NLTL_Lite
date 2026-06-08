"""
webserver.py — servidor HTTP minimalista.

Compatible con MicroPython estándar (sin libs externas). Sirve archivos
estáticos desde `ui/static/` y enruta /api/* a `ui.api`.
"""
import socket
import json
import gc
import os

import network

from ui import api


STATIC_DIR = "/ui/static"
MIME = {
    ".html": "text/html",
    ".css": "text/css",
    ".js": "application/javascript",
    ".json": "application/json",
    ".csv": "text/csv",
    ".ico": "image/x-icon",
}


def start_ap(ssid: str, password: str) -> str:
    ap = network.WLAN(network.AP_IF)
    ap.config(essid=ssid, password=password if password else "")
    ap.active(True)
    while not ap.active():
        pass
    return ap.ifconfig()[0]


def serve_forever(port: int = 80):
    addr = socket.getaddrinfo("0.0.0.0", port)[0][-1]
    s = socket.socket()
    s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    s.bind(addr)
    s.listen(2)
    print(f"[http] listening on {addr}")
    while True:
        try:
            cl, remote = s.accept()
            cl.settimeout(5)
            _handle(cl)
        except OSError:
            pass
        except Exception as e:
            print(f"[http] err: {e}")
        finally:
            gc.collect()


def _handle(conn):
    try:
        req = conn.recv(2048).decode("utf-8")
        if not req:
            conn.close(); return
        line = req.split("\r\n", 1)[0]
        try:
            method, path, _ = line.split(" ", 2)
        except ValueError:
            _send(conn, 400, "text/plain", "bad request"); return
        # body para POST
        body = ""
        if method == "POST":
            if "\r\n\r\n" in req:
                body = req.split("\r\n\r\n", 1)[1]
        # routing
        if path.startswith("/api/"):
            status, ctype, payload = api.dispatch(method, path[5:], body)
            _send(conn, status, ctype, payload)
        else:
            _serve_static(conn, path)
    finally:
        conn.close()


def _serve_static(conn, path):
    if path == "/" or path == "":
        path = "/index.html"
    fpath = STATIC_DIR + path
    try:
        os.stat(fpath)
    except OSError:
        _send(conn, 404, "text/plain", "not found"); return
    ext = "." + fpath.rsplit(".", 1)[-1] if "." in fpath else ""
    ctype = MIME.get(ext, "application/octet-stream")
    conn.send(f"HTTP/1.0 200 OK\r\nContent-Type: {ctype}\r\n\r\n".encode())
    with open(fpath, "rb") as f:
        while True:
            chunk = f.read(1024)
            if not chunk:
                break
            conn.send(chunk)


def _send(conn, status, ctype, body):
    status_msg = {200: "OK", 400: "Bad Request", 404: "Not Found",
                  500: "Server Error"}.get(status, "?")
    if isinstance(body, (dict, list)):
        body = json.dumps(body); ctype = "application/json"
    if isinstance(body, str):
        body = body.encode("utf-8")
    conn.send(f"HTTP/1.0 {status} {status_msg}\r\n"
              f"Content-Type: {ctype}\r\n"
              f"Content-Length: {len(body)}\r\n"
              f"Access-Control-Allow-Origin: *\r\n\r\n".encode())
    conn.send(body)
