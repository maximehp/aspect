"""Serve the ordinary app and its resident CPU equilibrium compiler on loopback."""
import argparse
import gzip
import json
import os
import subprocess
import sys
import threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
lock = threading.Lock()
worker = None


FIELD_MEDIA = "application/vnd.aspect.field-v1"


def prepare(body, binary=False):
    global worker
    with lock:
        if worker is None or worker.poll() is not None:
            worker = subprocess.Popen(
                ["node", "scripts/lighting/service.mjs"], cwd=ROOT,
                stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                env={**os.environ, "ASPECT_RESEARCH_PYTHON": sys.executable},
            )
        worker.stdin.write((b"@binary " if binary else b"") + body + b"\n")
        worker.stdin.flush()
        raw = worker.stdout.readline()
        if not raw:
            raise ValueError("Room compiler exited before publishing")
        if binary:
            length = int(raw)
            raw = worker.stdout.read(length)
            if len(raw) != length:
                raise ValueError("Room compiler returned an incomplete field")
        return raw


class RoomHandler(SimpleHTTPRequestHandler):
    def do_POST(self):
        if self.path != "/api/lighting":
            return self.send_error(404)
        origin = self.headers.get("Origin")
        if self.headers.get("Host") not in self.server.hosts or (origin and origin != "http://" + self.headers["Host"]):
            return self.send_error(403)
        try:
            size = int(self.headers.get("Content-Length", 0))
            if not 0 < size <= 1_000_000:
                return self.send_error(413)
            body = self.rfile.read(size)
            json.loads(body)  # Accept exactly one valid document.
            if b"\n" in body or b"\r" in body:
                body = json.dumps(json.loads(body), separators=(",", ":")).encode()
            # Preserve the browser's numeric spelling for geometry signatures.
            binary = FIELD_MEDIA in (part.strip() for part in self.headers.get("Accept", "").split(","))
            raw = prepare(body, binary)
            compressed = gzip.compress(raw, compresslevel=2) if "gzip" in self.headers.get("Accept-Encoding", "") else raw
            self.send_response(200)
            self.send_header("Content-Type", FIELD_MEDIA if binary else "application/json")
            self.send_header("Cache-Control", "no-store")
            if compressed is not raw:
                self.send_header("Content-Encoding", "gzip")
            self.send_header("Content-Length", str(len(compressed)))
            self.end_headers()
            self.wfile.write(compressed)
        except (ValueError, OSError) as error:
            self.send_error(503, str(error))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--port", type=int, default=8736)
    args = parser.parse_args()
    os.chdir(ROOT)
    server = ThreadingHTTPServer(("127.0.0.1", args.port), RoomHandler)
    server.hosts = {f"{host}:{args.port}" for host in ("localhost", "127.0.0.1")}
    try:
        server.serve_forever()
    finally:
        server.server_close()
        if worker is not None:
            worker.stdin.close()
            worker.wait()
