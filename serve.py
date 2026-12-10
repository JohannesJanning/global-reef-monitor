"""Local web server for the 3D Ocean Warming & Coral Reef Risk Atlas."""

from __future__ import annotations

import argparse
import functools
import hashlib
import http.server
import json
import os
import socketserver
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request
import webbrowser
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent
WEB_DIR = PROJECT_ROOT / "web"
DATA_DIR = PROJECT_ROOT / "data" / "processed"
ACA_CACHE_DIR = PROJECT_ROOT / "data" / "raw" / "aca_cache"
ACA_CACHE_DIR.mkdir(parents=True, exist_ok=True)
_REFRESH_LOCK = threading.Lock()
_ACA_LOCK = threading.Lock()
_ACA_LAST_TS = 0.0
ACA_WFS_URL = "https://allencoralatlas.org/geoserver/wfs"


class AtlasRequestHandler(http.server.SimpleHTTPRequestHandler):
    def do_GET(self) -> None:
        parsed = urllib.parse.urlsplit(self.path)
        if parsed.path == "/api/aca-wfs":
            self._handle_aca_wfs(parsed.query)
            return
        super().do_GET()

    def _handle_aca_wfs(self, query_str: str) -> None:
        qs = urllib.parse.parse_qs(query_str)
        layer = (qs.get("layer") or ["benthic"])[0]
        bbox = (qs.get("bbox") or [""])[0]
        max_feat = min(800, max(50, int((qs.get("max") or ["500"])[0])))
        if not bbox or len(bbox.split(",")) != 4:
            self._send_json(400, {"error": "Invalid bbox"})
            return
        type_name = (
            "coral-atlas:geomorphic_data_verbose"
            if layer == "geomorphic"
            else "coral-atlas:benthic_data_verbose"
        )
        global _ACA_LAST_TS
        cache_key = f"{type_name}|{bbox}|{max_feat}"
        cache_file = ACA_CACHE_DIR / f"{hashlib.sha1(cache_key.encode()).hexdigest()}.json"
        if cache_file.exists():
            data = cache_file.read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return

        params = urllib.parse.urlencode(
            {
                "service": "WFS",
                "version": "1.1.0",
                "request": "GetFeature",
                "typeName": type_name,
                "maxFeatures": str(max_feat),
                "sortBy": "area_sqkm D",
                "outputFormat": "application/json",
                "bbox": f"{bbox},EPSG:4326",
            }
        )
        url = f"{ACA_WFS_URL}?{params}"
        try:
            with _ACA_LOCK:
                if cache_file.exists():
                    data = cache_file.read_bytes()
                else:
                    gap = time.time() - _ACA_LAST_TS
                    if gap < 0.6:
                        time.sleep(0.6 - gap)
                    req = urllib.request.Request(url, headers={"User-Agent": "CoralReefMonitor/1.0"})
                    with urllib.request.urlopen(req, timeout=12) as resp:
                        data = resp.read()
                    _ACA_LAST_TS = time.time()
                    cache_file.write_bytes(data)
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
        except Exception as exc:
            self._send_json(502, {"error": str(exc)})
    def do_POST(self) -> None:
        clean = self.path.split("?", 1)[0]
        if clean == "/api/refresh-realtime":
            if not _REFRESH_LOCK.acquire(blocking=False):
                self._send_json(429, {"ok": False, "error": "Refresh already in progress"})
                return
            try:
                proc = subprocess.run(
                    [sys.executable, str(PROJECT_ROOT / "scripts" / "fetch_realtime_and_solar.py"), "--realtime-only"],
                    cwd=str(PROJECT_ROOT),
                    capture_output=True,
                    text=True,
                    timeout=120,
                )
                if proc.returncode != 0:
                    self._send_json(500, {"ok": False, "error": proc.stderr[-500:] or proc.stdout[-500:]})
                    return
                rt_meta = json.loads((DATA_DIR / "realtime_meta.json").read_text(encoding="utf-8"))
                self._send_json(200, {"ok": True, "realtime_meta": rt_meta})
            except Exception as exc:
                self._send_json(500, {"ok": False, "error": str(exc)})
            finally:
                _REFRESH_LOCK.release()
            return
        self._send_json(404, {"ok": False, "error": "Not found"})

    def _send_json(self, code: int, obj: dict) -> None:
        body = json.dumps(obj).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def translate_path(self, path: str) -> str:
        clean = path.split("?", 1)[0].split("#", 1)[0]
        if clean.startswith("/data/"):
            rel = clean[len("/data/"):].lstrip("/")
            return str((DATA_DIR / rel).resolve())
        return super().translate_path(path)

    def end_headers(self) -> None:
        self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def log_message(self, format: str, *args) -> None:  # noqa: A002
        # Keep terminal output clean except errors
        if args and len(args) >= 2 and str(args[1]).startswith(("4", "5")):
            super().log_message(format, *args)


class ReusableTCPServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve the 3D Ocean & Coral Reef Risk Globe")
    parser.add_argument("--host", default="127.0.0.1", help="Host interface (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="Port number (default: 8765)")
    parser.add_argument("--open", action="store_true", help="Open browser automatically")
    args = parser.parse_args()

    handler = functools.partial(AtlasRequestHandler, directory=str(WEB_DIR))
    with ReusableTCPServer((args.host, args.port), handler) as httpd:
        url = f"http://{args.host}:{args.port}/"
        print(f"Ocean Warming & Coral Reef Risk 3D Globe running at {url}")
        print("Press Ctrl+C to stop.")
        if args.open:
            webbrowser.open(url)
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nServer stopped.")


if __name__ == "__main__":
    main()
