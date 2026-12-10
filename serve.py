"""Local web server for the 3D Ocean Warming & Coral Reef Risk Atlas."""

from __future__ import annotations

import argparse
import functools
import http.server
import ipaddress
import json
import math
import os
import socketserver
import subprocess
import sys
import threading
import time
import urllib.parse
import webbrowser
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent
WEB_DIR = PROJECT_ROOT / "web"
DATA_DIR = PROJECT_ROOT / "data" / "processed"

_REFRESH_LOCK = threading.Lock()
REFRESH_COOLDOWN_SECONDS = 60.0
MAX_POST_BODY_BYTES = 4096

_ALLOWED_HOSTNAMES = frozenset({"127.0.0.1", "localhost"})
_LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})


class _PathTraversalError(ValueError):
    """Raised when a request path attempts to escape its confined root."""


def is_loopback_host(host: str) -> bool:
    """Return True if *host* refers to a loopback interface."""
    normalized = host.strip().lower().strip("[]")
    if normalized in _LOOPBACK_HOSTS:
        return True
    try:
        return ipaddress.ip_address(normalized).is_loopback
    except ValueError:
        return False


def _parse_host_header(value: str) -> tuple[str, int | None] | None:
    """Parse an HTTP Host header into (hostname, port) if it is localhost/127.0.0.1."""
    raw = value.strip()
    if not raw or any(ch in raw for ch in ("/", "\\", "@", " ", "\t", "\r", "\n")):
        return None
    if ":" in raw:
        host_part, port_part = raw.split(":", 1)
        if not port_part.isdigit():
            return None
        port = int(port_part)
        if not (1 <= port <= 65535):
            return None
    else:
        host_part = raw
        port = None
    hostname = host_part.lower()
    if hostname not in _ALLOWED_HOSTNAMES:
        return None
    return hostname, port


def _extract_origin(url: str) -> str | None:
    """Extract normalized http://<host>[:<port>] origin from a URL or Origin header."""
    raw = url.strip()
    if not raw or any(ch in raw for ch in ("\r", "\n", "\x00")):
        return None
    try:
        parsed = urllib.parse.urlsplit(raw)
    except ValueError:
        return None
    if parsed.scheme.lower() != "http":
        return None
    if parsed.username is not None or parsed.password is not None:
        return None
    hostname = (parsed.hostname or "").lower()
    if hostname not in _ALLOWED_HOSTNAMES:
        return None
    try:
        port = parsed.port
    except ValueError:
        return None
    if port is None:
        return f"http://{hostname}"
    return f"http://{hostname}:{port}"


class AtlasRequestHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(
        self,
        *args,
        directory: str | os.PathLike[str] | None = None,
        data_dir: str | os.PathLike[str] | None = None,
        **kwargs,
    ) -> None:
        self.data_dir = Path(data_dir) if data_dir is not None else DATA_DIR
        super().__init__(
            *args,
            directory=str(directory) if directory is not None else str(WEB_DIR),
            **kwargs,
        )

    def version_string(self) -> str:
        return "AtlasLocalServer"

    def _allowed_origins(self) -> set[str]:
        port = self.server.server_address[1]
        origins = {
            f"http://127.0.0.1:{port}",
            f"http://localhost:{port}",
        }
        if port == 80:
            origins.update({"http://127.0.0.1", "http://localhost"})
        return origins

    def _validate_local_post_request(self) -> tuple[int, str] | None:
        """Validate loopback binding, Host, Origin/Referer, and body limits for POST API."""
        bind_host = getattr(self.server, "bind_host", self.server.server_address[0])
        if not is_loopback_host(bind_host) or not is_loopback_host(self.client_address[0]):
            return 403, "Refresh endpoint is disabled on non-loopback hosts"

        host_header = self.headers.get("Host")
        parsed_host = _parse_host_header(host_header) if host_header else None
        if parsed_host is None:
            return 403, "Forbidden Host header"
        _, host_port = parsed_host
        server_port = self.server.server_address[1]
        if host_port is not None and host_port != server_port:
            return 403, "Forbidden Host port"

        allowed_origins = self._allowed_origins()

        origin = self.headers.get("Origin")
        if origin is not None:
            parsed_origin = _extract_origin(origin)
            # Ensure Origin header contains no path/query/fragment beyond origin itself
            if (
                parsed_origin is None
                or parsed_origin not in allowed_origins
                or origin.strip().lower() != parsed_origin
            ):
                return 403, "Cross-origin request forbidden"

        referer = self.headers.get("Referer")
        if referer is not None:
            parsed_referer_origin = _extract_origin(referer)
            if parsed_referer_origin is None or parsed_referer_origin not in allowed_origins:
                return 403, "Cross-origin referer forbidden"

        sec_fetch_site = self.headers.get("Sec-Fetch-Site")
        if sec_fetch_site is not None and sec_fetch_site.strip().lower() not in {"same-origin", "none"}:
            return 403, "Cross-site request forbidden"

        if self.headers.get("Transfer-Encoding") is not None:
            return 400, "Unsupported Transfer-Encoding"

        content_length_raw = self.headers.get("Content-Length")
        if content_length_raw is not None:
            try:
                content_length = int(content_length_raw.strip())
            except ValueError:
                return 400, "Invalid Content-Length"
            if content_length < 0:
                return 400, "Invalid Content-Length"
            if content_length > MAX_POST_BODY_BYTES:
                self.close_connection = True
                return 413, "Request body too large"
            if content_length > 0:
                self.rfile.read(content_length)

        return None

    def do_GET(self) -> None:
        clean = self.path.split("?", 1)[0].split("#", 1)[0]
        if clean == "/api/refresh-realtime":
            self._send_json(
                405,
                {"ok": False, "error": "Method not allowed"},
                extra_headers={"Allow": "POST"},
            )
            return
        if clean == "/api" or clean.startswith("/api/"):
            self._send_json(404, {"ok": False, "error": "Not found"})
            return
        if clean == "/config.js" and not (Path(self.directory) / "config.js").is_file():
            body = b'window.GRM_CONFIG = { arcgisApiKey: "" };\n'
            self.send_response(200)
            self.send_header("Content-Type", "application/javascript; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        super().do_GET()

    def do_HEAD(self) -> None:
        clean = self.path.split("?", 1)[0].split("#", 1)[0]
        if clean == "/api/refresh-realtime":
            self._send_json(
                405,
                {"ok": False, "error": "Method not allowed"},
                extra_headers={"Allow": "POST"},
            )
            return
        if clean == "/api" or clean.startswith("/api/"):
            self._send_json(404, {"ok": False, "error": "Not found"})
            return
        super().do_HEAD()

    def do_POST(self) -> None:
        clean = self.path.split("?", 1)[0].split("#", 1)[0]
        if clean == "/api/refresh-realtime":
            self._handle_refresh_realtime()
            return
        self._send_json(404, {"ok": False, "error": "Not found"})

    def _handle_unexpected_method(self) -> None:
        clean = self.path.split("?", 1)[0].split("#", 1)[0]
        allow = "POST" if clean == "/api/refresh-realtime" else "GET, HEAD"
        self._send_json(
            405,
            {"ok": False, "error": "Method not allowed"},
            extra_headers={"Allow": allow},
        )

    do_PUT = _handle_unexpected_method
    do_DELETE = _handle_unexpected_method
    do_PATCH = _handle_unexpected_method
    do_OPTIONS = _handle_unexpected_method
    do_TRACE = _handle_unexpected_method

    def _handle_refresh_realtime(self) -> None:
        rejection = self._validate_local_post_request()
        if rejection is not None:
            status_code, error_msg = rejection
            self._send_json(status_code, {"ok": False, "error": error_msg})
            return

        refresh_lock: threading.Lock = getattr(self.server, "refresh_lock", _REFRESH_LOCK)
        if not refresh_lock.acquire(blocking=False):
            self._send_json(429, {"ok": False, "error": "Refresh already in progress"})
            return

        try:
            cooldown: float = getattr(self.server, "refresh_cooldown_seconds", REFRESH_COOLDOWN_SECONDS)
            last_completed: float | None = getattr(self.server, "last_refresh_completed_at", None)
            now = time.monotonic()
            if last_completed is not None and cooldown > 0:
                elapsed = now - last_completed
                if elapsed < cooldown:
                    retry_after = max(1, int(math.ceil(cooldown - elapsed)))
                    self._send_json(
                        429,
                        {
                            "ok": False,
                            "error": f"Refresh rate limited; retry after {retry_after}s",
                            "retry_after": retry_after,
                        },
                        extra_headers={"Retry-After": str(retry_after)},
                    )
                    return

            proc = subprocess.run(
                [sys.executable, str(PROJECT_ROOT / "scripts" / "fetch_realtime_and_solar.py"), "--realtime-only"],
                cwd=str(PROJECT_ROOT),
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.server.last_refresh_completed_at = time.monotonic()
            if proc.returncode != 0:
                self.log_error("Realtime refresh exited with code %s", proc.returncode)
                self._send_json(500, {"ok": False, "error": "Realtime refresh failed"})
                return

            rt_meta_path = (self.data_dir / "realtime_meta.json").resolve()
            if not rt_meta_path.is_relative_to(self.data_dir.resolve()):
                self._send_json(500, {"ok": False, "error": "Realtime metadata unavailable"})
                return
            rt_meta = json.loads(rt_meta_path.read_text(encoding="utf-8"))
            self._send_json(200, {"ok": True, "realtime_meta": rt_meta})
        except subprocess.TimeoutExpired:
            self.server.last_refresh_completed_at = time.monotonic()
            self.log_error("Realtime refresh timed out")
            self._send_json(504, {"ok": False, "error": "Realtime refresh timed out"})
        except Exception as exc:
            self.log_error("Realtime refresh failed with %s", type(exc).__name__)
            self._send_json(500, {"ok": False, "error": "Internal server error"})
        finally:
            refresh_lock.release()

    def _send_json(
        self,
        code: int,
        obj: dict,
        *,
        extra_headers: dict[str, str] | None = None,
    ) -> None:
        body = json.dumps(obj).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        if extra_headers:
            for key, value in extra_headers.items():
                self.send_header(key, value)
        self.end_headers()
        if getattr(self, "command", None) != "HEAD" and code >= 200 and code not in (204, 205, 304):
            self.wfile.write(body)

    def send_error(self, code: int, message: str | None = None, explain: str | None = None) -> None:
        try:
            shortmsg, _ = self.responses[code]
        except KeyError:
            shortmsg = "Error"
        error_message = message if message is not None else shortmsg
        self.log_error("code %d, message %s", code, error_message)
        self._send_json(code, {"ok": False, "error": error_message})

    def _resolve_safe_path(self, raw_path: str) -> Path:
        if "\x00" in raw_path:
            raise _PathTraversalError("Null byte in request path")
        clean = raw_path.split("?", 1)[0].split("#", 1)[0]

        decoded = urllib.parse.unquote(clean)
        if "\x00" in decoded or "\\" in decoded:
            raise _PathTraversalError("Invalid character in path")

        # Inspect iterative unquoting to block double/multi-encoded traversal probes
        probe = decoded
        for _ in range(3):
            next_probe = urllib.parse.unquote(probe)
            if "\x00" in next_probe or "\\" in next_probe:
                raise _PathTraversalError("Encoded invalid character in path")
            if any(part == ".." for part in next_probe.split("/")):
                raise _PathTraversalError("Encoded parent directory traversal not permitted")
            if next_probe == probe:
                break
            probe = next_probe

        if decoded.startswith("/data/"):
            root = self.data_dir.resolve()
            rel_str = decoded[len("/data/"):]
        elif decoded == "/data":
            root = self.data_dir.resolve()
            rel_str = ""
        else:
            root = Path(self.directory).resolve()
            rel_str = decoded

        raw_parts = rel_str.split("/")
        if any(part == ".." for part in raw_parts):
            raise _PathTraversalError("Parent directory traversal not permitted")

        safe_parts = [part for part in raw_parts if part and part != "."]
        candidate = root.joinpath(*safe_parts) if safe_parts else root
        resolved = candidate.resolve()
        if not resolved.is_relative_to(root):
            raise _PathTraversalError("Resolved path escapes root directory")
        return resolved

    def translate_path(self, path: str) -> str:
        return str(self._resolve_safe_path(path))

    def send_head(self):
        try:
            return super().send_head()
        except _PathTraversalError:
            self._send_json(403, {"ok": False, "error": "Forbidden"})
            return None

    def list_directory(self, path: str | os.PathLike[str]):
        self._send_json(403, {"ok": False, "error": "Directory listing forbidden"})
        return None

    def end_headers(self) -> None:
        self.send_header("Cache-Control", "no-cache")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "strict-origin-when-cross-origin")
        self.send_header("X-Frame-Options", "SAMEORIGIN")
        super().end_headers()

    def log_message(self, format: str, *args) -> None:  # noqa: A002
        # Keep terminal output clean except errors
        if args and len(args) >= 2 and str(args[1]).startswith(("4", "5")):
            super().log_message(format, *args)


class ReusableTCPServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True

    def __init__(
        self,
        server_address: tuple[str, int],
        RequestHandlerClass,
        bind_and_activate: bool = True,
        *,
        refresh_cooldown_seconds: float | None = None,
    ) -> None:
        self.bind_host = server_address[0]
        self.refresh_lock = threading.Lock()
        self.last_refresh_completed_at: float | None = None
        self.refresh_cooldown_seconds = (
            REFRESH_COOLDOWN_SECONDS
            if refresh_cooldown_seconds is None
            else float(refresh_cooldown_seconds)
        )
        super().__init__(server_address, RequestHandlerClass, bind_and_activate=bind_and_activate)


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve the 3D Ocean & Coral Reef Risk Globe")
    parser.add_argument("--host", default="127.0.0.1", help="Host interface (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8765, help="Port number (default: 8765)")
    parser.add_argument("--open", action="store_true", help="Open browser automatically")
    args = parser.parse_args()

    if not is_loopback_host(args.host):
        print(
            f"WARNING: Binding to non-loopback host '{args.host}' exposes this local server "
            "to the network. POST /api/refresh-realtime is disabled on non-loopback hosts.",
            file=sys.stderr,
        )

    handler = functools.partial(AtlasRequestHandler, directory=str(WEB_DIR), data_dir=str(DATA_DIR))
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

