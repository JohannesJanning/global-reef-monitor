"""Security regression tests for serve.py and repository hygiene."""

from __future__ import annotations

import functools
import http.client
import json
import os
import re
import socket
import subprocess
import sys
import threading
from pathlib import Path
from unittest import mock

import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import serve  # noqa: E402

CANARY_CONTENT = "HARMLESS_CANARY_OUTSIDE_ROOT_9f2a7c"


def _request(
    port: int,
    method: str,
    path: str,
    *,
    headers: dict[str, str] | None = None,
    body: bytes | None = None,
) -> tuple[int, dict[str, str], bytes]:
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
    try:
        req_headers = dict(headers) if headers else {}
        if "Host" not in req_headers:
            req_headers["Host"] = f"127.0.0.1:{port}"
        conn.putrequest(method, path, skip_host=True, skip_accept_encoding=True)
        for key, value in req_headers.items():
            conn.putheader(key, value)
        if body is not None and "Content-Length" not in req_headers:
            conn.putheader("Content-Length", str(len(body)))
        conn.endheaders()
        if body is not None:
            conn.send(body)
        resp = conn.getresponse()
        resp_headers = {k.lower(): v for k, v in resp.getheaders()}
        resp_body = resp.read()
        return resp.status, resp_headers, resp_body
    finally:
        conn.close()


@pytest.fixture(scope="module")
def _server_instance(tmp_path_factory):
    """Spin up serve.ReusableTCPServer on an ephemeral port with isolated test directories."""
    sandbox_root = tmp_path_factory.mktemp("atlas_security_sandbox")
    web_dir = sandbox_root / "web"
    data_dir = sandbox_root / "data"
    nested_data_dir = data_dir / "nested"
    web_dir.mkdir(parents=True)
    nested_data_dir.mkdir(parents=True)

    canary_file = sandbox_root / "canary_secret.txt"
    canary_file.write_text(CANARY_CONTENT, encoding="utf-8")

    (web_dir / "index.html").write_text("<!doctype html><html><body>Atlas OK</body></html>", encoding="utf-8")
    (data_dir / "meta.json").write_text(json.dumps({"ok": True, "source": "test"}), encoding="utf-8")
    (data_dir / "realtime_meta.json").write_text(json.dumps({"updated": "2026-12-10"}), encoding="utf-8")
    (nested_data_dir / "item.json").write_text(json.dumps({"nested": True}), encoding="utf-8")

    # Symlinks pointing outside their confined roots
    os.symlink(canary_file, data_dir / "escape_link.txt")
    os.symlink(sandbox_root, data_dir / "escape_dir")
    os.symlink(canary_file, web_dir / "escape_web_link.txt")
    os.symlink(sandbox_root, web_dir / "escape_web_dir")

    handler = functools.partial(
        serve.AtlasRequestHandler,
        directory=str(web_dir),
        data_dir=str(data_dir),
    )
    httpd = serve.ReusableTCPServer(("127.0.0.1", 0), handler, refresh_cooldown_seconds=60.0)
    port = httpd.server_address[1]
    thread = threading.Thread(target=httpd.serve_forever, kwargs={"poll_interval": 0.02}, daemon=True)
    thread.start()

    try:
        yield httpd, port, sandbox_root
    finally:
        httpd.shutdown()
        httpd.server_close()
        thread.join(timeout=5)


@pytest.fixture()
def test_server(_server_instance):
    """Reset per-test server state while reusing the fast ephemeral test server."""
    httpd, port, sandbox_root = _server_instance
    httpd.bind_host = "127.0.0.1"
    httpd.last_refresh_completed_at = None
    httpd.refresh_cooldown_seconds = 60.0
    yield httpd, port, sandbox_root
    httpd.bind_host = "127.0.0.1"
    httpd.last_refresh_completed_at = None


def test_normal_static_and_data_serving(test_server):
    _, port, _ = test_server

    status, headers, body = _request(port, "GET", "/index.html")
    assert status == 200
    assert b"Atlas OK" in body
    assert headers["x-content-type-options"] == "nosniff"
    assert headers["referrer-policy"] == "strict-origin-when-cross-origin"
    assert headers["x-frame-options"] == "SAMEORIGIN"

    status_root, _, body_root = _request(port, "GET", "/")
    assert status_root == 200
    assert b"Atlas OK" in body_root

    status_data, data_headers, data_body = _request(port, "GET", "/data/meta.json")
    assert status_data == 200
    assert json.loads(data_body.decode("utf-8")) == {"ok": True, "source": "test"}
    assert data_headers["x-content-type-options"] == "nosniff"
    assert data_headers["referrer-policy"] == "strict-origin-when-cross-origin"

    status_query, _, query_body = _request(port, "GET", "/data/meta.json?t=12345")
    assert status_query == 200
    assert json.loads(query_body.decode("utf-8"))["source"] == "test"

    status_nested, _, nested_body = _request(port, "GET", "/data/nested/item.json")
    assert status_nested == 200
    assert json.loads(nested_body.decode("utf-8")) == {"nested": True}


@pytest.mark.parametrize(
    "attack_path",
    [
        # Raw parent traversal on /data and /
        "/data/../canary_secret.txt",
        "/data/../../canary_secret.txt",
        "/data/nested/../../canary_secret.txt",
        "/../canary_secret.txt",
        "/../../canary_secret.txt",
        # URL-encoded traversal
        "/data/%2e%2e/canary_secret.txt",
        "/data/%2e%2e%2fcanary_secret.txt",
        "/data/%2e%2e%2f%2e%2e%2fcanary_secret.txt",
        "/data/..%2fcanary_secret.txt",
        "/%2e%2e/canary_secret.txt",
        "/%2e%2e%2fcanary_secret.txt",
        "/..%2fcanary_secret.txt",
        # Double-encoded traversal
        "/data/%252e%252e%252fcanary_secret.txt",
        "/data/%252e%252e/canary_secret.txt",
        "/%252e%252e%252fcanary_secret.txt",
        # Backslash traversal (raw, single-encoded, double-encoded)
        "/data/..\\canary_secret.txt",
        "/data/..%5ccanary_secret.txt",
        "/data/%5c..%5ccanary_secret.txt",
        "/data/%255c..%255ccanary_secret.txt",
        "/..\\canary_secret.txt",
        "/%5c..%5ccanary_secret.txt",
        # Null byte injection (single- and double-encoded)
        "/data/meta.json%00.txt",
        "/data/meta.json%2500.txt",
        "/data/../canary_secret.txt%00.json",
        "/index.html%00.png",
        # Symlink escapes on both /data and /
        "/data/escape_link.txt",
        "/data/escape_dir/canary_secret.txt",
        "/escape_web_link.txt",
        "/escape_web_dir/canary_secret.txt",
        # Absolute path injection after /data/
        "/data//etc/passwd",
    ],
)
def test_path_traversal_and_symlink_escape_blocked(test_server, attack_path):
    _, port, _ = test_server

    status, headers, body = _request(port, "GET", attack_path)
    assert status in (403, 404), f"Expected 403/404 for {attack_path!r}, got {status}"
    assert CANARY_CONTENT.encode("utf-8") not in body
    assert headers["x-content-type-options"] == "nosniff"
    assert headers["referrer-policy"] == "strict-origin-when-cross-origin"

    head_status, _, head_body = _request(port, "HEAD", attack_path)
    assert head_status in (403, 404)
    assert head_body == b""


def test_raw_null_byte_in_request_line_blocked(test_server):
    _, port, _ = test_server

    with socket.create_connection(("127.0.0.1", port), timeout=5) as sock:
        raw_req = (
            b"GET /data/meta.json\x00.txt HTTP/1.1\r\n"
            + f"Host: 127.0.0.1:{port}\r\n".encode("ascii")
            + b"Connection: close\r\n\r\n"
        )
        sock.sendall(raw_req)
        chunks = []
        while True:
            chunk = sock.recv(4096)
            if not chunk:
                break
            chunks.append(chunk)
    response = b"".join(chunks)
    status_line = response.split(b"\r\n", 1)[0].decode("iso-8859-1")
    status_code = int(status_line.split()[1])
    assert status_code in (400, 403, 404)
    assert CANARY_CONTENT.encode("utf-8") not in response
    assert b'"source": "test"' not in response


def test_directory_listing_disabled(test_server):
    _, port, _ = test_server

    status, _, body = _request(port, "GET", "/data/")
    assert status == 403
    assert b"meta.json" not in body


def test_aca_wfs_endpoint_removed(test_server):
    _, port, _ = test_server

    status, headers, body = _request(port, "GET", "/api/aca-wfs?layer=benthic&bbox=0,0,1,1")
    assert status == 404
    payload = json.loads(body.decode("utf-8"))
    assert payload["ok"] is False
    assert headers["x-content-type-options"] == "nosniff"
    assert headers["referrer-policy"] == "strict-origin-when-cross-origin"

    post_status, _, _ = _request(port, "POST", "/api/aca-wfs")
    assert post_status == 404

    assert not hasattr(serve, "ACA_CACHE_DIR")
    assert not hasattr(serve, "ACA_WFS_URL")


@pytest.mark.parametrize(
    "bad_headers",
    [
        {"Origin": "https://evil.example"},
        {"Origin": "http://evil.example"},
        {"Origin": "null"},
        {"Origin": "http://127.0.0.1:1"},
        {"Origin": "http://127.0.0.1.evil.example"},
        {"Referer": "https://evil.example/page.html"},
        {"Referer": "http://localhost:1/page.html"},
        {"Sec-Fetch-Site": "cross-site"},
        {"Host": "evil.example"},
        {"Host": "127.0.0.1.evil.example"},
        {"Host": "127.0.0.1:1"},
    ],
)
def test_refresh_realtime_csrf_and_host_protection(test_server, bad_headers):
    _, port, _ = test_server

    with mock.patch.object(serve.subprocess, "run") as mock_run:
        status, headers, body = _request(
            port,
            "POST",
            "/api/refresh-realtime",
            headers=bad_headers,
        )
        assert status == 403
        payload = json.loads(body.decode("utf-8"))
        assert payload["ok"] is False
        assert headers["x-content-type-options"] == "nosniff"
        assert headers["referrer-policy"] == "strict-origin-when-cross-origin"
        mock_run.assert_not_called()


def test_refresh_realtime_same_origin_cooldown_and_lock(test_server):
    httpd, port, _ = test_server
    fake_proc = subprocess.CompletedProcess(args=[], returncode=0, stdout="ok", stderr="")

    with mock.patch.object(serve.subprocess, "run", return_value=fake_proc) as mock_run:
        status, headers, body = _request(
            port,
            "POST",
            "/api/refresh-realtime",
            headers={
                "Origin": f"http://127.0.0.1:{port}",
                "Referer": f"http://127.0.0.1:{port}/",
                "Sec-Fetch-Site": "same-origin",
            },
        )
        assert status == 200
        payload = json.loads(body.decode("utf-8"))
        assert payload == {"ok": True, "realtime_meta": {"updated": "2026-12-10"}}
        assert headers["x-content-type-options"] == "nosniff"
        assert headers["referrer-policy"] == "strict-origin-when-cross-origin"
        assert mock_run.call_count == 1

        # Immediate second request must be rate-limited by cooldown
        status_rl, headers_rl, body_rl = _request(
            port,
            "POST",
            "/api/refresh-realtime",
            headers={"Origin": f"http://localhost:{port}"},
        )
        assert status_rl == 429
        assert "retry-after" in headers_rl
        assert json.loads(body_rl.decode("utf-8"))["ok"] is False
        assert mock_run.call_count == 1

    # While lock is held, concurrent refresh must return 429
    assert httpd.refresh_lock.acquire(blocking=False)
    try:
        status_busy, _, body_busy = _request(port, "POST", "/api/refresh-realtime")
        assert status_busy == 429
        assert "in progress" in json.loads(body_busy.decode("utf-8"))["error"].lower()
    finally:
        httpd.refresh_lock.release()


def test_refresh_realtime_oversized_body_unexpected_methods_and_non_loopback(test_server):
    httpd, port, _ = test_server

    # Oversized POST body rejected cleanly with 413
    oversized_body = b"x" * (serve.MAX_POST_BODY_BYTES + 128)
    status_413, _, body_413 = _request(
        port,
        "POST",
        "/api/refresh-realtime",
        headers={"Content-Length": str(len(oversized_body))},
        body=oversized_body,
    )
    assert status_413 == 413
    assert json.loads(body_413.decode("utf-8"))["ok"] is False

    # Unexpected methods rejected with 405
    status_get, headers_get, _ = _request(port, "GET", "/api/refresh-realtime")
    assert status_get == 405
    assert headers_get.get("allow") == "POST"

    status_put, _, _ = _request(port, "PUT", "/api/refresh-realtime")
    assert status_put == 405

    status_del, _, _ = _request(port, "DELETE", "/index.html")
    assert status_del == 405

    # Refused when bound to non-loopback host
    httpd.bind_host = "0.0.0.0"
    with mock.patch.object(serve.subprocess, "run") as mock_run:
        status_non_loopback, _, body_nl = _request(port, "POST", "/api/refresh-realtime")
        assert status_non_loopback == 403
        assert "non-loopback" in json.loads(body_nl.decode("utf-8"))["error"].lower()
        mock_run.assert_not_called()


def test_refresh_realtime_errors_hide_stack_traces(test_server):
    _, port, _ = test_server
    fake_stderr = "Traceback (most recent call last):\n  File '/secret/path.py', line 1\nRuntimeError: secret"
    failed_proc = subprocess.CompletedProcess(args=[], returncode=1, stdout="", stderr=fake_stderr)

    with mock.patch.object(serve.subprocess, "run", return_value=failed_proc):
        status, _, body = _request(port, "POST", "/api/refresh-realtime")
        assert status == 500
        payload = json.loads(body.decode("utf-8"))
        assert payload["ok"] is False
        assert "Traceback" not in payload["error"]
        assert "/secret/path.py" not in payload["error"]


def test_repo_contains_no_committed_secrets():
    result = subprocess.run(
        ["git", "ls-files"],
        cwd=str(PROJECT_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    tracked_files = [line.strip() for line in result.stdout.splitlines() if line.strip()]
    assert tracked_files, "Expected tracked files from git ls-files"

    # Ensure credential files are never committed
    for rel_path in tracked_files:
        assert Path(rel_path).name != ".cdsapirc", f"Committed credential file found: {rel_path}"

    secret_patterns = [
        ("GitHub classic PAT", re.compile(r"ghp_[A-Za-z0-9]{20,}")),
        ("GitHub fine-grained PAT", re.compile(r"github_pat_[A-Za-z0-9_]{20,}")),
        ("GitHub token", re.compile(r"gh[ousr]_[A-Za-z0-9]{20,}")),
        ("AWS access key", re.compile(r"AKIA[0-9A-Z]{16}")),
        ("Private key block", re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----")),
        (
            "CDS API credential key",
            re.compile(
                r"(?is)url:\s*https?://cds\.climate\.copernicus\.eu[^\n]*\n\s*key:\s*[0-9a-f]{6,}[:\-][0-9a-f\-]{16,}"
            ),
        ),
    ]

    binary_suffixes = {
        ".bin", ".png", ".jpg", ".jpeg", ".gif", ".webp", ".ico",
        ".nc", ".zip", ".gz", ".whl", ".ttf", ".woff", ".woff2", ".pdf",
    }

    findings: list[str] = []
    for rel_path in tracked_files:
        file_path = PROJECT_ROOT / rel_path
        if not file_path.is_file() or file_path.suffix.lower() in binary_suffixes:
            continue
        raw_bytes = file_path.read_bytes()
        if b"\x00" in raw_bytes[:4096]:
            continue
        text = raw_bytes.decode("utf-8", errors="ignore")
        for label, pattern in secret_patterns:
            if pattern.search(text):
                findings.append(f"{rel_path}: matched {label}")

    assert not findings, "Potential secrets found in tracked files:\n" + "\n".join(findings)


def test_main_warns_on_non_loopback_host(capsys):
    fake_server = mock.MagicMock()
    fake_server.__enter__.return_value = fake_server
    fake_server.serve_forever.side_effect = KeyboardInterrupt()

    with (
        mock.patch.object(sys, "argv", ["serve.py", "--host", "0.0.0.0", "--port", "0"]),
        mock.patch.object(serve, "ReusableTCPServer", return_value=fake_server),
    ):
        serve.main()

    captured = capsys.readouterr()
    assert "WARNING" in captured.err
    assert "non-loopback" in captured.err.lower()

