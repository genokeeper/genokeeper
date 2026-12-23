"""`curl_http.urlopen` through the real `curl` against a local server, and the command line
it sends: a stub of `urlopen` hid the certificate defect of `build-fine-panel` (BR-081)."""

from __future__ import annotations

import http.server
import threading
import urllib.error
import urllib.request
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from genokeeper import curl_http

BODY = b"0123456789" * 100


class _Handler(http.server.BaseHTTPRequestHandler):
    def do_GET(self) -> None:
        if self.path == "/cut":
            self.send_response(200)
            self.send_header("Content-Length", "1000")
            self.end_headers()
            self.wfile.write(b"only a part")
            self.close_connection = True
            return
        if self.path == "/moved":
            self.send_response(304)
            self.end_headers()
            return
        if self.path == "/missing":
            self.send_error(404)
            return
        start = 0
        if rng := self.headers.get("Range"):
            start = int(rng.removeprefix("bytes=").split("-")[0])
        self.send_response(206 if rng else 200)
        self.send_header("ETag", '"abc"')
        self.send_header("X-Seen-Agent", self.headers.get("User-Agent", ""))
        self.send_header("Content-Length", str(len(BODY) - start))
        self.end_headers()
        self.wfile.write(BODY[start:])

    def do_HEAD(self) -> None:
        self.send_response(200)
        self.send_header("ETag", '"head"')
        self.send_header("Content-Length", str(len(BODY)))
        self.end_headers()

    def log_message(self, format: str, *args: Any) -> None:
        pass


@pytest.fixture
def server() -> Iterator[str]:
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()


def test_get_head_range_and_missing(server: str) -> None:
    request = urllib.request.Request(server + "/f", headers={"User-Agent": "probe"})
    with curl_http.urlopen(request, timeout=10) as response:
        assert response.read(5) == b"01234" and response.headers["etag"] == '"abc"'
        assert response.headers["x-seen-agent"] == "probe"
    ranged = urllib.request.Request(server + "/f", headers={"Range": "bytes=995-"})
    with curl_http.urlopen(ranged, timeout=10) as response:
        assert response.status == 206 and response.read() == BODY[995:]
    head = urllib.request.Request(server + "/f", method="HEAD")
    with curl_http.urlopen(head, timeout=10) as response:
        assert response.headers["etag"] == '"head"' and response.read() == b""
    with pytest.raises(urllib.error.HTTPError) as caught:
        curl_http.urlopen(urllib.request.Request(server + "/missing"), timeout=10)
    assert caught.value.code == 404


def test_an_unreachable_host_is_a_urlerror_naming_it() -> None:
    with pytest.raises(urllib.error.URLError, match=r"127\.0\.0\.1"):
        curl_http.urlopen(urllib.request.Request("http://127.0.0.1:9/x"), timeout=5)


def test_the_command_line_never_weakens_verification(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sent: list[list[str]] = []

    def refuse(command: list[str], **_kw: object) -> None:
        sent.append(command)
        raise FileNotFoundError

    monkeypatch.setattr(curl_http.subprocess, "Popen", refuse)
    with pytest.raises(urllib.error.URLError, match="curl is not installed"):
        curl_http.urlopen(
            urllib.request.Request(
                "https://example.test/x", headers={"Range": "bytes=0-9"}
            ),
            timeout=30,
        )
    [command] = sent
    assert command[0] == "curl" and command[-1] == "https://example.test/x"
    assert ["--proto-redir", "=https"] == command[command.index("--proto-redir") :][:2]
    assert not {"-k", "--insecure", "--proxy-insecure"} & set(command)
    assert "--suppress-connect-headers" in command
    assert "Range: bytes=0-9" in command


def test_a_cut_transfer_is_an_error_not_a_short_body(server: str) -> None:
    with (
        curl_http.urlopen(
            urllib.request.Request(server + "/cut"), timeout=10
        ) as response,
        pytest.raises(urllib.error.URLError, match="cut short"),
    ):
        response.read()


def test_a_3xx_without_a_location_is_the_response(server: str) -> None:
    with curl_http.urlopen(
        urllib.request.Request(server + "/moved"), timeout=10
    ) as response:
        assert response.status == 304 and response.read() == b""
