"""`net.urlopen` against a real local TLS server: a certificate the system does not trust is
refused, not downloaded from (BR-081: stubs of `urlopen` hid the certificate defect)."""

import http.server
import shutil
import ssl
import subprocess
import threading
import urllib.error
from collections.abc import Iterator
from pathlib import Path

import pytest

from genokeeper import net
from genokeeper.ancestry import panel_fine


class _Hello(http.server.BaseHTTPRequestHandler):
    def do_GET(self) -> None:
        self.send_response(200)
        self.send_header("Content-Length", "2")
        self.end_headers()
        self.wfile.write(b"hi")

    def log_message(self, format: str, *args: object) -> None:
        pass


@pytest.fixture
def self_signed(tmp_path: Path) -> Iterator[str]:
    """A local HTTPS server with a self-signed certificate for `localhost`."""
    openssl = shutil.which("openssl")
    if openssl is None:
        pytest.skip("openssl is not installed")
    cert, key = tmp_path / "cert.pem", tmp_path / "key.pem"
    subprocess.run(
        [openssl, "req", "-x509", "-newkey", "rsa:2048", "-nodes", "-days", "1",
         "-subj", "/CN=localhost", "-addext", "subjectAltName=DNS:localhost",
         "-keyout", str(key), "-out", str(cert)],
        check=True, capture_output=True,
    )  # fmt: skip
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Hello)
    context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    context.minimum_version = ssl.TLSVersion.TLSv1_2
    context.load_cert_chain(cert, key)
    server.socket = context.wrap_socket(server.socket, server_side=True)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield f"https://localhost:{server.server_address[1]}/"
    server.shutdown()


def test_a_certificate_the_system_does_not_trust_is_refused(self_signed: str) -> None:
    with pytest.raises(urllib.error.URLError) as caught:
        net.urlopen(self_signed, timeout=10)
    assert isinstance(caught.value.reason, ssl.SSLCertVerificationError)


def test_the_build_names_the_host_in_one_line_and_downloads_nothing(
    self_signed: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(
        panel_fine, "PINNED", (panel_fine.Pinned("f.bin", self_signed, "0" * 64),)
    )
    target = tmp_path / "source"
    with pytest.raises(ValueError, match=r"^cannot download from localhost: [^\n]+$"):
        panel_fine.fetch(target)
    assert list(target.iterdir()) == []


def test_the_context_is_the_system_trust_store() -> None:
    import truststore

    assert isinstance(net._context(), truststore.SSLContext)  # pyright: ignore[reportPrivateUsage]


def test_the_system_trust_store_context_reaches_urllib(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Dropping the context (the original defect) would leave every other test green."""
    import truststore

    seen: dict[str, object] = {}

    def record(url: object, timeout: float, context: object = None) -> None:
        seen["context"] = context

    monkeypatch.setattr(net.urllib.request, "urlopen", record)
    net.urlopen("https://example.invalid/", timeout=1)
    assert isinstance(seen["context"], truststore.SSLContext)


def test_no_download_bypasses_net() -> None:
    package = Path(net.__file__).parent
    direct = [
        f"{path.relative_to(package)}: {call}"
        for path in package.rglob("*.py")
        if path.name != "net.py"
        for call in ("urllib.request.urlopen(", "ssl.create_default_context(")
        if call in path.read_text()
    ]
    assert direct == []
