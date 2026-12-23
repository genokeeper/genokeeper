"""`urllib.request.urlopen`'s shape over `curl`, for a host whose certificate chain Python
cannot complete.

Python verifies a server against its own certificate bundle; a server that sends an
incomplete chain (ClinGen's and UCSC's hosts, measured 2026-12-23 on a Mac) fails there with
"unable to get local issuer certificate", while `curl` verifies it against the system's
trust store. Verification stays on here: nothing in this module accepts a bad certificate.
"""

from __future__ import annotations

import email.message
import email.parser
import re
import subprocess
import urllib.error
import urllib.parse
import urllib.request
from typing import IO, Self

# `--suppress-connect-headers`: a proxy's own reply to CONNECT is not the server's response.
CURL = [
    "curl",
    "-sS",
    "-i",
    "-L",
    "--proto-redir",
    "=https",
    "--suppress-connect-headers",
]
HEADER_MAX = 64 * 1024  # a header line, and all of a block's lines, may not be longer
_STATUS = re.compile(rb"HTTP/\S+ (\d{3})")


class Response:
    """What `check` reads of a response: `headers`, `status`, `read(n)` and `with`."""

    def __init__(
        self, proc: subprocess.Popen[bytes], status: int, headers: email.message.Message
    ) -> None:
        self._proc = proc
        self.status = status
        self.headers = headers

    def read(self, size: int = -1) -> bytes:
        """At most `size` bytes. A stream that ends before `size` (or `size` < 0) is the
        whole transfer: curl's exit status says whether it was cut short."""
        assert self._proc.stdout is not None
        data = self._proc.stdout.read(size)
        if (size < 0 or len(data) < size) and self._proc.wait() != 0:
            raise urllib.error.URLError("the transfer was cut short")
        return data

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *_rest: object) -> None:
        self._proc.kill()  # the body may be a 2 GB file of which only the start was read
        for stream in (self._proc.stdout, self._proc.stderr):
            if stream is not None:
                stream.close()
        self._proc.wait()


def _head_block(stream: IO[bytes]) -> tuple[int, email.message.Message] | None:
    """The status and headers of the response that the stream's next header block holds
    (curl's `-i` prints one per redirect), or None at its end."""
    lines: list[bytes] = []
    size = 0
    while line := stream.readline(HEADER_MAX + 1):
        size += len(line)
        if size > HEADER_MAX:
            raise urllib.error.URLError("the response's headers are too long")
        if line in (b"\r\n", b"\n"):
            break
        lines.append(line)
    if not lines:
        return None
    found = _STATUS.match(lines[0])
    if found is None:
        raise urllib.error.URLError(f"not an HTTP response: {lines[0][:60]!r}")
    headers = email.parser.BytesParser().parsebytes(
        b"".join(lines[1:]), headersonly=True
    )
    return int(found.group(1)), headers


def urlopen(request: urllib.request.Request, timeout: float) -> Response:
    """The response to `request` (its method, URL and headers), redirects followed over
    HTTPS only. `HTTPError` for a status of 400 or more, `URLError` for a transfer that
    failed (a certificate that does not verify included): the same as `urllib`'s."""
    command = [*CURL, "--max-time", str(int(timeout))]
    if request.get_method() == "HEAD":
        command.append("-I")
    for name, value in request.header_items():
        command += ["-H", f"{name}: {value}"]
    command.append(request.full_url)
    try:
        proc = subprocess.Popen(
            command,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
    except FileNotFoundError:
        host = urllib.parse.urlsplit(request.full_url).hostname
        raise urllib.error.URLError(
            f"curl is not installed (needed for {host})"
        ) from None
    assert proc.stdout is not None and proc.stderr is not None
    block = _head_block(proc.stdout)
    # A 1xx block is followed by the real one; a 3xx block only when curl follows it, which
    # it does for a Location. Any other 3xx is the response.
    while block is not None and (
        block[0] // 100 == 1 or (block[0] // 100 == 3 and "location" in block[1])
    ):
        block = _head_block(proc.stdout)
    if block is None:
        err = proc.stderr.read().decode(errors="replace").strip()
        proc.wait()
        host = urllib.parse.urlsplit(request.full_url).hostname
        why = err.splitlines()[-1] if err else f"curl exit {proc.returncode}"
        raise urllib.error.URLError(f"{host}: {why}")
    status, headers = block
    if status >= 400:
        proc.kill()
        proc.wait()
        raise urllib.error.HTTPError(request.full_url, status, "", headers, None)  # pyright: ignore[reportArgumentType]
    return Response(proc, status, headers)
