"""The one place the project opens an HTTPS URL from Python.

Python's `ssl` reads a file of root certificates (macOS: `/private/etc/ssl/cert.pem`, a file of
macOS itself, which on the Mac measured lacks two newer roots) and refuses a server whose chain ends at a
root that file lacks: UCSC's and ClinGen's hosts, measured 2026-12-23 (BR-081). The operating
system's own trust store has the root. `truststore` hands the decision to it (Security.framework
on macOS, SChannel on Windows, OpenSSL's default paths on Linux). Verification stays on and no
download falls back to an unverified one.
"""

import functools
import http.client
import ssl
import urllib.request
from typing import cast

import truststore


@functools.cache
def _context() -> ssl.SSLContext:
    return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)


def urlopen(
    request: urllib.request.Request | str, timeout: float
) -> http.client.HTTPResponse:
    """`urllib.request.urlopen`, verifying certificates against the system's trust store."""
    return cast(
        http.client.HTTPResponse,
        urllib.request.urlopen(request, timeout=timeout, context=_context()),
    )
