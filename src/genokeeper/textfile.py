"""Text files a tool wrote, plain or gzipped."""

import gzip
import zlib
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO, cast

# What a gzip stream cut short or corrupted raises while it is read: three classes that
# share no base but `Exception`.
DAMAGED = (EOFError, zlib.error, gzip.BadGzipFile)


@contextmanager
def open_text(path: Path) -> Iterator[TextIO]:
    """`path` open as text (gzip when it ends in `.gz`); `ValueError` naming it when the
    gzip stream is damaged where it is read."""
    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt") as handle:
            yield cast(TextIO, handle)
    except DAMAGED as e:
        raise ValueError(f"{path.name}: a damaged or incomplete gzip file") from e
