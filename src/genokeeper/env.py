"""The environment variables the analyser reads, `GENOKEEPER_<name>`. The name each had before
the project was renamed from genomelab, `GENOMELAB_<name>`, is not read: a line says so, and
`config.load_paths` stops on a lab named that way, as the default one would be read or filled instead."""

import os
import sys
from collections.abc import Mapping
from functools import cache

PREFIX = "GENOKEEPER_"
OLD_PREFIX = "GENOMELAB_"


def getenv(name: str, environ: Mapping[str, str] = os.environ) -> str | None:
    """`$GENOKEEPER_<name>`, else None; an empty value counts as unset."""
    if only_old(name, environ):
        say_old(name)
    return environ.get(PREFIX + name) or None


def only_old(name: str, environ: Mapping[str, str] = os.environ) -> bool:
    """Whether the variable is set under its old name alone."""
    return not environ.get(PREFIX + name) and bool(environ.get(OLD_PREFIX + name))


@cache
def say_old(name: str) -> None:
    """Name the new variable on stderr, once per process."""
    print(
        f"genokeeper: {OLD_PREFIX}{name} is no longer read: set {PREFIX}{name} instead",
        file=sys.stderr,
    )
