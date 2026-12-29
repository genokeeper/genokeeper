"""Each environment variable is read under its name; one set under its name before the rename
from genomelab is named and not read (`genokeeper.env`)."""

import pytest

from genokeeper.env import getenv, say_old


def test_the_old_name_is_said_once_and_not_read(
    capsys: pytest.CaptureFixture[str],
) -> None:
    say_old.cache_clear()
    assert getenv("X", {"GENOKEEPER_X": "new", "GENOMELAB_X": "old"}) == "new"
    assert getenv("X", {"GENOKEEPER_X": "", "GENOMELAB_X": ""}) is None
    assert getenv("X", {}) is None
    assert capsys.readouterr().err == ""
    for _ in range(2):
        assert getenv("X", {"GENOMELAB_X": "old"}) is None
    assert capsys.readouterr().err == (
        "genokeeper: GENOMELAB_X is no longer read: set GENOKEEPER_X instead\n"
    )
