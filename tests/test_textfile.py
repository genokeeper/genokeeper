"""Text files a tool wrote, plain or gzipped."""

import gzip
from collections.abc import Callable
from pathlib import Path

import pytest

from genokeeper.deletions.callers import vcf_records
from genokeeper.smn import paralog_rows
from genokeeper.textfile import open_text

WHOLE = gzip.compress(b"chr15\t1\t2\n" * 5000)


@pytest.mark.parametrize(
    "damaged",
    [
        b"no gzip",
        WHOLE[: len(WHOLE) // 2],
        WHOLE[:10] + b"\xff" + WHOLE[11:],
        WHOLE[:-6] + b"\xff" + WHOLE[-5:],
    ],
    ids=["not gzip", "cut short", "a damaged block", "another checksum"],
)
def test_a_damaged_gzip_is_a_value_error_naming_the_file(
    tmp_path: Path, damaged: bytes
) -> None:
    path = tmp_path / "calls.vcf.gz"
    path.write_bytes(damaged)
    with pytest.raises(ValueError, match="calls.vcf.gz"), open_text(path) as handle:
        handle.read()


def test_a_whole_file_reads_plain_or_gzipped(tmp_path: Path) -> None:
    for name, data in (("a.gz", WHOLE), ("a.tsv", b"chr15\t1\t2\n" * 5000)):
        (tmp_path / name).write_bytes(data)
        with open_text(tmp_path / name) as handle:
            assert sum(1 for _ in handle) == 5000


@pytest.mark.parametrize("read", [paralog_rows, lambda path: list(vcf_records(path))])
def test_the_readers_of_gzipped_tables_name_a_cut_one(
    tmp_path: Path, read: Callable[[Path], object]
) -> None:
    path = tmp_path / "calls.vcf.gz"
    path.write_bytes(gzip.compress(b"#" * 50_000)[:-20])
    with pytest.raises(ValueError, match="calls.vcf.gz"):
        read(path)
