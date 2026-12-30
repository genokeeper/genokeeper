"""The ready-made calibration tables, one archive a sequencer: `scripts/bootstrap.sh` checks it
against the sha256 in `resources/tables/release.pin`, which whoever replaces the release's file
cannot move, and `install` unpacks it. `build` prepares an archive and publishes nothing.

    python -m genokeeper.calibrate.pack install LAB SEQUENCER ARCHIVE
    python -m genokeeper.calibrate.pack build LAB SEQUENCER ARCHIVE     # prints its sha256
"""

import io
import json
import shutil
import sys
import tarfile
import tempfile
from dataclasses import asdict, replace
from importlib import resources
from pathlib import Path

from genokeeper import calibrate
from genokeeper.align import DNBSEQ
from genokeeper.calibrate import BENCH_BED, stage3, tables
from genokeeper.calibrate.records import ALIGNED, RECORDED, library_dir, read_record
from genokeeper.checksum import sha256_file
from genokeeper.typing_files import typing_files

NOTICE = "ready-tables-NOTICE.txt"
NOT_SHIPPED = "not shipped"  # bootstrap.sh's `aligned` looks for it in a record
SHIPPED = tuple(name for name in tables.TABLES if name not in tables.SHARED)


def _records(lab: Path) -> list[Path]:
    return [library_dir(lab, key) / ALIGNED for key in RECORDED]


def _contents(lab: Path) -> list[Path]:
    """What a pack holds: the tables' folders, the libraries' records and the notice; in
    DNBSEQ's alone, what serves both sequencers: two benchmark BEDs and the ancestry file."""
    found = [tables.folder(lab, name) for name in SHIPPED] + _records(lab)
    found.append(calibrate.calibration_dir(lab) / NOTICE)
    if calibrate.platform == DNBSEQ:
        found.append(calibrate.layout(lab)["truth"] / BENCH_BED)
        found += [stage3.hg002_truth(lab)[1], typing_files(lab).reference_p()]
    return found


def _sums(lab: Path, path: Path) -> dict[str, str]:
    """Each file of `path` (a folder or a file) but hidden ones, by its path in `lab`."""
    files = path.rglob("*") if path.is_dir() else [path]
    return {
        p.relative_to(lab).as_posix(): sha256_file(p)
        for p in sorted(files)
        if p.is_file() and p.name[0] != "."
    }


def install(lab: Path, archive: Path) -> None:
    """Unpack `archive` into `lab` over what an earlier pack wrote and nothing else: a table or
    record that is not byte for byte a pack's is the user's, and stays."""
    old = tables.ready_files(lab)
    placed: dict[str, str] = {}
    with tempfile.TemporaryDirectory(dir=lab / "calibration", prefix=".ready-") as tmp:
        new = Path(tmp)
        with tarfile.open(archive) as tar:
            tar.extractall(new, filter="data")
        sources = {path: new / path.relative_to(lab) for path in _contents(lab)}
        ours = old.items() | _sums(new, new).items()
        kept = {path for path in sources if not _sums(lab, path).items() <= ours}
        slice3f = tables.folder(lab, "slice3f")
        if kept & {*_records(lab)}:  # these two name the alignments by their keys
            kept |= {*_records(lab), tables.folder(lab, "foundation"), slice3f}
        # The ancestry file is the bootstrap's, and in that table's versions: they go together.
        reference = typing_files(lab).reference_p()
        kept.discard(reference)
        if slice3f in kept and reference.is_file():
            kept.add(reference)
        for path, source in sources.items():
            if path in kept or not source.exists():
                continue
            placed |= _sums(new, source)
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.rmtree(path) if path.is_dir() else path.unlink(missing_ok=True)
            shutil.move(source, path)
    tables.ready_list(lab).write_text(
        json.dumps({"archive": sha256_file(archive), "files": placed}, indent=1)
    )
    print(f"ready-made {calibrate.platform} tables -> {calibrate.calibration_dir(lab)}")
    if left := [name for name in SHIPPED if tables.folder(lab, name) in kept]:
        print(f"left out, for tables or alignments of your own: {', '.join(left)}")


def _write_bare(lab: Path, new: Path) -> None:
    """In `new`: records without this machine's paths, stage 3 without HG002's haplogroup."""
    for key, path in zip(RECORDED, _records(new), strict=True):
        record = read_record(lab, key)
        assert record is not None
        # A table's versions read the call step's key from the gVCF's folder.
        called = record.gvcf and Path(record.gvcf).parent.name
        gvcf = called and f"{NOT_SHIPPED}/{called}/sample.g.vcf.gz"
        bare = replace(record, cram=NOT_SHIPPED, gvcf=gvcf, replaced=None)
        path.write_text(json.dumps(asdict(bare)))
    folder = tables.folder(new, "stage3")
    table = stage3.read_table(folder)
    for library, measured in table.measured.items():
        if library != stage3.RULES:
            measured["yleaf"]["haplogroup"] = NOT_SHIPPED
    stage3.write_table(folder, table)
    (folder / tables.REPORT).write_text(stage3.report(table) + "\n")


def build(lab: Path, archive: Path) -> None:
    """Write the pack of `lab`'s tables; `ValueError` for a table not made on Linux x86_64 or a
    file that names a folder of this machine."""
    for name in SHIPPED:
        versions = tables.folder(lab, name) / tables.VERSIONS
        if tables.MACHINE not in json.loads(versions.read_text()):
            raise ValueError(f"{name} was not measured on Linux x86_64")
    with tempfile.TemporaryDirectory() as tmp:
        new = Path(tmp)
        notice = resources.files("genokeeper") / "resources" / "tables" / NOTICE
        for path in _contents(lab):
            target = new / path.relative_to(lab)
            target.parent.mkdir(parents=True, exist_ok=True)
            if path.is_dir():
                shutil.copytree(path, target)
            else:
                target.write_bytes(
                    (notice if path.name == NOTICE else path).read_bytes()
                )
        _write_bare(lab, new)
        with tarfile.open(archive, "w:gz") as tar:
            for name in _sums(new, new):
                data = (new / name).read_bytes()
                if str(lab).encode() in data or str(Path.home()).encode() in data:
                    raise ValueError(f"{name} names a folder of this machine")
                info = tarfile.TarInfo(name)  # and no user's name
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
    print(sha256_file(archive))


if __name__ == "__main__":
    command, lab, sequencer, archive = sys.argv[1:]
    with calibrate.using(sequencer):
        {"install": install, "build": build}[command](Path(lab), Path(archive))
