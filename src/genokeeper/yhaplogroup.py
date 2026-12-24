"""The Y haplogroup from Yleaf (slice 3a).

Yleaf runs offline in its image (`containers.IMAGES["yleaf"]`, built from docker/, with its
tree and position files) behind the core gate as `dna:yleaf`, on the CRAM, its index and the
FASTA (with its `.fai`) mounted read-only and one output directory mounted read-write.
`--ref-fasta` keeps it from fetching a reference (it has no network) and `--no-update-check`
from checking for new data.
"""

import csv
import re
from dataclasses import dataclass
from pathlib import Path

from genokeeper.containers import run_container

YLEAF_VERSION = "4.1.6"
LABEL = "dna:yleaf"
PREDICTION = "hg_prediction.hg"
FOLDER = "yleaf"
_COLUMNS = {"Hg", "Hg_marker", "QC-score", "Valid_markers"}


@dataclass(frozen=True)
class YHaplogroup:
    """Yleaf's haplogroup, its defining marker, its QC score (the share of the path's markers
    in a consistent state) and the markers it read."""

    name: str
    marker: str
    qc_score: float
    valid_markers: int


def run_yleaf(cram: Path, fasta: Path, out_dir: Path, *, threads: int) -> Path:
    """Yleaf on `cram` (GRCh38) into `out_dir/yleaf`, which must not exist yet: Yleaf asks
    on stdin before reusing an output folder, and the container has none. Returns its
    prediction `out_dir/yleaf/hg_prediction.hg`; the sample's markers are in
    `out_dir/yleaf/<sample>/<sample>.out`. `RuntimeError` when Yleaf did not finish the
    sample: it logs whatever stopped it, predicts from what is there and exits 0. From a
    markers file cut short it predicts a wrong haplogroup with a QC score of 1, so the one
    sign that it finished is `<sample>.info`, which it writes last."""
    folder = out_dir / FOLDER
    if folder.exists():
        raise FileExistsError(f"{folder}: Yleaf needs a new output folder")
    run_container(
        "yleaf",
        [
            "Yleaf", "-cram", f"/cram/{cram.name}", "-cr", f"/ref/{fasta.name}",
            "--ref-fasta", f"/ref/{fasta.name}", "-rg", "hg38", "-o", f"/out/{FOLDER}",
            "-t", str(threads), "--no-update-check",
        ],
        mounts=[
            (cram.parent, "/cram", True),
            (fasta.parent, "/ref", True),
            (out_dir, "/out", False),
        ],
        label=LABEL,
    )  # fmt: skip
    if not (folder / cram.stem / f"{cram.stem}.info").is_file():
        raise RuntimeError(f"Yleaf did not finish {cram.name}{_stopped(folder)}")
    return folder / PREDICTION


def _stopped(folder: Path) -> str:
    """What stopped Yleaf, by its log in `folder`: the command that failed, with the first
    and last lines of what it said (the first is often a warning), else why it skipped the
    sample; empty when the log says neither."""
    log = folder / "run.log"
    text = log.read_text(errors="replace") if log.is_file() else ""
    records = re.split(r"^(?=(?:DEBUG|INFO|WARNING|ERROR) )", text, flags=re.MULTILINE)
    said = [x for x in records if x.startswith("ERROR ")]
    said = said or [x for x in records if " - Skipping " in x]
    if not said:
        return ""
    lines = [x for x in said[0].splitlines() if x.strip(" '")]
    last = f" ... {lines[-1]}" if len(lines) > 1 else ""
    return f": {lines[0].partition(' - ')[2]}{last}"


def read_yleaf(path: Path) -> YHaplogroup | None:
    """The one sample's haplogroup in Yleaf's prediction at `path`; None when it is `NA`.
    `ValueError` unless the table is whole: Yleaf ends every line, and writes one row for
    each sample it finished, also when it predicts nothing."""
    table = [line.split("\t") for line in path.read_text("utf-8").split("\n")]
    whole = len(table) == 3 and table[2] == [""] and len(table[0]) == len(table[1])
    if not whole or not _COLUMNS <= set(table[0]):
        raise ValueError(f"{path.name}: not one sample's whole table from Yleaf")
    row = dict(zip(table[0], table[1], strict=True))
    if row["Hg"] in ("", "NA"):
        return None
    return YHaplogroup(
        row["Hg"], row["Hg_marker"], float(row["QC-score"]), int(row["Valid_markers"])
    )


def derived_markers(out_file: Path) -> set[str]:
    """The markers a sample's Yleaf `.out` file calls derived (`state` is `D`)."""
    with out_file.open(newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        return {row["marker_name"] for row in rows if row["state"] == "D"}
