"""What pgsc_calc refuses in a scoring file (`fault`), read without running it.

pgsc_calc's first step reads every scoring file of a batch and stops at the first thing it
cannot read, so one bad file leaves every score of its layer unassessed. The rules are those
of `pgscatalog.core`'s `CatalogScoreVariant` and `ScoreHeader` in the pygscatalog image
`containers.IMAGES` pins, read 2026-12-29: read them again with another image. A file that
passes can still hold variants that are never matched. One rule is ours: a weight that is not
finite is refused, because the program reads it and the score's sum is then no number.

`python -m genokeeper.prs.scorefile FILE...` prints each file's fault (scripts/bootstrap.sh
runs it on what it downloaded); a run leaves a file with a fault out of its batch
(`pipeline.readable_scores`).
"""

import csv
import gzip
import math
import sys
import zlib
from collections.abc import Callable, Mapping, Sequence
from datetime import date
from pathlib import Path

_BUILDS = {"GRCh37", "hg19", "GRCh38", "hg38", "NCBI36", "hg18", "NCBI35", "hg17"}
_TEXT = {
    *("rsID", "rsid", "chr_name", "effect_allele", "other_allele", "locus_name"),
    *("imputation_method", "variant_description", "inclusion_criteria"),
    *("hm_source", "hm_rsID", "hm_chr", "hm_inferOtherAllele", "variant_type"),
}
_VARIANT_TYPES = {"APOE_allele", "CYP_allele", "HLA_allele", "HLA_AA", "HLA_serotype"}
_FREQUENCY = "allelefrequency_effect"


def _flag(text: str) -> bool:
    if text.lower() not in ("true", "false", "1", "0"):
        raise ValueError(text)
    return text.lower() in ("true", "1")


def _at_least(least: int) -> Callable[[str], None]:
    def check(text: str) -> None:
        if int(text) < least:
            raise ValueError(text)

    return check


def _finite(text: str) -> None:
    if not math.isfinite(float(text)):
        raise ValueError(text)


def _frequency(text: str) -> None:
    if not float(text) >= 0:
        raise ValueError(text)


# Each column the program parses, and whether it takes a blank there.
_PARSED: dict[str, tuple[Callable[[str], object], bool]] = {
    "effect_weight": (_finite, False),
    **dict.fromkeys(("OR", "HR"), (float, True)),
    _FREQUENCY: (_frequency, True),
    "chr_position": (_at_least(1), True),
    "hm_pos": (_at_least(0), True),
    **dict.fromkeys(("is_haplotype", "is_diplotype"), (_flag, True)),
    **dict.fromkeys(("hm_match_chr", "hm_match_pos"), (_flag, True)),
    **dict.fromkeys(("is_interaction", "is_dominant", "is_recessive"), (_flag, False)),
}


def _header_fault(lines: Sequence[str], pgs_id: str) -> str | None:
    header: dict[str, str] = {}
    for line in lines:
        if not line.startswith("##") and "=" in line:
            key, _, value = line[1:].strip().partition("=")
            if "=" in value:
                return f"a second '=' in the header line of {key}"
            header[key] = value
    for key in ("pgs_id", "trait_reported", "genome_build", "HmPOS_build"):
        if key not in header:
            return f"no {key} in the header"
    if header["pgs_id"] != pgs_id:
        return f"pgs_id {header['pgs_id']!r} in the file of {pgs_id}"
    if header["genome_build"] not in (*_BUILDS, "NR", ""):
        return f"genome_build {header['genome_build']!r}"
    if header["HmPOS_build"] not in ("GRCh38", "hg38"):
        return f"harmonised to {header['HmPOS_build']!r}, not GRCh38"
    try:
        date.fromisoformat(header.get("HmPOS_date", ""))
    except ValueError:
        return "no HmPOS_date"
    return None


def _row_fault(row: Mapping[str, str]) -> str | None:
    """What no single column shows."""

    def true(column: str) -> bool:
        return bool(row.get(column)) and _flag(row[column])

    if true("is_dominant") and true("is_recessive"):
        return "dominant and recessive"
    letters = set(row["effect_allele"]) <= set("ACGT")
    kind = row.get("variant_type")
    if kind and (
        kind not in _VARIANT_TYPES
        or letters
        or not (row.get("is_haplotype") or row.get("is_diplotype"))
    ):
        return f"variant_type {kind!r} for the effect allele {row['effect_allele']!r}"
    rsid = (row.get("rsID") or row.get("rsid") or "").strip()
    chrom, pos = row.get("chr_name"), row.get("chr_position")
    placed = (chrom and pos) or (rsid not in ("", ".") and not pos)
    complex_ = not letters or any(
        true(c) for c in ("is_haplotype", "is_diplotype", "is_interaction")
    )
    if not placed and not complex_ and row.get("hm_source") != "Unknown":
        return "no position and no rsID"
    return None


def fault(path: Path) -> str | None:
    """The first thing in the harmonised scoring file `path` (`<PGS ID>_hmPOS_GRCh38.txt.gz`)
    that would stop pgsc_calc, None when nothing would."""
    comments: list[str] = []
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for first in handle:
                if not first.startswith("#"):
                    break
                comments.append(first)
            else:
                return "no variants"
            found = _header_fault(comments, path.name[:9])
            if found:
                return found
            columns = first.rstrip("\n").split("\t")
            for column in columns:
                if (
                    column not in _TEXT
                    and column not in _PARSED
                    and not column.startswith(f"{_FREQUENCY}_")
                ):
                    return f"unknown column {column}"
            for column in ("effect_allele", "effect_weight"):
                if column not in columns:
                    return f"no column {column}"
            parsed = [
                (i, c, *_PARSED.get(c, (float, False)))
                for i, c in enumerate(columns)
                if c not in _TEXT
            ]
            number = 0
            rows = (line for line in handle if not line.startswith("#"))
            for number, fields in enumerate(csv.reader(rows, delimiter="\t"), 1):
                if len(fields) != len(columns):
                    return (
                        f"row {number}: {len(fields)} fields for {len(columns)} columns"
                    )
                for i, column, parse, blank in parsed:
                    text = fields[i]
                    if blank and not text.strip():
                        continue
                    try:
                        parse(text)
                    except ValueError:
                        return f"row {number}: {column} {text!r}"
                found = _row_fault(dict(zip(columns, fields, strict=True)))
                if found:
                    return f"row {number}: {found}"
            return None if number else "no variants"
    except (OSError, EOFError, zlib.error, UnicodeDecodeError, csv.Error) as e:
        return f"not read: {e}"


def main(argv: Sequence[str] | None = None) -> int:
    """Print the fault of each scoring file named; 1 when there is one."""
    faults = [
        f"{path.name}: {found}"
        for path in map(Path, sys.argv[1:] if argv is None else argv)
        if (found := fault(path))
    ]
    print("".join(f"{line}\n" for line in faults), end="")
    return 1 if faults else 0


if __name__ == "__main__":
    sys.exit(main())
