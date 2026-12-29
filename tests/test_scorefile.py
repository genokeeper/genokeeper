"""What pgsc_calc refuses in a scoring file (`genokeeper.prs.scorefile`), on invented rows."""

import gzip
from pathlib import Path

import pytest

from genokeeper.prs import scorefile

HEADER = {
    "format_version": "2.0",
    "pgs_id": "PGS999999",
    "trait_reported": "invented",
    "genome_build": "GRCh37",
    "HmPOS_build": "GRCh38",
    "HmPOS_date": "2022-07-29",
    "HmPOS_match_chr": '{"True": null, "False": null}',
}
ROW = {
    "rsID": "rs1",
    "chr_name": "1",
    "chr_position": "100",
    "effect_allele": "A",
    "other_allele": "G",
    "effect_weight": "-0.5",
    "hm_source": "ENSEMBL",
    "hm_rsID": "rs1",
    "hm_chr": "1",
    "hm_pos": "200",
    "hm_inferOtherAllele": "",
}


def _file(tmp_path: Path, header: dict[str, str], *rows: dict[str, str]) -> Path:
    path = tmp_path / "PGS999999_hmPOS_GRCh38.txt.gz"
    lines = ["###PGS CATALOG SCORING FILE", *(f"#{k}={v}" for k, v in header.items())]
    lines += ["\t".join(rows[0]), *("\t".join(r.values()) for r in rows)]
    path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
    return path


@pytest.mark.parametrize(
    "row",
    [
        {},
        {"rsID": "", "hm_rsID": ""},  # a position without an rsID
        {"chr_name": "", "chr_position": ""},  # an rsID without a position
        {"hm_chr": "", "hm_pos": ""},  # not placed on GRCh38: read, never matched
        {"other_allele": "C/G"},
        {"effect_allele": "P", "is_haplotype": "True", "chr_position": "", "rsID": ""},
        {"variant_type": "HLA_allele", "is_haplotype": "True", "effect_allele": "P"},
        {"rsID": "", "chr_position": "", "hm_source": "Unknown"},
        {"allelefrequency_effect": "", "OR": "", "allelefrequency_effect_EUR": "0.2"},
    ],
)
def test_a_file_the_program_reads_has_no_fault(
    tmp_path: Path, row: dict[str, str]
) -> None:
    assert scorefile.fault(_file(tmp_path, HEADER, ROW | row)) is None


@pytest.mark.parametrize(
    ("header", "said"),
    [
        ({"HmPOS_build": "GRCh37"}, "harmonised to 'GRCh37', not GRCh38"),
        ({"HmPOS_date": ""}, "no HmPOS_date"),
        ({"genome_build": "b37"}, "genome_build 'b37'"),
        (
            {"trait_reported": "a = b"},
            "a second '=' in the header line of trait_reported",
        ),
        ({"pgs_id": "PGS000001"}, "pgs_id 'PGS000001' in the file of PGS999999"),
        ({"genome_build": None}, "no genome_build in the header"),
    ],
)
def test_a_header_the_program_refuses(
    tmp_path: Path, header: dict[str, str | None], said: str
) -> None:
    kept = {k: v for k, v in (HEADER | header).items() if v is not None}
    found = scorefile.fault(_file(tmp_path, kept, ROW))
    assert found is not None and found.startswith(said)


@pytest.mark.parametrize(
    ("row", "said"),
    [
        ({"weight_note": "x"}, "row 2: unknown column weight_note"),
        ({"effect_weight": ""}, "row 2: effect_weight ''"),
        ({"effect_weight": "0,5"}, "row 2: effect_weight '0,5'"),
        # The program reads these two, and the score's sum is then no number.
        ({"effect_weight": "nan"}, "row 2: effect_weight 'nan'"),
        ({"effect_weight": "-inf"}, "row 2: effect_weight '-inf'"),
        ({"chr_position": "0"}, "row 2: chr_position '0'"),
        ({"hm_pos": "1e5"}, "row 2: hm_pos '1e5'"),
        ({"OR": "NR"}, "row 2: OR 'NR'"),
        ({"allelefrequency_effect_EUR": ""}, "row 2: allelefrequency_effect_EUR ''"),
        ({"is_dominant": ""}, "row 2: is_dominant ''"),
        ({"is_dominant": "True", "is_recessive": "True"}, "row 2: dominant and rec"),
        ({"rsID": "", "chr_position": ""}, "row 2: no position and no rsID"),
        ({"rsID": ".", "chr_name": ""}, "row 2: no position and no rsID"),
        ({"variant_type": "HLA_allele", "is_haplotype": "True"}, "row 2: variant_type"),
        ({"variant_type": "odd", "effect_allele": "P"}, "row 2: variant_type"),
    ],
)
def test_a_row_the_program_refuses(
    tmp_path: Path, row: dict[str, str], said: str
) -> None:
    """The second row holds the fault: every row is read, not the first alone."""
    good = ROW | dict.fromkeys(set(row) - set(ROW), "")
    good |= {k: "False" for k in row if k in ("is_dominant", "is_recessive")}
    good |= {k: "0.2" for k in row if k.startswith("allelefrequency_effect_")}
    found = scorefile.fault(_file(tmp_path, HEADER, good, good | row))
    if "weight_note" in row:  # a column is one for every row
        said = said.replace("row 2: ", "")
    assert found is not None and found.startswith(said)


def test_a_short_row_and_an_empty_file(tmp_path: Path) -> None:
    path = _file(tmp_path, HEADER, ROW)
    text = gzip.decompress(path.read_bytes()).decode()
    path.write_bytes(gzip.compress((text + "rs2\t1\n").encode()))
    assert scorefile.fault(path) == "row 2: 2 fields for 11 columns"
    path.write_bytes(gzip.compress(text.split("\nrs1\t")[0].encode()))
    assert scorefile.fault(path) == "no variants"
    path.write_bytes(b"<html>")
    found = scorefile.fault(path)
    assert found is not None and found.startswith("not read:")


def test_a_file_without_weights_is_refused(tmp_path: Path) -> None:
    row = {k: v for k, v in ROW.items() if k != "effect_weight"}
    assert scorefile.fault(_file(tmp_path, HEADER, row)) == "no column effect_weight"


def test_a_cut_and_a_damaged_file_are_faults_and_no_crash(tmp_path: Path) -> None:
    """The plainest broken files: a transfer that stopped, and a byte changed on the disk."""
    path = _file(tmp_path, HEADER, *[ROW | {"rsID": f"rs{n}"} for n in range(999)])
    whole = path.read_bytes()
    path.write_bytes(whole[: len(whole) // 2])
    assert (scorefile.fault(path) or "").startswith("not read: Compressed file ended")
    path.write_bytes(whole[:200] + b"\xff" * 50 + whole[250:])
    assert (scorefile.fault(path) or "").startswith("not read: ")


def test_the_command_names_each_faulty_file(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = _file(tmp_path, HEADER, ROW)
    assert scorefile.main([str(path)]) == 0
    path = _file(tmp_path, HEADER, ROW | {"effect_weight": "x"})
    assert scorefile.main([str(path)]) == 1
    assert capsys.readouterr().out == f"{path.name}: row 1: effect_weight 'x'\n"
