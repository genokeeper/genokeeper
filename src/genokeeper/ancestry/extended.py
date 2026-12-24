"""The second ("extended") reference, under `<lab>/ancestry-fine-extended/`: the fine panel
at the sites it shares with GSE23636 (`ancestry.gse23636`), pruned among those, with part of
that cohort added to the one group `GROUP`; the rest of the cohort is held out in `test.bed`.
"""

import hashlib
import json
import shutil
import tempfile
from collections.abc import Sequence
from pathlib import Path

from genokeeper.ancestry import build_fine, closest, gse23636, panel_fine
from genokeeper.checksum import sha256_file

GROUP = "Jew_Ashkenazi.HO"
FOLDER = "ancestry-fine-extended"
MANIFEST = "manifest.json"
SPLIT = "split.json"  # the ids of both parts; never read into a report

_BYTES = tuple(tuple((b >> (2 * k)) & 3 for k in range(4)) for b in range(256))
_MAGIC = b"\x6c\x1b\x01"


def reference_dir(lab: Path) -> Path:
    return lab / FOLDER


def read_test(ref: Path) -> Path:
    """The bed of the cohort's held-out part, at the reference's sites."""
    return ref / "test.bed"


def _ids(bim: Path) -> list[str]:
    return [line.split()[1] for line in bim.read_text().splitlines()]


def _rows(bed: Path, n_people: int, n_sites: int) -> list[bytes]:
    data = bed.read_bytes()
    width = (n_people + 3) // 4
    if data[:3] != _MAGIC or len(data) != 3 + width * n_sites:
        raise ValueError(f"{bed}: not a SNP-major bed of {n_people} x {n_sites}")
    return [data[3 + v * width : 3 + (v + 1) * width] for v in range(n_sites)]


def merge_beds(
    ref_bed: Path,
    cohort_bed: Path,
    wanted: Sequence[str],
    out_bed: Path,
    *,
    panel: bool = True,
) -> list[tuple[str, str]]:
    """`out_bed`: the people of `ref_bed` (none with `panel` false), then those people of
    `cohort_bed` whose id is in `wanted` (in the cohort's order), at the reference's sites
    (the cohort's are matched by id); the fam rows (group, id), the
    cohort's under `GROUP`."""
    ref_fam = panel_fine.read_fam(ref_bed.with_suffix(".fam"))
    cohort_fam = panel_fine.read_fam(cohort_bed.with_suffix(".fam"))
    sites = _ids(ref_bed.with_suffix(".bim"))
    cohort_sites = _ids(cohort_bed.with_suffix(".bim"))
    at = {v: i for i, v in enumerate(cohort_sites)}
    chosen = set(wanted)
    take = [k for k, (_, iid) in enumerate(cohort_fam) if iid in chosen]
    ref_rows = _rows(ref_bed, len(ref_fam), len(sites))
    cohort_rows = _rows(cohort_bed, len(cohort_fam), len(sites))
    kept = ref_fam if panel else []
    rows = [*kept, *((GROUP, cohort_fam[k][1]) for k in take)]
    pad = [1] * (-len(rows) % 4)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with out_bed.open("wb") as handle:
        handle.write(_MAGIC)
        for v, site in enumerate(sites):
            theirs = [c for byte in cohort_rows[at[site]] for c in _BYTES[byte]]
            codes = [c for byte in ref_rows[v] for c in _BYTES[byte]][: len(kept)]
            codes += [theirs[k] for k in take] + pad
            handle.write(
                bytes(
                    a | b << 2 | c << 4 | d << 6
                    for a, b, c, d in zip(
                        codes[0::4], codes[1::4], codes[2::4], codes[3::4], strict=True
                    )
                )
            )
    out_bed.with_suffix(".bim").write_text(ref_bed.with_suffix(".bim").read_text())
    out_bed.with_suffix(".fam").write_text(
        "".join(f"{g}\t{i}\t0\t0\t0\t-9\n" for g, i in rows)
    )
    return rows


def _assert_held_out(ref: Path) -> None:
    """`ValueError` when the reference's fam holds a person of `SPLIT`'s test part."""
    test = set(json.loads((ref / SPLIT).read_text())["test"])
    leaked = [i for _, i in panel_fine.read_fam(ref / "pruned.fam") if i in test]
    if leaked:
        raise ValueError(
            f"the second reference holds {len(leaked)} people of the held-out part"
        )


def build(lab: Path, *, opener: panel_fine.Opener = panel_fine.open_url) -> Path:
    """Build the second reference beside the finished main one; the path of its manifest,
    written last. Any failure removes the folder whole."""
    out = reference_dir(lab)
    (out / MANIFEST).unlink(missing_ok=True)
    try:
        return _build(lab, out, opener)
    except BaseException:
        shutil.rmtree(out.resolve(), ignore_errors=True)
        raise


def _build(lab: Path, out: Path, opener: panel_fine.Opener) -> Path:
    main_manifest = sha256_file(build_fine.reference_dir(lab) / build_fine.MANIFEST)
    source = gse23636.fetch_cohort(out / "source", opener=opener)
    with tempfile.TemporaryDirectory(dir=out, prefix=".build-") as tmp:
        work = Path(tmp)
        counts = gse23636.shared_sites(lab, source, work)
        panel = work / "panel"
        build_fine.build_fine_panel(
            lab, opener=opener, only_sites=work / "shared_sites.txt", out=panel
        )
        cohort = gse23636.write_cohort(panel, work)
        people = [i for _, i in panel_fine.read_fam(cohort.with_suffix(".fam"))]
        parts = gse23636.split(people)
        if parts is None:
            raise ValueError(f"a cohort of {len(people)} people is too small to split")
        reference, test = parts
        merge_beds(panel / "pruned.bed", cohort, reference, out / "pruned.bed")
        merge_beds(panel / "pruned.bed", cohort, test, read_test(out), panel=False)
    (out / SPLIT).write_text(json.dumps({"reference": reference, "test": test}))
    _assert_held_out(out)
    closest.write_reference(out)
    data = {
        "cohort": {pin.name: pin.sha256 for pin in gse23636.PINS},
        "sites": len(_ids(out / "pruned.bim")),
        **counts,
        "reference_part": len(reference),
        "test_part": len(test),
        "split_seed": gse23636.SPLIT_SEED,
        "ids_digest": hashlib.sha256("\n".join(sorted(people)).encode()).hexdigest(),
        "main_manifest": main_manifest,
    }
    return panel_fine.write_manifest(out / MANIFEST, data)
