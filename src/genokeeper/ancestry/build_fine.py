"""`genokeeper build-fine-panel`: the fine reference under `<lab>/ancestry-fine/`
(`ancestry.panel_fine`'s steps in order, then `ancestry.trio`'s check). Behind the core
gate as `dna:ancestry`; the one network step is the download, which the user's command
starts.

The trio check needs the GIAB benchmark sets of HG002, HG003 and HG004 under
`<lab>/giab/`, which a default bootstrap does not fetch. With them the build runs the
check. Without them it builds only when the kept individuals are exactly the list the
check passed on (`CHECKED_KEPT`, a checksum of their ids): the package is pinned, so that
list is a constant, and a changed selection refuses in one line, before any plink2 run.
"""

import argparse
import hashlib
import json
import sys
from collections.abc import Sequence
from pathlib import Path

from genokeeper.ancestry import closest, panel_fine, trio
from genokeeper.config import grch38_fasta, load_paths
from genokeeper.containers import DockerUnavailable
from genokeeper.tools import ToolFailed, ToolMissing

FOLDER = "ancestry-fine"
MANIFEST = "manifest.json"
# SHA-256 of the kept individuals ("group<TAB>id" lines, in the package's order) that the
# kinship check passed on: no one of them is above `trio.KINSHIP` to HG002, HG003 or HG004
# (the 4,024 individuals of the pinned package). It is tied to the ids alone: a change to
# `panel_fine.PINNED`, `select` or `trio.KINSHIP` needs the check run again and this value
# replaced with it; `tests/test_build_fine.py` fails when the pinned files or the threshold
# change.
CHECKED_KEPT = "45f903c2d464da47482bbb310a697e492440d59bd863dca85926a77f0e7316fc"


def kept_digest(people: Sequence[panel_fine.Individual]) -> str:
    text = "".join(f"{p.group}\t{p.iid}\n" for p in people)
    return hashlib.sha256(text.encode()).hexdigest()


def reference_dir(lab: Path) -> Path:
    return lab / FOLDER


def has_reference(lab: Path) -> bool:
    """Whether the lab holds a finished fine reference (the manifest is written last)."""
    out = reference_dir(lab)
    return (out / MANIFEST).is_file() and (out / closest.PCA_DIR).is_dir()


def build_fine_panel(
    lab: Path,
    *,
    opener: panel_fine.Opener = panel_fine.open_url,
    only_sites: Path | None = None,
    out: Path | None = None,
) -> Path:  # pyright: ignore[reportPrivateUsage]
    """Build the reference; the path of its manifest. `ValueError` for a checksum that does
    not match, a reference that still holds the trio or a relative of it. `only_sites`: a
    file of site ids (`Site.id`, one per line), the only ones kept before pruning; `out`: a
    folder to build in instead of the lab's own (`ancestry.extended` passes both)."""
    out = out or reference_dir(lab)
    (out / MANIFEST).unlink(
        missing_ok=True
    )  # a failed build leaves no usable reference
    source = panel_fine.fetch(reference_dir(lab) / "source", opener=opener)
    package = panel_fine.PACKAGE
    people = panel_fine.read_individuals(
        source[f"{package}.fam"], source[f"{package}.janno"]
    )
    kept, people_dropped = panel_fine.select(people)
    members = trio.trio_members(lab)
    checked = all(m.vcf.is_file() and m.bed.is_file() for m in members)
    if not checked and kept_digest(kept) != CHECKED_KEPT:
        raise ValueError(
            "the kept individuals are not the ones the trio check passed on, and the GIAB"
            f" benchmark sets of {', '.join(trio.TRIO)} are not under {lab / 'giab'}:"
            " `scripts/bootstrap.sh --with-calibration --with-hg002 --with-hg004` fetches them"
        )
    sites, sites_dropped = panel_fine.lift_sites(
        source[f"{package}.bim"], source[panel_fine.CHAIN_NAME], grch38_fasta(lab)
    )
    if only_sites is not None:
        wanted = set(only_sites.read_text().split())
        sites = [s for s in sites if s.id in wanted]
    panel_fine.build_reference(source, kept, sites, out)
    relatives: dict[str, float] = {}
    check: dict[str, object] = {
        "trio_check": "not run: the kept individuals are pinned"
    }
    if checked:
        relatives, rates, own = trio.kinship_to_trio(out / "pruned.bed", members)
        check = {
            "trio_check": "run",
            "trio_call_rate": rates,
            "trio_own_kinship": own,
        }
    if relatives:
        panel_fine.drop_individuals(out, relatives)
        people_dropped["related to the GIAB trio"] = len(relatives)
    panel_fine.assert_trio_absent(out / "pruned.fam", relatives)
    closest.write_reference(out)
    data = panel_fine.manifest(
        source, people_dropped, sites_dropped, len(sites),
        out / "pruned.fam", out / "pruned.bim",
        {**check, "kinship_threshold": trio.KINSHIP, "n_pc": closest.N_PC},
    )  # fmt: skip
    return panel_fine.write_manifest(out / MANIFEST, data)


def _handler(_args: argparse.Namespace) -> int:
    from genokeeper.ancestry import extended  # it imports this module

    lab = load_paths().lab
    try:
        path = build_fine_panel(lab)
    except (ValueError, OSError, DockerUnavailable, ToolFailed, ToolMissing) as e:
        print(f"genokeeper: build-fine-panel: {e}", file=sys.stderr)
        return 1
    print(
        f"fine reference built: {path.parent} (manifest {path.name})", file=sys.stderr
    )
    try:
        second = extended.build(lab)
    except (ValueError, OSError, DockerUnavailable, ToolFailed, ToolMissing) as e:
        print(
            f"genokeeper: build-fine-panel: the second reference was not built: {e}",
            file=sys.stderr,
        )
        return 1
    data = json.loads(second.read_text())
    print(
        f"second reference built: {second.parent} ({data['sites']} sites,"
        f" {data['reference_part']} people added, {data['test_part']} held out)",
        file=sys.stderr,
    )
    for key, value in data["gate"].items():
        print(f"second reference, gate, {key}: {value}", file=sys.stderr)
    return 0


def register(subparsers: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:  # pyright: ignore[reportPrivateUsage]
    """Add the `build-fine-panel` sub-command."""
    p = subparsers.add_parser(
        "build-fine-panel",
        help="download AADR's Human Origins modern samples (653 MB, once) and the"
        " GSE23636 cohort (222 MB, once) and build the two fine-scale references",
    )
    p.set_defaults(handler=_handler)
