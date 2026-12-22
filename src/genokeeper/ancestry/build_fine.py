"""`genokeeper build-fine-panel`: the fine reference under `<lab>/ancestry-fine/`
(`ancestry.panel_fine`'s steps in order, then `ancestry.trio`'s check). Behind the core
gate as `dna:ancestry`; the one network step is the download, which the user's command
starts."""

import argparse
import sys
from pathlib import Path

from genokeeper.ancestry import panel_fine, trio
from genokeeper.config import grch38_fasta, load_paths

FOLDER = "ancestry-fine"
MANIFEST = "manifest.json"


def reference_dir(lab: Path) -> Path:
    return lab / FOLDER


def build_fine_panel(
    lab: Path, *, opener: panel_fine.Opener = panel_fine.open_url
) -> Path:  # pyright: ignore[reportPrivateUsage]
    """Build the reference; the path of its manifest. `ValueError` for a checksum that does
    not match, a reference that still holds the trio or a relative of it."""
    out = reference_dir(lab)
    source = panel_fine.fetch(out / "source", opener=opener)
    package = panel_fine.PACKAGE
    people = panel_fine.read_individuals(
        source[f"{package}.fam"], source[f"{package}.janno"]
    )
    kept, people_dropped = panel_fine.select(people)
    sites, sites_dropped = panel_fine.lift_sites(
        source[f"{package}.bim"], source[panel_fine.CHAIN_NAME], grch38_fasta(lab)
    )
    panel_fine.build_reference(source, kept, sites, out)
    relatives, rates, own = trio.kinship_to_trio(
        out / "pruned.bed", trio.trio_members(lab)
    )
    if relatives:
        panel_fine.drop_individuals(out, relatives)
        people_dropped["related to the GIAB trio"] = len(relatives)
    panel_fine.assert_trio_absent(out / "pruned.fam", relatives)
    data = panel_fine.manifest(
        source, people_dropped, sites_dropped, len(sites),
        out / "pruned.fam", out / "pruned.bim",
        {"trio_call_rate": rates, "trio_own_kinship": own, "kinship_threshold": trio.KINSHIP},
    )  # fmt: skip
    return panel_fine.write_manifest(out / MANIFEST, data)


def _handler(_args: argparse.Namespace) -> int:
    path = build_fine_panel(load_paths().lab)
    print(
        f"fine reference built: {path.parent} (manifest {path.name})", file=sys.stderr
    )
    return 0


def register(subparsers: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:  # pyright: ignore[reportPrivateUsage]
    """Add the `build-fine-panel` sub-command."""
    p = subparsers.add_parser(
        "build-fine-panel",
        help="download AADR's Human Origins modern samples (650 MB, once) and build the"
        " fine-scale reference",
    )
    p.set_defaults(handler=_handler)
