"""`genokeeper build-fine-panel` (`genokeeper.ancestry.build_fine`): the steps in order, a
relative of the trio dropped, the manifest written; each step is a stand-in."""

import json
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

import pytest

from genokeeper.ancestry import build_fine, panel_fine, trio
from genokeeper.cli import build_parser

P = panel_fine.PACKAGE


def test_the_subcommand_is_registered() -> None:
    args = build_parser().parse_args(["build-fine-panel"])
    assert args.handler is build_fine._handler  # pyright: ignore[reportPrivateUsage]


def _stub(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, relatives: dict[str, float]):
    src = tmp_path / "src"
    src.mkdir()
    files = {
        f"{P}.fam": "G\tA1\t0\t0\t1\t0\nG\tK1\t0\t0\t1\t0\n",
        f"{P}.janno": "Poseidon_ID\tGroup_Name\tAADR_Assessment\nA1\tG\tPASS\nK1\tG\tPASS\n",
        f"{P}.bim": "1\ta\t0\t10\tG\tA\n",
        f"{P}.bed": "bed",
        panel_fine.CHAIN_NAME: "chain",
    }
    for name, text in files.items():
        (src / name).write_text(text)
    monkeypatch.setattr(
        panel_fine, "fetch", lambda *_a, **_k: {n: src / n for n in files}
    )
    monkeypatch.setattr(
        panel_fine, "lift_sites", lambda *_a: ([], Counter({"unmapped": 3}))
    )

    def build(source, people, sites, out: Path, **_kw) -> Path:  # type: ignore[no-untyped-def]
        out.mkdir(parents=True, exist_ok=True)
        (out / "pruned.fam").write_text(
            "".join(f"{p.group}\t{p.iid}\t0\t0\t0\t-9\n" for p in people)
        )
        (out / "pruned.bim").write_text("1\tx\t0\t10\tG\tA\n")
        return out / "pruned.bed"

    def drop(out: Path, ids: Iterable[str]) -> None:
        gone = set(ids)
        keep = [
            l
            for l in (out / "pruned.fam").read_text().splitlines()
            if l.split()[1] not in gone
        ]
        (out / "pruned.fam").write_text("".join(f"{l}\n" for l in keep))

    monkeypatch.setattr(panel_fine, "build_reference", build)
    monkeypatch.setattr(panel_fine, "drop_individuals", drop)
    monkeypatch.setattr(
        trio,
        "kinship_to_trio",
        lambda *_a, **_k: (relatives, {"HG002": 0.9}, {"HG002-HG003": 0.25}),
    )


def test_a_relative_is_dropped_and_counted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _stub(tmp_path, monkeypatch, {"K1": 0.25})
    lab = tmp_path / "lab"
    path = build_fine.build_fine_panel(lab)
    assert (lab / "ancestry-fine" / "pruned.fam").read_text().count("\n") == 2 - 1
    data = json.loads(path.read_text())
    assert data["individuals_dropped"] == {"related to the GIAB trio": 1}
    assert data["sites_dropped"] == {"unmapped": 3}
    assert data["groups"] == {"G": 1}
    assert data["trio_call_rate"] == {"HG002": 0.9}
    assert data["trio_own_kinship"] == {"HG002-HG003": 0.25}


def test_the_build_fails_when_the_final_fam_holds_a_relative(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _stub(tmp_path, monkeypatch, {"K1": 0.25})
    monkeypatch.setattr(panel_fine, "drop_individuals", lambda *_a: None)
    with pytest.raises(ValueError, match="relative"):
        build_fine.build_fine_panel(tmp_path / "lab")
