"""`genokeeper build-fine-panel` (`genokeeper.ancestry.build_fine`): the steps in order, a
relative of the trio dropped, the manifest written; each step is a stand-in."""

import json
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

import pytest

from genokeeper.ancestry import build_fine, extended, panel_fine, trio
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

    giab = tmp_path / "giab"
    giab.mkdir()
    (giab / "f").write_text("")
    monkeypatch.setattr(
        trio,
        "trio_members",
        lambda _lab: [trio.TrioMember(n, giab / "f", giab / "f") for n in trio.TRIO],
    )
    monkeypatch.setattr(panel_fine, "build_reference", build)
    monkeypatch.setattr(build_fine.closest, "write_reference", lambda _out: None)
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
    assert data["trio_check"] == "run"
    assert data["trio_call_rate"] == {"HG002": 0.9}
    assert data["trio_own_kinship"] == {"HG002-HG003": 0.25}


def test_only_sites_restricts_the_sites_before_pruning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _stub(tmp_path, monkeypatch, {})
    sites = [panel_fine.Site(k, "chr1", k, "G", "A", "A", "G") for k in (1, 2, 3)]
    monkeypatch.setattr(panel_fine, "lift_sites", lambda *_a: (sites, Counter()))
    fetched: list[Path] = []
    fetch = panel_fine.fetch
    monkeypatch.setattr(
        panel_fine,
        "fetch",
        lambda folder, **_k: fetched.append(folder) or fetch(folder),
    )
    built: list[list[int]] = []
    build = panel_fine.build_reference

    def record(source, people, sites, out: Path) -> Path:  # type: ignore[no-untyped-def]
        built.append([s.pos for s in sites])
        return build(source, people, sites, out)

    monkeypatch.setattr(panel_fine, "build_reference", record)
    wanted = tmp_path / "shared.txt"
    wanted.write_text("chr1:3:G:A\nchr1:1:G:A\nchr1:9:G:A\n")
    lab, out = tmp_path / "lab", tmp_path / "scratch"
    main = build_fine.build_fine_panel(lab)
    before = main.read_text()
    path = build_fine.build_fine_panel(lab, only_sites=wanted, out=out)
    assert built == [[1, 2, 3], [1, 3]]
    assert path == out / build_fine.MANIFEST and path.is_file()
    assert main.read_text() == before
    # The panel's 653 MB are read from the main reference's folder, not fetched again.
    assert fetched == [lab / "ancestry-fine" / "source"] * 2


def test_the_build_fails_when_the_final_fam_holds_a_relative(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _stub(tmp_path, monkeypatch, {"K1": 0.25})
    monkeypatch.setattr(panel_fine, "drop_individuals", lambda *_a: None)
    with pytest.raises(ValueError, match="relative"):
        build_fine.build_fine_panel(tmp_path / "lab")


def _without_sets(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _stub(tmp_path, monkeypatch, {})
    missing = tmp_path / "none"
    monkeypatch.setattr(
        trio,
        "trio_members",
        lambda _lab: [trio.TrioMember(n, missing, missing) for n in trio.TRIO],
    )

    def no_check(*_a, **_k):  # type: ignore[no-untyped-def]
        raise AssertionError("the kinship check must not run without the sets")

    monkeypatch.setattr(trio, "kinship_to_trio", no_check)


def test_without_the_benchmark_sets_an_unchecked_selection_refuses_before_plink2(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _without_sets(tmp_path, monkeypatch)

    def no_lift(*_a, **_k):  # type: ignore[no-untyped-def]
        raise AssertionError("refusal comes before the site lift")

    monkeypatch.setattr(panel_fine, "lift_sites", no_lift)
    with pytest.raises(ValueError, match="--with-hg002"):
        build_fine.build_fine_panel(tmp_path / "lab")


def test_without_the_sets_the_pinned_selection_builds_and_says_the_check_did_not_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _without_sets(tmp_path, monkeypatch)
    kept = [panel_fine.Individual("G", i, "PASS") for i in ("A1", "K1")]
    monkeypatch.setattr(build_fine, "CHECKED_KEPT", build_fine.kept_digest(kept))
    path = build_fine.build_fine_panel(tmp_path / "lab")
    data = json.loads(path.read_text())
    assert data["trio_check"].startswith("not run")
    assert "trio_call_rate" not in data


def test_a_failed_build_removes_the_old_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _without_sets(tmp_path, monkeypatch)
    lab = tmp_path / "lab"
    (lab / "ancestry-fine").mkdir(parents=True)
    old = lab / "ancestry-fine" / build_fine.MANIFEST
    old.write_text("{}")
    with pytest.raises(ValueError):
        build_fine.build_fine_panel(lab)
    assert not old.exists()


def test_the_command_reports_a_refusal_in_one_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def refuse(_lab: Path) -> Path:
        raise ValueError("no sets")

    monkeypatch.setattr(build_fine, "build_fine_panel", refuse)
    monkeypatch.setattr(
        build_fine, "load_paths", lambda: type("P", (), {"lab": tmp_path})()
    )
    assert build_fine._handler(build_parser().parse_args(["build-fine-panel"])) == 1  # pyright: ignore[reportPrivateUsage]
    assert capsys.readouterr().err == "genokeeper: build-fine-panel: no sets\n"


def test_the_main_reference_survives_a_failed_second_build(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _stub(tmp_path, monkeypatch, {})
    lab = tmp_path / "lab"
    monkeypatch.setattr(build_fine, "load_paths", lambda: type("P", (), {"lab": lab})())
    main = lab / "ancestry-fine" / build_fine.MANIFEST

    def refuse(_lab: Path) -> Path:
        assert main.is_file()  # it runs after the main reference is complete
        raise ValueError("no cohort")

    monkeypatch.setattr(extended, "build", refuse)
    args = build_parser().parse_args(["build-fine-panel"])
    assert build_fine._handler(args) == 1  # pyright: ignore[reportPrivateUsage]
    assert main.is_file()
    failed = [l for l in capsys.readouterr().err.splitlines() if "no cohort" in l]
    assert failed == [
        "genokeeper: build-fine-panel: the second reference was not built: no cohort"
    ]


def test_the_command_builds_both_references(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    second = tmp_path / "second" / "manifest.json"
    second.parent.mkdir()
    second.write_text(
        '{"sites": 5, "reference_part": 3, "test_part": 2, "gate": {"named": true}}'
    )
    monkeypatch.setattr(
        build_fine, "load_paths", lambda: type("P", (), {"lab": tmp_path})()
    )
    monkeypatch.setattr(build_fine, "build_fine_panel", lambda lab: lab / "m.json")
    monkeypatch.setattr(extended, "build", lambda _lab: second)
    args = build_parser().parse_args(["build-fine-panel"])
    assert build_fine._handler(args) == 0  # pyright: ignore[reportPrivateUsage]
    said = capsys.readouterr().err
    assert "5 sites, 3 people added, 2 held out" in said
    assert said.endswith("second reference, gate, named: True\n")


def test_the_checked_selection_is_tied_to_the_pins() -> None:
    """`CHECKED_KEPT` holds ids only. Changing a pinned file or the kinship threshold must
    come with a new kinship run and a new `CHECKED_KEPT`, then this digest."""
    import hashlib

    text = (
        "".join(f"{p.name}={p.sha256}\n" for p in panel_fine.PINNED)
        + f"kinship={trio.KINSHIP}\n"
    )
    assert (
        hashlib.sha256(text.encode()).hexdigest()
        == "9ff12fc64180a91263463014602603a2dfdb2d788bfb9783ed058204f9f2c5fd"
    )
