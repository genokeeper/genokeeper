"""The ready-made calibration tables' pack (`genokeeper.calibrate.pack`): what it may replace in
a user's lab, and what the commands say of its tables. No file here holds a measured rate."""

import io
import json
import shutil
import tarfile
from pathlib import Path

import pytest

from genokeeper import calibrate, containers
from genokeeper.align import DNBSEQ, ILLUMINA
from genokeeper.calibrate import pack, stage3, tables
from genokeeper.calibrate.records import Record, read_record, write_record
from genokeeper.typing_files import typing_files


def _archive(lab: Path, archive: Path, text: str) -> Path:
    """A pack whose every file holds `text`."""
    with tarfile.open(archive, "w:gz") as tar:
        for path in pack._contents(lab):
            inside = path / tables.VERSIONS if path.name in pack.SHIPPED else path
            info = tarfile.TarInfo(inside.relative_to(lab).as_posix())
            data = json.dumps({"v": text, "bwa": "0.7.19", "machine": "linux/amd64"})
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data.encode()))
    return archive


@pytest.fixture
def lab(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A Mac's, whatever machine runs the test."""
    monkeypatch.setattr(containers, "AMD64", False)
    (tmp_path / "lab" / "calibration").mkdir(parents=True)
    return tmp_path / "lab"


def _holds(lab: Path) -> dict[str, str]:
    """What each table and record in the lab holds, by its name or its folder's."""
    found = {
        p.name: p / tables.VERSIONS
        for n in pack.SHIPPED
        if (p := tables.folder(lab, n))
    }
    found |= dict(zip(pack.RECORDED, pack._records(lab), strict=True))
    found["P"] = typing_files(lab).reference_p()
    return {
        name: "own" if (text := path.read_text()) == "own" else json.loads(text)["v"]
        for name, path in found.items()
        if path.is_file()
    }


def _own(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("own")


@pytest.mark.parametrize("platform", [DNBSEQ, ILLUMINA])
def test_a_newer_pack_replaces_its_own_files_and_no_table_of_the_user_s(
    lab: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, platform: str
) -> None:
    monkeypatch.setattr(calibrate, "platform", platform)
    if platform == DNBSEQ:  # the bootstrap built it, for no table yet
        _own(typing_files(lab).reference_p())
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    assert set(_holds(lab).values()) == {"1"}
    _own(tables.folder(lab, "stage3") / tables.VERSIONS)
    _own(tables.folder(lab, "cnv") / "notes.txt")  # a file of the user's beside ours
    pack.install(lab, _archive(lab, tmp_path / "2", "2"))
    held = _holds(lab)
    assert (held.pop("stage3"), held.pop("cnv")) == ("own", "1")
    assert set(held.values()) == {"2"}
    assert (tables.folder(lab, "cnv") / "notes.txt").is_file()


def test_a_lab_with_records_of_its_own_keeps_them(
    lab: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """And is given neither table that names the alignments, nor the other records; its
    ancestry file stays, for its own table may name it."""
    _own(pack._records(lab)[0])
    _own(typing_files(lab).reference_p())
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    held = _holds(lab)
    assert (held.pop("pcrfree"), held.pop("P")) == ("own", "own")
    assert held.keys() == {*pack.SHIPPED} - {"foundation", "slice3f"}
    assert "alignments of your own: foundation, slice3f" in capsys.readouterr().out


def test_a_link_of_the_user_s_is_never_replaced(lab: Path, tmp_path: Path) -> None:
    """One to a disk that is not connected too, in place of a table, a record or a folder."""
    links = (tables.folder(lab, "stage3"), pack._records(lab)[2])
    for link in links:
        link.parent.mkdir(parents=True, exist_ok=True)
        link.symlink_to(tmp_path / "gone" / link.name)
    live = tables.folder(lab, "cnv")
    (tmp_path / "live").mkdir()
    live.symlink_to(tmp_path / "live")
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    assert all(link.is_symlink() for link in (*links, live))
    gone = {"stage3", "cnv", "foundation", "slice3f"}
    assert _holds(lab).keys() == {*pack.SHIPPED, "P"} - gone


def test_the_ancestry_file_of_a_user_s_other_table_stays(
    lab: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The file serves both sequencers; a table that names another would be stale."""
    _own(typing_files(lab).reference_p())
    with calibrate.using(ILLUMINA):
        _own(tables.folder(lab, "slice3f") / tables.VERSIONS)
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    held = _holds(lab)
    assert held["P"] == "own" and "slice3f" not in held
    with calibrate.using(ILLUMINA):
        (tables.folder(lab, "slice3f") / tables.VERSIONS).unlink()
        pack.install(lab, _archive(lab, tmp_path / "2", "2"))
        assert "slice3f" not in _holds(lab) and "cnv" in _holds(lab)


def test_an_install_cut_short_leaves_no_table_taken_for_the_user_s(
    lab: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    move, moved = shutil.move, list[object]()

    def cut(source: Path, path: Path) -> None:
        if len(moved) == 5:
            raise KeyboardInterrupt
        moved.append(move(source, path))

    with monkeypatch.context() as m, pytest.raises(KeyboardInterrupt):
        m.setattr(shutil, "move", cut)
        pack.install(lab, _archive(lab, tmp_path / "2", "2"))
    pack.install(lab, _archive(lab, tmp_path / "3", "3"))
    held = _holds(lab)
    assert set(held.values()) == {"3"} and {*pack.SHIPPED} < held.keys()


@pytest.mark.parametrize("linux", [True, False])
def test_beside_own_records_hg002_cells_comes_to_a_mac_alone(
    lab: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, linux: bool
) -> None:
    """On Linux its versions are held to the user's own alignment, and would be stale."""
    monkeypatch.setattr(containers, "AMD64", linux)
    _own(pack._records(lab)[0])
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    assert ("hg002_cells" in _holds(lab)) is not linux


def test_a_pack_holds_the_files_it_knows_and_nothing_else(
    lab: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A stray file or a link in a table's folder stops the build by its name."""
    monkeypatch.setattr(pack, "_write_bare", lambda *_: None)
    tops = pack._contents(lab)
    files = {p for p in tops if p.name not in pack.SHIPPED}
    files |= {tables.folder(lab, n) / f for n in pack.SHIPPED for f in pack.FILES[n]}
    for path in files:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('{"machine": "linux/amd64"}')
    out = tmp_path / "out"
    pack.build(lab, out)
    with tarfile.open(out) as tar:
        assert {lab / name for name in tar.getnames()} == files
    stray = tables.folder(lab, "cnv") / "my_genome.g.vcf"
    stray.write_text("invented")
    with pytest.raises(ValueError, match=stray.name):
        pack.build(lab, out)
    stray.unlink()
    table = tables.folder(lab, "cnv") / "table.json"
    table.rename(tmp_path / "elsewhere")
    table.symlink_to(tmp_path / "elsewhere")
    with pytest.raises(ValueError, match=str(table)):
        pack.build(lab, out)
    table.unlink()
    table.write_text(
        '"https://a.b/c/d", "ghcr.io/x/y@sha256:0", "not shipped/K/s.gz", 1/2/3'
    )
    pack.build(lab, out)
    for text in ('"/mnt/disk/lab"', "in /data/x/lab", "--a=/srv/x/y", "file:///root/x"):
        table.write_text(text)
        with pytest.raises(ValueError, match="names a folder"):
            pack.build(lab, out)


def test_calibrate_builds_nothing_over_a_ready_made_table(
    lab: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Current, it says where it was measured; after a tool's update, what to do instead."""
    now = {"v": "1", "bwa": "0.7.19"}

    row = tables.Table("cnv", (), lambda _lab: now, lambda *_: pytest.fail("built"))
    pack.install(lab, _archive(lab, tmp_path / "1", "1"))
    capsys.readouterr()
    monkeypatch.setattr(tables, "TABLES", {"cnv": row})
    monkeypatch.setattr(tables, "judge", tables.open_table)
    assert tables.calibrate(lab, only=None, report=False, threads=1) == 0
    assert capsys.readouterr().out == (
        "cnv: current (measured on Linux, not compared with a Mac); to measure your own,"
        f" move {tables.folder(lab, 'cnv')} away\n"
    )
    now["bwa"] = "0.7.20"
    assert tables.calibrate(lab, only=None, report=False, threads=1) != 0
    said = "stale: bwa changed; update Genokeeper or install bwa 0.7.19"
    assert said in capsys.readouterr().err
    tables.ready_list(lab).unlink()  # a table of the user's own
    own = tables.Stale(f"stale: bwa changed; {tables.RUN}")
    assert tables.open_table(lab, "cnv") == own


def test_a_pack_holds_no_path_of_its_maker_and_no_haplogroup(
    lab: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    called = f"{lab}/call/KEY/s.g.vcf.gz"
    for key in pack.RECORDED:
        record = Record(f"{lab}/x.cram", "k", {}, called, None, True, None, None)
        write_record(lab, key, record)
    measured = {"pcr": {"yleaf": {"haplogroup": "R1"}}}
    table = stage3.Stage3Table({}, {}, {}, {}, measured)
    stage3.write_table(tables.folder(lab, "stage3"), table)
    monkeypatch.setattr(stage3, "report", lambda table: str(table.measured))
    pack._write_bare(lab, lab)
    text = "".join(p.read_text() for p in lab.rglob("*") if p.is_file())
    assert str(lab) not in text and "R1" not in text
    bare = read_record(lab, "hg003")
    assert bare is not None and Path(str(bare.gvcf)).parent.name == "KEY"
