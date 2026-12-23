"""The fine-scale reference (`build-fine-panel LAB`): AADR's Human Origins modern samples
(v62, CC0), downloaded by the user's machine, lifted to GRCh38 and written as a pruned PLINK
bed under `<lab>/ancestry-fine/`. Nothing sample-level is shipped; the build keeps the
selected individuals' genotypes on the user's disk only.

The steps, each counted in `manifest.json`:

1. `fetch`: the package's files and the UCSC hg19 -> hg38 chain, each pinned by sha256; a
   mismatch refuses. The only network step; the files stay in `source/`.
2. `select`: the individuals kept (`Individual`): assessment PASS, no `Ignore_` or
   `-QCremove` label, and no ID of the GIAB trio.
3. `lift_sites`: each autosomal site lifted by pyliftover (unmapped and multiply-mapped
   sites dropped; a site on the reverse strand has its alleles complemented), then checked
   against the GRCh38 FASTA: the two alleles must be the FASTA's base and one other. A/T and
   C/G sites are dropped before that check, because their alleles match the FASTA on either
   strand and a flipped one would pass unseen.
4. `build_reference`: plink2 (pgsc_calc's image, offline) writes the kept individuals at the
   kept sites, REF set to the FASTA's base, then prunes it (`PRUNE`).
5. `ancestry.trio`: the trio's genotypes at those sites against every kept individual by
   KING kinship; a relative is dropped (`drop_individuals`) and the final fam is checked
   (`assert_trio_absent`). `ancestry.build_fine` runs the steps.
"""

import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
import urllib.parse
from collections import Counter
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import IO, Any, Self

import pysam
from pyliftover import LiftOver

from genokeeper.containers import PLATFORMS, run_container
from genokeeper.typing_files import LABEL, PRUNE

PACKAGE = "AADR_v62_HO_Modern_not_in_1240K"
_REPO = "https://{host}/poseidon-framework/aadr-archive/main/" + PACKAGE + "/" + PACKAGE
# Git-LFS files come from media.githubusercontent.com, the others from raw.
_MEDIA = "media.githubusercontent.com/media"
_RAW = "raw.githubusercontent.com"
CHAIN_URL = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
)
CHAIN_NAME = "hg19ToHg38.over.chain.gz"
# As the project's other downloads: redirects stay on HTTPS, a stalled transfer is cut and tried again.
CURL = [
    "curl", "-fsS", "--proto-redir", "=https", "--retry", "5", "--retry-all-errors",
    "--connect-timeout", "30", "--speed-limit", "10000", "--speed-time", "120",
]  # fmt: skip


@dataclass(frozen=True)
class Pinned:
    """A file the build downloads: its URL and sha256."""

    name: str
    url: str
    sha256: str


PINNED = (
    Pinned(
        f"{PACKAGE}.bed",
        _REPO.format(host=_MEDIA) + ".bed",
        "9c828ffc78a94aa384c4f474c2da215ddc9fc05f0b16b9b9bf693604c7a96529",
    ),
    Pinned(
        f"{PACKAGE}.bim",
        _REPO.format(host=_MEDIA) + ".bim",
        "969b48d791976b159f20b3b49a59b1f645149cbc9f0f7b0a1a58273effb7bd41",
    ),
    Pinned(
        f"{PACKAGE}.fam",
        _REPO.format(host=_RAW) + ".fam",
        "6acee85f3604e3daf02fd899ac8596b6dbb096bb33cff6dce0b8d584e90aaade",
    ),
    Pinned(
        f"{PACKAGE}.janno",
        _REPO.format(host=_RAW) + ".janno",
        "22834436e186ad80ea75561309ce16572628911503667de29dfb7fda23dad891",
    ),
    Pinned(
        CHAIN_NAME,
        CHAIN_URL,
        "3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d",
    ),
)
CITATION = (
    "Mallick et al. 2024 (Sci Data 11:182), the Allen Ancient DNA Resource v62,"
    " Human Origins modern samples, Harvard Dataverse doi:10.7910/DVN/FFIDCW (CC0 1.0)"
)

# AADR's own marks for a label that is not a reference group (Ignore_<why>, <name>-QCremove).
_IGNORED = re.compile(r"^Ignore_|-QCremove")
# The GIAB Ashkenazi trio's NIST and Coriell names, as a whole token: 1000 Genomes' HG00233
# and HG00234 are other people.
TRIO_ID = re.compile(
    r"(?<![A-Za-z0-9])(NA24385|NA24149|NA24143|HG00[234])(?![0-9])", re.IGNORECASE
)
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_PALINDROMES = {frozenset("AT"), frozenset("CG")}
_CHUNK = 1 << 20
Opener = Callable[[str], IO[bytes]]


class _Curl:
    """A download streamed from `curl`, which every other download of the project uses: it
    verifies the server's certificate against the system's trust store, which completes a
    chain the server sends incomplete (Python's `urllib` does not: UCSC's host, measured
    2026-12-23). Verification stays on; a failed transfer or a bad certificate is one line
    naming the host."""

    def __init__(self, url: str) -> None:
        self.host = urllib.parse.urlsplit(url).hostname or url
        try:
            self.proc = subprocess.Popen(
                [*CURL, url],
                stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
        except FileNotFoundError:
            raise ValueError(
                f"cannot download from {self.host}: curl is not installed; install it"
                " and run the command again"
            ) from None

    def read(self, size: int = -1) -> bytes:
        assert self.proc.stdout is not None
        return self.proc.stdout.read(size)

    def __enter__(self) -> Self:
        return self

    def __exit__(self, kind: object, *_rest: object) -> None:
        assert self.proc.stdout is not None and self.proc.stderr is not None
        if kind is not None:
            self.proc.kill()
        err = self.proc.stderr.read().decode(errors="replace").strip()
        self.proc.stdout.close()
        self.proc.stderr.close()
        if self.proc.wait() != 0 and kind is None:
            why = err.splitlines()[-1] if err else f"curl exit {self.proc.returncode}"
            raise ValueError(
                f"cannot download from {self.host}: {why}; check the network and run the"
                " command again (a certificate error is never bypassed)"
            )


def open_url(url: str) -> IO[bytes]:
    return _Curl(url)  # pyright: ignore[reportReturnType]


def fetch(lab_source: Path, *, opener: Opener = open_url) -> dict[str, Path]:
    """Each `PINNED` file in `lab_source` (name -> path), downloaded when missing or when its
    sha256 differs, through a `.part` file renamed only on a match. `ValueError` on a
    mismatch after the download: nothing wrong is left in place."""
    lab_source.mkdir(parents=True, exist_ok=True)
    found = {}
    for pin in PINNED:
        path = lab_source / pin.name
        if not path.is_file() or _sha256(path) != pin.sha256:
            part = path.with_name(path.name + ".part")
            try:
                with opener(pin.url) as response, part.open("wb") as out:
                    while chunk := response.read(_CHUNK):
                        out.write(chunk)
                if _sha256(part) != pin.sha256:
                    raise ValueError(f"{pin.url}: its sha256 is not the pinned one")
                os.replace(part, path)
            finally:
                part.unlink(missing_ok=True)
        found[pin.name] = path
    return found


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


# --- individuals ----------------------------------------------------------------------------


@dataclass(frozen=True)
class Individual:
    """One row of the package: the group label AADR gave it (`.fam`'s family id), its id and
    AADR's assessment."""

    group: str
    iid: str
    assessment: str


def read_individuals(fam: Path, janno: Path) -> list[Individual]:
    """The `.fam`'s individuals with the `.janno`'s assessment, in file order. `ValueError`
    when the two files do not list the same ids in the same order."""
    with janno.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    people = [line.split() for line in fam.read_text().splitlines() if line.strip()]
    if [r["Poseidon_ID"] for r in rows] != [p[1] for p in people]:
        raise ValueError(
            f"{fam.name} and {janno.name} do not list the same individuals"
        )
    return [
        Individual(p[0], p[1], r["AADR_Assessment"])
        for p, r in zip(people, rows, strict=True)
    ]


def select(people: Iterable[Individual]) -> tuple[list[Individual], Counter[str]]:
    """The individuals kept and the count dropped per cause (`ignored label`, `assessment
    not PASS`, `GIAB trio id`), the first cause that applies."""
    kept, dropped = [], Counter[str]()
    for person in people:
        if TRIO_ID.search(person.iid) or TRIO_ID.search(person.group):
            dropped["GIAB trio id"] += 1
        elif _IGNORED.search(person.group):
            dropped["ignored label"] += 1
        elif person.assessment != "PASS":
            dropped["assessment not PASS"] += 1
        else:
            kept.append(person)
    return kept, dropped


# --- sites ----------------------------------------------------------------------------------


@dataclass(frozen=True)
class Site:
    """A kept site on GRCh38: row `index` of the package's bim, `chrom` (`chr1`), `pos`,
    the FASTA's base `ref`, the other allele `alt`, and the panel's alleles as the
    package wrote them, complemented when the site lifted to the reverse strand (`a1`,
    `a2`)."""

    index: int
    chrom: str
    pos: int
    ref: str
    alt: str
    a1: str
    a2: str

    @property
    def id(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"


def _complement(allele: str) -> str:
    return allele.translate(_COMPLEMENT)


def _autosome(name: str) -> bool:
    return (
        name.removeprefix("chr").isdigit() and 1 <= int(name.removeprefix("chr")) <= 22
    )


def lift_sites(bim: Path, chain: Path, fasta: Path) -> tuple[list[Site], Counter[str]]:
    """The panel's sites on GRCh38, ordered by position, and the count dropped per cause, the
    first that applies: `not autosomal`, `not a plain SNV`, `palindromic (A/T or C/G)`,
    `unmapped`, `multiply mapped`, `maps off the autosomes`, `reference base not an
    allele` (the FASTA's base is neither allele, or is N in a masked region) and `shared
    position` (two sites on one position: both dropped, as the projection needs one row per
    position). The chain file is read from disk; no network."""
    lifter = LiftOver(str(chain), use_web=False, write_cache=False)
    dropped = Counter[str]()
    lifted: list[Site] = []
    with pysam.FastaFile(str(fasta)) as reference:
        for index, line in enumerate(bim.read_text().splitlines()):
            chrom, _id, _cm, pos, a1, a2 = line.split()
            if not chrom.isdigit() or not 1 <= int(chrom) <= 22:
                dropped["not autosomal"] += 1
                continue
            a1, a2 = a1.upper(), a2.upper()
            if (
                len(a1) != 1
                or len(a2) != 1
                or not set(a1 + a2) <= set("ACGT")
                or a1 == a2
            ):
                dropped["not a plain SNV"] += 1
                continue
            if frozenset((a1, a2)) in _PALINDROMES:
                dropped["palindromic (A/T or C/G)"] += 1
                continue
            hits = lifter.convert_coordinate(f"chr{chrom}", int(pos) - 1) or []
            if not hits:
                dropped["unmapped"] += 1
                continue
            if len(hits) > 1:
                dropped["multiply mapped"] += 1
                continue
            target, zero_based, strand, _score = hits[0]
            if not _autosome(target):
                dropped["maps off the autosomes"] += 1
                continue
            if strand == "-":
                a1, a2 = _complement(a1), _complement(a2)
            base = reference.fetch(target, zero_based, zero_based + 1).upper()
            if base not in (a1, a2):
                dropped["reference base not an allele"] += 1
                continue
            alt = a2 if base == a1 else a1
            lifted.append(Site(index, target, zero_based + 1, base, alt, a1, a2))
    counts = Counter((s.chrom, s.pos) for s in lifted)
    kept = [s for s in lifted if counts[(s.chrom, s.pos)] == 1]
    if len(kept) < len(lifted):
        dropped["shared position"] = len(lifted) - len(kept)
    kept.sort(key=lambda s: (int(s.chrom.removeprefix("chr")), s.pos))
    return kept, dropped


def write_lifted_bim(source_bim: Path, sites: Sequence[Site], out: Path) -> Path:
    """A bim of the same rows as `source_bim` for plink2: each kept site on its GRCh38
    position with the id `Site.id` and its alleles as lifted, every other row on contig 0
    (`--chr 1-22` leaves it out)."""
    kept = {s.index: s for s in sites}
    rows = []
    for index, line in enumerate(source_bim.read_text().splitlines()):
        _chrom, _id, cm, _pos, a1, a2 = line.split()
        site = kept.get(index)
        if site is None:
            rows.append(f"0\tdropped{index}\t{cm}\t0\t{a1}\t{a2}")
        else:
            c = site.chrom.removeprefix("chr")
            rows.append(f"{c}\t{site.id}\t{cm}\t{site.pos}\t{site.a1}\t{site.a2}")
    out.write_text("\n".join(rows) + "\n")
    return out


# --- the reference --------------------------------------------------------------------------


def _plink2(args: Sequence[str], mounts: Sequence[tuple[Path, str, bool]]) -> None:
    run_container(
        "pgsc_plink2",
        ["plink2", *args],
        mounts=mounts,
        platform=PLATFORMS["pgsc_plink2"],
        label=LABEL,
    )


def build_reference(
    source: Mapping[str, Path],
    people: Sequence[Individual],
    sites: Sequence[Site],
    out: Path,
) -> Path:
    """`out/pruned.{bed,bim,fam}`: `people` at `sites`, REF the
    FASTA's base (the bim's A2, ALT the A1, as `ancestry.admixture` reads them), pruned by
    `PRUNE`; the fam's family id is the group. plink2 runs offline in pgsc_calc's image.
    Returns the bed."""
    out.mkdir(parents=True, exist_ok=True)
    package = source[f"{PACKAGE}.bed"]
    with tempfile.TemporaryDirectory(dir=out, prefix=".build-") as tmp:
        work = Path(tmp)
        write_lifted_bim(source[f"{PACKAGE}.bim"], sites, work / "lifted.bim")
        (work / "keep.txt").write_text("".join(f"{p.group}\t{p.iid}\n" for p in people))
        (work / "ref.txt").write_text("".join(f"{s.id}\t{s.ref}\n" for s in sites))
        mounts = [
            (package.parent, "/source", True),
            (work, "/work", True),
            (out, "/out", False),
        ]
        _plink2(
            [
                "--bed", f"/source/{package.name}", "--bim", "/work/lifted.bim",
                "--fam", f"/source/{package.stem}.fam", "--keep", "/work/keep.txt",
                "--chr", "1-22", "--ref-allele", "/work/ref.txt", "2", "1",
                "--sort-vars", "--make-pgen", "--out", "/out/.all",
            ],
            mounts,
        )  # fmt: skip
        _plink2(["--pfile", "/out/.all", *PRUNE, "--out", "/out/.prune"], mounts)
        _plink2(
            [
                "--pfile", "/out/.all", "--extract", "/out/.prune.prune.in",
                "--make-bed", "--out", "/out/pruned",
            ],
            mounts,
        )  # fmt: skip
    for scratch in out.glob(".all.*"), out.glob(".prune.*"):
        for path in scratch:
            path.unlink()
    for log in out.glob("pruned.log"):
        log.unlink()
    return out / "pruned.bed"


def read_fam(fam: Path) -> list[tuple[str, str]]:
    """The fam's (group, id) rows."""
    return [
        (f[0], f[1])
        for f in (line.split() for line in fam.read_text().splitlines())
        if f
    ]


def group_sizes(fam: Path) -> dict[str, int]:
    """Reference individuals per group in `fam`, by group name."""
    return dict(sorted(Counter(group for group, _ in read_fam(fam)).items()))


def assert_trio_absent(fam: Path, relatives: Iterable[str] = ()) -> None:
    """`ValueError` when `fam` lists an id of the GIAB trio (`TRIO_ID`) or one of
    `relatives` (the ids `ancestry.trio` found related to it). This is a check on the file
    the reference was written to, so it holds whatever the selection did."""
    banned = set(relatives)
    bad = [
        iid
        for group, iid in read_fam(fam)
        if TRIO_ID.search(iid) or TRIO_ID.search(group) or iid in banned
    ]
    if bad:
        raise ValueError(
            f"{fam}: the reference holds the trio or a relative: {bad[:5]}"
        )


def manifest(
    source: Mapping[str, Path],
    people_dropped: Counter[str],
    sites_dropped: Counter[str],
    sites_kept: int,
    fam: Path,
    pruned_bim: Path,
    extra: Mapping[str, Any],
) -> dict[str, Any]:
    """What a result states about the build that produced it: the package, its pinned
    checksums, what was dropped for which cause and the group sizes."""
    return {
        "panel": PACKAGE,
        "citation": CITATION,
        "sha256": {name: _sha256(path) for name, path in source.items()},
        "individuals_dropped": dict(people_dropped),
        "sites_dropped": dict(sites_dropped),
        "sites_lifted": sites_kept,
        "sites_pruned": len(pruned_bim.read_text().splitlines()),
        "groups": group_sizes(fam),
        **extra,
    }


def write_manifest(path: Path, data: Mapping[str, Any]) -> Path:
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    return path


def drop_individuals(out: Path, ids: Iterable[str]) -> None:
    """Remove the individuals `ids` from `out/pruned.{bed,bim,fam}` (plink2, offline)."""
    remove = out / ".remove.txt"
    gone = set(ids)
    remove.write_text(
        "".join(f"{g}\t{i}\n" for g, i in read_fam(out / "pruned.fam") if i in gone)
    )
    mounts = [(out, "/out", False)]
    _plink2(
        [
            "--bfile", "/out/pruned", "--remove", "/out/.remove.txt",
            "--make-bed", "--out", "/out/.dropped",
        ],
        mounts,
    )  # fmt: skip
    for ext in ("bed", "bim", "fam"):
        os.replace(out / f".dropped.{ext}", out / f"pruned.{ext}")
    remove.unlink()
    (out / ".dropped.log").unlink(missing_ok=True)
