# Contributing to Genokeeper

Thank you for helping. Genokeeper reads people's genomes, so one rule comes before all others.

## Never share genome data

No contribution, issue, pull request, commit message or log may contain a person's genome data:
genotypes, rsIDs with their alleles, findings, haplogroups, counts from a person's run, the output
of `genokeeper query`, `show`, `genotype`, `changes` or `dashboard`, or file names that carry a
kit or sample ID. Test data comes from a public sample (GIAB's HG002, HG003 and HG004, 1000
Genomes) or is invented, and says which. The genome-data guard (`scripts/check_no_genome_data.sh`)
refuses the common mistakes; it cannot read what a sentence says.

## Set up

```bash
git clone https://github.com/genokeeper/genokeeper.git && cd genokeeper
uv sync
git config core.hooksPath .githooks
```

The hooks run the genome-data guard before every commit and push. Developing needs no genome: the
test suite runs on fixtures it builds at test time. It does run some real tools, the ones CI
installs (`.github/workflows/ci.yml`):

- bcftools 1.25, samtools 1.25, htslib 1.25 (bgzip, tabix), seqtk 1.5, bwa 0.7.19 and mosdepth
  0.3.15 on `PATH`: `brew install bcftools samtools htslib seqtk bwa mosdepth` on a Mac; on
  Linux x86_64 the bootstrap installs them into `<lab>/tools/bin`, with bcftools, samtools and
  htslib 1.24 and mosdepth 0.3.14 (no newer mosdepth is built for htslib 1.25 there);
- rtg-tools 3.13 at `<lab>/tools/rtg-tools-3.13/rtg`, where `<lab>` is `$GENOKEEPER_HOME` or
  `~/genome-lab`, with an `rtg.cfg` that turns off its crash reports and usage logging.
  `bash scripts/bootstrap.sh` installs it there (with everything else); CI runs that
  script's `step_tools` (which brings Java on Linux) and `step_tools38`. Without rtg-tools, the
  five tests in `tests/test_calibrate_measure.py` that run `rtg vcfeval` error;
- WhatsHap's pinned image in Docker, for the phasing tests (CI pulls it at the digest
  `genokeeper.containers` pins).

Running the pipeline itself needs the whole bootstrap
([docs/reference.md](docs/reference.md#building-the-store)).

To keep private IDs (your kit or sample ID) out of every commit, list them, one extended regular
expression per line, in `.git/info/genome-private-ids`. That file is never committed.

## Before a pull request

Run what CI runs:

```bash
uv run basedpyright
uv run ruff check
uv run ruff format --check
uv run pytest -q -n auto
bash scripts/check_no_genome_data.sh --tracked
```

- Keep a pull request to one change, with a test that fails without it.
- Write code, comments, commit messages and pull requests in English.
- A new download is pinned by checksum: a sha256 written in the script, or the md5 its
  publisher lists when that is the only digest it gives (NCBI's, ClinVar's, Zenodo's and the
  cloud buckets' listings), never an md5 computed here; the one exception is `genokeeper demo`'s
  download, whose files' sha256 come from the release's manifest, itself pinned in the package
  (`demo/install.py`). HTTPS carries every download. A new tool runs in a container started with
  `--network none` (`run_container` in `src/genokeeper/containers.py`). Anything that sends data off
  the machine needs a row in README, "Privacy and network", and a reason it cannot run locally.
- A new data source or tool states its licence in `docs/reference.md`; terms a user must
  accept (non-commercial ones among them) also go in the README's "Terms you accept" and
  "Licence"; and if the repository carries any of its data, in NOTICE.

## Coding assistants

You may use coding assistants. Say in the pull request which parts a tool wrote. Run the checks
above (`uv run basedpyright`, `uv run ruff check`, `uv run ruff format --check`,
`uv run pytest -q -n auto` and `bash scripts/check_no_genome_data.sh --tracked`), read every
changed line, and be able to explain it: a pull request whose author cannot answer a reviewer's
question about its own code is closed. Issues and comments are written, or checked word by word,
by their author.

## Reviewing

Maintainers review a pull request from outside in a checkout with no genome data and no lab: the
git hooks, `uv run genokeeper` and an agent's project settings all run the checked-out code.

## Releasing

A release is one merged pull request that sets the version in `pyproject.toml` and
`CITATION.cff` and dates its section in `CHANGELOG.md`, then the tag `v<version>` on that commit
of `main`. The tag runs `.github/workflows/release.yml`: it refuses a tag that differs from the
version or a section still marked unreleased, publishes to PyPI by trusted publishing (the
`pypi` environment) and opens the GitHub release with that section as its notes, which Zenodo
archives under a DOI.

Before it, read ClinVar's classes per disease again, against the newest ClinVar VCF of the lab. The
list in the package goes out of date without a sign, as no refresh fetches it:

```bash
uv run python scripts/clinvar_disease_classes.py <lab>/clinvar/<date>/clinvar_GRCh38.vcf.gz > /tmp/classes.tsv
diff src/genokeeper/resources/clinvar_disease_classes.tsv /tmp/classes.tsv
```

Read each changed or new row on ClinVar's page before taking it: leave out a tumour finding (the
script drops a class every submission of which says somatic) or a class that rests on a drug, and say so in the file. The dates in the header
always differ; a new version (`vcv`) alone changes nothing.

Build the list of conditions again too, from the lab's newest ClinGen and GenCC files:

```bash
uv run python scripts/conditions.py <lab>/clingen/<date>/gene-validity.csv \
  <lab>/gencc/<date>/gencc-submissions.tsv > /tmp/conditions.tsv
diff src/genokeeper/resources/checks/conditions.tsv /tmp/conditions.tsv
```

A new condition prints `?` for its area and its Russian name: write both by hand, the name a medical
source uses where there is one. The script stops at a gene left without a condition; name one in
`src/genokeeper/resources/checks/genes.tsv`, with the reason.

The HG002 demo is published apart from a release, from the maintainer's machine, and no demo
file is attached to a release of this repository (Zenodo would archive it):

1. `python -m genokeeper.demo build` runs HG002 twice (ClinVar 20260503, then the lab's
   newest) into `<lab>/demo/hg002/`; it takes about a day and needs 125 GB free from an
   empty root (105 GB and a 20 GB margin), less what a resumed build's root already holds.
2. `python -m genokeeper.demo package OUT` writes the store, the three pages, the refresh log
   and `manifest.json` into an empty OUT, and refuses when a path of the maintainer's machine
   is in any of them. It prints the next three commands with the files named and quoted.
3. Publish those files by name, never `OUT/*`, which would upload whatever else OUT holds, to
   a release of their own, `hg002-<version>`, which is never replaced: an installed
   genokeeper keeps the pin it was built with. Then write the pin
   (`src/genokeeper/resources/demo/release.pin`: the release's URL and the manifest's sha256)
   and commit it before the wheel is built; `genokeeper demo` refuses any other manifest.
4. `gh workflow run pages.yml --repo genokeeper/genokeeper`, once the pin is on main, checks
   the manifest against the pin and the pages against the manifest, and deploys them to
   GitHub Pages. The share image `docs/demo/site/social.png`, when
   committed, is added to the site.

## Licence

Genokeeper is licensed under the GNU AGPL, version 3 or any later version. By contributing, you
agree that your contribution is licensed the same way.

## Conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md).
