# Genokeeper

Genokeeper analyses your own whole-genome sequencing (WGS) data on your own Mac. It takes the
raw FASTQ reads of a 30x WGS run, aligns them to GRCh38 and calls the variants with DeepVariant,
then reports ClinVar findings, carrier status, drug response (pharmacogenomics), polygenic
scores, haplogroups, repeat expansions and copy-number changes. It grades a small
variant's genotype with the error rate of its kind of call, measured on public reference samples
(Genome in a Bottle's HG002, HG003 and HG004). A DeepVariant call with no measured rate, such as
one outside those samples' truth regions, is marked "outside calibrated regions" and graded on
DeepVariant's own quality score.
`genokeeper refresh` grades your calls again on the newest releases of ClinVar, ClinGen, GenCC,
CPIC, ClinPGx and the GWAS Catalog and shows what changed. Nothing leaves your machine unless
you ask ([Privacy and network](https://github.com/genokeeper/genokeeper#privacy-and-network)).

> **Research and educational use only.** Not intended for diagnosis, prevention, prediction,
> prognosis or treatment; not a medical device, not CE-marked. Confirm any result in a clinical
> laboratory.

**Status:** alpha (0.5.x), one maintainer; a whole genome has been run in full only on Apple-silicon
Macs; until 1.0 a minor version may change commands and outputs, and from 1.0 on
[these stay](https://github.com/genokeeper/genokeeper/blob/main/docs/stable-interface.md). **Use:** the code is AGPL-3.0-or-later, but five
components the bootstrap fetches are non-commercial only, so the pipeline as a whole is for
non-commercial use ([Licence](https://github.com/genokeeper/genokeeper#licence)).

**Install from the repository, not from this package alone.** `pip install genokeeper`, on
Python 3.14, gives you the command-line tool, but building the lab it runs on (the pinned containers, reference
data and calibration samples) needs `scripts/bootstrap.sh` and the `docker/` folder of the
source checkout. Follow the
[Quick start](https://github.com/genokeeper/genokeeper#quick-start) instead:

```bash
git clone https://github.com/genokeeper/genokeeper.git
cd genokeeper
uv sync --locked
```

To look at what it reports before you sequence anything, `uvx --python 3.14 genokeeper demo` (macOS
or Linux, with [uv](https://docs.astral.sh/uv/getting-started/installation/)) downloads a public demo on
GIAB's HG002 (a store of about 690 MB; the folder takes about 880 MB) into `~/genokeeper-demo`, a folder
Claude Code or Codex can answer questions about, and writes its dashboard there. Keep `--python 3.14`:
DuckDB, which Genokeeper needs, has no ready-made package for Python 3.15 yet, and on 3.15 uv starts
compiling it instead, which takes many minutes. The same results are at
[genokeeper.github.io/genokeeper](https://genokeeper.github.io/genokeeper/).

Requirements, supported input (DNBSEQ-T7 or Illumina reads as FASTQ, BAM or CRAM, or a GRCh38 gVCF from
DeepVariant or DRAGEN, in this version), privacy and every network connection the tool makes are in the
[README](https://github.com/genokeeper/genokeeper#readme). Licence: AGPL-3.0-or-later.
