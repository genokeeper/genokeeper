# Genokeeper

[![CI](https://github.com/genokeeper/genokeeper/actions/workflows/ci.yml/badge.svg)](https://github.com/genokeeper/genokeeper/actions/workflows/ci.yml)
[![Licence: AGPL v3](https://img.shields.io/badge/licence-AGPL--3.0--or--later-blue.svg)](LICENSE)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/16523/badge)](https://www.bestpractices.dev/projects/16523)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24134245.svg)](https://doi.org/10.5281/zenodo.24134245)
[![runs on: macOS (Apple silicon)](https://img.shields.io/badge/runs%20on-macOS%20(Apple%20silicon)-lightgrey.svg)](#what-hardware-time-and-disk-space-does-it-need)

The current version is at [github.com/genokeeper/genokeeper](https://github.com/genokeeper/genokeeper).

<!-- release-notes:start -->
> **Research and educational use only.** Not intended for diagnosis, prevention, prediction,
> prognosis or treatment; not a medical device, not CE-marked. Confirm any result in a clinical
> laboratory.

Genokeeper analyses your own whole-genome sequencing (WGS) data on your own Mac. It takes the
raw FASTQ reads of a 30x WGS run, aligns them to GRCh38 and calls the variants with DeepVariant,
then reports ClinVar findings, carrier status, drug response (pharmacogenomics), polygenic
scores, haplogroups, repeat expansions and copy-number changes. It grades a small
variant's genotype with the error rate of its kind of call, measured on public reference samples
([Genome in a Bottle](https://doi.org/10.1038/sdata.2016.25)'s HG002, HG003 and HG004). A
DeepVariant call with no measured rate, such as one outside those samples' truth regions, is
marked "outside calibrated regions" and graded on DeepVariant's own quality score. When
you run `genokeeper refresh`, it fetches the newest releases of ClinVar, ClinGen, GenCC, CPIC,
ClinPGx and the GWAS Catalog and grades your calls on them again. An optional daily check tells you
when a newer release is out. It never runs the refresh for you.
<!-- release-notes:end -->

**Will it work for you today?**
- **Your files:** the reads of an original DNBSEQ-T7 run or of an Illumina run, about 30x, as a FASTQ pair. One BAM or
  CRAM of the whole run is taken too (a CRAM with its reference FASTA), but no whole genome has been
  run that way yet. Without reads, one person's GRCh38 gVCF from DeepVariant or DRAGEN gives a smaller
  run ([what it leaves out](docs/reference.md#calls-from-a-gvcf)). Not a plain VCF
  or another caller's, not a 23andMe-style file.
- **Your machine:** a Mac with Apple silicon and 48 GB of memory, 1 TB of free disk, about 1.5 TB of
  downloads and several days.
- **No match?** [How Genokeeper compares](#how-genokeeper-compares) names tools that take other
  files or ask for less memory.
- **No genome?** [Open the HG002 dashboard](https://genokeeper.github.io/genokeeper/dashboard.html):
  the results of a public reference genome, in your browser, with nothing to install.

**Status:** alpha (0.5.x), one maintainer; a whole genome has been run in full only on Apple-silicon
Macs; until 1.0 a minor version may change commands and outputs ([CHANGELOG](CHANGELOG.md)),
and from 1.0 on [these stay](docs/stable-interface.md). **Use:** the code is
AGPL-3.0-or-later, but five components the bootstrap fetches are non-commercial only, so the
pipeline as a whole is for non-commercial use ([Licence](#licence)).

**As far as we know, a first.** In a search for prior art on 2026-11-14 we found no other
open-source personal-genome tool that shows, on each measured genotype call, the chance it is
wrong as measured on Genome in a Bottle samples in its own calibration runs, next to an evidence
level that quotes the curator. Nor one that combines this with calling the raw reads on your own
machine, grading the same calls again on new releases with a diff per result, plain-language
explanations labelled with the model and the sources they were written from, a command an AI
agent can query, and a public demo built from a reference sample's own reads.

**Try it without your genome.** With [uv](https://docs.astral.sh/uv/getting-started/installation/) installed, on macOS or Linux:

```bash
uvx --python 3.14 genokeeper demo
```

Keep `--python 3.14`: DuckDB, which Genokeeper needs, has no ready-made package for Python 3.15 yet, and
on 3.15 uv starts compiling it instead, which takes many minutes.

It downloads the published HG002 demo, the findings store of a GIAB reference sample (about
690 MB), into `~/genokeeper-demo`, which then takes about 880 MB on disk: the store and a copy of
its results for each run. The manifest is checked against the sha256 the package pins and each file
against the manifest, and a line says so once they match. It then writes the dashboard there, which
takes a few minutes, and ends with where the dashboard is, how to ask Claude Code or Codex about it,
and questions to try (`<home>` stands for your home folder):

```text
genokeeper demo: wrote <home>/genokeeper-demo
The dashboard, to open in a browser: <home>/genokeeper-demo/dashboard.html
To ask Claude Code or Codex about HG002:
  cd <home>/genokeeper-demo && uv sync
  claude    # or: codex, and trust the folder: that turns its web search off
Questions to try:
  1. Is HG002 a carrier of anything their children could inherit?
  2. How would HG002 respond to clopidogrel, which CYP2C19 activates?
  3. List every change the last ClinVar update brought, below the default thresholds too.
```

In that folder, type `uv sync --python 3.14` for the same reason.

The same results are online at
[genokeeper.github.io/genokeeper](https://genokeeper.github.io/genokeeper/).

**Nothing leaves your machine unless you ask.** Genokeeper has no telemetry, no analytics and
no crash reporting. The pipeline never uploads your reads, genotypes or findings. The
aligner and its helpers (bwa, samtools, bcftools, mosdepth) run on your machine and, as far as
we know, open no connection of their own; no test checks this. Every other tool that reads your
data runs in a container with no network, and a test checks that a run's own Python process
opens no connection.
Two optional features send finding data out, and only when you use them: the `genome-ask` skill,
to the company behind the agent you ask (Anthropic with Claude Code; OpenAI, or the provider you
set, with Codex), and `genokeeper explain`, to Anthropic, or to OpenAI if you choose a `gpt-`
model.
[Privacy and network](#privacy-and-network) lists every connection the tool makes and how to
check the claim yourself.

**Supported input (this version):** the reads of an original DNBSEQ-T7 run, as tellmeGen delivers
it, for example, or of an Illumina run, about 30x: one pair of FASTQ files (`*.fq.gz` or `*.fastq.gz`), or one
BAM or CRAM that holds every read of the run, whose reads are written back as a FASTQ pair and
aligned again ([Reads from a BAM or CRAM](docs/reference.md#reads-from-a-bam-or-cram)). Each
sequencer's reads are called with a model of their own and graded with error rates measured on its
own calibration samples; Illumina's come from a NovaSeq 6000, and a result whose kind was not
measured on Illumina is not assessed and says so. Reads from any other sequencer are refused with
the reason. Without reads, one person's GRCh38 gVCF
from DeepVariant or DRAGEN gives a smaller run: its genotypes carry no measured error rate, and whatever
is read from the alignment is not assessed
([Calls from a gVCF](docs/reference.md#calls-from-a-gvcf)).

**Requirements:**
- a Mac with Apple silicon and 48 GB of memory or more: give Docker 16 GB of it. Each heavy step
  has run within that on a public genome, on a Mac or a Linux PC, but not all in one run. The
  search for insertions comes closest, with about 2.6 GB to spare. If it runs out of memory, the
  report says that insertions were not assessed: give Docker more memory and run again. A Mac
  with Apple silicon is the only platform a whole genome has been run and calibrated on in full. On
  Linux x86_64 one public genome has been run to a part of the results, under WSL2
  ([On Linux x86_64](#on-linux-x86_64)); Intel Macs and Linux on arm64 are tracked in
  [#48](https://github.com/genokeeper/genokeeper/issues/48);
- about 1.5 TB of downloads, and 1 TB of free disk at the peak; about 0.85 TB stays after
  calibration, and about 0.5 TB once you free what may go
  ([Freeing disk](docs/operations.md#freeing-disk) adds it up);
- several days of mostly unattended downloading and computing before the first graded result;
- optional: [Claude Code](https://claude.com/claude-code) or [Codex](https://github.com/openai/codex), for
  the `genome-ask` skill and `genokeeper explain`. Both use your own login, so they count against your
  plan's usage, or are billed per token if the agent runs on an API key. Cursor,
  GitHub Copilot, Gemini CLI, Antigravity, OpenCode and other agents are not tried.

[Quick start](#quick-start) takes a fresh Mac from nothing to the dashboard, step by step. The
maintainers' detail (each tool, each calibration measurement, how a run and a refresh behave)
is in [docs/reference.md](docs/reference.md).

## See it

Except the HG002 demo at its end, everything in this section is made from an invented genome,
not anyone's results.

**Ask your agent.** The `genome-ask` skill answers questions about your genome in a Claude
Code or Codex session from `genokeeper query`. Every claim comes with how reliable the genotype is and how
strong the evidence behind it is. The skill never chooses a drug or a dose for you. Here is a
real, unedited Claude Code session on the invented genome:

![A Claude Code session: the genome-ask skill answers which painkillers the invented genome's CYP2D6 and CYP2C9 results affect, with each result's reliability and evidence](docs/demo/genome-ask.gif)

Other research questions it answers the same way, about what the store holds and how reliable
each result is:
- "Which carrier findings does the store hold, and how reliable is each?" It lists the carrier
  findings, how sure each genotype is, and the genes this run could not assess.
- "What does the store hold on heart disease, and how strong is the evidence?" It gives the
  ClinVar findings and the polygenic scores, each score as a percentile with its population and
  its predictive power.
- "Which genotype does the store hold at the factor V Leiden site, and how reliable is that
  call?" It reports the genotype at the site, from `genokeeper genotype`.
- "What changed since the last update?" It reports what the last refresh graded again, from
  `genokeeper changes`.

**The dashboard.** `genokeeper dashboard` writes one static page of every finding, with the
research-only intended use stated above its heading. It opens with four groups: what to show a
doctor, what to show whoever prescribes your medicines, what matters for family planning, and what
is only of interest. Below them is a 3x4 matrix of thresholds,
genotype reliability down the side and strength of evidence across, each cell counting the
findings it keeps and choosing them on a click; topic chips; and a search box.
Below the list, the page counts what the chosen cell hides and why. A second tab, Medicines, answers
by a medicine's name, in English or Russian, and says plainly when its gene was not read.
A third, What was checked, answers "did you look for this disease, and how well?" for some 500 conditions.
The Doctor sheet is a page to print for a doctor, and the Guide explains
the words of the page and what it leaves out on purpose.

A whole genome yields thousands of candidate findings, and most rest on an uncertain genotype or
weak evidence. Each finding carries two measures:
- how likely its genotype is wrong, measured on reference samples;
- how strong the evidence behind its claim is.

**The HG002 demo.** The same pipeline run on GIAB's HG002, a public reference genome, is at
[genokeeper.github.io/genokeeper](https://genokeeper.github.io/genokeeper/). In the matrix's
loosest cell, any genotype and any evidence, HG002 has 409 results; at the default thresholds,
83 remain, and 5 at high reliability and strong evidence. The site shows what a newer ClinVar
release changed and how often each kind of call is wrong, with the samples it was measured on.
`uvx --python 3.14 genokeeper demo`, at the top of this page, puts the same store in a folder you can ask
questions about.

![The HG002 demo's landing page: one opened result beside the headline counts](docs/demo/hg002-landing.png)

![The HG002 demo's dashboard: the threshold matrix at its default, medium or better and moderate or more, what stands out, and the first results with their generated plain-language titles](docs/demo/hg002-dashboard.png)

An open row shows its genotype, its evidence and sources, and, once `genokeeper explain` has run,
a short gist and a plain-language explanation. The page labels both with the model that wrote
them and the sources it was given.

The invented genome below, made to touch every topic, shows 2,405 findings in the loosest cell
and 18 at the default thresholds.

![The demo dashboard: the chosen cell moves from the matrix's loosest to the default, the count falls from 2,405 findings to 18, then two rows open with explanations written by a language model](docs/demo/dashboard.gif)

To try the page yourself, download [docs/demo/dashboard.html](docs/demo/dashboard.html) and open
it in a browser. It loads nothing from the network.

![The demo dashboard at its default thresholds: the topic chips, the threshold matrix, what stands out and the first findings with genotype-reliability and evidence bars](docs/demo/dashboard.png)

**Language.** Text is in English by default. The dashboard holds English and Russian, with an EN / RU
switch at the top that works offline and remembers your choice where the browser allows it.
`GENOKEEPER_LANG=ru` (or `--lang ru` on `dashboard` and `explain`) sets the language the dashboard
first opens in, and the language of the explanations and the update notices. The skill answers in the language you ask in.

## Quick start

From a fresh Apple-silicon Mac to the dashboard and the agent skill, in the order that works.
Your FASTQ goes through a first `genokeeper run` before the reference samples are fetched, so
that you know it passes the checks before 600 GB of downloads. Times are rough, for a recent Mac that meets the requirements; downloads take as long as your connection
makes them. Every download step can be rerun: it resumes a cut transfer and skips what is done.
Read [Terms you accept](#terms-you-accept) before step 5.

**1. Prerequisites.**
- Xcode's command line tools (`xcode-select --install`) and [Homebrew](https://brew.sh).
- uv: `brew install uv`. The bootstrap does not install it.
- Rosetta (`softwareupdate --install-rosetta`): eight of the pinned images are published for
  Intel (linux/amd64) only.
- [Docker Desktop](https://www.docker.com/products/docker-desktop/), running for every step
  below. In Settings, Resources, give it 16 GB of memory or more. In Settings, General, keep
  "Use Rosetta for x86_64/amd64 emulation on Apple Silicon" on.
- Optional: [Claude Code](https://claude.com/claude-code) or [Codex](https://github.com/openai/codex), for step 10's skill and `explain`.

#### On Linux x86_64

For trying out, not yet for a whole result. One public genome (HG003) has been run, under WSL2 on
Ubuntu 24.04 with rootless Docker, everything held to 16 GB of memory. The run ended normally and
wrote its results, but it reused the alignment and the calls made earlier on that PC: no
genome has gone from FASTQ to results there in one run.
- **What you can expect today:** the alignment and calls, the error rates of small variants (after
  `genokeeper calibrate --only small_variants`, which has been run there), ClinVar findings,
  drug response, part of the polygenic scores, the mitochondrial haplogroup, single-gene traits, research
  associations and predicted variants.
- **What you cannot:** repeats, SMN1, the Y haplogroup, deletions, copy number, insertions, paralogs, Lp(a), HLA,
  blood groups and ancestry were "not assessed". They need calibration tables that nobody has built on Linux; whether
  `genokeeper calibrate` builds them there is untested. The 27 research scores failed for lack of memory.
- **Not tried there:** the bootstrap from start to end, a run from a gVCF, and the daily check's timer on a real
  machine. How much memory is enough is not known: 16 GB for the whole run was not.

[The full record](docs/reference.md#what-has-been-run-on-linux-x86_64) names each step. In place of step 1:
- `curl`, `git`, `tar` and [uv](https://docs.astral.sh/uv/getting-started/installation/).
- [Docker Engine](https://docs.docker.com/engine/install/), usable without `sudo`: `docker info`
  must answer as your user. Membership of the `docker` group does that and gives root on the
  machine; [rootless Docker](https://docs.docker.com/engine/security/rootless/) does it without.
  Containers use the machine's own memory, and no image needs emulation.
- Nothing else to install: the bootstrap puts bcftools, samtools, htslib, seqtk, bwa, mosdepth,
  unzip and Java into the lab at pinned versions, without root. Put them on PATH in your shell
  profile (it prints this line with your lab's folder):

```bash
export PATH="$HOME/genome-lab/tools/bin:$PATH"
```

Under WSL2, keep the checkout and the lab in the Linux file system, not under `/mnt/c`.

**2. Clone and install.** uv fetches the Python the project pins.

```bash
git clone https://github.com/genokeeper/genokeeper.git && cd genokeeper
uv sync
git config core.hooksPath .githooks
```

The hooks run the genome-data guard before every commit and push, so your data cannot be
committed by mistake.

**3. Choose where the lab goes.** The lab is the folder of tools, references and reference
samples; the bootstrap fills `~/genome-lab/`. To put it on another disk, set
`$GENOKEEPER_HOME` in your shell profile now. Every command reads it. Set it before step 5: the
lab records absolute paths, so moving it later is not supported.

```bash
echo 'export GENOKEEPER_HOME=/Volumes/Data/genome-lab' >> ~/.zshrc && source ~/.zshrc
```

Your run's own outputs (the store, the alignment, the dashboard) go to `reports/` inside the
checkout, so clone onto a disk with room for your FASTQ pair and about 100 GB more.

**4. Put your reads in `data/raw/` and check their platform.** Exactly two FASTQ files,
`*.fq.gz` or `*.fastq.gz`, from a DNBSEQ-T7 or an Illumina run. The run pairs them in name order, so read 1's
file must sort first (`…_1.fq.gz`, `…_2.fq.gz`). A delivery split into lanes is concatenated
into one pair first, the lanes in the same order on both sides, and the lane files kept outside
`data/raw/` (gzip files concatenate into a valid gzip file):

```bash
mkdir -p data/raw
cat L01_1.fq.gz L02_1.fq.gz > data/raw/genome_1.fq.gz
cat L01_2.fq.gz L02_2.fq.gz > data/raw/genome_2.fq.gz
```

Without FASTQ, one BAM or CRAM that holds every read of the run works too: put it alone in
`data/raw/`, or name it with `--reads`. A CRAM also needs `--reference`, the FASTA its provider
aligned to, for the check below too: without it the run asks for the flag and judges no read.
[Reads from a BAM or CRAM](docs/reference.md#reads-from-a-bam-or-cram) says what is
checked, how long it takes and how much disk it needs.

With calls and no reads, `genokeeper run --gvcf FILE` (experimental) builds a run from one person's GRCh38
gVCF from DeepVariant (or put the file alone in `data/raw/`) or, with `--sex male|female`,
from DRAGEN (its `*.hard-filtered.gvcf.gz`). A plain VCF, another caller's
file or another build is refused in one line. With a BAM or CRAM, use `--reads`: reads give
everything a gVCF gives, measured error rates, and what a gVCF cannot.
[Calls from a gVCF](docs/reference.md#calls-from-a-gvcf) lists what such a run leaves out.

Then check, in seconds and before any download, that the reads come from the platform this
version supports. With nothing else installed yet, the first run checks read 1's first 100,000
reads and stops. Of a BAM or CRAM it checks the first 100,000 records, and needs samtools and
seqtk for that. Step 5 installs both; to check now on a Mac, run `brew install samtools seqtk`
first.

```bash
uv run genokeeper run
```

On a DNBSEQ-T7 it goes on to say the gnomAD table of step 5 is missing, which is expected now.
Reads from another platform are refused with what they are instead (see
[Troubleshooting](docs/operations.md#troubleshooting)), so you find out before any download.

If the delivery has a 23andMe-format genotype file (`*.txt`, not `*.vc.txt`), put it beside
the FASTQ: the run checks the sample's identity against it, and records "not checked" without
it.

**5. Bootstrap the lab.** It installs the command line tools (through Homebrew on a Mac), pulls or
builds the pinned container images, and downloads the references and knowledge bases. It
streams gnomAD's 0.88 TB once to build a table of a few GB. Hours at 100 MB/s, a day or more on
a slower line.

```bash
bash scripts/bootstrap.sh --check   # what is missing; changes nothing
bash scripts/bootstrap.sh --with-gnomad --with-vep --with-masked-reference --with-sv --with-typing
```

`--check` lists every missing file of every step, whatever `--with-…` flags you give it, and
exits 0. The one exception is the two publication sources (LitVar2's variants file and
ClinVar's citations, about 2.2 GB, used for no grading): they are listed and fetched only with
`--with-publications`. A line that ends "(run with --with-vep)" says which flag fetches the file; it reads
the same when you gave that flag. The lines for the reference samples (HG002, HG003, HG004 and
their truth sets) name no flag: they belong to step 7. It checks the container images only
while Docker is running.

Leave out `--with-hg002` and `--with-hg004` for now: step 7 fetches those samples, once your own
reads have passed step 6.

**6. First run: alignment and QC.** Step 5 must be complete: `run` refuses without the gnomAD
table that `--with-gnomad` builds, and names the flag. The run checks that the reads come from
a T7 or an Illumina sequencer, aligns them with bwa to GRCh38 (about 5 to 6 hours, a rough estimate, not measured by
the code), refuses a sample whose alignment fails the QC gate (depth, mapping, duplicates,
insert size, contamination). With no calibration table yet it then stops with exit code
2. That is expected: "this run is aligned (… bases) and keeps that; the calibration table at …
is not calibrated". The alignment is cached, and step 9 does not repeat it.

```bash
uv run genokeeper run
```

**7. Fetch the reference samples.** HG003's FASTQ (147 GB, kept until step 8 cuts it down),
HG002's two libraries (300 GB read, one file of about 150 GB on disk at a time, about 170 GB of
cut-down reads kept), HG004's library (144 GB read whole, then cut down) and GIAB's truth sets
for the three:

```bash
bash scripts/bootstrap.sh --with-calibration --with-hg002 --with-hg004
```

Then align them, each like a run (hours apiece):

```bash
uv run python -m genokeeper.calibrate.hg002 align pcrfree  # HG002 PCR-free: aligned and called
uv run python -m genokeeper.calibrate.hg002 align pcr      # HG002 PCR: aligned only
uv run python -m genokeeper.calibrate.hg002 align hg004    # refused unless HG004 shows as female
uv run python -m genokeeper.calibrate.hg002 accept hg004   # accepted at SNP F1 0.99 or more
```

**8. Calibrate.** It builds every calibration table in order. The first, `small_variants`,
cuts HG003 down to 120 billion bases (about 39x), deletes the 147 GB download, aligns and calls HG003, and scores
it against GIAB's truth. The others measure the structural, repeat, copy-number, sex-dosage and
typing calls on the aligned samples. A table whose inputs are missing is skipped with one line
naming the command that supplies them (exit code 3, or 2 when it built none); a rerun builds only what is still stale.
Expect a day or more.

```bash
uv run genokeeper calibrate
```

A shorter path to a first result: in step 7 fetch only `--with-calibration` and skip the
`align` commands, then run `uv run genokeeper calibrate --only small_variants`. The run then
grades the small variants, and every structural, repeat, copy-number, sex-dosage and typing
statement reads "not calibrated" until the rest is done. It saves about 450 GB of downloads.

**9. Second run.** It reuses the alignment, then calls, phases, annotates and grades
everything into `reports/genokeeper.duckdb`, printing the identity verdict and an accounting of
every source. Most of a day. SpliceAI is the slowest part, and its time grows with the number
of your variants in the genes it scores: the code measured one SpliceAI process at 1,224 s on
1,757 of HG003's sites, and four at 597 s (`src/genokeeper/annotate/vep.py`). A run starts one
SpliceAI process per three of its threads.

```bash
uv run genokeeper run
```

**10. Read the results.**

```bash
uv run genokeeper dashboard   # writes reports/dashboard.html; open it in a browser
uv run genokeeper query       # the findings at the default thresholds
```

For the agent skill, start Claude Code (`claude`) in the checkout, or Codex (`codex`, and trust
the folder), and ask in plain words, for example: "Which carrier findings does the store hold, and how reliable is each?" The skill
sends the `genokeeper query` answers it reads to Anthropic through your Claude Code session, or, if you ask through
Codex, to OpenAI or the provider you set in it.
The optional `genokeeper explain` sends findings to Anthropic, or to OpenAI for a `gpt-`
model. No other step sends your data off the machine.

**11. The daily update check (optional).** It notifies you when a source has a newer release,
and once when a source could not be checked for three days.
It never fetches or grades anything: you run `uv run genokeeper refresh` when you choose.

```bash
brew install terminal-notifier       # open its app once for the permission prompt
uv run genokeeper schedule install
```

Approve the agent once under System Settings → General → Login Items & Extensions → "Allow in
the Background". On Linux, `schedule install` alone sets up a systemd user timer; it sends no
notification, and `genokeeper changes` and the dashboard show what the check found.

## Commands

Each command prints its options with `--help`.
[What stays the same from version 1.0 on](docs/stable-interface.md) names the commands and options that keep working. The ones
a new user meets:

| Command | Does |
|---|---|
| `run` | aligns, calls and grades `data/raw/`'s FASTQ pair into the store. `--fastq1` and `--fastq2` name other files (both or neither); `--reads FILE` takes a BAM or CRAM of the whole run in their place, and `--reference FASTA` the FASTA a CRAM was compressed against; `--gvcf FILE` (experimental) takes one person's GRCh38 gVCF from DeepVariant or DRAGEN in place of the reads, for a run without measured error rates or anything read from the alignment; `--clinvar38 PATH` grades on that ClinVar GRCh38 VCF instead of the newest in the lab; `--genotypes PATH` names the 23andMe-format file; `--sex male\|female` overrides the sex read from chrX depth, and is required with a DRAGEN gVCF; `--threads N` |
| `query`, `show`, `genotype` | read the store: the findings at the filters, one statement in full, the answer at a gene's or marker's sites; `--json` prints what the skill reads |
| `dashboard` | writes `reports/dashboard.html` |
| `demo` | downloads the public HG002 demo into `~/genokeeper-demo`, checks it, and writes its dashboard; `--dir PATH` names another folder |
| `explain` | asks Claude Code, or Codex for a `gpt-` model (experimental), for a plain explanation of each finding not explained yet; `--dry-run` prints every prompt and the call count and sends nothing |
| `refresh` | fetches the newest knowledge-base releases and grades your calls on them; `--explain` also explains the new findings |
| `changes` | what changed between two snapshots (one per run). By default it compares the latest run with the previous refresh's run; `--base RUN_ID` compares with another snapshot, `--run RUN_ID` picks the newer one. It lists only what entered or left the trusted findings; `--all` lists every change |
| `check-updates` | the update check by hand; `--notify` sends the notification |
| `schedule install`, `schedule uninstall` | the daily update check |
| `calibrate` | rebuilds every stale calibration table; `--only NAME` builds one (`small_variants`, `hg002_cells`, `stage3`, `deletions`, `cnv`, `insertions`, `paralogs`, `foundation`, `slice3f`, and `ancestry_fine` once `build-fine-panel` has run), `--report` prints what each measured |
| `build-faf` | builds the gnomAD table (`bootstrap.sh --with-gnomad` runs it). With no option it streams each chromosome the table lacks or whose source changed; `--chrom chr1` (repeatable) builds that chromosome; `--check` lists the chromosomes the table lacks and uses no network |

`run` and `query` print the run id (`run <id>`).

## Terms you accept

The repository's own code is AGPL (see [Licence](#licence)). The tools and data the bootstrap
fetches keep their own terms, and you accept them by running the bootstrap. No step asks you to
click through them, so read these first:

- **Aldy** calls CYP2D6 and CYP2B6. Its licence, from the Indiana University Research and
  Technology Corporation (IURTC), permits non-commercial research only. It excludes clinical
  trials and diagnostic use without IURTC's written consent, and forbids processing data for a
  third party or distributing the software. Running the lab on someone else's genome for them
  is processing for a third party. The bootstrap builds Aldy's image from `docker/`; after that,
  this prints the licence:

  ```bash
  docker run --rm --network none "$(uv run python -c 'from genokeeper.containers import IMAGES; print(IMAGES["aldy"])')" aldy license
  ```
- **SpliceAI's models and scores** are CC BY-NC 4.0: non-commercial use only. The bootstrap
  builds SpliceAI's image with them.
- **The PGS Catalog's scoring files** come under each score's own terms: cite the score's
  publication, follow its authors' restrictions and EBI's terms of use. Each score's terms are
  in `src/genokeeper/resources/pgs/scores.toml` (`licence`).
- **ClinPGx's annotations** are under CC BY-SA 4.0, by the licence file in the download of
  2026-12-05, which also says the data may not be sold.
- **StellarPGx** (a third CYP2D6 caller) is MIT-licensed.
- **hmmix** (the Neanderthal share) ships the GPL-3.0 text in its wheel, while PyPI and its
  repository say MIT. It runs here for you and is never redistributed.
- **Docker Desktop** has its own terms, which it shows the first time it starts; you accept them
  there.

Other non-commercial terms apply to REVEL's scores, AlphaMissense's predictions and Scramble;
[Licence](#licence) lists them, and
[docs/reference.md](docs/reference.md#building-the-store) gives every tool's terms.

## Keeping it up to date

**The knowledge bases.** Run `uv run genokeeper refresh` when you want new releases, for example
when the daily check notifies you. It fetches each source's newest file, runs `genokeeper run`
only when a grading input, a calibration table or Genokeeper's own code changed, and shows the result in the dashboard's Changes tab and in
`genokeeper changes`. For a new ClinVar release it never re-aligns or re-calls your reads, nor
runs VEP and SpliceAI again. After Genokeeper's own code changed, its run redoes every step the
change touched, which can be any of them, VEP and SpliceAI included. The pinned tools and data
(gnomAD, the PGS Catalog, VEP, PharmCAT and others) are reported when newer, never applied: they
change only with a new version of Genokeeper.

**Genokeeper itself.**

```bash
git pull
uv sync
bash scripts/bootstrap.sh --with-gnomad --with-vep --with-masked-reference --with-sv --with-typing
uv run genokeeper calibrate
uv run genokeeper run
```

The bootstrap, run again with the flags you used, fetches or builds only what the new version
pins differently. A new version can change the pipeline (a tool, an image, a flag). Each
calibration table records the pipeline it was measured on, so a change makes it stale. `run`
then refuses while the small-variant table is stale, naming `genokeeper calibrate`; a stale
table for another kind of call leaves those statements unassessed. `genokeeper calibrate`
rebuilds only the stale tables and says "current" for the rest. If the change touched your own
steps, the run redoes only those; a changed aligner re-aligns.

After a change to the variant caller (DeepVariant's image, checkpoint or command line), no
calibration table uses calls the old caller made ([BR-043](docs/bugs/BR-043.md)): the tables
measured on them read stale, and `genokeeper calibrate` refuses naming the library to call
again. `uv run python -m genokeeper.calibrate.hg002 recall <library>` calls that library's
recorded alignment again, with nothing re-aligned and no download (hours per library). For
HG004, run `accept hg004` after it. Then run `genokeeper calibrate` again.

## Freeing disk

Where the space goes, the peak, and what may be deleted once calibration is done:
[docs/operations.md](docs/operations.md#freeing-disk).

## Uninstall

The commands that remove the daily check, the images and the lab, and what to delete by hand:
[docs/operations.md](docs/operations.md#uninstall).

## Troubleshooting

Docker memory, Rosetta, reads from another platform, a QC refusal, disk running out, and
`bootstrap --check` after step 5: [docs/operations.md](docs/operations.md#troubleshooting).

## Privacy and network

Genokeeper has no telemetry, no analytics, no crash reporting and no account. The list below is
every connection it makes, followed by the evidence that the rest of it makes none.

**Offline by construction.** Once the bootstrap has built the lab, these commands work with the
network off: `genokeeper run`, `query`, `show`, `genotype`, `changes` and `dashboard`.
- bwa, samtools, bcftools and mosdepth read your reads and calls on the host, as installed by
  Homebrew or, on Linux, from conda-forge and bioconda. A run from a BAM or CRAM
  (`run --reads`) adds seqtk, from the same source, which counts the reads of the FASTQ pair
  samtools writes from your file. As far as we know, none of the five makes a network call
  of its own here. One case is known where samtools and mosdepth could: decoding a CRAM's
  reads, each looks for the reference in `REF_PATH`, which can name a server, when the
  index of the reference it is given lacks a contig. Every call here that decodes a CRAM's
  reads names its reference; the calls that only check a file, read its header or index it
  name none, since they decode no read. For `run --reads` that reference comes with an
  index made afresh from the FASTA you give. Every other call uses the lab's FASTA and
  trusts the index the bootstrap wrote beside it. Tests check the reference argument of
  some of these calls, and that `run --reads` finds its reference with `REF_PATH` pointing
  elsewhere (`tests/test_reads.py`, `tests/test_paralogs.py`, `tests/test_insertions.py`).
  No test watches a host tool's sockets.
- Every other tool that reads them runs in a pinned container started with
  `--network none --pull never`. Genokeeper starts each such container in one place:
  `run_container` in `src/genokeeper/containers.py`, tested in `tests/test_containers.py`.
- The two Nextflow pipelines, pgsc_calc and StellarPGx, start their tasks' containers
  themselves. Nextflow itself runs on the host, on the Java the bootstrap put in the lab,
  with `NXF_OFFLINE` set; each task gets `--network none`, and
  `check_containment` reads every task's launch line after the run and refuses results whose
  container lacked the flag (`src/genokeeper/prs/pgsc.py`, `src/genokeeper/pgx/stellarpgx.py`).
- VEP runs with `--offline` on its local cache.
- `test_a_run_opens_no_network_connection` (in `tests/test_pipeline_invariants.py`) runs the
  pipeline of `genokeeper run` on a mini genome, with its containers and several tool calls
  faked, and refuses every name lookup and connection made through Python's `socket`
  module. The run completes and attempts none. That is all the test proves. It does not see
  a subprocess's sockets: not those of the host tools above, and not those of the
  containers, which it replaces. The containers rely on `--network none`, which
  `tests/test_containers.py` checks on the `docker run` command line. It does not see a
  connection a C library opens inside the Python process either (BR-071): pysam reads VCF,
  FASTA and index files there, each a local path, and the only CRAMs it opens are the
  calibration's public libraries, each with its reference named.
- The dashboard is one static page whose Content-Security-Policy is `default-src 'none'`, so it
  can load nothing. A PubMed link opens only when you click it.

**What goes out, and when:**

| Command | Goes to | Sends |
|---|---|---|
| `bash scripts/bootstrap.sh` | the download hosts of the tools and references ([docs/reference.md](docs/reference.md#building-the-store)) | requests for public files, each checked by its checksum; Homebrew runs with `HOMEBREW_NO_ANALYTICS=1`, and rtg-tools runs with crash reports and usage logging off |
| `genokeeper refresh` | the same public release hosts | requests for public files |
| `genokeeper build-fine-panel` | `media.githubusercontent.com` and `raw.githubusercontent.com` (AADR's Human Origins package on the Poseidon mirror), `hgdownload.soe.ucsc.edu` (the hg19 to hg38 and hg18 to hg38 chains) and `ftp.ncbi.nlm.nih.gov` (GEO series GSE23636, over HTTPS) | requests for eight public files (the package's `.bed` and `.bim` from the first host, its `.fam` and `.janno` from the second, the two chains from UCSC, the cohort's map and genotypes from GEO), each checked by its pinned sha256 |
| `genokeeper build-faf`, which `bootstrap.sh --with-gnomad` runs | `storage.googleapis.com` (gnomAD's public bucket) | requests for the gnomAD v4.1 joint sites files and their size and md5 |
| `python -m genokeeper.calibrate.hg002 fetch`, which `bootstrap.sh --with-hg002` and `--with-hg004` run | `ftp.sra.ebi.ac.uk` (ENA) for HG002; `ftp.cngb.org` (CNGB) for HG004, which redirects each request to `dbftp.genomics.cn`. The fetch follows a redirect, over HTTPS only, to whichever host the origin names | requests for the public reads of the reference samples |
| `genokeeper check-updates`, and the daily check if you install it (`genokeeper schedule install`) | the release endpoints of ClinVar, ClinGen, GenCC, ClinPGx, the GWAS Catalog, MedlinePlus, LitVar, CGD, the PGS Catalog, gnomAD and CSpec, and GitHub's release API | version requests, with no sample, run or user identifier |
| `genokeeper demo` | GitHub: the release of `genokeeper/hg002-demo` the package pins | requests for the demo's manifest (checked against the sha256 the package pins), store and refresh-log record (each against the manifest) |
| `python -m genokeeper.demo build` (maintainer only) | NCBI's ClinVar archive | requests for ClinVar 20260503, its `.md5` and its `.tbi` |
| `genokeeper explain` or `genokeeper refresh --explain` (opt-in) | Anthropic, through your own Claude Code login; OpenAI, through your own Codex login, for a `gpt-` model | for each finding and watch item (a borderline repeat, an SMN1 silent-carrier marker) not yet explained: its gene, variant, your genotype and the claim (`--dry-run` prints every prompt first) |
| the `genome-ask` skill, if you ask questions through Claude Code or Codex (opt-in) | Anthropic, through your own Claude Code session; OpenAI, or the provider you set, through your own Codex session | the `genokeeper query`, `show`, `genotype` and `changes` answers the agent reads in order to answer you |

Nothing in the table runs on its own except the daily check, which you install yourself. The
last two rows are the only ones that send finding data, and only when you ask a question or run
`explain`.

Every row that downloads follows redirects, so a host named above can pass a request on to
another host of its choosing: the bootstrap's curl runs with `-L`, the reference samples'
fetch with `-L` held to HTTPS, and the other commands fetch with Python's `urlopen` (through `genokeeper.net`, which
checks certificates against the operating system's trust store), which follows them. The one redirect known today is CNGB's, in its row. Each request is still only
a request for a public file.

Certificate checks. Python's downloads verify the server's certificate with the operating
system's trust store. On macOS the system does the verifying: when a server does not send its
full chain it may fetch the missing certificate from the certificate authority's own server
(plain HTTP, port 80), and it may ask the authority whether a certificate was revoked. Such a
request shows that authority this machine's address and which certificate is being checked,
never anything about a genome. Observed: given only a host's own certificate, macOS connected
out on port 80 for the missing one; in ordinary use of the commands no such connection was seen,
because the servers send their full chains. Not established: whether macOS also makes
revocation requests here. On Linux verification reads local files only.

**Without a language model.** Nothing needs one.
- The dashboard shows every finding with its sources, and leaves the explanation empty until
  you run `genokeeper explain`.
- `query`, `show` and `genotype` print the store's data as it is.

**Your data and git.** `data/raw/` and `reports/` never enter git: `.gitignore` excludes them,
and the genome-data guard (`scripts/check_no_genome_data.sh`, run by the hooks of step 2 and in
CI) refuses genomic files and data files outside the data folders. List your kit or sample ID,
one extended regular expression per line, in `.git/info/genome-private-ids` (never committed),
and the guard refuses it too. Claude Code sessions in the checkout cannot read `data/raw/`,
`reports/` or the lab's `calibration/` with their file tools; a lab moved by `$GENOKEEPER_HOME`
is outside that rule. [docs/reference.md](docs/reference.md#data) gives the details and limits.

**Outside Genokeeper.** Docker Desktop sends its own usage statistics unless you turn them off in
its settings.

**Check it yourself.** After the bootstrap, turn the network off and run `uv run genokeeper run`
and `uv run genokeeper dashboard`. Or watch the processes with an outbound firewall (LuLu, Little
Snitch).

## Built on

The tools, truth sets and knowledge sources Genokeeper runs, each with its paper, are listed in
[docs/built-on.md](docs/built-on.md). The papers describe the tools, not Genokeeper's own
accuracy, and no group listed there endorses its output.

## How Genokeeper compares

[A longer comparison of eight open-source tools](https://genokeeper.github.io/genokeeper/open-source-genome-tools.html)
lists what each takes, where it runs, what leaves the computer and how it states errors.

- **Your sequencing company's report.** The company makes it with its own pipeline.
  Genokeeper calls the same raw reads on your machine, shows on each measured call how likely it
  is wrong, and grades the calls again whenever you run `genokeeper refresh`. For a result you
  will act on, neither replaces a clinical laboratory.
- **Report sites you upload a raw-data file to.** They read a file you send to their servers.
  Genokeeper starts from the FASTQ, and its pipeline uploads none of your data
  ([Privacy and network](#privacy-and-network)).
- **Personal tools that start from reads**, such as [OwnGenome](https://github.com/GeiserX/OwnGenome).
  What follows about it is from its own documentation, read on 2026-12-24. It takes FASTQ, BAM or
  VCF from any vendor, long reads too, and runs on Linux, Windows (WSL2) and Macs, where it says
  emulation makes it 2 to 5 times slower on Apple silicon. It asks for 16 GB of memory at least and
  recommends 32 GB; a 16 GB machine needs swap for the polygenic scores. It asks for about 700 GB of
  free disk from FASTQ. It publishes its accuracy on HG002 for SNVs and indels, inside and outside
  difficult regions too, and for structural variants as a whole. Genokeeper takes only a DNBSEQ-T7's or an Illumina's reads and needs a larger
  Mac. What it adds is an error rate on the single result: each genotype that a Genome in a Bottle
  truth set reaches shows the chance it is wrong, measured on calls of the same kind. We found no
  such rate per result in the OwnGenome pages we read. If your machine
  has less than 48 GB but meets those needs, OwnGenome fits and Genokeeper does not.
- **Open-source tools that start from a VCF**, such as OpenCRAVAT or PharmCAT on its own. They
  annotate calls that some other pipeline made. Genokeeper makes the calls itself and measures
  the error rate of each kind; PharmCAT is one of the tools it runs. If your reads are from neither a
  DNBSEQ-T7 nor an Illumina, or you only have a plain VCF or one from another caller or build, those tools fit
  better: Genokeeper refuses those reads, and of calls it reads only a GRCh38 gVCF from
  DeepVariant or DRAGEN, without an error rate.
- **General pipelines**, such as nf-core/sarek. They take many sequencers and run on clusters
  and clouds. Genokeeper is one fixed pipeline for one person's genome on one Mac, with the
  grading, the findings store, the dashboard and the refresh built in.

## FAQ

### Is this medical advice or a diagnostic test?

No. It is for research and educational use only, not a medical device, and any result should be
confirmed in a clinical laboratory.

### How accurate are the results?

A small variant's genotype carries the error rate of its kind of call, measured on GIAB's HG002,
HG003 and HG004. A DeepVariant call with no measured rate, such as one outside those samples'
truth regions, is still shown: its chance of error reads "not measured", it is marked "outside
calibrated regions", and its grade rests on DeepVariant's own quality score. Repeat loci, copy
numbers and gene types have calibration tables of their own; a locus or gene its table rules out
is withheld, not graded. Polygenic scores, GWAS associations
and VEP predictions carry none of their own. The demo's
[calibration page](https://genokeeper.github.io/genokeeper/calibration.html) shows every table
and the samples behind it. The demo is HG002, itself a calibration sample: its rows marked "same
sample" are shown on the data they were measured on, and HG002 may be in DeepVariant's training
data.

### Does my genome data leave my computer?

Not unless you ask. What goes out is requests for public files, version requests, and finding
data only when you use `genokeeper explain` or the `genome-ask` skill. Your reads, genotypes and
findings are never uploaded otherwise. [Privacy and network](#privacy-and-network) lists every
connection.

### Can I try it without sequencing my genome?

Yes. The [HG002 dashboard](https://genokeeper.github.io/genokeeper/dashboard.html) opens in your
browser. `uvx --python 3.14 genokeeper demo` downloads the same results (about 690 MB; 880 MB on disk)
on macOS or Linux, into a folder you can ask questions about.

### What hardware, time and disk space does it need?

An Apple-silicon Mac with 48 GB of memory or more, 16 GB of it for Docker, about 1.5 TB of
downloads, 1 TB of free disk at the peak, and several days before the first graded result.

### Does it run on Linux or Windows?

In part. On Linux x86_64, under WSL2, one public genome has been run to a part of the results: whatever
needs a calibration table other than the small variants' was not assessed, and no genome has gone from FASTQ
to results there in one run ([On Linux x86_64](#on-linux-x86_64)). A Mac with Apple silicon is the only
platform where all of it has been run. Progress is tracked in
[#48](https://github.com/genokeeper/genokeeper/issues/48). The HG002 demo already runs on macOS or Linux.

### Which sequencing data does it take?

The reads of an original DNBSEQ-T7 run, as tellmeGen delivers it, for example, or of an Illumina
run, about 30x: one pair of FASTQ files, or one BAM or CRAM that holds every read of the run, whose reads are
written back as a FASTQ pair and aligned again. Each sequencer's reads are graded with error
rates measured on its own samples (Illumina's: a NovaSeq 6000); what was not measured on Illumina is
not assessed. Reads from any other sequencer are refused with the reason. With calls and no reads, one person's GRCh38 gVCF from DeepVariant or DRAGEN
(`run --gvcf`, experimental) gives a run whose genotypes carry no measured error rate and in which whatever
needs reads is not assessed.

Seven guides go further:
[asking Claude Code or Codex about your genome](https://genokeeper.github.io/genokeeper/ask-claude-code-codex-genome.html),
[what to do with the files of a genome test](https://genokeeper.github.io/genokeeper/genome-test-files.html),
[finding out how you respond to drugs](https://genokeeper.github.io/genokeeper/drug-response-from-genome.html),
[polygenic scores from your own genome](https://genokeeper.github.io/genokeeper/polygenic-scores-from-genome.html),
[what to do with tellmeGen FASTQ files](https://genokeeper.github.io/genokeeper/tellmegen-fastq.html),
[analysing a DNBSEQ-T7 genome on a Mac](https://genokeeper.github.io/genokeeper/dnbseq-t7-mac.html) and
[running DeepVariant on Apple silicon](https://genokeeper.github.io/genokeeper/deepvariant-apple-silicon.html).

### Can I analyse my 23andMe or other raw DNA file with it?

No. A genotyping-array file (23andMe format) is not input: Genokeeper needs the paired FASTQ of a
whole-genome run. A 23andMe-format file beside the FASTQ is used only to check the sample's
identity.

### Can I ask an AI assistant about my results?

Yes, if you choose to: the `genome-ask` skill answers questions in your own Claude Code or Codex session
from the findings store, with each claim's genotype reliability and strength of evidence. It sends
the answers it reads to Anthropic, or, through Codex, to OpenAI or the provider you set. Nothing in Genokeeper needs a language model
([how to ask, and what both agents answered on a public genome](https://genokeeper.github.io/genokeeper/ask-claude-code-codex-genome.html);
[Privacy and network](#privacy-and-network)).

### Was it written with AI, and how is it checked?

Coding agents work in this repository under [AGENTS.md](AGENTS.md). A change passes the same
checks whoever wrote it: on a pull request that changes code, CI runs basedpyright, ruff and the
test suite; the genome-data guard runs on every push and pull request; and
[CODEOWNERS](.github/CODEOWNERS) names the maintainer as the reviewer of every file. The error
rates are measured, not assumed.

### Is it free, and why AGPL?

Yes, for non-commercial use. The code is AGPL-3.0-or-later: anyone may use, change and share it,
and whoever shares a changed version or offers it over a network must publish its source. Five
components the bootstrap fetches are non-commercial only, so the pipeline as a whole is for
non-commercial use ([Licence](#licence)).

### Who maintains it, and how often is it updated?

One maintainer. [CHANGELOG](CHANGELOG.md) lists each release. The knowledge bases do not wait
for a release: `genokeeper refresh` fetches their newest files whenever you run it, and the
optional daily check tells you when one is out.

## Contributing

Issues labelled
[help wanted](https://github.com/genokeeper/genokeeper/issues?q=is%3Aissue+is%3Aopen+label%3A%22help+wanted%22)
are open to contributors; each says what done means, how to verify it and where to start.
[CONTRIBUTING.md](CONTRIBUTING.md) gives the setup, the checks to run, and the rule before all
others: no genome data in any contribution. You may use coding assistants: say in the pull request
which parts a tool wrote, and be ready to explain every changed line
([Coding assistants](CONTRIBUTING.md#coding-assistants)).

## Licence

Genokeeper's own code is licensed under the GNU Affero General Public License, version 3 or any
later version ([LICENSE](LICENSE)). You may use, change and share it. If you share a changed
version, or offer it to others over a network (a hosted service included), you must make its
source available under the same licence. Running it for yourself requires nothing.
[NOTICE](NOTICE) lists the third-party data the repository carries and their terms. Among them
are Illumina's repeat catalog, STRchive's thresholds, ClinGen's and GenCC's data, MITOMAP, RBCeq2,
PharmCAT's example report, and the HLA and guideline tables
derived from ClinPGx (PharmGKB).

The tools and data the bootstrap fetches keep their own licences
([docs/reference.md](docs/reference.md#building-the-store) sets them out), and each user
downloads them from their sources. Five are non-commercial only:
- Aldy;
- REVEL's scores;
- the SpliceAI models (CC BY-NC 4.0);
- AlphaMissense's predictions (CC BY-NC-SA 4.0);
- Scramble (CC BY-NC-SA 4.0).

ClinPGx's data is under CC BY-SA 4.0, by the licence file in its download of 2026-12-05, and its
terms say the data may not be sold.

IPD-IMGT/HLA's `hla.dat` is CC BY-ND 4.0. T1K builds its index from it in the lab, and that
adaptation is never distributed. T1K is MIT-licensed and OptiType BSD-3-Clause.

So the pipeline as a whole is for non-commercial use, whatever the AGPL allows for the code. The
container images built from `docker/` must not be published, because Aldy's licence forbids
distributing it.

Research and educational use only; not a medical device.
