# Disk, uninstall and troubleshooting

How much disk a lab takes and what may be deleted, how to remove Genokeeper, and what to do when a
step refuses or fails. The step numbers are those of the README's
[Quick start](../README.md#quick-start).

## Freeing disk

Where the space goes. The numbers are approximate; each names its source.

| What | Where | About | Source |
|---|---|---|---|
| tools, references, knowledge bases (step 5) | the lab | 100 GB | a rough estimate, not measured by the code |
| the 37 container images | Docker's virtual disk | 50 GB | their sizes as `docker image inspect` reports them on a built lab |
| your FASTQ pair | `data/raw/` | its own size, F below | |
| your run: alignment, cached steps, store | `reports/` | 100 GB, 45 GB of it the alignment | a rough estimate, not measured by the code |
| HG003's download (steps 7 to 8) | the lab | 147 GB | the bootstrap |
| HG004's download (step 7, while it is cut down) | the lab | 144 GB | the bootstrap |
| HG002's cut-down reads | the lab | 170 GB | the bootstrap |
| HG003's and HG004's cut-down reads | the lab | 85 GB each | they hold 120 billion bases, as each of HG002's two does |
| four aligned reference libraries | the lab | 45 GB each | a rough estimate, not measured by the code |

HG002's 170 GB for two cut-down pairs suggests F is about 85 GB for a 30x run.

- **Peak:** in step 8, just before `calibrate` deletes HG003's download. On disk then: the lab,
  the images, your FASTQ and run, HG003's download and its cut-down reads, HG002's and HG004's
  cut-down reads, and three aligned libraries. That is about 870 GB plus F, so about 950 GB.
  Keep 1 TB free.
- **After calibration:** about 770 GB plus F, so about 850 GB.
- **After freeing what is listed below:** about 430 GB plus F, so about 0.5 TB.

May be deleted once `genokeeper calibrate` says every table is current:
- HG004's cut-down reads: `uv run python -m genokeeper.calibrate.hg002 clean hg004`.
- HG002's and HG003's cut-down reads, by hand: the lab's
  `calibration/hg002/pcrfree/downsampled/`, `calibration/hg002/pcr/downsampled/` and
  `calibration/hg003/downsampled/`. While a library keeps its alignment record nothing reads
  them: the bootstrap fetches nothing for such a library, and a re-alignment writes the reads
  back from its alignment.
- After a re-alignment, `clean <library>` deletes the old alignment and the reads the new one
  was made from.
- The polygenic scores' temporary files that an earlier version left, about 24 GB for each result: the folders
  `reports/work/pgsc/*/work` and `reports/work/pgsc_research/*/work`, while no run is at work. A run deletes its own,
  and those beside the results it uses, but not those beside older results.
- Docker's build cache: `docker builder prune`. Keep the images: a run never pulls one.

On a Mac, Docker's virtual machine keeps the space of a deleted file that a container used. A run empties
most of its large temporary files before it deletes them, so that their space comes back at once
(measured on DeepVariant's step with a small sample, not on a whole genome). `bootstrap.sh` does the same
with the panel and the frequencies it unpacks for its references (not measured on a bootstrap). These
still wait for a restart of Docker Desktop ([BR-120](bugs/BR-120.md)):
- what a tool deletes inside its own container;
- plink2's working files of `genokeeper build-fine-panel`, and its pruning lists in
  `bootstrap.sh --with-typing`, of a size not measured;
- the frequency files (`roh/.freq.*`, up to 16.4 GB) that a killed build of version 0.3.1 or earlier
  left. The next finished build deletes them without emptying them first, because a build of that
  version could still be reading them;
- the old alignment that `clean` deletes, and what you delete by hand.

A restart stops every container, so do it when none is at work.

Keep:
- `reports/work/`, above all your alignment. `refresh` and every later `run` reuse it; without
  it a run aligns again (about 5 to 6 hours, a rough estimate, not measured by the code).
- `reports/genokeeper.duckdb` (`genomelab.duckdb` before 1.0), the store: it holds every run's snapshot that `changes` compares.
- your FASTQ pair in `data/raw/`: every run checks it.
- the aligned reference libraries and their `aligned.json` records under the lab's
  `calibration/`: `calibrate` rebuilds a stale table from them.
- the rest of the lab.

## Uninstall

```bash
uv run genokeeper schedule uninstall          # removes the daily check, if you installed it
uv run python -c 'from genokeeper.containers import IMAGES; print("\n".join(IMAGES.values()))' \
  | xargs docker image rm                     # removes the pinned images
rm -rf "${GENOKEEPER_HOME:-$HOME/genome-lab}" # removes the lab
```

Then delete the checkout. It holds your FASTQ in `data/raw/` and your results in `reports/`, so
move out what you want to keep first. Remove the `GENOKEEPER_HOME` line from your shell profile
if you added one. The Homebrew formulas the bootstrap installed (bcftools, samtools, htslib,
seqtk, bwa, mosdepth, openjdk, openjdk@21) and the ones you installed (uv, terminal-notifier)
can go with `brew uninstall` if nothing else needs them. On Linux the tools go with the lab:
remove the line that put its `tools/bin` on PATH.

## Troubleshooting

**Docker memory.** Give Docker 16 GB or more, in Docker Desktop, Settings, Resources. Each heavy step
has run within 16 GB on a public genome, on a Mac or a Linux PC, but not all of them in one run.

- INSurVeyor, which finds insertions, comes closest to the limit: 13.2 GiB of its own, with about 2.6 GB
  to spare. When it runs out of memory the run goes on and the insertions are not assessed, with the reason.
  A library with longer fragments needs more. Give Docker more memory and run again: finished steps are kept.
- The polygenic scores run in batches of scoring files sized for 16 GB, or for Docker's memory when it has
  less. A run warns when Docker has less than that, and names a scoring file too big for the memory there is.
- DeepVariant sizes its work to Docker's memory, so less memory only makes it slower: at 16 GB it starts
  7 processes at once, where a Mac with 14 cores could run 14.

On a Mac, Docker's virtual machine can keep all the memory you give it, also when nothing runs in it.
On one Mac with 48 GB, after a run had ended, Docker held 32 GB when set to 32 GB, and the Mac had
13 GB in swap files; set to 16 GB, it held 15 GB. That does not compare the two settings: the Mac had
more free memory when the second run began, and another container had run beside it. The virtual
machine can also hold the disk space of some deleted files ([BR-120](bugs/BR-120.md)). Restarting
Docker Desktop gives both back; there the 15 GB went down to 2.7. It stops every container, so do it
when none is at work.

**Alignment memory.** bwa and `samtools sort` run on the machine itself, not in Docker. The run reads
how much memory it may use (the machine's, or on Linux a lower limit set by systemd or a container),
gives the sort what the rest leaves, and prints the choice. With 16 GiB and 11 threads that is 486 MiB
for each thread; from about 19 GiB on it is the usual 768. On a Mac, Docker's memory is not taken off:
macOS may swap if both are busy. "the alignment needs about … GiB of memory" is a refusal before
bwa starts, and "samtools sort was killed" means that the memory ran out all the same, for example
beside other programs. Close them or raise the limit and run it again; no finished step is repeated.
The message also names a lower `--threads` when one needs clearly less memory. One or two threads
fewer may not: the sort takes over what they leave
([BR-096](bugs/BR-096.md)).

**Container memory on Linux.** The variant caller and the score steps plan for what `docker info` says. With rootless Docker
a limit on the run itself (systemd, a container) holds its containers too: they then plan for that limit less 5 GiB, which the
run's own processes hold beside them, and at least half of it. pgsc_calc asks for 16 GB, so give such a run 21 GiB or more;
with less the run says that scores may fail. Only limits of cgroup v2 are read, here and for the alignment: under cgroup v1 a run
plans for the whole machine ([BR-181](bugs/BR-181.md)).

**"… holds fewer reads than …"** One file of the FASTQ pair ended before the other, for example because a lane was left
out when its files were joined. It is known only at the end of the alignment, whose result is not kept. Join the files of
that side again, in the same order as the other's. A first or a middle lane missing ends it with bwa's "paired reads have different names".

**"Docker damages files its containers append to"** (Mac only). Before its first container that
writes, a run appends to test files in a shared folder and reads them back; the bytes differed.
Docker Desktop 4.102.0 with the Docker VMM engine does this, and a result made on it could be wrong
with no error. In Docker Desktop's Settings, General, Virtual Machine Options, change it to Apple
Virtualization framework and rerun. That cured it on the Mac where it was found, and for the
[report to Docker](https://github.com/docker/desktop-feedback/issues/839)
([BR-055](bugs/BR-055.md)). Restarting Docker without that change does not. A step made before this
check, while such a Docker ran, may hold damaged files and is not detected.

**"a container could not append to a file in a shared folder"** (Mac only). The same check could
not write one of its files; the message quotes the error. Look first at the free space in the
folder it names: a full disk does this on any engine. If there is room and the engine is Docker
VMM, change it as above: it has been seen to refuse such a write with "Resource temporarily
unavailable".

**Docker on Linux.** "this user may not use Docker" means the Docker service refuses your user:
join the `docker` group, which gives root on the machine, or set up
[rootless Docker](https://docs.docker.com/engine/security/rootless/). Containers run as you
(as root under rootless Docker, whose root is you), so the files they write are yours.

**Rosetta** (Mac only). Eight images (DeepVariant, VerifyBamID2, mutserve, WhatsHap, OptiType, T1K,
bigBedToBed and StellarPGx) are Intel-only. They need Rosetta installed
(`softwareupdate --install-rosetta`) and Docker Desktop's "Use Rosetta for x86_64/amd64
emulation on Apple Silicon" on.

**Reads from another platform.** The run reads the flowcell id in the read names and the base
qualities. A DNBSEQ-G400 run (flowcell `V…`), a DNBSEQ-T7+ run (flowcell `ML…`, or qualities
binned to four levels) and platforms other than Illumina are refused, naming what was found. This
version has no path for them: the variant caller's models and every calibration sample are the
original T7's or Illumina's.

**A QC refusal.** The QC gate judges a sample twice. After alignment, before calling, it reads
mean depth, the share of bases at 20x, mapped reads, duplicates, insert size and contamination;
a refusal there comes in step 6. After DeepVariant has called, it reads Ti/Tv and the het/hom
ratio as well; a refusal on those comes only in step 9, because the first run stops before
calling. The message names the metric. The bounds and their sources are in
`config/grading.toml` under `[qc]`. A sample that fails is a question for your sequencing
provider. Changing a bound is your own decision, and it changes what the next refresh re-runs.

**Disk running out.** Three steps check the free space first and refuse with "… needs N GB free
in …, M GB is", keeping 20 GB to spare: downloading HG002's and HG004's libraries, cutting
HG002's down, and re-aligning a reference library from its alignment. The others do not check:
HG003's 147 GB download, cutting HG003 and HG004 down, and every other step fail with their
tool's own error when the disk fills. Free space as
[Freeing disk](#freeing-disk) says, then run the same command again: downloads resume where they
stopped, and finished steps are not redone.

**`bootstrap --check` still lists the reference samples after step 5.** That is expected. It
lists the inputs of every step whatever `--with-…` flags you give it (only LitVar2's file and
ClinVar's citations wait for `--with-publications`), and the reference samples (HG002,
HG003, HG004 and their truth sets) come in step 7. Their lines go once step 7 has fetched them.
