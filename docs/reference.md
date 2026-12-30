# Genokeeper reference

The maintainers' detail behind the [README](../README.md): how the work was staged, what the
bootstrap fetches and builds, what each calibration table measured and on which samples, how a
run, the query, the explanations and the refresh behave, and each tool's terms. The README is
the user guide; read it first. A "stage" or a "slice" below is a step of the build history;
[roadmap.md](roadmap.md) has the plan behind them, and `BR-…` ids are entries in the bug ledger
([bug-reports.md](bug-reports.md)).

## Stages

1. **Findings with two confidences**, in four slices:
   - **1a** findings core: the DuckDB store, ClinVar claims, the query CLI and the agent
     skill (first on the delivered GRCh37 calls, now on our own GRCh38 ones);
   - **1b** pharmacogenomics: PharmCAT, CYP2D6, CYP2B6, the HLA drug alleles and
     PharmGKB's clinical annotations;
   - **1c** the dashboard and the generated explanations;
   - **1d** polygenic scores (pgsc_calc) with APOE, the mitochondrial haplogroup
     (Haplogrep3) and single-SNP research associations (the GWAS Catalog);
   - **1e** variants ClinVar has not classified: Ensembl VEP with REVEL, AlphaMissense,
     SpliceVault and gnomAD's pext, SpliceAI in the listed genes, graded as predictions.
2. **Re-alignment to GRCh38**: bwa, a QC gate, DeepVariant into a gVCF, chrM by mutserve,
   read-backed phasing (2a); genotype error rates calibrated on HG003 (2b).
3. **Structural variants, repeat expansions and Y haplogroups**, in slices: **3a** SMN1 copy
   number, eleven repeat-expansion loci and the Y haplogroup, calibrated on HG002;
   **3b** deletions of 50 bp or more in the ACMG SF and carrier genes (DELLY and Dysgu,
   matched by Truvari), calibrated on HG002; **3c** the foundation under them: the masked
   GRCh38, a sample identity check, per-gene coverage, sex-chromosome dosage and an
   allele-fraction guard; **3d** copy number from read depth, insertions
   of 50 bp or more, the paralog loci, GBA1 and Lp(a); **3e** thirteen more repeat loci,
   RFC1 and CFTR's poly-T/TG, with 23 loci stated as not covered;
   inversions and translocations are not covered.
4. **The knowledge-base refresh** and its change feed.

## Building the store

In the order that works on a new lab (the README's [Quick start](../README.md#quick-start)
walks through it step by step):

```bash
bash scripts/bootstrap.sh --check          # list what is missing; changes nothing
bash scripts/bootstrap.sh --with-gnomad --with-vep --with-masked-reference --with-sv --with-typing
uv run genokeeper run                      # aligns, checks quality, stops: not calibrated
bash scripts/bootstrap.sh --with-calibration --with-hg002 --with-hg004  # cut to 120 billion bases
uv run python -m genokeeper.calibrate.hg002 align pcrfree  # also pcr, and hg004 (refused unless female)
uv run python -m genokeeper.calibrate.hg002 accept hg004   # accepted at SNP F1 0.99 or more
uv run genokeeper calibrate [--only NAME]  # every stale calibration table, in order
uv run genokeeper run                      # FASTQ -> GRCh38 calls -> reports/genokeeper.duckdb
```

A lab whose libraries were aligned before slice 3c moves them onto the masked reference with
`realign` instead of `align`, then `clean` (slice 3c, below).

On Linux x86_64 the images are native linux/amd64 builds of the same tool versions
(`AMD64_IMAGES` in `src/genokeeper/containers.py`, their locks in `docker/amd64/`). Parascopy
1.19.0 runs on htslib 1.24 there and on 1.21 on a Mac: bioconda's builds differ. An image's name
is in its steps' cache keys and in the versions of the tables measured with it, so a table that
names an image with two builds, made on a Mac, is stale on Linux. A Mac takes a table made on Linux
x86_64: the two builds of one image count as equal there, and everything else is compared as usual.
Nobody has compared the two machines' rates. Such a table records its origin (`machine` in its
`versions.json`), and a run graded with one on a Mac says once, in its record, on the dashboard and in
`query`: "Error rates: measured on Linux, not compared with a Mac." A Mac's table, and any that an
earlier release made, holds no such mark, so nothing marks a copied one as stale where it names no
image with two builds: `small_variants`, `hg002_cells` and `foundation`.

A table copied to another machine needs its whole folder, `versions.json` and `bases.json` with it.
Two tables are also compared with the records of the libraries they were measured on, and read as
stale without them:

| Table | Records to copy, under the lab's `calibration/` |
|---|---|
| `foundation` | `hg002/pcrfree/aligned.json`, `hg002/pcr/aligned.json`, `hg003/aligned.json`, `hg004/pcrfree/aligned.json` |
| `slice3f` | the same but `hg002/pcr/aligned.json` |

Illumina's records lie under `calibration/illumina/` in the same folders. No CRAM or gVCF has to come along. A record names its CRAM by the path on the machine that wrote it:
on a machine with alignments of its own, keep a copy of its four records first, because `calibrate`
needs them back before it can measure from those alignments. A run needs no record for the other
tables; `hg002_cells` is refused only where the machine's own record of `pcrfree` is of another
alignment, and a Linux table on a Mac is not held to the Mac's record at all.

The bootstrap can also fetch ready-made tables, one archive a sequencer, by the address and sha256 in
`src/genokeeper/resources/tables/release.pin`. None is published yet, so it fetches none. When one is, it
replaces only files an earlier archive wrote. A table or an alignment record of your own stays, and beside
records of your own `foundation` and `slice3f` are left out, because they name the alignments they were
measured on. `python -m genokeeper.calibrate.pack build LAB SEQUENCER ARCHIVE` prepares an archive from a
lab calibrated on Linux x86_64 and prints its sha256; it publishes nothing. It refuses a file it does not
know, a link and most absolute paths. That check is a help, not a proof: it misses a lone `/data`, `file:///mnt/a/b`,
`../name/lab` or a path after an escaped newline, and it refuses a harmless `+/-/+` or ` /km/ `. It cannot tell a
sample's name or lines of a VCF inside a table. So a person reads the archive's texts before its sha256 is pinned.

[What has been run there](#what-has-been-run-on-linux-x86_64) is listed below.

The bootstrap fills `~/genome-lab/`: the ClinVar GRCh38 weekly VCF, ClinGen's gene-disease
validity export, the CGD gene table, NCBI's GRCh38 no-alt FASTA (0.87 GB download, about
3.2 GB unpacked, md5-checked; CRAMs written before slice 3c decode against it, and the FAF
builder normalises with it), the GIAB v3.6 GRCh38
stratifications and the region BEDs derived from them, the DeepVariant T7 checkpoint, bwa,
mosdepth and rtg-tools at pinned versions, PharmCAT's positions, CPIC's gene-drug pairs and
MT-RNR1 alleles (from its JSON API), ClinPGx's
clinical annotations, the GWAS Catalog's associations (with their ontology annotations, filed
under the release's build date), MedlinePlus Genetics' gene and condition summaries (the
explanations' grounding), IPD-IMGT/HLA's `hla.dat` with T1K's HLA index built from it, the
container images (pulled by digest; Aldy's,
BCyrius's and Haplogrep3's, which no registry publishes at their pinned versions, built from
`docker/` with every input pinned, Haplogrep3's with its PhyloTree tree baked in), and
slice 1d's polygenic scores under `pgs/`: Nextflow 25.10.0 with its nf-schema plugin (it runs
offline, on Homebrew's openjdk@21), pgsc_calc at the commit its tag v2.3.0 points to,
StellarPGx at commit `1952a4494f` (GitHub's archive of SBIMB/StellarPGx, sha256-pinned, under
`stellarpgx/<commit>/`, run by the same Nextflow in its upstream image
`twesigomwedavid/stellarpgx-dev`, pinned by digest), the
chosen scores' harmonised GRCh38 scoring files and the research scores' (a separate step,
so that fetching one never re-fetches a chosen file; all md5-checked against the PGS
Catalog's, and read for what would stop pgsc_calc (`genokeeper.prs.scorefile`): such a file is named, and never replaces a readable one; slice 3g's 34 new files are 677,577,718 bytes, fetched once they were approved), the
HGDP+1kGP reference panel (16 GB, md5-checked, moved from `prefetch/1d/pgsc_calc/` when a
copy with that md5 is there) and the panel's ancestry positions, filtered from it by plink2
in pgsc_calc's own image. The
flags combine in any order. `--with-gnomad` also builds the gnomAD v4.1 FAF table
(`uv run genokeeper build-faf`): it streams the 24 joint sites VCFs once (0.88 TB, chr22 alone 15.6 GB), each checked against the bucket's md5, and
keeps a few GB of Parquet under `gnomad/4.1/`. A rerun streams only the chromosomes the table
lacks or whose bucket md5 changed; without the flag the bootstrap only says the table is
missing, and `--check` lists the missing chromosomes. `--with-calibration` fetches stage
2b's inputs: GIAB's HG003 v4.2.1 GRCh38 benchmark, HG003's DNBSEQ-T7 FASTQ from CNGBdb
(147 GB, md5-checked, resumed after a cut transfer, not fetched again once downsampled) and
an rtg SDF of the GRCh38 FASTA, under `calibration/` and beside the reference.
`--with-vep` fetches slice 1e's files into `vep/116/`, each sha256-pinned and moved from
`prefetch/1e/` when a copy with the pin is there: Ensembl's indexed VEP 116 GRCh38 cache
(27.6 GB, unpacked), REVEL v1.3 (sorted on GRCh38 and indexed for VEP's plugin),
AlphaMissense, SpliceVault's GRCh38 data, gnomAD v4.1's base-level pext (as an indexed BED
with each gene's largest value) and UCSC's NMD Escape track for MANE (as BED, by
bigBedToBed in its pinned image); without the flag it says they are missing. While it runs the
step needs the archive and the unpacked cache side by side, about twice the cache's size; the
archive is deleted as soon as the cache is unpacked. ClinGen's
dosage sensitivity list comes with every bootstrap, and SpliceAI's image is built from
`docker/` with its TensorFlow, models and dependencies pinned.
`--with-publications` also fetches the two publication sources (about 2.2 GB, no grading
input): LitVar2's whole variants file into `litvar/<Last-Modified date>/` and ClinVar's
`var_citations.txt` into `clinvar-citations/<date>/`. `--refresh STEP` (STEP: `clinvar clingen
clingen_dosage cpic pharmgkb gwas medlineplus litvar clinvar_citations`) fetches that one
source's newest release even when the manifest says it is done, files it under its dated folder,
prints `refreshed: STEP <folder>` and exits non-zero on any failure; `genokeeper refresh` calls
it once per source. Every one of these requests is for a whole file at a fixed URL.

Stage 3a's tools run from images the bootstrap builds from `docker/` (by hand: `uv run python -m
genokeeper.containers build <name>`), each with its inputs pinned and read with `--network none`: `expansionhunter`
(ExpansionHunter 5.0.0), `reviewer` (REViewer 0.2.7, its own image because its htslib pin
differs from ExpansionHunter's), `smncaller` (SMNCopyNumberCaller 1.1.2), `parascopy`
(Parascopy 1.19.0) and `yleaf` (Yleaf 4.1.6). Every bootstrap also fetches Parascopy's
precomputed data (52 MB, Zenodo record 15019940, md5-checked). `--with-hg002` fetches GIAB's
HG002 v5.0q GRCh38 truth and the two public HG002 libraries (ENA, PRJNA1465120): each FASTQ is
downloaded whole and resumably over parallel range requests (one raw file, about 150 GB, on
disk at a time), md5-checked, downsampled to 120 billion bases (`TARGET_BASES`, about 39x) and deleted, so about 170 GB of
downsampled FASTQ stay under `calibration/`. `uv run genokeeper calibrate` (or `--only
stage3`) runs both libraries through the run's own align, QC gate and the three tools and
writes the stage-3 calibration table under `calibration/`; a run refuses a table made with
other image digests, catalog or reference. A watch item (a borderline or intermediate repeat,
an SMN1 silent-carrier marker) or a non-finding of SMN, a repeat locus or a paralog locus is
neither in the feed nor in its counts: the dashboard lists them under the feed, each kind
apart, with its call and its stored reason where it has one (CFTR's poly-T/TG aside, and a
normal flagged as an exclusion in its own block).

Slice 3b's callers run from images built the same way: `delly` (DELLY 2.7.0, one container
per primary chromosome, as it parallelises over samples only), `dysgu` (Dysgu 1.10.0) and
`truvari` (Truvari 5.5.0), each with `--network none`. The bootstrap's `sv` step moves
gnomAD v4.1's SV sites VCF (1.74 GB) and its index into `sv/` from `prefetch/3b/` when the
copy there has the pinned sha256, or downloads them with `--with-sv` (without it the step
says what is missing); `--with-hg002` also fetches GIAB's HG002 v5.0q structural-variant
truth (50 MB, sha256-pinned). `uv run genokeeper calibrate` (or `--only deletions`) runs
both HG002 libraries through the run's deletion steps and writes the deletion table under
`calibration/deletions/`: each deletion class's chance of being false over the listed
genes' exons. A run without the `sv` files, or without a current deletion table, leaves the
deletion screen unassessed with the reason and goes on; the run's tools name DELLY, Dysgu
and Truvari only when the screen ran.

The genes these screens read are ACMG's SF v3.3 and carrier Tier 3 lists and
`resources/genelists/screen_genes.tsv`, 811 genes with exons to screen in all: DPYD, CHEK2, every gene ClinGen gives
haploinsufficiency score 3, 25 genes it has no such score for though a lost copy is known to cause a dominant
disease (PAX6, EHMT1, EPCAM, OPA1, SERPINC1, PROS1 and others; the result says why, and where both copies are called lost it names the diseases of one and of two), and every recessive gene with two or more pathogenic or likely pathogenic single-gene
deletions of 50 bp or more on its exons in ClinVar (a gene's reason is in its row, and its ClinVar records are in
`screen_genes_evidence.tsv`, with what is known of one lost copy and the genes left out for it; NPHP1, RUNX2 and CCM2 are added by name). STRC, SDHA and SBDS
are left out because every exon has a near copy, SLC37A4 and SHANK3 because MANE has no exon of theirs on a primary
chromosome. Where 20% or more of a gene's exon sequence has a near copy elsewhere (PMS2, PKD1, CHEK2, NF1 and some 50
others), its results and `genotype --gene` say so. One lost
copy of a recessive gene of that file is carrier status, and for the 21 that also have a dominant disease the result
says what a lost copy means for it; one lost X-linked copy in a woman is placed as a small variant of
that gene is, and says that it can affect her too. On public HG002 (PCR-free) the 568 genes added on 2026-12-27
bring 2 deletion findings (both false: GIAB's benchmark covers them and has no such deletion), 3 depth findings,
no insertion finding, and 25 more statements on withheld events of 1 Mb or more.

Slice 3d screens the same exons for what the deletion screen
leaves. Losses and gains of read depth of 1 kb or more come from DELLY's `delly cnv` (the
3b image, one whole-genome run) and CNVpytor 1.3.2 (`cnvpytor`). Insertions of 50 bp or
more come from Dysgu and INSurVeyor 1.1.3 (`insurveyor`), matched by Truvari, with mobile
elements labelled by Scramble 1.0.2 (`scramble`) on the target exons only. Each goes through
3b's gene gate and wording: at validity limited, needing confirmation. A depth event of
500 kb or more is shown as "screening result, needs a chromosomal microarray" only where it
overlaps a region or gene ClinGen scores 3 for haploinsufficiency or triplosensitivity, and
ends in a segmental duplication only where it matches a ClinGen recurrent CNV region. Such an
event is shown, not calibrated: no truth set holds one. The bootstrap's `clingen_regions` step fetches ClinGen's region curations and
recurrent CNV BED (CC0), and rerunning `scripts/bootstrap.sh` refreshes them; `genokeeper
refresh` does not. The GJB6-D13S1830 deletion is a named DFNB1 carrier locus. STRC
(Parascopy, with CATSPER2's unique depth) is a carrier locus. RHD, AMY1, C4 and CYP2A6
(Parascopy, CYP2A6 checked against Aldy) are information, and RHD is a copy number, never a
blood type. GBA1 comes from Gauchian 1.0.2 (`gauchian`), its copies compared with Parascopy's
over GBA1's GBAP1-homologous exons 9-11. Lp(a)'s KIV-2 count comes from KILDA 1.2.3 (`kilda`),
as information beside the blood test. ClinGen's recessive genes at Definitive or Strong with
no dominant curation (Tier 4, 1,332 genes) join Tier 3 in the carrier gate. `uv run genokeeper
calibrate` builds the `cnv`, `insertions` and `paralogs` tables on HG002's two libraries
and the HG002/HG003/HG004 trio, and measures the `deletions` table again, because its exon set
and class features change. Each depth or insertion class's chance of being false is measured
as 3b's, gains also by Mendelian consistency on the trio. A paralog locus is withheld where any
of the four libraries gave no call, where HG002's two libraries disagree, where a library
contradicts its sample's truth (HG002's assembly-derived copy numbers, HG003's and HG004's for
STRC), or where HG002 shows more copies than its parents together; GBA1 also where HG002 is not
wild type, and Lp(a) where KILDA's count differs from HG002's by more than
`[lpa] max_kiv2_error` (a share of that count). A screen without a current table is
unassessed with its reason.

The 3d tables as measured on 2026-11-05 and 06, on the masked reference. A withheld item means
"not graded": the statement stays unassessed with the table's reason, and `claim.withheld` keeps
the run's own value at low reliability for `genokeeper query --json` and the `genome-ask` skill,
never as a result.

- **Withheld:** AMY1 ("not covered: no call in calibration": HG004 gave no usable call, while
  both of HG002's libraries gave the truth's 6). STRC, RHD, C4, CYP2A6, GBA1 and Lp(a) are graded.
- **Not measured:** a mobile element only Scramble called. Neither HG002 library had a rare one
  inside the benchmark around the target exons (0 of the 8 truth insertions there found), so the
  `mei` band has no rate and such an event reads "not calibrated: no mei calls measured", its
  value kept the same way. An insertion Dysgu or INSurVeyor called keeps its own class, and
  Scramble only labels it.
- **Large events:** none of the three genomes gave a large call, so no large band is withheld.
  A large event in a run has no rate: it is shown, not calibrated.
- **CNVpytor stays:** 356 of the 405 calls both depth callers made were false, against 1,583 of
  DELLY's 1,755.

| Band | Truth events found (HG002 PCR-free, PCR) | Chance of being false, across the classes measured |
|---|---|---|
| Depth loss, 1-5 kb | 20 and 31 of 42 spike-ins | 0.971 to 0.999 |
| Depth loss, 5-500 kb | 17 and 16 of 18 spike-ins | 0.832 to 0.965 |
| Depth gain, 1-5 kb | 2 and 7 of 40 spike-ins | 0.963 to 0.983 |
| Depth gain, 5-500 kb | 11 and 16 of 20 spike-ins | 0.915 to 0.992 |
| Insertion, 50-999 bp | 1,643 and 1,494 of 12,243 | 0.998 to 1.000 |
| Insertion, 1 kb or more | 96 and 93 of 2,113 | 0.998 to 0.999 |
| Deletion, 50-999 bp | 1,328 and 1,195 of 7,260 | 0.851 to 0.996 |
| Deletion, 1 kb or more | 86 and 86 of 197 | 0.136 to 0.997 |

Every class's point estimate stays above `[deletions] likely_below` (0.1), so every event with
a rate reads "possible", none "likely". No call is weak evidence of no event: the found column is the screen's reach. The
insertion rates are if anything high: that table widened each target by the inserted length, which the next
build does not (BR-037). Eight classes have an interval wider than 0.5
and are kept as measured: the depth gains of 1-5 kb called by both callers with an end masked,
and by DELLY alone with a junction, masked or not; the depth gains of 5-500 kb with a
junction, by both callers with an end masked and by DELLY alone with none; and the deletions of
1 kb or more with an end masked by both callers with depth support, and by Dysgu alone, masked
or not.

From `[deletions] depth_decides_from` (1 Mb) the depth decides: a heterozygous deletion that
long halves the read depth along it, so a call whose depth ratio does not drop below
`max_depth_ratio` is withheld (unassessed, its value under `claim.withheld`) whatever its
class's rate. From that length the ratio is taken over the bases a read can cover: DELLY counts the
centromere and other gaps too, which can make a false call look like a loss (BR-044). The correction only ever
raises a ratio, except where the call reaches a chromosome's end or a gap, and even a true loss would not read below
the bound: there the inside is compared with the better-covered side alone. The ratio is DELLY's; for a call only Dysgu
made, the same reads are counted from the alignment with samtools (BR-253). A call with no readable sequence
beside it to compare is shown, and its reason says that the depth neither supports nor contradicts it. Such an event is one statement,
`deletions:large:<chrom>:<pos>-<end>`, which names every gene it hits under `claim.genes_hit`, and `query --gene`
finds it by any of them. Its reason gives the ratio, what one lost copy would leave with the person's own copies there
(half of two, two thirds of three) and the bound. A call the depth supports keeps a statement per gene. On public HG002 (PCR-free) all 25
shown calls of 1 Mb or more are withheld (up to 223 Mb, ratios 0.89 to 8.3; the lowest was 0.69 before): 25
statements where there were 97. The deletion table leaves such calls out of its rates.

Slice 3e's repeat loci run from the one `expansionhunter` image, now built from source:
`uv run python -m genokeeper.containers build expansionhunter` (or the bootstrap), then `uv
run genokeeper calibrate` (or `--only stage3`) re-measures the stage-3 table with the 24
loci, RFC1's motif analysis, CFTR's poly-T/TG and the trio checks on HG002, HG003 and HG004;
a run without a current table leaves every graded repeat statement unassessed, naming
`genokeeper calibrate`, and still writes the 22 not-covered statements.

The table of 2026-11-06 keeps 15 of the 24 loci (HTT, AR, DMPK, C9orf72, ATXN1, ATXN3, ATXN7,
ATN1, FXN, TCF4, PABPN1, CNBP, ATXN10, JPH3, FGF14) and CFTR's poly-T/TG
(`expansionhunter:CFTR-polyT-TG`), and withholds the 12 items below. The table has no HG002 truth
for FXN, TCF4, CNBP or FGF14, so those four rest on the libraries' agreement and the trio. A
withheld item is not graded, which is not dropped: it stays unassessed with the table's reason,
and the value the tool measured stays visible to the skill at the lowest reliability (see
[Asking about the genome](#asking-about-the-genome)). Each reason below starts "not covered:" in
the store. PCR-free and PCR are HG002's two libraries.

| Withheld | The table's reason | What was measured |
|---|---|---|
| ATXN2 | false call in calibration | Truth 22/30. PCR sized it exactly; PCR-free called 22/27 (interval 26–64), 3 off and not Mendelian. HG002's 30 is above the normal maximum of 28; an exact call of it was withheld too, and is not from the next table on. |
| CACNA1A | false call in calibration | Truth 11/11. PCR-free's interval reached 19, past the normal maximum of 18; PCR called 10/11. |
| FMR1 | false call in calibration | Truth 31. PCR-free was exact; PCR called 24 with interval 19–60 and no spanning read. |
| AFF2 | false call in calibration | Truth 19. PCR-free was exact, but no allele of HG004's is within 2 repeats of it; PCR called 16 with interval 16–79 and no spanning read. |
| FMR1's two-X branch | the X rule did not hold on the trio in calibration | HG004 must be a two-X normal carrying HG002's allele. It read 30/31 on 1 spanning read, unassessed. |
| AFF2's two-X branch | the X rule did not hold on the trio in calibration | HG004 read 26/26 on no spanning read, unassessed, and neither allele is near HG002's 19. |
| NOP56 | HG002's two libraries disagree in calibration | Both 4/7. PCR-free has 2 spanning reads behind an allele, under the floor of 3, so it is unassessed; PCR is a normal on 10. |
| TBP | HG002's two libraries disagree in calibration | Both 37/36. PCR-free is a normal on 5 spanning reads; PCR has 2, unassessed. |
| PPP2R2B | the rule never gave a normal on a healthy calibration sample | All four samples read 10/10. Two alleles of one length are unassessed under the exclusion rule. |
| ZFHX3 | the rule never gave a normal on a healthy calibration sample | All four samples read 20/20, unassessed the same way. |
| THAP11 | the rule never gave a normal on a healthy calibration sample | All four samples read 29/29, unassessed the same way. |
| RFC1 | calibration did not see the harmless expanded RFC1 allele HG002 carries | All four samples read normal, "no expanded allele", but HG002 carries a benign expanded AAAAG allele (GIAB's v5.0q truth) that both libraries had to see. They missed it, so a normal here has not been shown to see an expanded allele (BR-038). |

While FMR1 and AFF2 are withheld as genes, a two-X sample's statement carries the gene's reason
rather than its branch's.

The size thresholds are STRchive's, and other sources draw some lines elsewhere: MedlinePlus
puts spinocerebellar ataxia type 3 (ATXN3) above 50 repeats where the table's minimum is 60,
says people with 29 to about 39 JPH3 repeats "may or may not" develop symptoms, and gives 66
or more for Friedreich ataxia (FXN) where the table has 56. So a size between the normal
range and the table's minimum is never worded as below the disease range: it is a watch or
unassessed. ATXN3's watch names MedlinePlus's line, ATXN2's and CACNA1A's GeneReviews' (33 or more, and 20 to
33), and an unassessed size at a locus graded
by exclusion says that other sources place the start of disease lower at some loci. A finding also says how many copies
are expanded where that changes its meaning: on the X (AR), one expanded copy of a two-X
sample's two is filed under carrier status, since women with one are typically unaffected;
at a recessive locus (FXN), one expanded allele is carrier status and both are the
condition's own genotype, filed under risks. "One" is said only when the other allele has
enough reads and its whole interval lies under the disease minimum. Otherwise the reason
says that the second allele is not settled, the finding is under risks when that allele's
own estimate is in the disease range, and `genotype` answers `needs_confirmation`.

SMN1: one copy from both callers is a carrier finding. No copy from both is a finding
under risks, worded as possible zero copies to confirm by MLPA and never as a diagnosis: it
is the genotype of spinal muscular atrophy, which can begin in adulthood. The default view
shows it, and its reason says that a false zero is possible and its rate is not measured.
`genotype` answers it, and both FXN alleles expanded, `needs_confirmation`, never a word
about carrying. The callers disagreeing, or one giving nothing, is unassessed.

`uv run genokeeper calibrate [--only NAME] [--report] [--threads N]` is the one calibration
command: it rebuilds every stale table (one whose recorded versions differ from this
pipeline's) in dependency order, each swapped in whole, and says "current" for the rest. A table no run can
read (a damaged or missing file, a format this version does not know) is built again too: one line
says why, that it can take hours, and where a copy of the old table is kept
(`calibration/<name>.unreadable-…`, yours to delete). A table with a file the disk
refuses (no permission, a folder that is a file, a link to nothing) is left as it is: one line names the file, that table and
those that need it are skipped, and the others are built. A
table whose inputs are missing is skipped with one line naming them and the command that
supplies them (exit 3 when another table was built, else 2). `--only NAME` builds that table alone (`small_variants`,
`hg002_cells`, `stage3`, `deletions`, `cnv`, `insertions`, `paralogs`, `foundation`,
`slice3f`, `ancestry_fine`) and refuses while one it needs is stale. `ancestry_fine` is optional:
a lab without the reference of `genokeeper build-fine-panel` leaves it out of the default
command, of "tables current" counts and of the refresh plan, and only `--only ancestry_fine`
asks for it (and refuses, naming that command). The `small_variants` table downsamples HG003's FASTQ to 120 billion bases into
`calibration/hg003/downsampled/`, runs it through the run's
own align, QC gate, sex (refusing unless male) and call steps (every reference library's first
million read pairs are aligned first, and one whose insert size or duplicates already fail the gate
is refused before its hours of alignment; duplicates made by PCR show only at full depth), scores its gVCF against GIAB's truth with rtg (given an 8 GiB Java heap and at most 8 threads: rtg alone would take 90% of the machine's memory, and be killed where the job is allowed less), and writes the
calibration table (`calibration/small_variants/`): genotype error per GQ bin, row type, SNV or indel
and easy or difficult region, with the versions of the pipeline it measured (bwa, samtools,
the DeepVariant image, the checkpoint's and reference's md5, the DeepVariant flags).
`--report` prints the table, HG003's SNP and INDEL F1, and its held-out checks (odd against
even chromosomes, chr1–19 against chr20–22), each beside the limit that stops stage 2b.

Slice 3c aligns everything to GIAB's GRCh38 with the GRC false duplications masked (the
lab's `reference/GRCh38_no_alt_maskedGRC.fa`): `--with-masked-reference` moves it from
`prefetch/3c/` at its sha256 pin or downloads it, derives the masked intervals by comparing
it with NCBI's FASTA (refused unless they equal the committed copy), bwa-indexes it and
builds its rtg SDF. GIAB's v4.2.1 truths were made on the unmasked reference and can lack a
real variant on the copy of a false duplication that stays, so HG003's table and HG004's F1
leave out those correct copies as well as the mask. At run time HG002's cells rate a site on
such a copy where v5.0q's benchmark holds it, and any other site there is uncalibrated. The
libraries aligned before it are re-aligned from their own CRAMs:
`python -m genokeeper.calibrate.hg002 realign pcrfree` (and `pcr`, `hg003`) turns the old
CRAM back into a FASTQ pair, refused unless its reads and bases equal the CRAM's, and
aligns it again; `clean` then deletes what the new record replaced. On a new lab, `align
pcrfree` and `align pcr` align HG002's downsampled pairs, and `genokeeper calibrate` aligns
HG003 itself. `--with-hg004` fetches
HG004's v4.2.1 truth and downloads its PCR-free library (CNGB `CNR1441269`, from the lane
of 2b's HG003; ENA's trio runs are mislabelled), downsampled to the same 120 billion bases; `align hg004` aligns and calls it, refused unless its
sex is female, and records it not yet accepted; `accept hg004` then scores it against
HG004's truth and accepts it only when its SNP F1 reaches 0.99.

**Illumina's tables (experimental).** `genokeeper run` grades Illumina reads with these tables alone, and with
`[illumina]`'s bounds in `config/grading.toml`; a result whose table or bound is missing is not assessed. To measure them: `python -m genokeeper.calibrate.hg002 --platform
illumina fetch pcrfree` (also `pcr`, `hg003`, `hg004`; `align` and `accept` as above) takes Google's
public NovaSeq 6000 libraries of the trio (353 GB), and `genokeeper calibrate --platform illumina`
builds the tables, `small_variants` aligning HG003 itself. Reads are aligned under `PL:ILLUMINA` and
called with the WGS model in DeepVariant's own image. Everything lies under `calibration/illumina/`,
and every table there records its platform, so none is taken for a DNBSEQ-T7's, wherever it is copied.
`ancestry_fine` uses no reads: both sequencers read the one table. A working folder holds runs of one sequencer; the
lab may be shared. The `foundation` report's bounds go into `[illumina]` and `stage3`'s fewest reads into its
`min_allele_reads`, never into the DNBSEQ-T7's own sections.
The `foundation` table then measures, on HG002's two libraries, HG003 and HG004, the X and
Y depth ratios and the chrX allele balance a normal karyotype gives, and HG002's true
heterozygotes' allele fractions; `--report` proposes the `[dosage]` and `[af_guard]`
bounds, which go into `config/grading.toml` by hand, in a commit citing the report.

The `foundation` table as measured on 2026-11-05, on the masked reference, over HG002 PCR-free,
HG002 PCR, HG003 and HG004. The three male libraries' X depth ratios run from 0.4908 to 0.5090
and their Y ratios from 0.5121 to 0.5306; HG004, female, reads 0.9847 and 0.0276, and its SNP F1
against its v4.2.1 truth is 0.9962. The chrX heterozygous share is 0.0371 on HG002 PCR-free
(69,855 sites), 0.0648 on HG003 (71,552) and 0.5912 on HG004 (100,474); HG002 PCR is aligned and
not called, so it gives the depth ratios alone. Those measurements set `[dosage]`'s `x_het_min`
at 0.33 and `y_absent_max` at 0.06. `[af_guard]`'s `min_het_vaf` of 0.25 comes from HG002
PCR-free alone: 2,138,950 true heterozygous SNVs, 1.399% of them below 0.30.

`genokeeper run` reads the paired FASTQ in `data/raw/` (`--fastq1`/`--fastq2` name them),
or the reads of a BAM or CRAM ([below](#reads-from-a-bam-or-cram)),
checks the reads come from an original DNBSEQ-T7 or an Illumina sequencer, aligns them with
bwa, refuses a sample that fails the QC gate (`config/grading.toml` [qc]) before calling,
calls it with DeepVariant into a gVCF and chrM with mutserve, and grades every claim of the
ClinVar GRCh38 release on our own call at its allele; candidate compound heterozygotes are
phased from the reads. Then the pharmacogenes: PharmCAT 3.5.1 on our calls at each of its
positions (a call graded low or unknown goes in as a no-call), given the outside callers'
calls (CYP2D6 where BCyrius and Aldy agree on the activity score, or where StellarPGx's score equals one of theirs when they do not, CYP2B6 from Aldy, HLA-A and
HLA-B where OptiType and T1K agree on the drug alleles, MT-RNR1 from mutserve), each gene
stored as a gene call under drugs; and PharmGKB's level 1B, 2A and 2B clinical annotations
on drugs PharmCAT's report does not name (outside PharmCAT's genes, whatever the drug), located at their rsID's ClinVar allele and graded on our call
there ([how](#clinpgx-direction)). Then the polygenic scores, 50 scores (11 from slice 1d, 34 from slice 3g, 5 added since): pgsc_calc v2.3.0 (Nextflow, offline;
every process in its pinned image with `--network none`, checked task by task after the run,
which refuses results it cannot verify) on a VCF of our calls at every chosen score's and the
panel's ancestry positions (an unknown or low call has no row there), each score a finding with
its percentile against the population you are closest to (one below 0.75 overlap is
unassessed, what pgsc_calc computed kept under `claim.withheld`; one for the other sex, as prostate cancer's is
for a woman, is "not applicable", and "sex undetermined" where the X and Y depths do not clearly show one sex,
contradict the run's or could not be measured, with no percentile kept in either case), and APOE's diplotype from our
calls at rs429358 and rs7412. A score counts upwards in its trait; where the low end is the
unfavourable one (HDL cholesterol, vitamin D, grip strength, fat-free mass, physical activity, FEV1/FVC)
its claim says so (`unfavourable`: `low`, else none) and the dashboard writes it beside the
percentile. A score is "moderate" in an ancestry group where it has an evaluation with at least 100 cases (1,000
people for a measured trait), a bound chosen here and not a published threshold, where the 95% interval
excludes no effect, and where the people tested took no part in building the score. An evaluation that fails a rule does not count, and the
reason names it with why where the group has no other. Where the last is not known for any evaluation of the group the grade is "limited" (hypertension in
Europeans, type 2 diabetes in East Asians: BR-290), and the more exact test is named. A weak score that is not for a laboratory test also names the more exact test, or says that there is none. Thirteen scores never have their heaviest variant read (its letters do not say which strand they
are on, or it is not on chr1-22): the reason says so, with the share of the score's squared weights it holds, and the grade
stays (BR-268). Before the first score step the run reads every scoring file, once per set of files, which can take minutes: a
file pgsc_calc could not read leaves its own score unassessed, with what is wrong, and the others are computed. When no chosen score's
file can be read, the run says so and goes on without these scores and without the ancestry similarity their step gives.
pgsc_calc runs once per batch of scoring files, each batch as many
variants as Docker's memory holds (1 kB for each), up to 16 GB: from there on four batches for these scores and
four for the research ones, and more with less memory. Every batch must place you at the same ancestry similarity, or their
results are refused. Which scores share a batch moves Z in the fourth decimal and can move a
percentile by a fraction of a point (pgsc_calc adds rounded sums), so a score that moved by no more
than 0.001 in Z and one percentile point is not listed as changed, even when its decile did.
Once a score step's results are in place and have been read, the run deletes Nextflow's work folder beside them
(`reports/work/pgsc/<key>/work`, and `pgsc_research` for the research scores): about 23.5 and 24.7 GB on public
HG002, of 24.5 and 27.0 that the steps held, with 45 and 27 scores; not measured with today's 50 and 93. While a step runs it needs that room. A folder an earlier version left
goes at the next run that reuses its results. One that cannot be deleted is named in one line and tried again at the
next run. On a Mac Docker's virtual machine keeps deleted files open, so the run empties them first, and
their space comes back without a restart of Docker Desktop (measured on DeepVariant's step, not on this one). What
still needs a restart: [Freeing disk](operations.md#freeing-disk).
93 more scores outside the chosen set (`[[research_score]]`
in `src/genokeeper/resources/pgs/scores.toml`, each with `why`) run apart, in pgsc_calc runs of
their own, so the chosen scores' cache stays as it was, and are stored as research: validity
limited, topic research, never actionable, returned only to `--gene`, `--marker` or `--text`
and never on the dashboard's feed. A score for what a laboratory measures in blood (`lab_test`: 4 chosen,
30 research) opens its reason with "not a blood test", the dashboard names it "Genetic score for" the test and
never puts it among what stands out, and nothing says that the blood value is high or low. A research score says little about one person, and one
below the 0.75 overlap is still shown with its overlap: nothing is hidden, its reliability is
stated. The target of both runs, the chosen scores' and the research scores', writes each allele on a row of
its own: a person who carries another ALT of a position has a no-call for this one. A no-call
has no row in the target: it counts as unmatched in the overlap, and neither you nor the panel's people are scored
there (until 0.3.1 pgsc_calc scored it as one copy of the effect allele, BR-220). Where a scoring file only guesses the other allele and
gives a list, an ALT from the list is written only if no score and no ancestry position names one there. An insertion or
deletion is left out where the reference genome has both of its alleles, as it has for every deletion: the file does not
say which one is the reference, and such a pair names no ALT either (BR-221). After pgsc_calc's first run its table of
paired variants is read: a pair that is not the same variant on both sides, or no readable table, fails the step as
pgsc_calc's own failure does, and the table is kept in `reports/work/<step>-failed/`. Then the mitochondrial
haplogroup: Haplogrep3 3.3.2 (offline, in its image) on mutserve's homoplasmic chrM calls,
on PhyloTree Build 17's rCRS tree (`phylotree-rcrs@17.3`); the chrM positions too few reads
cover are named beside it, and with more than 1% of chrM uncovered it is unassessed. Then
the research associations: the GWAS Catalog's single-SNP associations at p ≤ 5e-8 (one per
SNP, risk allele and trait set, the strongest study's), each located on the HGDP+1kGP
panel's variants (their alleles give the SNP's REF and ALTs; a risk allele that is none of
them or could be read on either strand is skipped, and so is a trait that speaks of a
dose) and graded on our call there: carrying the allele the study reports, also
when it is the reference, is a finding, at validity limited, with the study's odds ratio
or beta and never an absolute risk. The catalog calls that allele the "risk allele", but
since 2021 it keeps an odds ratio under 1 as reported, so the allele can be the one with
lower odds; the claim says which way (`effect_direction`: `higher`, `lower`, or none where
no effect is given or the odds ratio is exactly 1). Under 1, a copy of the other allele is the finding, and two
copies of the reported one are not; a beta is graded by the reported allele, for the store does not hold which
way is unfavourable. A tie at the smallest p-value goes to the study accession that
sorts first. Then the variants ClinVar has not classified: VEP 116
(offline, in Ensembl's image) on every PASS allele of ours that no ClinVar record
classifies germline, whatever its shape, SpliceAI on those in the listed genes; a predicted
loss of function in a gene ClinGen rates haploinsufficient, or in a carrier Tier 3 gene,
that passes the LoF filter's six gates (homopolymer and low mappability, MANE, NMD on the real stop with ClinVar's downstream
truncations as rescue, no start-loss, pext, SpliceVault), a missense at or above its
calibrated REVEL or AlphaMissense score (REVEL read from another transcript of the same protein
change where REVEL v1.3 does not name the transcript and its rows agree), or a splice change at SpliceAI 0.2, is a finding
at validity limited, "predicted, not classified", with a note to discuss it with a
geneticist (`config/grading.toml` [predicted]); outside the listed genes, or failing a
gate, it is research. The NMD gate reads new stops alone: a canonical splice change at the last
intron, after which decay is not expected, still passes it (BR-197). In TTN, of which ACMG's list reports truncating
variants alone, a loss of function that passes the gates is a finding although ClinGen does not
rate the gene haploinsufficient, and a missense or a splice prediction is research; a loss in
DSC2 or DSG2 is research, because ClinGen finds the evidence for one lost copy insufficient. A
deleted exon in TTN, DSC2 or DSG2 is not read by these rules (BR-210). A predicted allele above 1% (gnomAD's filtering frequency) is never a finding, in a recessive
gene either, unless the gene has its own limit. A predicted finding never outranks a ClinVar-classified one in the
feed. Rare, probably damaging variants in the genes of Genomics England PanelApp's
Intellectual disability panel (panel 285, version 11.93, 2,867 genes, one pinned file from
the bootstrap) are stated from the same VEP records when gnomAD's filtering allele frequency is under
1%, and under the gene's own limit where it has one, as research: validity limited,
topic research, never actionable, returned only to `--gene`, `--marker` or `--text` and
never on the dashboard's feed, each `predicted, not classified`, naming the panel, the
gene's confidence level and its inheritance, and repeating no predicted finding. SpliceAI
scores only the listed genes, so a splice change in another panel gene is not scored by
it; a panel file that is missing or damaged leaves one unassessed statement and the
rest of the run as it is. It is a computer's prediction on a broad panel, which most
people carry something on, and never a diagnosis, of intellectual disability, ADHD or
autism alike. The store keeps no dosing text; PharmCAT's HTML report, whose path the run prints,
stays under `reports/work/pharmcat/` for you. `--sex male|female` overrides the sex
inferred from the X copy count (chrX non-PAR depth over the autosomes: one X male, two female);
`--threads` defaults to this machine's CPUs. Each slow step is cached under `reports/work/`
and reused while its inputs are unchanged. Each call's `p_wrong` is the error rate measured
for its cell, with its interval, on GIAB reference samples: HG003 inside its benchmark regions,
and elsewhere HG002's cells, which may have been in DeepVariant's training, inside v5.0q's
benchmark and at the locus's ploidy, once they are current. They hold a male's chrX and chrY
outside the PARs and the correct copies of the false duplications. Any other call, a non-PAR
chrX call with two X chromosomes among them, is marked "outside calibrated regions". The run refuses
to start without a complete FAF table (naming `--with-gnomad`), with a calibration table
measured under other pipeline versions (naming `genokeeper calibrate`), or without any other
input the bootstrap supplies (naming `scripts/bootstrap.sh`); with no calibration table it
aligns and measures QC, then refuses.

Each table's folder holds `bases.json`, the bases of each library it was measured on. A run whose own
bases are under 0.8 or over 1.25 times those (a design value) keeps the rates and says once
"error rates measured at another depth": at the end of the run, above the answers of
`genokeeper query` and at the top of the dashboard. A table an earlier release wrote holds no
`bases.json` and gives no such warning.

Slice 3c's checks run on every run. After the call, the run compares its genotypes at the
GWAS Catalog SNPs with the delivered 23andMe-format file in `data/raw/` (the one `*.txt`,
not `*.vc.txt`, with its column line; `--genotypes PATH` names another, and two candidates
refuse): below 0.98 concordance over at least 1,000 SNPs it refuses before grading; with
fewer SNPs, or no file, the identity is recorded "not checked" with the reason. This catches
a FASTQ mix-up, not a sample swap at the lab, which derived that file from the same reads.
Each heterozygous call below `[af_guard] min_het_vaf` is warned "allele fraction low", and
in the nine clonal-haematopoiesis genes its reliability is capped at low ("may be clonal,
not inherited; confirm in another tissue"). Each gene of the ACMG SF and carrier lists, the
stage-3 genes and CBS, KCNE1, CRYAA and U2AF1 gets a coverage row: the share of its MANE CDS
covered at MAPQ 20 by 10 reads per expected copy, beside the shares in difficult strata and
outside the calibrated benchmark; a gene below `[coverage] min_callable` is "not reliably
assessed" in `query --gene` and `genotype --gene`, unless a stage-3 source states it. The
sex-chromosome dosage (X and Y depth ratios, the chrX allele balance) is one statement,
`dosage:sex-chromosomes`: every non-normal pattern a "screening result, needs a karyotype",
mosaic loss of Y research information, and unassessed while the `foundation` calibration table
is missing ("not calibrated") or stale; FMR1 and AFF2, which read that dosage, are then
unassessed too.
The run prints the identity verdict and how many genes fall below the callable share, and
records the reference in its tools: `genokeeper changes` names "reference changed" (the
Changes tab, "reference genome", in Russian «референсный геном») as the cause of every change
between two runs on different references, so a call the mask moved is not read as new knowledge. It prints its accounting, one line per source (ClinVar,
PharmGKB, PharmCAT, pgsc_calc, Haplogrep3, the GWAS Catalog, VEP, stage 3a's SMN, ExpansionHunter and Yleaf, slice 3b's deletions, slice 3d's `cnv`, `insertions`, `paralogs` and `lpa`, and slice 3f's typing sources): each input row is a finding, a watch item, a non-finding, an unassessed
claim (a finding were the genotype or gene call known) or dropped with a reason. A store another schema version wrote is refused untouched (there are no
migrations): move it aside and run again. Then read the store with `genokeeper query` /
`show` (below) or ask Claude Code.

Slice 3f types what the variant track does not. `--with-typing` fetches its HHV-6 genomes and
hmmix's files (about 3.5 GB, each sha256-pinned) and builds the panel files admixture and
runs of homozygosity read; `genokeeper calibrate --only slice3f` measures its table on the
GIAB trio, and without a current table each 3f statement is unassessed "not calibrated".
OptiType and T1K type HLA: a class I allele both read is a finding (HLA-B\*27, the PharmGKB
2A/2B drug alleles, C\*06:02 and B\*51 as research associations), and the coeliac screen
needs T1K's DQ types and six DQ tag SNPs to agree; its rule-out is a non-finding flagged as
an exclusion, which the dashboard lists under the feed in its "Excluded by screening" block
with the test that would confirm it. KIR is not covered. mutserve's chrM heteroplasmies are
graded against a floor (`[mito] heteroplasmy_floor`, 10%, which the calibration can raise
but never lower), MITOMAP's Confirmed variants join ClinVar's, and haplocheck's
contamination check withholds the heteroplasmies (so does haplocheck failing, its image
missing on a lab bootstrapped before 3f among the causes). The unmapped reads are aligned to HHV-6A
and HHV-6B for inherited integrated HHV-6; bcftools roh reports runs of homozygosity;
RBCeq2 2.4.5 types every blood group system but RhD and RHCE, MNS and the platelet antigens
(their positions, corrected in 2.4.5, are not checked here yet), and a system with a no-call at any of
its positions is unassessed; pgsc_calc's similarity, fastmixture's supervised admixture
and hmmix's Neanderthal share describe ancestry; and the traits (lactase persistence,
ADH1B, ACTN3, TAS2R38, CYP1A2, slice 3g's six single-gene traits: FUT2, ABCC11, MC1R,
HERC2, AMPD1 and CCR5Δ32, and ALDH2's rs671) are read from our genotypes, and the genotype behind Gilbert
syndrome from PharmCAT's UGT1A1 result. The ancestry statements, the
blood group phenotypes, the HHV-6 band and the traits are information, not calibrated.
PharmCAT gains read-backed phase sets and UGT1A1\*28 when the table trusts them, and the G6PD
haplotypes it does not call are named; PharmGKB's level 3 and the HLA disease associations
join the GWAS Catalog as research associations, returned only to a query that names them; GenCC joins ClinGen for
gene-disease validity; and a polygenic score is shown as its decile. Nothing in 3f is
actionable.

**What the `slice3f` table measured** (`genokeeper calibrate --report` prints it). It was built
on 2026-11-06 from the GIAB trio's three called libraries (HG002 PCR-free, HG003, HG004).
Withheld means not graded, not dropped: the statement stays unassessed, and the claim keeps the
tool's value under `withheld`, at the lowest reliability, with the table's reason (a chrM
heteroplasmy may keep its level in the claim's `level` or its warnings instead). Two things are
withheld:

- **Eight blood group systems: ABO, C4A, C4B, CTL2, FUT3, MAM, PIGG and XG.** Each is measurable
  on no library: on each of the three, a position the system reads is a no-call in our calls or
  in the truth's, so RBCeq2's genotype on one could not be set against its genotype on the
  other. That is a missing measurement, not a wrong genotype. The other 37 of the 45 packaged
  systems were compared on at least one library, and no genotype differed.
- **chrM heteroplasmy.** The highest call below `[mito] min_homoplasmy` (0.9) in the unmixed
  libraries was 0.58. One at 0.20 or above leaves the table with no floor, so a MITOMAP or
  ClinVar statement on a chrM call below homoplasmy stays unassessed, with the reason "false
  heteroplasmy at 0.58 in calibration". The gate counts every call below homoplasmy in the
  unmixed libraries as false, and no truth set for chrM heteroplasmy was compared, so a real
  heteroplasmy in one of these cell lines would withhold it too: "false" is the gate's
  assumption, not a finding. Homoplasmic chrM calls and the haplogroup are not touched.

PharmCAT's read-backed phase sets are not trusted: one pair of sites was compared with HG002's
phased truth and agreed, and the table needs 20 (BR-036). The next calibration compares every heterozygous SNV
of the drug genes but CYP2D6's, which PharmCAT takes from other callers, on HG002 and on both parents, whose phase follows from
what each passed on to HG002. A gene with a pair in disagreement is withheld, and PharmCAT gets it without phase; all are
withheld only when the pairs leave an error rate above 14% possible (BR-265). Only calls whose own
chance of being wrong is at most `[reliability] p_low` (1%, GQ 20) are phased or join others (BR-274). The report gives each gene's pairs and the
highest error rate they leave possible: three pairs without an error still allow 63%. Until then PharmCAT runs without phase
sets, as before 3f; the phasing of compound-heterozygote candidates and of APOE is not gated by this
table. The other measures:

- UGT1A1\*28 is trusted: its TA repeat matched the truth on all three libraries, each inside
  its benchmark, and HG003 carries TA7.
- HLA: no gene with a published type is withheld. OptiType (class I) and T1K gave HG002's type
  at all six that have one (HLA-A, -B, -C, -DRB1, -DQA1, -DQB1), and each parent carries the
  allele HG002 got from it; T1K's other genes have no truth here. No coeliac DQ tag SNP
  differed from a truth; all six are graded on HG003 and HG004, four on HG002.
- haplocheck, which is no gate here because the table has no floor, flagged all four mixtures
  of HG003's chrM reads into HG002's (2% to 20%) and none of the three unmixed libraries.
- HHV-6: background ratios of 0, 0 and 4.0×10⁻⁵, a non-finding ceiling of 1.2×10⁻⁴ against the
  band's 0.5. The trio offers no positive, so this measures the background only.
- Runs of homozygosity: no run of 5 Mb or more is false or missed on any library, and the 12 Mb
  isodisomy spiked into chr2 was found on all three.
- The Neanderthal share: 1.06% to 1.15%, inside ±30% of the 1.18% published for NA20810.
- Ancestry: HG002's fastmixture proportions are within 0.45 percentage points of its parents'
  mean in every group. That is a consistency check with no gate, so ancestry stays information.

**Aldy's terms.** CYP2D6 (with BCyrius) and CYP2B6 are called by Aldy 4.8.3, whose licence
from the Indiana University Research and Technology Corporation (IURTC) permits use solely
for non-commercial research, excludes clinical trials and diagnostic use involving human
subjects without IURTC's written consent, and forbids providing data processing to a third
party or distributing the software (its `LICENSE.rst`, shown by `aldy license`). Each user
accepts that licence for their own non-commercial research on their own genome; running the
lab on someone else's genome for them is processing for a third party. Its pharmacogenomic
results are not a diagnosis.
StellarPGx, the third CYP2D6 caller, is MIT-licensed (github.com/SBIMB/StellarPGx, run at
commit `1952a4494f` in its upstream image `twesigomwedavid/stellarpgx-dev`, pinned by digest);
it is run here for you, never redistributed.
ClinPGx's (PharmGKB's) annotations download (`summaryAnnotations.zip`, the one ClinPGx
serves now) is licensed CC BY-SA 4.0, as the `LICENSE.txt` in the download of 2026-12-05 says; it
asks for attribution to ClinPGx and says the data may not be sold. The frozen
`clinicalAnnotations.zip` an earlier bootstrap fetched (CC BY-SA 4.0 too) is still read. The
downloads stay in the lab, and the annotations a run matches in its store
([the demo](#third-party-data-in-the-demo) is the exception). One table derived from that
frozen release is in the repository, `src/genokeeper/resources/hla/alleles.tsv`, under CC BY-SA
4.0 (NOTICE).

**Polygenic score terms.** pgsc_calc is Apache-2.0. Each scoring file comes under the PGS
Catalog's terms its score records (`src/genokeeper/resources/pgs/scores.toml`, `licence`: cite
the score's publication and follow its authors' restrictions under EBI's terms of use; the
chosen ones add none). The HGDP+1kGP panel is the PGS Catalog's build of gnomAD v3.1's HGDP
and 1000 Genomes callset, whose primary data gnomAD releases under CC0 1.0. The scoring files
and the panel stay in the lab, never redistributed; the demo carries HG002's results.

**Haplogroup terms.** Haplogrep3 is MIT-licensed, and so is genepi's packaging of PhyloTree
Build 17 (van Oven, 2016) it classifies on.

**Prediction terms.** SpliceAI's code is GPL-3.0 and its models and scores CC BY-NC 4.0;
AlphaMissense's predictions are CC BY-NC-SA 4.0 (the copyright line in its file): both are
non-commercial only, and personal use on your own genome is within that. AlphaMissense's project
page now names CC BY 4.0; we follow the file's header, because the file is what a run reads.
REVEL's scores are free for non-commercial use; VEP is Apache-2.0. The score files stay in
the lab, never redistributed; the demo shows the single scores behind HG002's predicted
findings. A predicted finding is not a diagnosis.

**Stage 3a terms.** ExpansionHunter 5.0.0 (Apache-2.0 at tag v5.0.0), SMNCopyNumberCaller
1.1.2 (Apache-2.0) and Parascopy 1.19.0 (MIT) are permissive. REViewer 0.2.7 is GPL-3 at its
tag, and Yleaf 4.1.6's LICENSE.txt says GPL-3 while its setup.py says MIT: both are run here
for you, never redistributed. The repeat catalog is cut from Illumina's ExpansionHunter v5.0.0 catalog, its thresholds are STRchive v2.31.0's, and
Parascopy's data is Zenodo record 15019940's. Illumina has since moved ExpansionHunter,
REViewer, SMNCopyNumberCaller, Cyrius and SpliceAI to the PolyForm Strict License 1.0.0 on
their main branches, so a newer version of any of them is read for its licence before use.
A stage-3 result is a screening result that needs confirmation, never a diagnosis; FMR1 is assessed only by slice 3e's rule (below).

**Stage 3e terms.** ExpansionHunter runs at commit `9e93322f4a` (Illumina, 2022-02-02),
whose LICENSE.txt is Apache-2.0; the licence became PolyForm Strict later, so no newer commit
is used without reading it first. It is built here from source, offline and by checksum:
htslib 1.22.1 (not the 1.10.2 the commit names: the lab's CRAMs are version 3.1, which
htslib reads only from 1.12 on), Boost 1.73.0 from archives.boost.io (the URL the commit
names now redirects), spdlog 1.6.1, abseil 20210324.2 and googletest 1.10.0. The image stays
in the lab, never redistributed. The catalog is Illumina's v5.0.0 GRCh38 one plus four
entries cut to whole repeat units from STRchive v2.28.0's ExpansionHunter asset (PABPN1,
ZFHX3, THAP11, FGF14) and CFTR's poly-T/TG, read off GRCh38 and ClinVar; the thresholds are
STRchive v2.31.0's. Out by design: TRGT (long reads only, and a PacBio-only licence),
ScatTR (validated on simulations alone) and genome-wide repeat screening (thousands of
alleles nobody can interpret without a cohort on the same platform). Every non-normal result
is a screening result that needs confirmation, never a diagnosis; a normal at FMR1, AFF2 or
an exclusion-only locus says nothing about anyone but the sample.

**Stage 3b terms.** DELLY 2.7.0 (BSD-3-Clause at tag v2.7.0), Dysgu 1.10.0 (MIT at tag
v1.10.0) and Truvari 5.5.0 (MIT at tag v5.5.0) are permissive. The exons are cut from NCBI's
MANE v1.5 (`src/genokeeper/resources/deletions/SOURCE.md`), the population frequencies are
gnomAD v4.1's SV sites, and the truth is GIAB's HG002 v5.0q. A shown deletion counts as a
loss of function only where 1e's predicted ones do (a carrier Tier 3 or ClinGen
haploinsufficient gene); it is at validity limited and needs confirmation by MLPA, a
microarray, qPCR or long reads, never a diagnosis. Duplications are slice 3d's; SLC37A4 is
not covered (MANE v1.5 places its only transcript on a fix contig, off the primary assembly the
callers run on), and the screen can miss a deletion.

**Stage 3d terms.** CNVpytor 1.3.2 is MIT-licensed. INSurVeyor 1.1.3 is GPL-3.0 and Gauchian
1.0.2 GPLv3 at its tag (only its `master` moved to PolyForm in 2024). KILDA 1.2.3 is
AGPL-3.0, and Scramble 1.0.2 CC BY-NC-SA 4.0: personal non-commercial use, as here, is within
it. Each is run here for you, never redistributed, and KILDA is never served. ClinGen's
gene-disease validity export (the Tier 4 list, dated 2026-12-29) and its region curations and
recurrent CNV regions are CC0. Every non-normal 3d result is a screening result that needs
confirmation, never a diagnosis. Not covered: depth events under about 1 kb (most single-exon events), target
exons in segmental duplications without a Parascopy model, GSTT1, UGT2B17 (Parascopy's
UGT2B15 model covers 21% of its MANE span), where an extra whole-gene copy lies, and
inversions and translocations (short-read inversion recall is 0.12-0.17 at 30x).

**Slice 3f terms.** haplocheck 1.3.3 and RBCeq2 2.4.5 are MIT. fastmixture 1.3.0 is
GPL-3.0, and hmmix 0.9.2's wheel ships the GPL-3.0 text while PyPI and its repository say
MIT: both are run here for you, never redistributed. hmmix's helper files and the
archaic genomes are CC BY 4.0 (Zenodo records 11212339 and 13368126). MITOMAP's Confirmed
list (`src/genokeeper/resources/mito/`, read 2026-10-30) is CC BY 3.0: cite MITOMAP as its
CitingMitomap page asks. GenCC's submissions are CC0. ClinPGx's level 3 annotations come
from the same download as the levels above, under the same terms. An HLA allele, the coeliac
screen, a MITOMAP variant and HHV-6 are screening results that need confirmation; the ancestry,
blood group, HHV-6 band and trait statements are information, never a diagnosis.

**GWAS Catalog terms.** The NHGRI-EBI GWAS Catalog's associations are available under the
general Terms of Use for EMBL-EBI Services (its licensing page, read 2026-10-21). They stay
in the lab, and those a run matches in its store; the demo carries HG002's.

<a id="third-party-data-in-the-demo"></a>**Third-party data in the demo.** What a
run takes from these sources about your own genome is written to your store, and nothing publishes
it. The one store that is public is HG002's: the demo's pages and its release carry the matched
associations, annotations and single scores above, under each source's own terms and not under
Genokeeper's licence. SpliceAI's, REVEL's and AlphaMissense's are non-commercial only, and Aldy's
results come from a tool licensed for non-commercial research only.
[NOTICE](../NOTICE) lists the sources with their terms and credits, and so does the sources page of
the demo from 0.4.0 on.

**MedlinePlus Genetics terms.** The National Library of Medicine's plain-language gene and
condition summaries are its own text, in the public domain (`evidence/medlineplus.py`); NLM
asks for attribution and implies no endorsement. They ground the explanations, and the public
demo release carries the summaries its explanations were grounded in, so they are not only
kept in the lab: attribution is in NOTICE.

**Drug-response grading.** Every drug row's level quotes one curator's level, never the stars
of ClinVar's review status (the submitter's own, not an evidence level). A gene PharmCAT calls
is graded once, on its gene row, at the guideline's recommendation strength; where the
guideline reports none, at CPIC's level for the gene-drug pair (A strong, B moderate, any
other limited), and the reason says so. A ClinPGx annotation of level 1B to 2B in such a gene has its own
row unless PharmCAT's report names one of its drugs under the same gene (nevirapine in CYP2B6, fentanyl in
CYP3A4; BR-232). A drug it names only under another gene (tacrolimus in CYP3A4, which PharmCAT names under CYP3A5;
acenocoumarol in CYP2C9 and CYP4F2, which it names under VKORC1) is that gene's result: ClinPGx's row stays beside it, and its
reason names PharmCAT's result, its gene and its source. So does a row in a gene PharmCAT does not call (clopidogrel in CES1, allopurinol in HLA-C,
carbamazepine in SCN1A, atorvastatin in APOE: `test_a_gene_pharmcat_does_not_call_gets_the_note_too`), and a row on a class or an active form
of a drug PharmCAT names under the same gene (antiepileptics under HLA-B, SN-38 under UGT1A1: a hand-made list). Where ClinPGx's own text links
the allele to another gene's result (HLA-A and HLA-C with allopurinol, linked to HLA-B\*58:01) the note gives that sentence and does not call
the result separate. A ClinPGx row is `actionable` only when it is a finding in a CPIC level A or B pair and none of its annotation's texts says
CPIC or DPWG gives no recommendation ("not clinically actionable"; `says_no_recommendation`): an ordinary pair (`*1/*1`) or an unassessed one tells the
prescriber nothing. A ClinVar drug-response record in such a gene is limited, graded on the gene's call,
unless a ClinPGx annotation on the same medicine and gene has a row at its allele (one about another medicine at the allele takes nothing from it). There, and in any other gene, ClinPGx's level of the same variant
(located at the record's own allele) grades it on ClinPGx's own words (1B strong, 2A and 2B moderate, 3 limited in
the research layer); the ClinVar record of that variant stays a limited row whose reason names
the annotations. ClinVar's record does not say which genotype it means or in which direction, so
beside ClinPGx annotations it draws no conclusion, whether you carry the variant or not: it is
unassessed and names them with their drugs, and the verdicts are theirs alone. A ClinVar
drug-response record that no annotation takes over is a limited finding when carried, and its reason
says the same of its direction. One with no star, no annotation at the variant and no gene call is unassessed when
carried, and stands in the closed section "Weak or unchecked" (BR-217). In a gene PharmCAT calls it says it is graded on the gene's
call. In any other it says which of two holds: annotations are shown at the variant, none naming both
the record's gene and a medicine the record names, and it names them with their genes and drugs
(`clinvar:828226`, tramadol in UGT2B7, beside results on codeine, morphine and others); or no ClinPGx
annotation is shown at the variant. Names are compared as written (a statin also by its class), so a
gene or a class written otherwise (UGT1A for UGT1A1, "opioids" for tramadol) does not take a record
over (BR-293). ClinVar's VCF holds one class per variant, and an expert
panel's drug class outranks the laboratories' class for a disease. For 16 such variants (Factor V
Leiden, five in CFTR, six in DPYD, two each in RYR1 and CACNA1S) a list in the package
(`clinvar_disease_classes.tsv`) holds ClinVar's own class for the disease, pathogenic or likely
pathogenic at two stars or more, with no conflicting class for another named disease. Each gives a second row,
`clinvar:<variation_id>:<RCV accession>`, graded like any pathogenic record; the drug row stays
(BR-202). Nine more variants (in ALDH2, DPYD, EGFR, KCNJ11, MT-RNR1, SLC19A1 and SLCO1B1) have only such
classes of one star or none, and the list holds each of them: carried, it is unassessed and stands in "Weak or unchecked" under its disease,
and it is no half of a pair. A class of changes found in tumours alone is left out. The list is as old as the version of genokeeper, and a row on it counts only while the VCF
still says `drug_response` alone. A refresh grades the same
calls by this rule, so a drug result can change grade at it.

<a id="clinpgx-direction"></a>**Which genotype a ClinPGx annotation is about.** ClinPGx writes one text for each genotype, and
the one at more risk is often the common one without the variant: for ITPA rs1127354 and
ribavirin it is CC that "may have an increased risk of anemia". So a finding is the genotype
its own text calls worse than another, two reference copies included, and a non-finding the
one it calls better. The words "less favourable" and "more favourable" are Genokeeper's reading
of the comparison, not ClinPGx's; a genotype between the other two is "less favourable" when it is
worse than either. The text is read by a strict rule, on its first sentence: one outcome (risk,
likelihood or response), named genotypes to compare each direction with, no condition or denial,
and three texts that agree. More risk is worse. More response is better only to a treatment: the
annotation names a condition, and no drug in it is a substance whose use ICD-10 classes as a
disorder of its own (F10 to F19: alcohol, opioids, sedatives, stimulants, tobacco and others; a
medicine among them is left out too, since the file does not say which use is meant) or a
diagnostic agent (ATC group V04, as methacholine in asthma). A sentence about some people alone
(men, children, one ancestry, carriers of another variant) or about a donor's genotype is not
read. A disease is: it is the statement's condition. Of the 28 annotations at levels 1B to 2B a
run places (download of 2026-12-05) it reads 21, and of the 1,437 at level 3 it reads 479. A first
version read 60 more, among them opposite statements by disease and "more response" to nicotine as
good; each such shape was then searched for in all 1,694 annotations it had read. Where the rule
does not read a text the statement is unassessed and says why, with the text, unless it is about
an amount of the drug, and the page's link. Two annotations of a tumour's variant (EGFR T790M) are left out. The dashboard and
`query` give ClinPGx's text for your genotype, never one that speaks of a dose, and how common
that genotype is worldwide: expected from the allele's frequency in the HGDP+1kGP panel, a
mixture of 3,380 people (6,760 alleles) from everywhere, so your own population can differ a lot. Where
the panel lacks the allele, and on chrX, nothing is said of it (36 of the 605 sites of level 3, 18
of them on chrX).

<a id="clinpgx-alleles"></a>**ClinPGx annotations keyed by star alleles and HLA types.** ClinPGx writes some annotations for named
alleles (`NAT2*5`, `CYP2C19*2`, `HLA-B*15:02`) and not for an rsID, and for the genes PharmCAT calls the
person's diplotype is PharmCAT's own (BR-231). Of the 60 annotations at levels 1B to 2B in those genes (download of 2026-12-05),
30 are of this kind; on the public genome HG002 PharmCAT names the drug for the same gene in 8 and keeps them (BR-232). The other 22 each get a gene-level
statement, with no marker, whose genotype is PharmCAT's diplotype (`*4/*6`). ClinPGx's texts speak of pairs ("one
copy of the \*5 allele in combination with any of the \*5, \*6, \*7, \*14, or \*16 allele"), so a text is never looked up
by one allele, and what a text says about which pairs is not parsed. The texts are a closed set, so all 129
texts of these annotations (24 annotations that have a text) were read by hand into `resources/clinpgx/allele_texts.tsv`,
twice, the second time by a reader who saw the source text only (131 rows, 129 texts; 58 texts were read first, and the two
readings differed on two rows, both omissions of "two copies of", and were reconciled; the other 71, CYP2D6's and CYP2C9's, were read
later and the two readings agreed on every row). A row is `text` (the first 16 hex digits of the text's SHA-256), `annotation` (the annotation's id), `gene`, `key`,
`about` (the pairs the sentence is about, `;`-joined, each `KEY+PARTNER`: an allele name, `*` for any partner, or a function class
`normal`, `decreased`, `no`, `increased` from `allele_function.tsv`, CPIC's function of the allele under the name PharmCAT 3.5.1 gives it; empty where the
sentence is about someone else, such as a donor), `direction` (`less` or `more` favourable where the sentence says the group has an
increased or a decreased risk of a harm than its comparison group, `none` where it is about how a drug is handled, gives two
outcomes in opposite directions or compares no harm) and `sentences` (the numbers of the sentences shown: the statement and the
caveat after it). No ClinPGx text is stored: the sentences are cut from the person's own download, which the hash pins.
An annotation is read only where the table holds every one of its texts, counted as the file holds them (a column `annotation` names whose
text a row is): one text unknown, changed, missing, doubled or dropped for a dose makes the whole annotation unassessed (a reason saying genokeeper
has not read it), and for an HLA type never "not carried", whatever the callers saw. The `note` column says where a row follows the source's own
slip (NAT2 `*39`); a key `*1xN` is about every copy number from two up (`*1x2`, `*1x≥3`). The annotation's keys and the types its
variant names must be the table's too, so a known text under a new key, or a type named with no row, also makes it unread. Tramadol's
texts all speak of a dose and are not kept, so its annotations are unread. The function classes are CPIC's own allele table
(`api.cpicpgx.org/v1/allele`, `clinicalfunctionalstatus`, read 2026-12-29, rows up to version 419 for CYP2C9 and 418 for CYP2D6); for every
allele both name it equals the one bundled in PharmCAT 3.5.1 (data of 2026-12-16), which the test
`test_the_function_table_is_what_the_pinned_pharmcat_says` checks against the pinned image where Docker has it, and
`allele_function_sources.tsv` records each gene's source, version and date. An allele of unknown or uncertain function (and CYP2D6's
`*68x2`, which PharmCAT names and CPIC's table does not) has no class: where the sentences speak of classes, a pair with such an
allele is unassessed ("CPIC gives none ... for one of your two alleles"), not read as ordinary, unless a text names the allele itself
(CYP2B6 `*22` and bupropion), whose sentence asks a class only of its partner. Every row shows each sentence of
its text that says the annotation covers pharmacokinetics only, and each that says CPIC or DPWG gives no recommendation ("not clinically
actionable"), whatever the medicine; `test_a_row_shows_every_sentence_that_qualifies_its_text` fails on one that no row shows. Where a pair takes two texts, those sentences stand after both alleles' sentences, once. A text about
the donor's allele, not the person's (CYP3A5 and tacrolimus, annotation 1451241780), has rows that show nothing. CYP2D6's and CYP2C9's texts (oxycodone,
mirtazapine, debrisoquine, dextromethorphan at levels 2A and 1B; acenocoumarol at 2A and 1B) are about how the drug is handled (no
direction) or, for acenocoumarol, a risk of bleeding or over-anticoagulation; ClinPGx's texts do not say that debrisoquine or
dextromethorphan are test drugs. Acenocoumarol's two annotations stand beside PharmCAT's DPWG result for the drug, which is VKORC1's,
and say so. An increased risk is "less favourable" and
a decreased one "more favourable"; an HLA type the person does not carry is a non-finding, read only where OptiType and T1K agree on it,
positive or negative (PharmCAT's diplotype is OptiType's alone, and the callers must agree only at `HLA-B*15:02`, `*57:01` and
`*58:01`); where they differ, or one made no call, it is unassessed and says so (the store's `hla:` rows ask the same of the types they
hold). A sentence about how a drug is handled is shown with the reason "direction unclear" and ClinPGx's level in its own words ("a
moderate level of evidence"), with no more said of it. A statement is also unassessed where PharmCAT gives no single diplotype with a
phenotype (CYP2D6 on HG002) or where no sentence read is about the pair. The names are compared as written, except that ClinPGx's `*1xN` is every copy number from two up. How common the diplotype is is
not given. The 7 annotations of genes PharmCAT does not call (HLA-C, HLA-DRB1, HLA-DPB1, CYP2A6) and the 280 of level 3 are not matched.

### What has been run on Linux x86_64

As of 2026-12-25, on one PC: WSL2, Ubuntu 24.04, rootless Docker, public GIAB data only. One 16 GiB memory
limit held `genokeeper` and its containers together, and a test wrapper told `genokeeper` that Docker had 16 GiB:
without it the score steps would have planned for the whole machine's memory, about 62 GiB (BR-181; they now read the
run's own limit, which has not been run there).
A whole genome has been run and calibrated in full on Macs with Apple silicon only.

| What | How far |
|---|---|
| Test suite | passes: 3,605 passed, 40 skipped, 35 of them the dashboard's for want of Node |
| Bootstrap | never from start to end. Its steps ran one at a time, and some reference files were copied from another lab after downloads failed. Two were never complete: `--with-typing` was killed for memory (fixed since, not run again there: BR-159), and `--with-sv` was not run. The Scramble image was missing |
| `calibrate --only small_variants` | built its table on HG003 (27x) from the FASTQ: alignment, QC, DeepVariant, grading; SNP F1 0.9956, indel F1 0.9933. The grading was killed for memory until its Java heap was limited by hand; the product now sets a limit itself (BR-121), which has not been run there |
| Every other table | not built. They need HG002's two libraries, some also HG004 |
| `genokeeper run` on HG003 | ended with exit code 0, with the alignment and the calls reused from the calibration. No genome has gone from FASTQ to results in one job |
| `run --gvcf` | not run |
| The daily check's timer | not run |

**What the run's results hold:** genotypes with the error rates of that small-variant table, ClinVar findings,
drug response (PharmCAT and ClinPGx), the mitochondrial haplogroup, the single-gene traits, research associations,
VEP's predicted findings, and 14 of the 45 chosen polygenic scores; the other 31 had too few matching
variants, as many as on public HG002 on a Mac. A fault of ours caused that (BR-196). It is fixed in this version, and
the scores were not run again on Linux.

**What was not assessed, for want of a table:** repeats, SMN1 and SMN2, the Y haplogroup, deletions, copy number,
insertions, paralogs, Lp(a), HLA, HHV-6, runs of homozygosity, blood groups and ancestry; the sex-dosage and
allele-fraction checks had no bounds. Separately, several of these callers were started once on the same alignment to
see that they run (DELLY, Dysgu, CNVpytor, the stage 3 and paralog tools, INSurVeyor); nothing they found was
graded, and Scramble was not among them.

**The 27 research scores failed:** a step of their pipeline was killed at the memory limit, and the run went on
without them. In the chosen scores' step tasks were killed too and passed on a retry. Under one limit
`genokeeper` itself takes about 4 GB that the containers then lack. How much memory a Linux machine needs is not
established.

### Reads from a BAM or CRAM

`genokeeper run --reads FILE` takes a BAM or CRAM that holds every read of the run, for a
delivery without FASTQ or one whose FASTQ was deleted. With no FASTQ in `data/raw/`, the one
`*.bam` or `*.cram` there is taken without the flag. The provider's alignment is never used:
its aligner, reference and flags are not the ones the calibration tables were measured with.
The reads are written back as a gzipped FASTQ pair (`samtools collate | samtools fastq`), once,
under `reports/work/reads/`, and the run goes on from the platform gate as it does for any pair.

- **Which records become reads.** Every primary record, once. A secondary or supplementary
  record is another alignment of a read already there. Duplicates, reads that failed the
  provider's QC and unmapped reads stay: they were in the FASTQ, and the run marks duplicates
  itself. Qualities kept in `OQ` are the ones written.
- **A CRAM needs `--reference FASTA`**, the FASTA its provider aligned to. Every contig's MD5 in
  the CRAM's header must be that FASTA's, so a FASTA of another build or naming is refused,
  naming the contig. That FASTA is the only source of the reference: samtools is given an
  index made from it for the run, in a temporary folder, so an older index beside the file
  cannot send it to `REF_PATH`, a cache or the path in the CRAM's header, and nothing is
  written beside your file. The FASTA is read plain or under bgzip, not gzip. The flag is
  needed once; later runs and `genokeeper refresh` reuse the pair. A CRAM given without it,
  in a lab that holds no converted pair, is refused in seconds with the flag named.
- **Refused in seconds, before anything else:** a file that is neither BAM nor CRAM by its first
  bytes, or cut short; read groups of more than one sample; and, among the first 100,000
  records, reads of another platform (the same test of read names and quality levels as for
  FASTQ; the header's `PL` is not read, since DNBSEQ data is often labelled ILLUMINA), reads
  that are not paired, a hard-clipped primary record (its bases are not in the file), and
  qualities the header says were recalibrated (`@PG` naming BQSR) with no `OQ` kept: the
  FASTQ, or a file that kept `OQ`, is what the run takes then. Recalibration is detected from
  the header's program records (`@PG`) alone: a program named for the step (`ApplyBQSR`,
  `BaseRecalibrator`, anything with `bqsr` in its name), or a command line that names it as an
  option or a word (`-BQSR`, `--run-bqsr`, `BQSR=…`, `ApplyBQSR`). Of a `KEY=value` token
  only the key is read. Any other token with a slash or a dot in it is not read unless it
  starts with a dash; an option's value made of letters alone is read (`-T nobqsr` counts),
  and an option that turns the step off is taken as naming it,
  so a file can be refused although its qualities are the sequencer's. The run's FASTQ is the
  way past a wrong refusal. No header of a sequencing provider's own pipeline was at hand to
  check these spellings against (BR-066), and the rule is due a redesign (BR-069). A run
  without samtools or seqtk on the PATH is refused here too.
- **Refused after the conversion:** a pair whose reads and bases are not the file's (`samtools
  stats` against `seqtk size`). That is how a read without its mate, or a single-end read, past
  the first records is found; such a file was filtered and is not a whole run.
- **Disk:** free space of 3.6 times a CRAM's size, or 2.6 times a BAM's, on the disk that holds
  `reports/`, checked once the file is hashed and before any read is written. The CRAM
  factor was measured on the calibration libraries; the
  BAM factor is derived from it. The pair stays in the step cache, about twice a CRAM's size.
- **Time:** one pass to count the reads and one to write them, before the alignment.

What this does not check. The pair's reads come in another order than the delivered FASTQ's,
and bwa estimates the insert size per batch of reads, so single alignments can differ from a
run on the FASTQ; the calibration's HG002 and HG003 libraries were re-aligned from pairs in the
same order. Pairs a provider removed whole cannot be seen. A hard clip past the first records
is not looked for. Recalibrated qualities are seen only when the header names the step. A
read with no qualities past the first records is written with a constant one (BR-064). The
tests run invented reads, where the pair, the alignment and the stored rows equal the FASTQ
run's; a whole genome has not been run from a BAM or CRAM yet.

### Calls from a gVCF

`genokeeper run --gvcf FILE` (experimental: it may change in any release) builds a run from one person's GRCh38 gVCF from DeepVariant or
DRAGEN, for someone who has the calls and not the reads. DRAGEN names its gVCF
`*.hard-filtered.gvcf.gz` ([below](#a-dragen-gvcf)). With no reads in `data/raw/`, the one `*.vcf.gz`
or `*.vcf` there is taken without the flag. With the reads of an original DNBSEQ-T7 or an Illumina run, use them instead, `--reads` for a BAM or CRAM and `--fastq1` with
`--fastq2` for a FASTQ pair: a run from reads gives everything below, with measured error
rates, and what a file of calls cannot. If you already have a run from a gVCF, start it in
another working folder: one folder holds runs of one kind, and today a BAM or CRAM is
converted, for hours, before the folder is refused (BR-184).

A gVCF and not a plain VCF, because only a gVCF says at each site whether the person is
reference, variant or unread. A plain VCF lists variant sites, so a site it does not list could
be either reference or never looked at, and no negative could be stated from it.

- **Refused in seconds, in one line, before any table is looked for:** a file that is not a VCF
  (a BCF is named), a directory, a file that cannot be read; no sample, or several; imputed
  genotypes (`DS`; or `GP`, which only DRAGEN writes itself); another build (GRCh37 and T2T-CHM13 are named by chr1's length;
  otherwise the first REF base that is not the lab's reference's); another caller by its
  header; records that are not that caller's gVCF (a symbolic ALT other than its own,
  `<*>` for DeepVariant and `<NON_REF>` for DRAGEN; a block
  without `MIN_DP`, a variant record whose FILTER is `.`); and a file with no reference block,
  which is a plain VCF. The header and the first 100,000 records are read.
- **Refused after the import:** a file that is not one whole germline genome. Its calls must
  cover at least 80% of the autosomes at 10 reads or more (a public whole genome covers 94%,
  an exome 1%), and their Ti/Tv and het/hom must sit inside `[qc]`'s bounds. And a file with
  a variant record whose REF base is not the lab's reference's (lifted over, or edited),
  found by `bcftools norm` on every variant record.
- **The import** writes the file bgzipped and indexed under `reports/work/calls/`, with
  `1`-style contig names as `chr1`, records on contigs the lab's reference lacks left out, and
  the sample under the run's own name; and beside it the variant records alone. Genotypes,
  qualities and depths are copied as written, with one rule: a record under another filter
  than `PASS`, `RefCall` and `NoCall`, a reference block among them, is written as a no-call,
  so its site, every base it spans and an allele that deletes it are `genotype unknown:
  no call`. The run prints how many records it read so, and nothing of their filters' names.
- **The bases the reference masks.** The lab's GRCh38 has N where the assembly falsely
  duplicates a region (ten intervals, 972,401 bases, on chr9, chr13, chr16, chr21 and chrX).
  A file called by someone else was most likely called on GRCh38 without that mask and holds
  records there: one public whole genome has 77,339. The import leaves out every record that
  starts on a masked base or whose REF reaches one, and the run prints how many. A run from
  reads reads nothing there either. A reference block that starts before a masked interval
  is kept whole; one that starts inside it is left out whole, so the few bases it covered
  past the interval read as `genotype unknown: no coverage`.
- **A file called without the mask states no genotype in twelve regions.** Each masked
  region is a false copy of a true one (1,237,625 bases in all; CBS, KCNE1 and SIK1 are in
  chr21's, PRODH in chr22's). A caller on the reference without the mask saw the reads of each true
  copy shared with its false one, so it can write a variant there as confident reference.
  When a record left out above has a real base, the file was called without the mask, and
  every genotype in those twelve regions, reference included, is `genotype unknown: this
  file was called on a reference without the mask of GRCh38's false duplications, where
  this region's reads are shared with a false copy; a run from DNBSEQ-T7 reads reads it`. That
  holds for every statement and for what PharmCAT, the scores, runs of homozygosity, blood
  groups and genetic similarity are given. The run prints one line naming the regions'
  count and those four genes. A file called on the masked reference is graded there as anywhere.
- **Sex** is `--sex`, or read from chrX: the share of SNVs on the mappable non-PAR chrX whose
  allele depths are balanced (at most 0.42 is male, at least 0.54 female; six male and five
  female public files give 0.05 to 0.32 and 0.59 to 0.65). A share between the two, or a file
  without allele depths, refuses and names `--sex`.
- **Every genotype is graded without a measured error rate.** The calibration tables were
  measured on this pipeline's own calls from DNBSEQ-T7 reads; they say nothing of another
  caller's version, model, reads or reference. So `p_wrong` is null, the level comes from the
  caller's own GQ and is never above medium, and each known genotype carries the warning `not
  calibrated: called by <caller> <version> outside this pipeline`. The caller and version are
  what the header declares; nothing checks them. A genotype is stored unphased.
  A `medium` here is therefore the caller's opinion and not a measurement, and it can be too
  kind: on one public whole genome run both ways, 2,088 of 947,908 genotypes (0.22%) read
  `medium` from the file and `low` from the reads, where the calibration measured an error of
  1.0% to 7.2% for their kind; about 3,840 statements, nearly all GWAS associations, rest on
  them (BR-179). Confirm in a clinical laboratory whatever matters.
- **Not assessed, with the reason `needs the reads: this run was built from a VCF`:** chrM
  (ClinVar's chrM claims, MITOMAP, the mitochondrial haplogroup), CYP2D6, CYP2B6, HLA-A, HLA-B
  and MT-RNR1 for PharmCAT, read-backed phase, repeats, SMN1 and SMN2, the Y haplogroup, the
  deletion screen, copy number, insertions, paralog loci, Lp(a), per-gene coverage, the
  sex-chromosome dosage check, HLA typing and HHV-6. None of these is a negative: `genotype
  --gene` and the dashboard's carrier topic say that deletions, depth changes, insertions,
  repeats and paralog loci were not screened, and the gene's counts of the first three are
  null, as for a run from reads whose screen did not run.
- **Assessed as in a run from reads:** ClinVar's claims, PharmCAT on its positions, ClinPGx,
  polygenic scores, GWAS associations, VEP-predicted findings, traits and, with a current
  slice 3f table, blood groups, runs of homozygosity and genetic similarity.
- **One kind of run per working folder.** A store that holds runs from reads refuses a VCF,
  and the reverse, naming another working folder (which may share the lab), so `changes`
  never compares calls from reads with a file's. `genokeeper refresh` on a store built from
  a VCF runs on the VCF in `data/raw/`.
- **Where it says so:** `genokeeper run` prints one line after the run's id; the dashboard
  shows one under its intended use; `query` prints it under the run's id, and `query --json` names the
  caller under `versions.calls_from`, which the `genome-ask` skill reads. `show`, `genotype`
  and `changes` do not say it (BR-185).

What this does not check. Whether the file was merged, normalised, filtered by position or
lifted over from another build after its caller wrote it: a lifted file has GRCh38's REF bases
and may have lost records on the way. Whether a file with no record on the masked bases was
called on the masked reference: one called without the mask and then cut to a set of regions
looks the same, is recorded as `masked`, and has its genotypes in the twelve regions stated.
The Neanderthal share and the run's own measures of the file (Ti/Tv, het/hom, the depth
medians) read the variant records as written, the twelve regions included. On one public
whole genome called without the mask the regions hold 4,048 of 6,538,964 variant records
(0.06%), with a het/hom of 1.43 against the file's 1.45, and seven `PASS` records on the
2,031 of their bases the Neanderthal step counts as callable. None of the regions is on
chrX, which the sex is read from. Whether the caller's GQ means for that caller's version
and reads what it means here. Past the first 100,000 records, a
variant record's REF is checked against the reference, and nothing else is but by bcftools
reading the file through and by the whole-genome bounds; a reference block's REF is not
checked there. The file is read where it lies,
read-only; the import's copy stays under the working folder's `reports/`, and no part of it is
sent anywhere. The lab needs the same bootstrap as for a run from reads, though the aligner
and DeepVariant are not started. The tests run invented files, where each rule above is
asserted. One public sample's whole genome (HG002) has been run from two DeepVariant gVCFs, and
once from [a DRAGEN one](#a-dragen-gvcf), all on a Mac: no whole genome has been run from a VCF
on Linux or Windows yet.

- **The gVCF this pipeline's own DeepVariant wrote**, compared with the run from its reads: every
  difference was one this section names or follows from it. A `low` genotype is given to the
  scores and to the blood-group caller as missing, so a score can move (by at most 5.8 percentile
  points there) and a blood group can be unassessed (four there).
- **A gVCF made elsewhere**: DeepVariant 1.10.0 on reads of the same sample from another sequencer
  (DNBSEQ-T7+, not the DNBSEQ-T7 this pipeline accepts), called without the mask. The import left
  out 77,337 records on masked bases. All 956 genotypes the run looks up in the twelve regions are
  unknown with the reason, and none outside them is by that rule. Of the 960 statements the run
  from reads makes there, 616 are unassessed and 344 are watch items: ClinVar variants of
  uncertain significance in CBS, a gene on the carrier list, where such a variant is a watch item
  unless the person is known not to carry it. Against the run from this
  pipeline's reads, 209 known genotypes differ and 944,824 are equal, as two sequencing runs of one
  person can; no statement changed between finding, watch item, non-finding and unassessed unless
  its genotype did or it needs the reads. Scores moved by at most 6.1 percentile points. The run
  took 9 hours 28 minutes; its largest container used 11.45 GiB of the 15.6 GiB Docker had.

Another DeepVariant version, and a file of another person, have not been run to the end.

#### A DRAGEN gVCF

`genokeeper run --gvcf FILE.hard-filtered.gvcf.gz --sex male|female`. Everything above holds,
with these differences:

- **`--sex` is required.** DRAGEN writes a man's chrX with one allele, and the limits that read
  the sex from the calls were measured on DeepVariant files. A wrong word is not noticed: a
  man's file run as `female` reads a variant on his only X as one copy of two, `medium`, with no
  warning. `genokeeper refresh` uses the sex the store's newest run was given with the same file;
  with another file in `data/raw/` it stops, and you run `genokeeper run` with `--sex`.
- **Read as unknown:** a base with no record, and an allele whose reference bases reach one; a
  block with GQ 0, which DRAGEN's manual calls no evidence; a block or
  a variant under any filter of DRAGEN's; and a genotype that calls an allele the caller did
  not name. DRAGEN's own filters cover most of the coding bases of a few genes that have a
  near copy elsewhere, so such a file says little of them: in one public genome of DRAGEN 4.4.7
  about nine in ten of ClinVar's statements in GBA1 and in HBA1 and HBA2, and seven in ten in
  CYP21A2, read unknown, against 0.5% of all.
- **Called with the mask, or without.** DRAGEN writes no block on most masked bases and a few
  at a region's edge, so the rule above would misjudge it. Its file counts as called with
  the mask when its records cover at most 1% of the masked bases of chr1-22, X and Y, and the
  median depth of the twelve true copies is at least 0.85 of the autosomes', a base with no
  record counting as depth 0. Otherwise the twelve regions read as unknown. Of public files,
  4.4.7 gives 0.0007% and 1.10; 3.7.6, called without the mask, 35% and 0.
- **An insertion or deletion in a difficult region** (a tandem repeat, a homopolymer, a
  segmental duplication or a stretch of low mappability) is `medium` only from GQ 40 and `low`
  below it, with a warning that says so. Every other call is `medium` from GQ 20, except in a file made
  without machine learning (below). This rests on one
  public genome, HG002 called by DRAGEN 4.4.7, against GIAB's v5.0q truth in all its benchmark
  regions, chrX and chrY included. From GQ 20, 1.83% of
  those calls were wrong (10,897 of 595,424), over the 1% `medium` allows; from GQ 40, 0.21%
  (591 of 282,974). The bound was chosen on the same genome; the only other
  file it was tried on is the one below. The polygenic scores and the blood-group caller take a call held at
  `low` as missing. From GQ 20, the other kinds of variant were wrong in 0.67% (single letters in
  difficult regions), 0.53% (insertions and deletions elsewhere) and 0.02% (single letters
  elsewhere) of calls, and reference blocks in under 0.003% of bases. Near GQ 20 each kind is
  worse than its average.
- **Files made without DRAGEN's machine-learning step** (no `##ML=` line, as in 3.7.6) are
  read the same, and the GQ 40 bound in difficult regions holds single-letter changes too. The run,
  the dashboard and `query` say that the file's confidence numbers are on an older scale. Measured on
  one file, public HG001 by DRAGEN 3.7.6, against GIAB's v4.2.1 truth. That truth leaves out hard
  regions v5.0q has, so each rate was also corrected: multiplied by how much higher 4.4.7's error rate
  on HG002 is on all of v5.0q than where both truths reach (on chr1-22 without the false
  duplications, where 4.4.7's 1.83% above reads 1.86%: 10,818 of 580,418).

  | Variants in difficult regions | From GQ | Wrong | Of | Rate | Corrected |
  |---|---|---|---|---|---|
  | single letters | 20 | 2,547 | 571,297 | 0.446% | 1.409% |
  | single letters | 40 | 874 | 539,230 | 0.162% | 0.512% |
  | insertions and deletions | 20 | 1,097 | 313,628 | 0.350% | 0.930% |
  | insertions and deletions | 40 | 679 | 303,050 | 0.224% | 0.596% |

  **For single letters the bound is looser than the rule written before the measurement.** That rule
  asked for at most 0.5% corrected and gave GQ 50; GQ 40 misses it with 0.512%, and was chosen
  after the numbers were seen. In the other six groups GQ 20 met the rule. One person and one version stand
  for every such file. The mark is the missing `##ML=` line, not the version: a newer file whose
  header lost that line is treated as an older one, and no 4.x file made without machine learning was
  seen.
- **Only the fields a run reads are copied** (GT, GQ, DP, MIN_DP, AD). The allele fraction is
  taken from AD, as DRAGEN writes no VAF.

One DRAGEN file has been run to a finished store: public HG002 by 4.4.7 (2026-12-26, 11 hours on
a busy Mac). It shows that the steps after the genotypes (PharmCAT, scores, predicted variants,
blood groups, ancestry) finish on such a file, not that their results are right: that was not
measured. A file made without machine learning has not been run past the genotypes. Files of
DRAGEN 3.7.6 and 4.4.7 were read whole, 4.0.3 and 4.2.7 in part, 4.5 and 4.6 not at all. A GATK
gVCF whose header was changed to say DRAGEN would pass, since both write `<NON_REF>`.

**Sequencing.com.** Two other open-source projects,
[WGS Extract](https://github.com/WGSExtract/wgsextract-cli/blob/main/docs/interop.md) and
[OwnGenome](https://github.com/GeiserX/OwnGenome/blob/main/docs/vendor-guide.md), report that Sequencing.com gives its
customers a gVCF; WGS Extract says it is made by DRAGEN. We have not seen a customer's file and
found no statement by the company. genokeeper checks the file before it grades anything. If
the file is laid out differently, it stops with one line that says what differs. If that
happens, please open an issue with the reason it gives. Leave out the file's path and any
position, and never attach the file.

## The fine-scale reference

`genokeeper build-fine-panel` builds the reference that the fine-scale similarity statements
read (`ancestry:closest`, below). Nothing sample-level ships with
genokeeper: the command downloads AADR's Human Origins modern samples (v62, CC0 1.0, the
Poseidon mirror's package, 653 MB once) and UCSC's hg19 to hg38 chain into `<lab>/ancestry-fine/source/`, each file
pinned by sha256 (a mismatch refuses), and writes `pruned.{bed,bim,fam}`, `manifest.json`, `centroids.json` (group counts, centres and
spreads; no individual's coordinates) and `pca/` (plink2's eigenvalues, allele weights and
frequencies) beside it. Cite Mallick et al. 2024 (Sci Data 11:182) and the Dataverse record
doi:10.7910/DVN/FFIDCW; the original studies of the groups are listed in AADR's annotation file.

The steps: the individuals kept are those AADR assesses PASS, whose group label is not
`Ignore_…` or `…-QCremove` and whose id is not one of the GIAB trio's; the sites are lifted
with pyliftover (MIT; a pure-Python reader of the chain file, no network at run time), a site on
the reverse strand has its alleles complemented, and a site is kept only if the GRCh38 FASTA's
base is one of its two alleles. A/T and C/G sites would pass that check on either strand, so
they are dropped first. The reference is then LD-pruned (plink2, window 1000, step 50, r² 0.1,
MAF 0.01) in pgsc_calc's image, offline. The trio's genotypes at the kept sites come from GIAB's
public benchmark sets under `<lab>/giab/` (a called variant, homozygous reference inside the
benchmark regions, missing elsewhere), and KING kinship against every kept individual removes
any with kinship above 0.0442 (third degree or closer) to HG002, HG003 or HG004; the build then
checks the written fam and fails if the trio or a relative is in it. A KING table that does not
read HG002's parents as first degree (above 0.177) refuses the build: it could not see the
trio's relatives either.

The benchmark sets come with `scripts/bootstrap.sh --with-calibration`, `--with-hg002` and
`--with-hg004`, which also fetch reads, so a default lab does not have them. Without them the
build skips the kinship check and builds only if the kept individuals are exactly the 4,024 the
check passed on (a pinned checksum of their ids; the package is pinned, so the list is a
constant); any other selection refuses in one line before the plink2 runs, naming the missing
sets. The manifest says which happened (`trio_check`). A failed build removes the manifest, so
a half-built folder is not a reference.

**What the first build measured** (2026-12-23, v62 HO Modern):

- 4,316 individuals: 292 dropped (291 labelled `Ignore_`, 1 assessed QUESTIONABLE), 4,024 kept in
  356 groups; 48 groups have at least 20 individuals. No id of the trio is in the package.
- The Ashkenazi group holds 8 individuals, **7 of them assessed PASS**: the eighth (YZ024) is
  marked as a probable sample mix-up with an Iran_Zoroastrian sample. The reference has 7.
- 584,131 sites: 4,411 are not autosomal, 138 are unmapped, 42 map off the autosomes; 579,540
  are lifted and every one of them has a FASTA base that is one of its alleles. None is
  palindromic: the Human Origins array was designed without A/T and C/G sites, so the strand
  rule drops nothing here. 43,087 remain after pruning.
- No kept individual has kinship above 0.0442 to the trio. KING read HG002 against HG003 and
  HG004 at 0.245 and 0.250, and the trio's calls at the kept sites are 99.6%, 98.5% and 98.6%
  genotyped.
- Not run: the same check on genokeeper's own calls for the trio.

### Closest reference groups

`ancestry:closest` says which reference groups a genome is nearest to, as **genetic similarity to
reference samples**: not what a person is, not a heritage, not a nationality. The reference's
20 principal components come from plink2 (`--pca 20 allele-wts`); the person and each reference
individual are projected through the same `--score` call, so their coordinates are comparable.
A group's centre is the mean of its individuals' coordinates; groups of 20 or more individuals
can be named, and the nearest three of them by Euclidean distance are listed with the panel's
own label, the number of reference individuals, the distance and the group's spread. Every
ancestry finding ends with: "This describes similarity of your DNA to reference samples. It says
nothing about religion, identity or nationality, and it does not change any health result."

How far a repeat of the measurement moves the answer is measured on the person: the genotypes
are projected ten more times on a random half of the 1 Mb blocks of sites, and the standard
deviation of the first group's distance is the *repeat spread*. Every group with a centre
competes, whether or not it has enough individuals to be named. A group is "clearly closest"
only when its centre is the nearest of all, it can be named, its own claims were not too often
wrong in the table, and the gap to the second centre of any group exceeds the table's factor
times that spread; with no factor measured nothing is called clear. When the nearest centre
belongs to a group with too few samples to name, the statement lists the nearest groups that can
be named and says that such a group is as close or closer ("a reference group with too few
samples to name is as close or closer"). A person whose nearest centre is farther than 99% of
held-out reference individuals are from their own gets "no reference group is close". With fewer
than 75% of the reference's sites genotyped in the calls the statement is unassessed (that
threshold is a design value, not measured). A group with fewer than 20 reference individuals is
never named unless the table names it; a statement that is not "clearly closest" and has no
sentence of its own about such a group (it does not say that one is as close or closer, or that
no group is close) adds that a group with too few samples may also be close and the panel cannot
tell. Every ancestry
finding's stored reason ends with the sentence above; an unassessed statement carries only its
reason.

The table `ancestry_fine` (`genokeeper calibrate --only ancestry_fine`, which needs the
reference of `genokeeper build-fine-panel`) holds what the statement reads. It is measured by
five-fold cross-validation over the reference (seed fixed): for each fold the PCA is rebuilt
without the fold and **every** held-out individual, whatever its group, is projected and ranked
against every centre. A "clearly closest" claim is wrong when the individual's group is another
one. Measured on 2026-12-23 on the pinned package, after Docker Desktop's engine switch (the
append fault no longer reproduces), twice, with an identical `table.json`:

- 1,706 held-out individuals belong to the 48 groups with 20 or more individuals; the nearest
  centre of all is their own group's for 915 (54%); 11 groups reach 90% and 6 reach all. The rest have a neighbouring centre nearer, often
  one of a group with too few individuals to name (Yoruba.HO is 0 of 21, with YRI.HO beside it;
  Dong.HO 0 of 20; Qiang.HO 0 of 20); each statement shows its first group's held-out count;
- "clearly closest": the factor is chosen as the smallest of 2, 3, 4, 6 and 8 whose claims,
  over all 4,024 held-out individuals and after leaving out groups whose own claims are wrong
  more than 5% of the time, are wrong at most 4% of the time over at least 30 claims. Claims
  [claims, wrong] by factor: 2: [218, 11], 3: [270, 20], 4: [232, 13], 6: [172, 11],
  8: [119, 3]; factor 8 is kept and no group is left out. Judging each fold by the factor chosen
  on the other four folds gives 119 claims, 3 wrong (2.5%), under the 5% the claim promises;
- what each kind of person is told: of the 1,713 individuals of groups that can be named, 116 are
  "clearly closest" (none wrong), 925 get the nearest groups unranked, 640 get "a group with too
  few samples to name is as close or closer" and 32 "no reference group is close"; of the 2,311
  individuals of the other 307 groups, 3 are "clearly closest" (all three wrong), 216 get the
  unranked list, 2,024 the too-few-samples note and 68 "no reference group is close" (the 1,713
  include the 7 Ashkenazi individuals, which are counted by their leave-one-out check below, not
  in the 1,706 above). The claim
  is therefore rare and rarely wrong; most people get a list, not a ranking;
- no reference group is close: beyond 3.07 spreads from the centre of the individual's own group,
  the 99th percentile over held-out individuals of every group that has a centre;
- the Ashkenazi group has 7 individuals that AADR assesses PASS. Each was left out in turn, the
  PCA rebuilt, and its nearest centre of all read: 7 of 7 nearest to it, so the group may be
  named, with the note "supported by 7 of 7 held-out reference individuals; not confirmed on an
  independent set". The pass mark is at most one miss; applied with the same rule (each
  individual's nearest centre of all, from the folds) to the 221 groups of 5 to 19 individuals it
  passes 40, but 62 of those 221 groups, among them the 22 of exactly five individuals, cannot be
  tested in full by the folds (159 can), so the 40 shows neither that the mark is weak nor that it
  is strong ([BR-072](bugs/BR-072.md)).

Sizes of the claim: 0 wrong of 116 claims on the individuals of groups that can be named has a 95%
(Clopper-Pearson) upper bound of 3.1%; pooled over everyone, 3 wrong of 119 claims is 0.5% to
7.2%. The held-out people are the reference's own mix of groups, not the mix of people who run
genokeeper; the rows for factors 2 to 6 count claims after gating on the same individuals, and
the factor grid and marks were set after a first table.

The LD-pruning stays at r² 0.1 with 43,087 sites. What limits the ranking is how distinguishable
neighbouring groups are, not the number of sites. Limits the table does not remove: the pruning
used every individual, relatives within a group sit in different folds, folds are not stratified
by group, and the repeat spread comes from ten repeats of one person
([BR-075](bugs/BR-075.md)). The repeat spreads of the three GIAB benchmark genomes fall between
the 11th and the 45th percentile of the held-out array individuals', so the factor transfers
for benchmark-quality genotypes; whether it does for every sequencing run is not measured.

#### The second reference for the Ashkenazi group

The reference has 7 individuals of the Ashkenazi group (`Jew_Ashkenazi.HO`), so what the
statement says of that group rests on a leave-one-out check of seven people. `genokeeper
build-fine-panel` therefore builds a second reference beside the first, under
`<lab>/ancestry-fine-extended/`: the same panel at the sites it shares with GSE23636 (471
Ashkenazi controls genotyped on an Affymetrix 6.0 array; GEO series GSE23636, public since
2010-08-16; Bray et al., PNAS 2010, [doi:10.1073/pnas.1004381107](https://doi.org/10.1073/pnas.1004381107);
the series' summary record states no terms of use, and none was established beyond that,
BR-173), LD-pruned among those sites, with part of that cohort added to the one group. The rest
of the cohort is held out: its people are in no file of the reference, but they do take part in
two filters that choose the cohort's sites before the split (a site not variable in the whole
cohort, or missing in more than 5% of it, is dropped). The held-out part is min(200, 45% of the cohort) people drawn
with a fixed seed (20261223), and each part must hold at least 100. The cohort's two files and
UCSC's hg18 to hg38 chain are downloaded once (222 MB), each pinned by sha256; a failed or stopped build keeps them and the
reference built before; nothing derived
from them ships. A second build that fails removes its folder and leaves the first reference as
it was.

**What runs for whom.** `genokeeper build-fine-panel` measures a gate on the second reference
as the last step of building it and keeps it in that reference's manifest, with the numbers
and the plink2 image it was measured under; a gate measured under other ones is not read.
No calibration table holds anything of the second reference: building, rebuilding or
removing it leaves `ancestry_fine` current. A run on a lab that has the second reference projects
the person on it once (step `closest-extended`) and keeps the nearest group of all. The second
reference decides only what is said of
this one group. Every other part of the statement, the listed groups and their distances
included, comes from the first reference; no distance of the second is shown or compared with one
of the first.

**The gate.** The group is named on the second reference only if all of these hold:

- of the held-out people, at least 0.90 have the group as their nearest of all, and the lower
  end of the Wilson 95% interval of that share is at least 0.85;
- a batch check passes, so that an artefact of the array is not read as a population match: on
  each of the first 10 components the mean of the panel's own people of the group and the mean
  of the held-out people differ by at most 1.2 held-out standard deviations, and the
  genomic-control inflation of the allele-frequency difference between the panel's own people
  and the cohort's added part is under 1.3. The verdict is computed on the unrounded values; the
  manifest stores them rounded to three places.

The build also counts, over five folds of the second reference, how many held-out people of
every other group have this group as their nearest. The statement cites that count; it is not
one of the gate's conditions.

**What the statement says.** A person is *confirmed* when the group is their nearest in the
second reference. Then the claim carries `independent_check` with status `confirmed`, and the reason gives
the second reference's numbers in place of the leave-one-out sentence: the people of the group in
it, its sites, how many of the held-out people had the group as their nearest, and how many
held-out people of other groups did. This is said also where the first reference does not list
the group: the two references answer different questions. Where the first reference finds no
group close, the second adds nothing and the statement is the first's alone. Where the
first reference lists the group and the person is not confirmed, the group stays listed, the
status is `not_confirmed` and the reason says so in place of the leave-one-out sentence. Not
confirmed and not listed: nothing changes.

**The fallback.** With no second reference, no gate in its manifest or one measured under other
numbers, a gate that does not name the
group, a `closest-extended` step that failed, or under 75% of the second reference's sites
genotyped in the calls, the statement is exactly the one the first reference gives alone. The
step's failure is never a reason to withhold `ancestry:closest`.

**Limits.**

- The added and the held-out people were genotyped on an array; a genome run through genokeeper
  is sequenced. The batch check compares array people with the panel's own, not with sequenced
  ones.
- One cohort: the people added and the people who test the gate come from the same study.
- The "clearly closest" tier is withheld for this group wherever the second reference is read:
  the margin that tier promises was not stable for it when the same people were divided in
  different ways, so the statement gives the measured counts and no ranking claim.
- No percentage is given: the second reference names a nearest group, not a share of ancestry.

**The cohort's check.** The cohort was checked once, on the pinned files, on 2026-12-23: 471
people in; 0 dropped for call rate, 0 for kinship above 0.0442 inside the cohort, 0 for kinship
above 0.0442 to the panel's seven people of the group, 0 for kinship to the GIAB trio; 471 out.
The build does not repeat a check that can drop nobody from pinned bytes; it refuses a file whose
sha256 differs. The check must be run again before a pin changes; its code is on branch
`feature/fine-ancestry-ashkenazi`, commit 14bd3ad, `ancestry/gse23636.py`, function `prepare`.

**No distance bound.** How far a person may sit from the group's centre and still be confirmed
is not limited. A bound taken from the held-out array people (the 99th percentile of their
distance to the centre, 1.73 of the group's spreads) did not hold for sequenced genotypes: of
three sequenced people of the group (the GIAB trio's benchmark genotypes), two were beyond it
while all three had the group as their nearest. So the rule reads the nearest group, the
quantity the counts below measure, and leaves "no group is close" to the first reference.

**Measured** (builds of 2026-12-24, on macOS arm64 and again on Linux x86_64 with every figure
equal; both labs hold the GIAB trio's benchmark sets. With those sets the second build repeats
the kinship check against the trio at its own sites and drops one panel person the first
reference keeps (BR-085); a lab without them keeps that person, so its own counts of other
groups' people are one higher than these). The second reference has 34,727 sites (137,353 shared before pruning)
and 278 people of the group: the panel's 7 and 271 of the cohort; 200 are held out. Of the 200,
200 have the group as their nearest of all (lower end of the Wilson interval 0.981). Over five
folds, 0 of 4,016 held-out people of other groups and 278 of 278 of the group's own have it as
their nearest. Batch check: the largest difference on a component is 0.815 held-out standard
deviations and the inflation 1.053; passed.

Sequenced genotypes, by nearest group only: five public GIAB samples placed from their benchmark
genotypes. HG002, HG003 and HG004 (the Ashkenazi trio, one family) have the group as their
nearest; HG001 and HG005, of other ancestries, do not. A full run of HG002's own reads (a
calibration library, through the pipeline) gives the same nearest group as its benchmark
genotypes, and the statement reads confirmed. Not measured: sequenced people of the group
outside that one family, and sequenced people of the populations genetically nearest to it.

### Percentages over merged reference groups: measured, not shown

No statement shows a percentage over the fine reference's groups: `ancestry:closest` lists the
nearest groups and nothing more, and the coarse `ancestry:admixture` is unchanged. A second
statement, shares of a few merged groups as ranges, was built and measured on the same
reference and not shipped. What was built, and why it stopped, is kept here so nobody rebuilds
it blind.

- **Built.** Reference groups merged in two steps (the ranking's confusions, with ties broken
  by sorted name and any group under 20 people merged whatever its recovery, then each label's
  recovery of its own share on one held-out fold), a supervised fastmixture projection of the
  person on the merged groups' allele frequencies, a range per label from 100 repeats on random
  halves of the 1 Mb blocks, and a table of simulated mixtures of held-out people (four
  mixture kinds, donors from a fold that chose no label) that said whether the ranges held the
  true share. The code is on pull request genokeeper/genokeeper#107, which was not merged: the
  branch `feature/fine-ancestry-percentages` is kept as a pointer, commits 9a4c706 to 44a0dc8.
- **The rule, written before the first table under it was read.** The rule is commits 0509359
  to 44a0dc8. A label may carry a share when it has at least 20 reference people and 3
  held-out ones on the selection fold, recovers at least 0.8 of its own share there, and its
  own simulated cases (at least 30, donors drawn balanced) hold the true share in at least 0.85. One amendment came after the first table's figures and moved
  no threshold: a person whose marked labels sum to under 5% gets no statement.
- **A stricter variant, proposed after the first table.** That table showed two labels resting
  on 5 and 6 distinct donors, and a floor of 20 distinct donors per label was then considered.
  It was never part of the rule; its column below says what it would have marked.
- **Four fold splits, same code, same rule** (the seed moves the folds and the mixture draw
  together; the evidence is the committed code plus a one-line edit that reads
  `SEED = int(os.environ.get("GENOKEEPER_ANCESTRY_FINE_SEED", 20261223))` in
  `calibrate/ancestry_fine.py`, not committed). Two labels are the same when they share at
  least 80% of their groups in both directions, a rule stated before the four tables were
  compared:

  | seed | labels | pooled cases held by the range | labels marked by the rule | would be marked with the donor floor |
  |---|---|---|---|---|
  | 20261223 | 7 | 178 of 211 | 6 | 3 |
  | 20261224 | 7 | 167 of 211 | 3 | 1 |
  | 20261225 | 6 | 144 of 180 | 3 | 1 |
  | 20261226 | 6 | 132 of 180 | 2 | 1 |

  The pooled bar was 0.85 and no split met it. Africa (Biaka, YRI, Yoruba) recurs in all four
  splits and is marked in all four, on 15 or 16 distinct donors, so the floor removes it;
  Faza_Bajun (one East African group) recurs in all four, on 4 or 5 donors, and is marked in 3
  (in the fourth it had 1 held-out person on the selection fold, under the 3 needed). The
  Near-East/Caucasus/South-Asia label (16 or 17 groups) recurs in 3 of 4 and is marked in 2 of
  those 3, East Asia (6 groups) in 3 of 4 and marked in 2 of 3, the European label in 3 of 4 and
  marked in 1 of 3, the Siberian label (9 or 10 groups) in 3 of 4 and marked in none (its ranges
  held the true share in 8, 8 and 17 of 30 cases), and Nganasan (one Siberian group) alone in 3
  of 4 and marked in 1. The fourth split merged most of Eurasia, the Ashkenazi group included,
  into one label of 32 groups, left East Asia as a label of 10 groups (21 of 30 held, not
  marked) and made Chukchi and Ulchi a label of their own (0 of 30 held, not marked).
- **The Ashkenazi group** (7 reference people) was named in 7 of 7 leave-one-out trials in
  every split and was never a label of its own: it sat inside the European label of 12 or 13
  groups three times and inside the 32-group label once. Counted from the kept files, the
  simulated mixtures drew no donor from it in the first table, the rule's build and the
  splits of 20261224 and 20261226, and 2 donors (one draw each) in the split of 20261225. So its
  people were seldom, and in three of the four splits never, among the donors a label's range
  was tested on.
- **Why it stopped.** The label set and which labels may carry a share change with the fold
  split, and the ranges did not hold the true share: the pooled bar of 0.85 was not met in any
  split and the Siberian label held it in 8 of 30 cases twice. A percentage that appears or
  vanishes with the split is not a property of the person.
- **What a retry needs.** This is a reading, not a measurement. The range is the spread of
  repeats of one person's own blocks against a fixed reference, so it measures sampling noise;
  the misses look like bias from overlapping labels (a label was kept when it recovered 0.8 of
  its own share, so up to a fifth may be lost to a neighbour), which more donors and more
  repeats do not shrink. A retry would calibrate each label's width on the errors of simulated
  mixtures held out from choosing the labels; most ranges would then be wider than 30 points
  and read "present, amount uncertain". That is a research round, not a patch.

## Asking about the genome

Open Claude Code or Codex in this repository and ask in plain words ("am I a carrier of
anything?", "what is in BRCA1?"). For Codex run `uv sync` first, because its sandbox has no
network, and trust the folder when it asks: only then does it read `.codex/config.toml`, which
turns its web search off and refuses `data/raw/`, `reports/work/` and
`~/genome-lab/calibration/` to every command in its sandbox. **Start
Codex without `-s` (`--sandbox`):** `codex -s workspace-write` or `-s read-only`, like choosing
other permissions, replaces these rules, and its commands can then read the raw files. Nor do the rules
hold a command you approve to run outside the sandbox, other checkouts' folders on Linux beyond
the depth the file sets, the names of the files in another checkout's folders, reads you keep
anywhere but `data/raw/`, or a calibration folder that `$GENOKEEPER_HOME` moved. The answers the
agent reads go to Anthropic with Claude Code, and to OpenAI, or the provider you set, with Codex. The `genome-ask` skill (one file, linked from `.claude/skills/`
and `.agents/skills/`) reads the findings store and answers with each claim's genotype reliability, clinical validity, effect
and sources, plus what the filters hid. A claim at a site whose genotype is unknown is never a
finding: the query counts these `unassessed` claims per gene, with why the genotype is
unknown, and lists them on request. What a calibration table withholds stays one of those
claims, never a finding, a watch item, a normal or an exclusion, and the dashboard's counts
do not change; where the tool measured a value, the claim keeps it for the skill under
`withheld`, at the lowest reliability, with the table's reason, what it would mean were it
true and the test that would confirm it. Carrier and "do I have" questions go through `genokeeper
genotype`: an answer per site from its dosage and reliability (`carrier`, `not_a_carrier`,
`probably_not_a_carrier`, `unknown`; `possible_carrier` for a screening result that needs
confirmation, a stage-3 carrier finding among them; `needs_confirmation` for another
deletion, depth event or insertion, for every stage-3 finding under risks, which is about
the person's own condition (an expanded HTT, a man's AR, no SMN1 copy, both FXN alleles
expanded), and for a repeat whose second allele is not settled; `information` for a copy number or Lp(a); "not assessed" when the
store holds no site), and for a
gene counts, what was not looked at, and the gene's main mechanism when SNV calls cannot
see it (SMN1, HBA1/HBA2, CYP21A2, GBA1, F8, DMD, FMR1), and what the deletion screens
cannot see in it (CBS: a large deletion over gnomAD-SV's common depth-only records there,
`gene.deletion_screen_limit`); for SMN1 and the repeat genes
the gene's stage-3 statement leads the sites with its own answer (the copy number or the
repeat count against its thresholds), and the mechanism flag is cleared when that statement
is assessed. CFTR's poly-T/TG (stage 3e) is printed as its own line, never as
cystic-fibrosis carrier status. Population frequency is assessed
for a run whose versions list `gnomad_faf`: there a pathogenic claim above BA1 (5%, outside
ClinGen's exception list and two alleles we add to it, G6PD V68M and CFTR's 5T), or above its gene's BS1 with under two review stars, is graded
`conflicting`; with two stars or more and no conflict its stars outrank BS1, and the reason
says that it is more common than expected for the gene, which does not say how often it causes
the disease. A claim is filed under the gene whose curated disease its record names, when
several genes overlap the variant. One copy is placed by the record's own diseases before the
gene's inheritance: a risk when each of them is curated dominant, though the gene is listed
recessive; carrier status, with a note naming the dominant disease, when it names both kinds
(GJB2's 35delG and R75W do, so the record cannot tell them apart). A truncating variant
(nonsense, frameshift, splice site) is such a risk only in a gene whose loss of one copy
ClinGen's dosage score calls sufficient (3), or where an expert panel classified it (three
stars or more; in this release 16 variants, all in PIK3R1): laboratories file recessive losses of function
under a gene's dominant disease too (SCN4A, COL7A1). In a gene ClinGen scores 3 that no ACMG list holds, a truncating
variant is that risk whatever its record names: the CGD calls DEPDC5 and HNRNPU recessive, and most of DEPDC5's records
name no disease curated as dominant alone (BR-254). So is one in IFT140, which has no score 3 but whose curation at ClinGen
(Definitive) says that one lost copy causes polycystic kidneys by itself; the reason is the one a deletion there has, with the kidneys usually working on (BR-275).
The reason names the disease ClinGen gives for the gene, adds what
its curators say of carriers who stay well (DEPDC5), and on a variant there that ClinVar does not call truncating, which
stays no finding, says that this does not rule the disease out. One truncating copy of ABCB4 stays carrier
status, as ACMG's list has it, with a note that it can itself cause gallstones or cholestasis.
Where no list and not the CGD state one inheritance for the gene, one copy is a risk, and its reason says what is known: a disease of the
record that is curated dominant or semidominant, with the words that the record does not say which condition the variant causes; or, on a variant
that loses the copy, that ClinGen's dosage score (3) calls one lost copy enough, with no disease named, since the gene's dominant one may come from an altered
protein; or the reason of `screen_genes.tsv`, with its `milder` half, for a gene it places as `dominant_loss` without that score. Where none of these holds it reads "inheritance unknown" (BR-300).
On a risk of one copy, a name of the record that needs two moves to `two_copies_condition`, and where one lost copy is enough, the variant loses it, the record names no
dominant disease and the sources name exactly one, that one leads. Otherwise the row is headed with what is left, or with
the classification alone. A name needs two only on positive evidence: it says "recessive" and not "dominant", or ClinGen curates its MONDO ID in this gene as
recessive alone while no undisputed submission to GenCC calls that ID dominant or semidominant, and ClinGen no wider or narrower disease of the name. In IFT140 GenCC's submissions are
enough where all say recessive. In any doubt the name stays in the heading (BR-282), so many diseases of two copies still stand there (BR-291).
The reasons are chosen after the pairing, which knows how many copies of the gene are hit: in trans, or beside a variant at two
copies, the reason speaks of both copies; with the phase unknown it says so and what one and both would mean (BR-269). One place counts
the copies hit (`sources.copies`), from the gene's small variants and the deletions, depth losses, tandem duplications and
insertions the screens call there; any other gain does not count. A truncating variant with conflicting reports, an unknown genotype, a
call its table withholds, and a loss called on both copies (that is not calibrated) leave the number not known.
One copy of DPYD is its own case, because PharmCAT reads only the 83 variants of CPIC's allele table and calls the gene normal beside
any other. In ClinVar's release of 2026-12-08, 163 DPYD records are pathogenic or likely pathogenic: 4 are variants PharmCAT reads (they
stay its result alone), 153 truncate the gene (nonsense, frameshift, splice donor or acceptor; by review, 26 at two stars, 96 at one and 31 at
none) and 6 are missense or lose the start codon. The 153, at one copy, are a finding under drugs, at most moderate and never actionable: CPIC's
2017 guideline (PMID 29152729, online 2017-11-20) says "Patients who are heterozygous for DPYD decreased/no function variants demonstrate partial DPD
deficiency and should receive reduced starting doses" (the row gives no dose), and its allele table gives no function to five truncating alleles (read 2026-12-29), but no source names a truncating variant
outside it: DPWG (PMID 31745289) gives "no recommendations ... for other variants in DPYD", and the capecitabine label (DailyMed, 2026-12-04) calls its list "not a
complete listing of all DPYD variants that may result in DPD deficiency". The row says that one copy is damaged, that before fluorouracil, capecitabine or tegafur a DPD test
(uracil in blood) or a specialist can settle it, and that a normal PharmCAT result did not look at the variant; beside a possible deletion it says that both copies are hit only if the deletion is real and on the other copy; where PharmCAT's own DPYD result is below normal (an allele it reads, which ClinVar files as a drug response and `sources.copies` therefore does not count), it adds that, if that allele is on the other copy, both copies are hit; "1.0 or 2.0" is told as "may be below normal", an activity score under 1 (0.5, 0.0) as PharmCAT already counting both copies as lowered (as without function at 0.0), and where the reads put an allele it reads on the variant's own copy, that this is so, with no "other copy". Two copies of the variant keep their grade and place and say what both copies would mean, naming the three drugs and the DPD test, and their claim names the drugs as one copy's does; an unknown genotype says the same as "if the variant is there". When a pair's partner is a variant no source settles, the text says that both copies carry a pathogenic variant, not that both are damaged. The 6 missense records say in one sentence that no source settles it. The pairs of the paragraph above are placed as they were.
Two small variants of one recessive gene are placed as possibly on different copies, as their reads show. A screen's loss beside a
small variant moves neither, because it is not confirmed: each row stays what it is alone, its own sentence on one copy included, and says that both copies would be hit
only if the loss is real and on the other copy. The variant's row gives the measured chance that such a call is false and what confirms
it (BR-276). A small variant on one copy inside a deletion or a depth loss speaks against it, so nothing is said there; within 50 bases
of a deletion's edge, or 1,000 of a depth loss's, it may lie outside, and the sentence stays. A loss of a megabase or more is no one gene's event and is not read here.
The copy counts of SMN1, STRC and GBA1 are not paired so. This is the cautious side, and it misses
true risks. In ClinVar's release of 2026-12-08, and before the expert panels' exception, 297 records whose every rated disease a source
calls dominant are not shown as that risk at one copy: 185
are no finding and 112 carrier status, as before this rule. Many are real risks: PIK3R1's
immunodeficiency 36 (15), DSG1's palmoplantar keratoderma (8), the cystic kidney or liver disease of
ALG8 (6) and ALG9 (7), ROR2's brachydactyly B1 (5), KIDINS220's (16) and COCH's
dominant deafness (4, all missense: a submitter lists that disease as recessive too) among the
first; ALX4's parietal foramina (5) and HBB's truncating dominant beta-thalassemia (3) among the
second. PIK3R1's own count is higher now that a badly rated disease beside is passed over (below): 47
of its truncating pathogenic records are no finding at one copy, and 16 are a risk. So "no finding"
at one copy in such a gene does not rule its dominant disease out. In the other direction, a missense variant
follows the disease its record names, also where that is wrong: WFS1 L804P (430096) names dominant
deafness 6, though its submitters describe recessive Wolfram syndrome. A woman's one X-linked copy
is carrier status with a note that it can affect her too, and a risk in GLA and OTC, where
ACMG SF reports every heterozygous woman. A record is graded on ClinGen's curation of a disease
it names. Where that is Disputed, Refuted or Limited and the record names another disease that
GenCC rates Definitive, Strong or Moderate for the gene, the better one decides, the reason
names both ratings, and one copy is placed as recessive when that disease is, unless ClinGen
supports a dominant disease of the gene. Such a copy and any other pathogenic ClinVar variant of
the gene are then read as a possible pair, though no list calls the gene recessive (in this
release in RAD50, ROBO1, KCNE1, AFG2B and ATP5F1D). The pair changes neither one's level: a
partner graded on the badly rated disease stays conflicting or limited, so the default view
leaves it out, and the other too when that one is itself graded below Moderate (ATP5F1D 489386). A predicted variant, one ClinVar does not hold, is no partner in these genes. A disease
ClinGen rates below Moderate (No Known Disease Relationship too) says nothing of one copy: a record
whose other diseases are all dominant is a risk (ATP6V1A 2627987, PIK3R1 60763), unless it is
truncating and held back by the rule above. The reason names the disease passed over.
Where the record names, beside the badly rated disease, only a general name that nobody rates ("Hereditary cancer-predisposing
syndrome"), a list in the package (`clinvar_general_names.tsv`: 22 names in 12 genes, each with its source) says which diseases of
the gene that name covers. If one is well supported, it grades the record one step lower than a record that names it, and the reason says so (BR-215).
Where ClinGen rates none of the diseases a record names, its rating of the gene's other disease stands for the record. In a gene
of the ACMG carrier lists (Tiers 3 and 4) it does not, if it is below Moderate and GenCC rates a disease the record names Definitive or Strong: POLG,
PCDH15 and LRP2 (BR-203). In other genes, and where GenCC says only Moderate, such a record stays limited or conflicting, below the default view: one copy
would otherwise be read as the gene's dominant disease also where the variant acts in another way (truncating variants in CLCN2 and SCN9A).
A pathogenic one that this rating alone holds back is marked `disputed` in its claim, with the reason, at one copy and at two. It is
no finding. `query` lists it under `disputed` whatever the thresholds, `show` and `explain` say it, and the page keeps it apart (below).
ClinGen's word outranks GenCC's on the same disease, a subtype of the badly rated disease (by
its name) is no other disease, and GenCC's bad ratings hide nothing. Two such genes, PIK3CA and
AKT1, cause overgrowth conditions that are usually mosaic, arising after conception, so an
inherited copy may mean something else. `actionable` in an ACMG SF gene leaves
out truncating RYR1 and APOB variants, whose diseases (recessive muscle disease, low
cholesterol) are not the ones the list names; for APOB this is our reading of ClinGen's
dosage curation, as the list itself prints "All P and LP". Drug questions read `--topic drugs`
(PharmCAT's gene results, PharmGKB's annotations, ClinVar's drug responses); the skill
never gives a dose or a drug choice and sends you to a prescriber.
The same data from the command line:

```bash
uv run genokeeper query                      # default view: reliability >= medium, validity >= moderate
uv run genokeeper query --gene BRCA1 --json  # the JSON contract the skill reads
uv run genokeeper query --min-reliability low --min-validity conflicting  # everything
uv run genokeeper query --list-unassessed    # also list the sites whose genotype is unknown
uv run genokeeper show clinvar:<variation_id>  # one statement, whatever its kind
uv run genokeeper genotype --gene CFTR       # per-site answers and the gene's counts
uv run genokeeper genotype --marker rs80357906 --json
```

Every statement in `query`, `show` and `genotype` carries three labels, computed when it is
printed and stored nowhere, so an older run has them too: `audience` (`doctor`, `prescriber`,
`family`, `interest` or `typical`; null for what is not a finding), `typical` (an ordinary
result, worked out only for a drug gene, a repeat and APOE: false elsewhere says nothing) and
`sensitive` (dementia and late-onset brain disease). `sensitive` is a hint: it goes by the gene and
the disease the claim names, from a list that may change
(`src/genokeeper/resources/sensitive.tsv`), and where a record names such a disease beside another
one it stays false, so that a result a doctor can act on is not hidden. The values of `audience`
may still change. The labels sort results and never grade or withhold one.

Two groups of JSON fields follow what the run's own screens did:

- `gene.deletions`, `gene.copy_number` and `gene.insertions` (`genotype --gene … --json`) count
  what each screen shows in the gene. Null means the screen did not run (a run built from a VCF,
  no calibration table, a failed tool); 0 means it ran and shows none, which is not "no
  deletion". `gene.deletion_screen_limit` is null where neither the deletion nor the depth screen ran.
  `gene.possible_carriers` is any number found, also when only some screens ran; with none found it
  is 0 only where all three ran and no statement of the gene's own (a repeat locus, SMN1, a paralog
  locus) is unassessed, else null.
- `coverage.owner` and `coverage.note` (`query --gene … --json`, and `gene.coverage` in
  `genotype`): `owner` names the stage-3 tool that states the gene (`smn`, `expansionhunter`), and
  the note then reads `assessed by <owner>`, only where that tool assessed something there in this
  run. Where it did not (a withheld locus, no call, a failed tool), `owner` is null and the note
  is the gene's own: `not reliably assessed: 93% callable`, or null where coverage is good.

What of this keeps its name and meaning in 1.x: [stable-interface.md](stable-interface.md).

The store is `reports/genokeeper.duckdb` by default, or `reports/genomelab.duckdb` where only that older name is there (`--db` moves it; `--run` picks a run
other than the latest).

## Dashboard and explanations

```bash
uv run genokeeper explain --dry-run   # each prompt that would be sent, and the call count
uv run genokeeper explain             # ask the model for the findings and watch items not explained yet
uv run genokeeper dashboard           # write reports/dashboard.html
```

`genokeeper dashboard` writes one static page of every finding (topic chips, the matrix of threshold pairs,
what the filter hides and why, expandable rows), built from the query alone. It loads
nothing from the network: its Content-Security-Policy allows only its own inlined script and
style. Its search box narrows the current view to findings whose gene, condition,
classification, id or drug names (what `genokeeper query --text` searches), or whose cached
explanation, contain the typed text, ignoring case and reading `_` as a space.

Above the matrix, four groups sort the results of the chosen thresholds by `audience`: a doctor's and
a prescriber's show their first five rows, family planning and interest a count by topic. An ordinary
result is in none, nor is a closed one. Each group's button narrows the list to it (`for=<group>` in
the link), and a link that carries a filter opens with the groups folded to one line.

The Medicines tab lists every medicine that a CPIC or DPWG guideline in PharmCAT speaks of, those without one that
CPIC pairs, at level A, A/B or B, with a gene PharmCAT calls (`src/genokeeper/resources/drugs.tsv`), and any other that a
PharmCAT, ClinPGx (level 1A to 2B) or HLA result of the run, or a carried ClinVar record, names.
ClinVar's or ClinPGx's records that say the same of one gene are one line with their number: the evidence level, the reason, the copies the person has, and ClinPGx's
category and direction are equal. The line gives how sure the least sure reading is. It opens to each of them, and stands open on paper.

A medicine's state starts from its guideline. `src/genokeeper/resources/clinpgx/guidelines.tsv` holds, for each guideline in the
pinned PharmCAT, the genes and alleles it goes by and what it asks for at each result: another dose or medicine, advice
only, no change, or that it gives no recommendation. `scripts/drug_guidelines.py` writes it from the image, by PharmCAT's own
flags, and by the text where nothing is flagged. One answer is set by hand, with its reason in the file: ivacaftor at a CFTR without
a variant it works on is advice, since it is only for people with cystic fibrosis who carry one. The store cannot
answer this: it keeps the strength of a recommendation, which is as strong where it is to change nothing, and no medicine
of a gene that was not read. An FDA text counts where it asks for a change and no guideline on the medicine goes by its
gene. The first that fits:

- `matters`: the guideline asks for another dose or medicine at this result, a ClinPGx annotation or HLA allele is for
  whoever prescribes (`audience`), or one of its genes holds a pathogenic variant (ClinVar, MITOMAP) at strong or moderate evidence;
- `advice`: every gene was read whole, and the guideline keeps the dose and the medicine but adds advice;
- `partly`: a gene or an HLA allele that the guideline goes by was not read, a call is of low reliability, PharmCAT does not know
  its effect, or a position that defines the gene was not read (G6PD always, which PharmCAT cannot call whole). The line names it;
- `not_read`: none of its genes was read;
- `note`: a ClinPGx annotation below level 1, a carried ClinVar drug-response record that names the medicine, a pathogenic
  variant at weaker evidence, or one copy of a variant for a recessive disease;
- `no_change`: PharmCAT read each of the guideline's genes whole, and "the guideline asks for no change at this result", an
  ultrarapid one among them. It is said of the variants the guideline names, not of the gene;
- `no_recommendation`: the same, but no guideline on it answers: the text says "no recommendation" or that the evidence is
  insufficient, or it speaks only of who carries an HLA allele;
- `no_guideline`: no CPIC or DPWG guideline covers it; the lines say what was read.

So one gene can matter for one medicine and change nothing for another: a normal CYP3A5 asks for more tacrolimus, and
HLA-B\*57:01 is about abacavir, not allopurinol. The Results tab folds a drug gene only when its phenotype is itself normal and no
guideline asks for a change at it, or when it is the reference (VKORC1, CFTR). An activity score is read from the claim's text,
where `≥3.0` and `1.0 or 2.0` stand as PharmCAT writes them. An annotation whose text gives no direction for the genotype, or speaks only of a dose or of
clearance, says so in its line and changes no state.

Under the genes, "Also on this gene" counts what else the run holds there (`genokeeper.medicines.held`), and each
count opens its rows: weak or unconfirmed notes about medicines, sites whose genotype was not read, results whose
effect is not settled, damaging variants read with low reliability, unconfirmed long changes, and other results, a kind added later included. The counts
change no state. Left out are a variant that is not carried, one that ClinVar calls benign, a run of homozygosity,
and a GWAS association whose trait is not about a medicine. A result belongs to a gene by its place, the variant's or
any span its claim names, over the gene's body and 3,000 bases on either side (none in mitochondrial DNA, whose
genes stand side by side), and by the gene it names: ClinVar files variants of UGT1A1 under UGT1A, and of G6PD
under IKBKG. That margin takes in the promoter and every position PharmCAT reads outside a gene's body, the
farthest being IFNL3's at 2.9 kb. A pathogenic variant in the margin under another gene's name is
that gene's and moves no medicine.

One sentence at the top of the tab names the genes that the run searched for long deletions, by the run's own record;
a run from a VCF searched none.

A common variant tied to height or cholesterol says nothing about a medicine: its association is a small
average difference between groups of people in that trait, and nearly everyone carries such a variant in or beside
almost every gene. An association does count where its trait is a response to a medicine, a reaction to
one, a medicine's level or its dose. The catalog's mapped trait decides, by these words: "response to",
"responsiveness to", "adverse", "side effect", "hypersensitivity", "toxicity", "toxic epidermal",
"Stevens-Johnson", "anti-drug", "pharmaco…", "dose", "dosage", "dosing", "treatment", "therapy"; "drug",
"medicine", "medication", "antibiotic", "chemotherapy", "asparaginase", "heparin" or "statin" before
"induced", "related", "allergy", "reaction", "resistance", "tolerance", "metabolite", "measurement", "level" or
"concentration"; and the name of a medicine in `drugs.tsv`, "acetaminophen", "clozapine", "warfarin" (inside a longer name too) or "thiopurine". The catalog writes "response to" of
exercise and of a diet too, and those count with the rest; so does an association that names no trait. "Use
measurement" does not count: who takes a medicine is who has the disease.

The tab follows no threshold. Results of the closed topic are never in this tab.

The tab "What was checked" (`genokeeper.checks`) lists 24 genetic tests people ask about, then more than
500 conditions by field of medicine, from the packaged `src/genokeeper/resources/checks/`; conditions
of one field with the same genes share a line. What a run read of a line is computed from the run:

| State | When |
|---|---|
| checked | for every gene, 95% or more of its coding sequence and of ClinVar's disease-causing sites were read at more than low reliability, the screens for long deletions, depth changes and insertions ran and the run's own list of their genes (`run.inputs.screened_genes`) holds it, and nothing hides a deletion or part of it |
| checked in part | any other line; each reason is written with its genes |
| not checked | in every gene the commonest cause was not looked at (`mechanism_not_assessed.tsv`, or an unassessed repeat), or nothing was read |

A disease that a repeat's length alone causes goes by its repeat, and another disease of the same gene by the
rule above. No state says anything about the person, and of a disease the list does not hold the tab
says nothing. The familiar tests name what the program cannot see and the test that answers better. The
closed topic's diseases are absent, whatever was read, until it is opened. A gene's button opens its
results in the Results tab, another its weaker ones. A run made before `screened_genes` was kept has no
line "checked": in which genes it looked for long deletions is not known, and each row says so.

The Doctor sheet is one page to print or save as a PDF, two sheets of A4 for the public HG002 in either language. It holds
every result of the groups for a doctor, a prescriber and family planning at the default thresholds, each with
its accuracy and the cautions stored with it: the reason, the call's warnings, the note on a man's one X. A
ClinVar result says what its copies usually mean, by the placement it was graded with (`labels.copies_mean`):
a carrier, a risk, or not known, never of the disease named. Its title names the
diseases as the list does (`recordDiseases` in `common.js`): where every disease of the record needs two copies, it says so of the record alone. Under the results for a prescriber stand the genes not read or read in part, then
by its state on the Medicines tab every medicine whose result is not printed above; then the familiar tests of "What was checked", those not checked at all first. What is left out is
named by kind and number, but for the closed topic, of which the page says to everybody only that it is never
printed. The sheet is the same whatever the reader chose, searched or opened. It names the run, ClinVar's
release and genokeeper's version, and no person. Its address is `#tab=sheet` alone, and the page's print rule
leaves Chrome no margin for the header and footer in which it prints the file's path; in another browser,
switch "Headers and footers" off. Send the print and not `dashboard.html`, which holds every result.

The Guide says in plain words what the terms of the page mean, and names what the page leaves out on
purpose, each with its reason. It is static text in `tab-guide.json`.

Under the list, the section "Weak or unchecked" is closed until it is opened. It holds the research
scores, the scores read below the overlap, and the withheld values that `genokeeper.weak` names: the
repeat sizes of ZFHX3, THAP11, PPP2R2B, NOP56, TBP, CACNA1A and ATXN2, AMY1's copies, a mobile element
only Scramble called, the eight unmeasured blood groups, a MITOMAP variant at a level of 60% or more, and ClinVar's
drug-response records and disease classes that too little review stands behind (BR-217). Its first group is "Disputed, needs
checking" (BR-203); a line above the list says how many there are and opens the section. While the closed topic is closed, that line counts
none of the topic's and says so on every page alike, and with no other disputed result there is no line; once the topic
is open, its card and the section hold them. A line on another disease keeps back only what it says of the topic. At the lowest evidence
thresholds a disputed finding also stands in the list and its counts, with the label.
The lines stand under the one reason they are weak: for a research score the one that
`resources/pgs/weak_reasons.tsv` names, read by hand from its `why`, which is folded under the line; a score for what a blood test measures stands
under a heading that says it is no blood test. Each has the
more exact test where there is one, and never a verdict. The search box and the closed topic narrow it; no threshold, count or
group holds it, and it does not print. Anything the module does not name stays hidden, such as FMR1, AFF2,
RFC1, a long deletion the read depth contradicts, or a score for the other sex.

The page holds English and Russian. The EN / RU switch at its top changes the language in place: the
tab, the filters, the open rows and the scroll position stay, and the browser remembers the choice
where it allows a page to store one. `--lang` and `GENOKEEPER_LANG` set only the language of the
first opening. A source's fixed terms (a CPIC phenotype, a medicine, a score's condition, an HLA allele's condition, the
name of a test) read in Russian on the Russian page, by `src/genokeeper/resources/names_ru.tsv`,
`drugs.tsv` and the names of "What was checked", and the search finds them in either language. Genes, alleles, diplotypes and identifiers
are never translated. The program's own notes read in Russian by `src/genokeeper/resources/notes_ru.tsv`: the page alone translates them, so the
store, `query` and `show` keep the English, and a note without a translation is shown in English. Any other text that exists in one language (a source's own words, an
explanation written in one) is shown in it on both pages and marked with its `lang`.

The page opens with the `sensitive` results closed: they are in no row, count, search or change,
and one card, the same whatever was found, opens them until the page is loaded again. This is a
convenience and no protection: the file holds them, and `query`, `show`, `genotype` and `changes`
print them, `query` also those under `disputed`. A record that names a disease of the topic beside another one (`labels.aside`) keeps its row,
without that name in any of its texts (the stored note, a warning, an explanation, ClinPGx's words), and one line, "This record says more, which not everyone
wants to read", opens the rest for that row; opening the topic opens it for all. A line under "To watch" or "Excluded by screening" does the same. A search for the disease does not
find such a row until then, and the Doctor sheet never prints the name; it says that the record says more only where no disease of one copy is left in it. Each row also says how accurate it is (the measured chance that the reading is wrong, a
score's own limit, or that it was not measured) and, where there is one, which ordinary test
answers better.

`genokeeper explain` writes, per finding, a short "what it means" and a plain headline, in
English unless `--lang ru` or `GENOKEEPER_LANG=ru` asks for Russian. The headline leads the
finding's row on the page above the source's own words. A stage-3
watch item (a borderline or intermediate repeat, an SMN1 silent-carrier marker) is asked for
too, as a watch item and never as a finding, and the page's stage-3 list shows its "what it
means" (not the headline) under its call, or nothing until one is written. It runs
headless Claude Code (`claude -p`, model `claude-opus-5-5`, no tools, no MCP servers, no
settings), or, for a model whose name starts with `gpt-` (`--model gpt-6.3-astra`), headless
Codex (`codex exec`, no shell, apps, plugins, hooks, skills, web search, image viewing or generation,
code mode or sub-agents, no user settings), each on your own login. On Codex 0.177.1 with
`gpt-6.3-astra` that left no tool that could open a local file (asked to, on invented files, it could
not). Codex has no switch for its patch tool, `apply_patch`, which another model may get; the
read-only sandbox refuses its writes. Your `~/.codex/AGENTS.md`, if you have one, still reaches Codex's
model: Codex has no option against it. Before the first call the command says which company the
findings and watch items go to, and it refuses when the program is missing; with every answer cached it
makes no call and needs neither. **`explain` and `refresh --explain` are the commands that send finding data (findings and stage-3 watch items) off
the machine**; a `refresh` without the flag sends nothing, and its new findings show without
an explanation until one of the two runs. Each prompt carries to Anthropic, or to OpenAI through Codex, one finding's facts — its id, topic and gene; its marker
(rsID, GRCh38 position); its genotype (the caller's `gt`, the allele and its dosage); its
validity (level, the source's own level, the reason); whether it is actionable; its effect; a
gene call's diplotype, phenotype, activity score, callers, level and warnings; the genotype
call's reliability warnings (not `p_wrong`, GQ or flags); on chrX, chrY and chrM a note on
what the dosage means; and for a stage-3 watch item its kind (`watch`), with a note in the
instructions that it is not a finding — and its sources, each as its id and text, with no version (the claim
itself, from which any absolute file path is left out, and the MedlinePlus Genetics summaries
of its gene and conditions). Nothing leaves with `explain --dry-run`, which prints those
prompts instead. An answer is kept only when it is the JSON object asked
for, with a headline, and cites at least one of its prompt's sources; a rejected or failed
one is counted and not kept. It asks four findings at a time (`--jobs` sets how many; 1 asks
one after another), and each finding asked prints one stderr line, in the order the answers
arrive and tagged with the finding's id, with its outcome, and a rejected answer's text or a
failed call's reason (an expired login: run `claude` and log in again; a usage or rate limit
shows as `API error 429 …`, after Claude Code's own retries). The command exits 3 when some
of the findings asked got no explanation and 1 when none got one; a rerun asks only the findings without an answer.
Accepted answers are cached in `reports/explanations/` (`--cache` moves it) under a sha256 of
the model, the prompt version and the prompt, so a rerun asks only for findings whose claim,
sources' text, model or prompt changed (a new release of a source alone does not). The page shows an explanation only while its key
still matches, and otherwise "No explanation generated yet" (in Russian, "Объяснение ещё не
сгенерировано").

`explain` takes `--min-reliability` and `--min-validity`, the filters of `query`: it then
explains only the findings that pass them (the default is every finding and stage-3 watch
item, and a filter leaves the watch items out). `--model` names the model (default
`$GENOKEEPER_MODEL`, else `claude-opus-5-5`). `--tone {plain,engaging}` chooses the writing
(default `$GENOKEEPER_TONE`, else `plain`): `plain` is the
text above, and its prompts and cache keys are unchanged; `engaging` writes for a curious reader
who is no specialist, adds a one-or-two-sentence gist (what you most likely are or will notice,
hedged as the sources allow, from the same sources and under the same limits: no diagnosis,
dose, drug choice or advice), which the dashboard shows above the paragraph. A run with another
model or tone writes new cache entries beside the existing ones (the model, tone and prompt
are in the key) and leaves them. `refresh --explain` and the dashboard read the same two
variables, so set them in the shell profile, as `GENOKEEPER_LANG`, to keep a model and tone:
an option given to one `explain` run alone is not remembered, and a later run without it
explains in the defaults. Each run ends with a summary of its calls (made, served from the
cache, failed), their cost in US dollars and their tokens; Codex reports no price, so there the
cost reads "not reported by Codex". On nine findings of the public HG002 demo in both languages
and tones (36 calls, `gpt-6.3-astra`, Codex 0.177.1, 2026-12-26) a Codex call took about 10,500
input tokens, about 7,400 of them from OpenAI's cache, and 90 to 155 output tokens. By that
measure a store of 400 findings takes about 4.2 million input tokens the first time and none on
a rerun; `--min-reliability` and `--min-validity` ask for fewer. The command refuses without
the bootstrap's MedlinePlus file.

## Refreshing

A refresh grades through `genokeeper run`, so each new run carries the research polygenic
scores and `genokeeper changes` counts them under research, listing one only when named. A
failure anywhere in the research run (a missing scoring file names `scripts/bootstrap.sh`)
leaves every research score unassessed, saying what failed: the run and the refresh go on.

```bash
uv run genokeeper refresh             # newest releases, a run when one is due, the Changes tab
uv run genokeeper refresh --explain   # the same, and explain the new findings and watch items (sends them)
uv run genokeeper changes             # what changed since the previous refresh
```

**History: once after stage 4 merged, a lab built before it ran `uv run genokeeper run` by
hand.** VEP's step key and the explanations' prompt version both changed, so that one run
annotated again with VEP and SpliceAI (about 4.5 h of SpliceAI in one process, about half that
in its shards, a figure no measurement in the code records) and `genokeeper explain` then
asked every explanation again. The refreshes after it reuse VEP's cache. `SPLICEAI_CORES` in
`src/genokeeper/annotate/vep.py` records the measurement the shards are sized by: on 1,757 of
HG003's sites (2026-10-29), one SpliceAI process took 1,224 s and four took 597 s.

A refresh reads the files in `data/raw/` alone and takes no `--fastq1`, `--reads`, `--gvcf` or `--sex`. If your last run needed one, a
refresh that has something to grade fetches the releases, fails and says so; `genokeeper run` with the same options then
grades on them, and `genokeeper dashboard` writes the page again (BR-184). The exception is a DRAGEN gVCF in `data/raw/`: a
refresh reuses the sex the store's newest run was given with the same file.

`genokeeper refresh` holds `reports/work/.refresh.lock` (a second refresh is refused) and runs
under umask 077. When the analyser (a hash of the package's code, its resources and
`config/grading.toml`) differs from the latest snapshot's, it first runs `genokeeper run` on the
releases already on disk. It then runs `scripts/bootstrap.sh --refresh STEP` once for each
refreshed source (ClinVar, ClinGen validity and dosage, CPIC, ClinPGx, the GWAS Catalog,
MedlinePlus, LitVar2 and ClinVar's citations) and records each one new, unchanged or failed.
It runs `genokeeper run` again only when a grading input's newest file has a sha256 other than
the latest snapshot recorded (ClinVar, ClinGen validity and dosage, CGD, CPIC, ClinPGx, the
GWAS Catalog), when a table the lab built holds something else since (the gnomAD FAF table, or a
calibration table, its text report aside), or the analyser still differs. A run re-grades from the
cached calls: it never re-aligns, re-calls or re-runs VEP and SpliceAI for a new ClinVar release, and
it never takes a pinned component.

It then writes the PMIDs LitVar2 and ClinVar's citations list for every trusted finding and
watch-list VUS to `reports/refresh/<started>/publications.json` (one list per refresh), with `--explain` asks for the
explanations that are not cached yet, and writes the dashboard with its Changes tab. A source that failed is
named in the tab's banner with the release its rows still date from, never shown as "no
change". Retention then deletes each refreshed source's dated folder that is not its newest
and that neither of the last two refreshes' runs read (MedlinePlus, LitVar2 and the citations
keep their newest only).

Each refresh appends one line to `~/genome-lab/refresh/log.jsonl`: the start and end, each
source's release before and after with its status, the runs, and the outcome. The line holds
an error's class only; its full text, which can name variants, goes to
`reports/refresh/<started>.error.txt`. The exit code is 0 when complete, 3 when partial (a
source failed), 1 when failed (a run refused), and 2 when another refresh is under way. A failed
refresh is never a comparison base: the next refresh compares with the last complete or
partial one, and runs even when the release it needs is already on disk.

### The daily update check

```bash
brew install terminal-notifier       # once; open its app once for the permission prompt
uv run genokeeper schedule install    # writes and loads the LaunchAgent, sends a test notification
uv run genokeeper schedule uninstall  # unloads it and removes the plist
uv run genokeeper check-updates       # the check by hand; --notify announces what is news
```

`genokeeper check-updates` asks each source for its newest version at a URL written in
`src/genokeeper/check.py` (a checksum file, a header, a listing or a small JSON document; no
request depends on your data) and writes `~/genome-lab/refresh/check.json`: per source its
newest version, the one here, and newer, same or failed. A source it could not check, or one
whose answer is not the shape of that source's version (a captive portal's page, a garbled
tag), is "could not check", never "up to date". With `--notify`, as the daily check on a Mac runs
it, a source that could not be read on three days of checks in a row is named in one
notification, and not again until it has read once and then failed for three days more. Several
checks on one day count once, and a day without a check does not count. Up to five sources are
named; above that the notification says how many of all sources could not be checked, as on a
machine that was offline, and the dashboard names them. A pinned component (PharmCAT, IPD-IMGT/HLA,
Ensembl VEP, Haplogrep3, STRchive, ExpansionHunter (its repeat catalog), Yleaf, PGS Catalog, gnomAD, CGD) and a ClinGen CSpec specification of a
`[bs1_by_gene]` gene (`src/genokeeper/resources/cspec_versions.tsv`) are reported when newer,
never applied; edit a threshold by hand with its source, and the specification's version
beside it.

`genokeeper schedule install` writes `~/Library/LaunchAgents/local.genokeeper.check-updates.plist`
(10:00 every day and at login, absolute paths, the main checkout as the project), loads it
with `launchctl bootout`, `enable` and `bootstrap`, and sends one test notification; it
removes the agent again and fails when launchd refuses a step or the notifier's exit status
is not 0. Approve the agent once under System Settings → General → Login Items & Extensions
→ "Allow in the Background"; this shows it allowed:

```bash
sudo sfltool dumpbtm | grep genokeeper
```

On Linux, `genokeeper schedule install` writes `genokeeper-check-updates.service` and `.timer`
under `~/.config/systemd/user/` and enables the timer: 10:00 every day, or at the next start when
the machine was off then. It sends no notification. Without a systemd user manager it installs
nothing and says so. The timer runs while your user manager does: under WSL2, while the
distribution is up.

The project was called genomelab before 2026-11. An agent installed then
(`local.genomelab.check-updates`) runs a command that no longer exists: `genokeeper schedule
install` removes it and installs the new one, so run it once after updating. A
`GENOMELAB_*` variable is no longer read: a line names the `GENOKEEPER_*` one to set. With `GENOMELAB_HOME` alone set, the
bootstrap and every command that uses the lab stop there, as they would otherwise read or fill another one.

A notification names source names, versions and days, never a gene or a variant, and fires
once per new set of newer versions: when the last refresh is 30 days old or more and a
refreshed source is newer, or when a pinned component or a specification has a version not
announced before. The dashboard and `genokeeper changes` say "the update check has not run for
N days" past 35.

## Data

Raw files live in `data/raw/` and **never enter git**: `.gitignore` excludes them, and
`scripts/check_no_genome_data.sh` refuses genomic paths, data files (JSON, HTML, SVG, text,
archives, anything but source, docs and config) outside the data folders (`tests/fixtures/`,
`src/genokeeper/resources/`, `docker/`, `docs/demo/`), files over 5 MB, the private IDs you list in
`.git/info/genome-private-ids` (your kit or sample ID, one extended regular expression per
line; the file is never committed), and a VCF that names a sample other than a public one (`HG…`, `NA…`: the pipeline names every
sample `sample`, so a fixture made from HG002's run renames its column to `HG002`). It runs as
the pre-commit hook, as the pre-push hook over the outgoing commits, and in CI. After cloning,
enable the hooks:

```bash
git config core.hooksPath .githooks
```

Claude Code sessions in this repository cannot read the genome data with their file tools:
`.claude/settings.json` denies reads of `data/raw/` and `reports/` (in this checkout and,
for worktree sessions, wherever on disk they sit) and of `~/genome-lab/calibration/`. Its
anchor is the harness's permission check, which an implementer subagent cannot change
without the user's approval prompt. It guards against accidental reads, not against a
determined shell: a script that opens the files itself is not stopped, and neither is a
search that reads without naming the file (`grep -r`, `find … -exec`); the `genome-ask`
skill's privacy rule sends searches through the Grep tool, `rg` or `git grep` instead. Settings files are
strict JSON, so this paragraph carries the rule's reason; `$GENOKEEPER_HOME` moves the lab
out of the rule's reach.

A typical delivery (tellmeGen's) holds:

| File | Content |
|---|---|
| `*_1.fq.gz`, `*_2.fq.gz` | raw paired reads: the only files `genokeeper run` reads |
| `*.md.cram` + `.crai` | the delivery's reads aligned to GRCh37/hg19 (not used) |
| `*.vcf.gz` | the delivery's DeepVariant 1.10 calls on GRCh37 (not used) |
| `*.vc.txt`, `*.txt` | 23andMe-format genotypes |

## Layout

```
data/raw/     raw delivery (never in git)
reports/      run outputs (never in git: they contain genotypes)
docs/demo/    the README's demo, made from an invented genome
scripts/      guards, setup and run scripts
```

Tools and annotation databases are installed outside the repository, under `~/genome-lab/`.

