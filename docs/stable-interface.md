# What stays the same from version 1.0 on

From version 1.0 until version 2.0, everything on this page keeps its name and its meaning, so that your habits, your
scripts and the agent you ask keep working. Anything not named here may change in any release.

**Your results are not promised.** Genokeeper reports what public sources say about your genome, and the sources change:
ClinVar reclassifies a variant, a guideline is rewritten, a mistake of ours is corrected. A finding can appear, move or
leave. `genokeeper changes` shows what did and why.

## Commands

| Command | Options that stay |
|---|---|
| `run` | `--fastq1`, `--fastq2`, `--reads`, `--reference`, `--sex`, `--threads`, `--genotypes`, `--clinvar38` |
| `query` | `--topic`, `--gene`, `--marker`, `--text`, `--min-reliability`, `--min-validity`, `--list-unassessed`, `--run`, `--db`, `--json` |
| `show` | `--run`, `--db`, `--json` |
| `genotype` | `--gene`, `--marker`, `--run`, `--db`, `--json` |
| `changes` | `--base`, `--run`, `--all`, `--gene`, `--marker`, `--text`, `--min-reliability`, `--min-validity`, `--json` |
| `dashboard` | `--run`, `--db`, `--out`, `--lang` |
| `explain` | `--dry-run`, `--lang`, `--run`, `--db`, `--min-reliability`, `--min-validity` |
| `refresh` | `--explain`; without it a refresh sends none of your data |
| `check-updates` | `--notify` |
| `schedule install`, `schedule uninstall` | |
| `demo` | `--dir` |
| `calibrate` | without options; which tables it builds may change |

**Experimental:** `run --gvcf` (a run from a gVCF), `explain --model` with a `gpt-` model, and `calibrate --platform illumina`.
They work as described, and may change or go in any release.

## The JSON

`query`, `show`, `genotype` and `changes` print JSON with `--json`. Its first field, `format`, is 1. It becomes 2 if a
field or word below goes or changes meaning. New fields and new words can appear at any time: skip what you do not know.
`null` means not measured or not applicable.

- `query`: `run_id`, `versions`, `findings`, `hidden`, `unassessed` (`total` and `by_gene`, with `sites`, `withheld`,
  `topics` and `reasons`), `disputed`, `unassessed_sites` with `--list-unassessed`, `coverage` with `--gene`.
- `show`: `run_id`, `versions`, `statement` (a finding or not: its `kind` says which).
- `genotype`: `run_id`, `versions`, `assessed`, `gene`, `sites`. A site is a result with four fields more: `answer`,
  `classification`, `condition`, `not_a_finding_because`.
- `changes`: `base`, `run`, `refresh`, `failed`, `check` (not in the demo), `changes`, `research`, `note`.

One result, in the first three:

- `id`, `kind`, `topic`, `gene`, `actionable`, `effect`, `sources`, `gene_call`, `dates`;
- `marker`: `rsid`, `grch38`;
- `genotype`: `gt`, `dosage`, `allele`;
- `reliability`: `level`, `p_wrong`, `p_wrong_ci`, `gq`, `flags`, `warnings`, `row_type`;
- `validity`: `level`, `source_level`, `reason`;
- `claim`: `type`, `condition`, `classification`, `gene`, `drugs`, `withheld`, each where the claim has it.

The words that stay:

- a result's kind: `finding`, `watch`, `non_finding`, `unassessed`;
- topics: `risks`, `carrier`, `drugs`, `traits`, `wellness`, `ancestry`, `research`;
- reliability: `high`, `medium`, `low`; validity: `strong`, `moderate`, `limited`, `conflicting`;
- answers: `carrier`, `not_a_carrier`, `probably_not_a_carrier`, `unknown`, `needs_confirmation`, `possible_carrier`,
  `information`;
- a change's kind: `entered`, `left`, `level`, `new`, `gone`, `details`, `publications`.

The sentences inside the JSON (a reason, a warning, a note) and all output without `--json` are for people: their wording may
change. The other fields are described in the
[genome-ask skill](../src/genokeeper/resources/skills/genome-ask/SKILL.md) and may change too.

## Exit codes

| Code | Meaning |
|---|---|
| 0 | done, also when nothing matches |
| 1 | it tried and failed, or `show` did not find the id. `explain`: no answer could be used; `check-updates`: no source could be read |
| 2 | refused: a wrong option, a missing file, a store in use. The error output says why |
| 3 | partly done: the output names what is missing |

Errors are plain text on the error output, also with `--json`.

- `check-updates` ends with 0 when only some sources could not be read: its output names them.
- Ctrl-C ends a command by the signal, with no code of this table.
- The codes of `build-faf` and `build-fine-panel`, two commands not promised here, may change.
- The setup script `scripts/bootstrap.sh` has codes of its own.

## Your files and settings

- Your data goes in `data/raw/`, and results come out in `reports/`, the page as `reports/dashboard.html`.
- The settings `GENOKEEPER_HOME`, `GENOKEEPER_LANG`, `GENOKEEPER_MODEL` and `GENOKEEPER_TONE` keep their names.
- **The store of results, `reports/genokeeper.duckdb`, may not open in a later version.** Genokeeper then says so, leaves the file as
  it is, and asks you to move it aside and run again. Such a run reuses the finished steps in `reports/work/`, so it aligns
  your reads again only if that step changed. The tables inside the store may change too: read it with the commands.
- A store made before 1.0 is called `reports/genomelab.duckdb`. It is found and used under that name, and nothing renames it. If
  both files are there, the commands use `genokeeper.duckdb` and say so; `--db` reads the other.
- The lab (`~/genome-lab`), `reports/work/` and the other folders in `reports/` can be built again, and may change.

## What a version number says

- **2.0:** something on this page goes, is renamed or changes meaning.
- **1.1, 1.2:** new commands, fields, genes and sources; a new version may ask for a new calibration or a new run. The
  [changelog](../CHANGELOG.md) says which.
- **1.0.1, 1.0.2:** corrections. They can change results too.
