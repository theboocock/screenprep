# screenprep

FASTQ → per-read tables → error-corrected barcodes → tallies, for the base-editor
screens. This is the step above [`screenfit`](../screenfit), which fits the count
model, and two steps above `ms_final5`, which writes the paper.

The read parsing itself is **not** here — that is
[`ampliconParser`](https://github.com/joshsbloom/ampliconParser) (Josh Bloom), pinned
in `DESCRIPTION` to the SHA that produced the shipped files. It is installed from a
private fork, `theboocock/ampliconParser`, whose `be-manuscript` branch holds exactly that
commit, so the version this work depends on is under our control. What is here is the
per-batch **definition of the experiment**: amplicon structure, sample sheet,
timepoints, merge and error-correction parameters, as data in `inst/batches/`.

## Why this exists

The two batches that have a recorded preprocessing were run by two scripts,
`2025_jan/analysis/01_preprocessing/{121725_BE,042326_BE}/*_preprocess.R`. They are
375 lines each and `diff` puts **five hunks** between them: the data directory, the
source run, a positional sample drop, the experiment assignment, and one loop bound.

Everything else was duplicated. That is why the third batch, **081626 — the glucose arm — had no preprocessing
script at all**: there was no place to add a batch *to*, so it never got added.

It has a config now, and not by guesswork. That batch kept `sample.df.qs`, the sheet
the missing script saved on its way through, so the sample names, their order, the
timepoints, the regex, the overlap bounds and the column flags were **read back out
of it**. What the sheet does not record — the starcode parameters, which change which
barcodes collapse — was taken from the two sibling batches, and then **confirmed by
output**: re-run from the FASTQs on 2026-11-13, the batch's merged `CBE.tally.qs` is
`identical()` to the shipped one (see *Verifying*). The config is marked
`verified: true`.

A batch with no config at all still fails by name rather than silently:

```r
screenprep::batch_config("999999")
#> Error: screenprep: no configuration for batch '999999'.
#>   Known batches: 042326, 081626, 121725
#>   If this batch was preprocessed, its parameters were never written down.
#>   Do not guess them: a wrong regex parses cleanly and yields garbage.
```

**What the manuscript takes from 081626 is one file**,
`CBE_GLU_afterGAL_min30min3fRP.qs`, read by `ms_final5/freeze/09_glucose_arm.R`. That
fit runs over four of the batch's samples, and its *t* = 0 is `Amp39_S1`, the 48 h
**galactose** timepoint rather than a glucose one. The config records that as
`manuscript_arm`. The batch holds other samples; listing them is not a claim that
they are part of this work.

## Install

```sh
conda env create -f environment.yml     # flash2, starcode, seqtk, pigz
conda activate be_amplicon
```

```r
remotes::install_github("theboocock/ampliconParser",
                        ref = "a6eb3d325a051d2a9e91ea0d0344beb5716446f5")
R CMD INSTALL .
```

R is deliberately **not** in the conda environment — `seqtrie` is not on conda-forge,
so an R-in-conda env would build it from source and gain nothing. `environment.yml`
has the details.

## Use

```r
Sys.setenv(SCREENPREP_ROOT = "/path/to/screenprep")

screenprep::list_batches()
#> [1] "042326" "081626" "121725"

screenprep::preprocess_batch("042326")
```

Five stages, run in this order, each resumable on its own:

| stage | makes | by |
|---|---|---|
| `merge_reads` | `processed/<s>.extendedFrags.fastq.gz` | FLASH2, overlap 40–200 |
| `parse_reads` | `<s>.R1.fst`, `<s>.raw.barcode.qs` | regex over the merged read |
| `correct_barcodes` | `<experiment>.ecbarcodes.qs` | starcode, distance 3, dominance 5 |
| `tally_samples` | `<s>.tally.qs` | per-sample read/UMI counts |
| `merge_tallies` | `<experiment>.tally.qs` | consensus-filtered, merged wide |

`preprocess_batch(..., stages = "merge_tallies")` runs one.

## Verifying

```r
screenprep::verify_batch("042326")     # runs into scratch, compares to what is shipped
```

**All three batches have been run from FASTQ and match what is shipped** (2026-11-12/13,
FASTQs under `$SCREENPREP_FASTQ_ROOT`):

| batch | merged `<experiment>.tally.qs` | per-sample tallies, `.ecbarcodes.qs` |
|---|---|---|
| 042326 | `identical()` | same content, row order differs |
| 121725 | `identical()` (ABE, CBE, guide_depletion) | same content, row order differs |
| 081626 | `identical()` | same content, row order differs |

Row order differs because FLASH2 merges reads on several threads and writes them in
whatever order they finish; nothing downstream of the merged tally depends on it.
121725 was verified with `tally_experiments` widened to all three experiments, so
`guide_depletion` was rebuilt from FASTQ too; its config is unchanged.

Peak memory is in the parse (up to 50 GB for the largest sample) and the merge (23 GB
for 042326, 56 GB for 081626).

`.R1.fst` is compared by hash; the `.qs` files by reading both and testing
`all.equal()`, because qs embeds compression state that is not guaranteed
byte-stable.

## Two things in the configs that are preserved, not fixed

**121725 tallied only two of its three experiments.** The original looped over
`names(sample.list)[1:2]` — alphabetically ABE and CBE — so `guide_depletion` was
skipped at the per-sample tally stage, while the stage *after* it merged all three,
reading tallies that run never wrote. They came from an earlier run under conditions
nothing records. `tally_experiments` and `merge_experiments` are therefore separate
keys and they disagree for that batch, on purpose.

**121725 dropped its last sample positionally**, `samples[-length(samples)]`, almost
certainly meaning "not Undetermined". The configs list samples explicitly and
`check_samples()` compares them against the glob, so a differently populated
directory errors instead of silently shifting which sample is excluded.

## Data

`data/` is symlinks, not files — about 136 GB across three batches. See
`data/README.md`. It is gitignored.
