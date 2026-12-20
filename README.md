# screenprep

FASTQ → per-read tables → error-corrected barcodes → tallies, for the base-editor
screens. This is the step above [`screenfit`](../screenfit), which fits the count
model, and two steps above `ms_final5`, which writes the paper.

What this package adds is the per-batch **definition of each experiment** — amplicon
structure, sample sheet, timepoints, merge and error-correction parameters — as data
in `inst/batches/`, rather than as one preprocessing script per batch.

The read-parsing functions are Joshua Bloom's, from
[`ampliconParser`](https://github.com/joshsbloom/ampliconParser), vendored verbatim
into `R/amplicon_parsing.R` under its MIT licence. There is no package to install for
them.

## Install

```sh
conda env create -f environment.yml     # flash2, starcode, seqtk, pigz
conda activate be_amplicon
```

```r
R CMD INSTALL .
```

R is not in the conda environment: `seqtrie` is not on conda-forge, so an R-in-conda
environment would build it from source and gain nothing. Install R and the package
dependencies yourself.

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

`preprocess_batch(..., stages = "merge_tallies")` runs one stage.

Peak memory is in the parse (up to 50 GB for the largest sample) and the merge (23 GB
for 042326, 56 GB for 081626).

An unknown batch fails by name rather than silently:

```r
screenprep::batch_config("999999")
#> Error: screenprep: no configuration for batch '999999'.
#>   Known batches: 042326, 081626, 121725
#>   If this batch was preprocessed, its parameters were never written down.
#>   Do not guess them: a wrong regex parses cleanly and yields garbage.
```

## Verifying

```r
screenprep::verify_batch("042326")     # runs into scratch, compares to what is shipped
```

**All three batches have been run from FASTQ and match what is shipped** (2026-11-12/13,
FASTQs under `$SCREENPREP_FASTQ_ROOT`), and all three configs are marked
`verified: true`:

| batch | merged `<experiment>.tally.qs` | per-sample tallies, `.ecbarcodes.qs` |
|---|---|---|
| 042326 | `identical()` | same content, row order differs |
| 121725 | `identical()` (ABE, CBE, guide_depletion) | same content, row order differs |
| 081626 | `identical()` | same content, row order differs |

Row order differs because FLASH2 merges reads on several threads and writes them in
whatever order they finish; nothing downstream of the merged tally depends on it.

`.R1.fst` is compared by hash; the `.qs` files by reading both and testing
`all.equal()`, because qs embeds compression state that is not guaranteed
byte-stable.

081626's config was reconstructed rather than copied from a script: the sample names,
order, timepoints, regex, overlap bounds and column flags were read back out of the
`sample.df.qs` the batch kept, and the starcode parameters — which the sheet does not
record — were taken from the sibling batches and then confirmed by the re-run above.

## Batch quirks worth knowing before you read a config

**121725 tallies only two of its three experiments, and merges all three.**
`tally_experiments` and `merge_experiments` are separate keys and they disagree for
this batch deliberately: the original looped over `names(sample.list)[1:2]`, so
`guide_depletion` was skipped at the per-sample tally stage while the merge read
tallies from an earlier run. Preserved as it ran.

**121725's sample list is explicit, not positional.** The original dropped its last
sample with `samples[-length(samples)]`, almost certainly meaning "not Undetermined".
The configs list samples by name and `check_samples()` compares them against the
glob, so a differently populated directory errors instead of silently shifting which
sample is excluded.

## Data

`data/` is symlinks, not files — about 136 GB across three batches, gitignored. See
`data/README.md`.
