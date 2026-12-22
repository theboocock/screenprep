# screenprep

`screenprep` converts paired-end FASTQ files from the base-editor screens into
tables of read and UMI counts for each experiment. [`screenfit`](https://github.com/theboocock/screenfit)
fits the count model to these tables, and the [manuscript workflow](https://github.com/theboocock/base_editor_ms_final5)
starts from the processed tables deposited on [Zenodo](https://doi.org/10.5281/zenodo.24613840).

Each batch has a configuration in `inst/batches/` that specifies the amplicon
structure, samples, time points, read overlap limits and barcode correction
parameters. All batches use the same preprocessing code.

## Installation

Install R 4.1 or later and the R packages listed under `Imports` in [DESCRIPTION](DESCRIPTION). The conda environment provides FLASH2, starcode, seqtk
and pigz. From the package root, run the following commands in a shell.

```sh
conda env create -f environment.yml
conda activate be_amplicon
R CMD INSTALL .
```

## Before you run a batch

1. **Link the data directories.** Follow [data/README.md](data/README.md) to
   recreate the symbolic links under `data/` to the three batch directories
   and `arrays` in the pipeline repository. The three batches occupy about
   136 GB. Git ignores these links.
2. **Locate the FASTQ files.** By default, `screenprep` looks in the batch
   directory under `data/`. If the files are elsewhere, set
   `SCREENPREP_FASTQ_ROOT` to the parent of the run directories. For example, if batch
   `042326` is in `/reads/bcls22/out/`, set the variable to `/reads`.
   The package matches `*_R1_001.fastq.gz` and `*_R2_001.fastq.gz` against
   the configured sample names. Missing or unexpected sample names stop the merge stage. Files beginning
   with `Undetermined` are excluded from the sample-name check.
3. **Check available memory and CPU cores.** Parsing uses 32 threads and
   peaked at about 50 GB of RAM for the largest sample. Merging peaked at
   23 GB for batch `042326` and 56 GB for batch `081626`.

> **Batch `121725` requires existing per-sample tallies for `guide_depletion`.**
> The original workflow generated new tallies for ABE and CBE only, then
> merged all three experiments using earlier tallies for `guide_depletion`.
> The configuration preserves this behavior through separate
> `tally_experiments` and `merge_experiments` settings.

## Run a batch

Start R in the activated environment and set `SCREENPREP_ROOT` to the package
directory.

```r
Sys.setenv(SCREENPREP_ROOT = "/path/to/screenprep")

screenprep::list_batches()
#> [1] "042326" "081626" "121725"
```

**By default, each stage writes directly to the linked batch directory.**
This updates files used by the pipeline repository. To keep existing results
intact, specify a separate output directory.

```r
screenprep::preprocess_batch("042326", out_dir = "/path/to/output/042326")
```

To write to the default directory, omit `out_dir`.

```r
screenprep::preprocess_batch("042326")
```

### Processing stages

The five stages run in the order shown. In the filenames below, `<s>`
denotes a sample and `<experiment>` denotes an experiment.

| Stage | Operation | Output |
| --- | --- | --- |
| `merge_reads` | Merge paired reads with FLASH2 using a 40–200 bp overlap | `processed/<s>.extendedFrags.fastq.gz` |
| `parse_reads` | Extract fields from merged reads using the configured regular expression | `<s>.R1.fst`, `<s>.raw.barcode.qs` |
| `correct_barcodes` | Correct barcodes with starcode using distance 3 and dominance 5 | `<experiment>.ecbarcodes.qs` |
| `tally_samples` | Count reads and UMIs for each sample | `<s>.tally.qs` |
| `merge_tallies` | Apply the consensus filter and combine sample tallies into a wide table | `<experiment>.tally.qs` |

Once the required inputs exist, you can rerun an individual stage.

```r
screenprep::preprocess_batch("042326", stages = "merge_tallies")
```

Use `screenprep::batch_config("042326")` to inspect a configuration.
An unknown batch ID raises an error listing the available batches.
Check the amplicon structure before adding a configuration. An incorrect
regular expression can match reads while extracting the wrong fields.

## Verify a batch

`verify_batch()` writes new outputs to a temporary directory and compares
them with the reference files, leaving those files intact.

```r
screenprep::verify_batch("042326")
```

On November 12–13, 2026, all three batches were rerun using FASTQ files
under `$SCREENPREP_FASTQ_ROOT`. The rerun used the existing
`guide_depletion` tallies described above for batch `121725`.
All three configurations are marked `verified: true`.

| Batch | Merged experiment tallies | Per-sample tallies and corrected barcodes |
| --- | --- | --- |
| `042326` | Passed `identical()` | Same content, different row order |
| `081626` | Passed `identical()` | Same content, different row order |
| `121725` | ABE, CBE and `guide_depletion` passed `identical()` | Same content, different row order |

FLASH2 writes merged reads as its threads finish, so row order can vary
between runs. These differences did not affect the merged experiment tallies.

Verification compares `.R1.fst` files by hash. For `.qs` files, it reads both
objects and compares them with `all.equal()` because compression can produce
different byte sequences for equivalent objects.

## Batch configuration notes

### 081626

The retained `sample.df.qs` supplied the sample names and order, time points,
regular expression, overlap limits and column flags. It omitted the starcode
parameters. The rerun reproduced the reference tallies using the starcode
settings from the other two batches.

### 121725

The original tally loop used `names(sample.list)[1:2]`, which excluded
`guide_depletion` from per-sample tallying. The merge still included it.

The original sample selection also dropped the last entry with
`samples[-length(samples)]`, presumably to exclude `Undetermined`.
The configuration now lists samples by name. `check_samples()` checks those
names against the FASTQ filenames so that changes in directory contents
cannot silently change which sample is excluded.
