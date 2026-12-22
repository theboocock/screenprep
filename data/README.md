# Screen batch data

Each batch has a directory for parsed reads, corrected barcodes, and tallies.
The raw FASTQs live with the original sequencing runs. In the project
workspace, the batch directories and the shared guide array are linked into
this checkout so `screenprep` and `screenfit` can use the same copy.

| Directory in `screenprep/data/` | Original FASTQ directory on Hoffman2 |
| --- | --- |
| `121725_BE/` | `/data0/yeast/shen/bcls20/out/` |
| `042326_BE/` | `/data0/yeast/shen/bcls22/out/` |
| `081626_BE/` | `/data0/yeast/shen/bcls25/out/` |
| `arrays/` | Shared guide array, `BE_array_101624.qs` |

## Link the pipeline data

From the `screenprep` repository root, run the following for a fresh checkout
alongside `2025_jan`. Change `pipeline_data` if your pipeline data is elsewhere.

```sh
pipeline_data=../2025_jan/data
for entry in 121725_BE 042326_BE 081626_BE arrays; do
  target=$(realpath -e "$pipeline_data/$entry") || exit 1
  ln -sT "$target" "data/$entry" || exit 1
done
```

These commands use GNU coreutils and stop if a destination already exists.
The three batch directories occupied about 136 GB in the original workspace.
Their contents are outside Git.

## Point screenprep at the FASTQs

Keep the original run layout when copying reads. For example, if the FASTQs
for batch `042326` are under `/reads/bcls22/out/`, set
`SCREENPREP_FASTQ_ROOT=/reads`. The package appends `bcls22/out` for that
batch. With the variable unset, it searches the linked batch directory.

See the [screenprep README](../README.md) for the preprocessing and verification
commands, including the existing guide-depletion tallies required for
batch `121725`.
