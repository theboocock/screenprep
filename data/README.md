# data/ — symlinks, not files

About 136 GB across three batches, linked rather than copied so there is one copy on
disk and `2025_jan/freeze/*.R` and `screenfit`'s `DATA_ROOT` keep working. Made
2026-11-10:

| link | target | size |
|---|---|---|
| `121725_BE` | `2025_jan/data/121725_BE` | 58 GB, 12 `.R1.fst` |
| `081626_BE` | `2025_jan/data/081626_BE` | 49 GB, 14 `.R1.fst` |
| `042326_BE` | `no_backup_storage/VariantEngineering/042326_BE/042326_BE` | 29 GB, 5 `.R1.fst` |
| `arrays` | `2025_jan/data/arrays` | 278 MB |

`2025_jan/data/042326_BE` is itself a symlink to the same place, so that one is
pointed at the resolved target rather than chained through it.

To recreate, from the repository root:

```sh
J=../2025_jan/data
for d in 121725_BE 042326_BE 081626_BE arrays; do
  ln -sfn "$(realpath $J/$d)" "data/$d"
done
```

## Two things worth knowing

**042326 is on a disk named `no_backup_storage`.** 29 GB of one of the three screen
batches, and the name is the warning. Nothing here changes that.

**There are no FASTQs in any of these.** The `.R1.fst` is one deterministic parse
below the raw reads and keeps every read, but it is not the raw data, and no journal
will take it. The reads are on hoffman2: `/data0/yeast/shen/bcls20/out/` (121725),
`bcls22/out/` (042326), and `bcls18/out/` for 081626 going by the batch dates —
check that last one, it is inferred from the pattern, not recorded anywhere.

Until they are back, `verify_batch()` cannot run.
