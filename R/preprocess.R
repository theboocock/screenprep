## The driver, and the check that says whether a run reproduced the shipped files.

STAGES <- c(merge_reads      = "stage_merge_reads",
            parse_reads      = "stage_parse_reads",
            correct_barcodes = "stage_correct_barcodes",
            tally_samples    = "stage_tally_samples",
            merge_tallies    = "stage_merge_tallies")

#' Preprocess one sequencing batch, FASTQ to merged tallies
#'
#' @param batch batch id; see [list_batches()]
#' @param root the screenprep checkout (or `$SCREENPREP_ROOT`)
#' @param out_dir where to write; defaults to the batch directory itself
#' @param stages which stages to run, in order. Defaults to all five.
#' @param validate_samples check the configured sample list against the FASTQs
#'   present. Leave on unless you are re-running a stage that needs no FASTQ.
#' @export
#' @examples
#' \dontrun{
#'   preprocess_batch("042326", root = "~/projects/baseeditor/screenprep")
#' }
preprocess_batch <- function(batch, root = Sys.getenv("SCREENPREP_ROOT", ""),
                             out_dir = NULL, stages = names(STAGES),
                             validate_samples = TRUE) {
  stages <- match.arg(stages, names(STAGES), several.ok = TRUE)
  stages <- names(STAGES)[names(STAGES) %in% stages]   # keep canonical order
  cfg <- batch_config(batch, root = root, out_dir = out_dir)

  message("[screenprep] batch ", cfg$batch,
          "  FASTQs from ", cfg$fastq_dir, "\n[screenprep] batch dir   ", cfg$data_dir,
          if (!identical(cfg$out_dir, cfg$data_dir))
            paste0("\n[screenprep] writes to  ", cfg$out_dir) else "")
  if (validate_samples && "merge_reads" %in% stages) check_samples(cfg)

  for (st in stages) {
    message("[screenprep] == ", st, " ==")
    do.call(STAGES[[st]], list(cfg))
  }
  invisible(cfg)
}

#' Did a run reproduce the files already on disk?
#'
#' Runs the batch into a scratch directory and compares what comes out against the
#' shipped artefacts, by SHA-256 where the format is deterministic and by content
#' where it is not. This is the check that turns "the code looks equivalent" into
#' "the code produces the same bytes", and it CANNOT BE RUN UNTIL THE FASTQs ARE
#' BACK: nothing in this package can regenerate a `.R1.fst` from a `.R1.fst`.
#'
#' `.R1.fst` is compared by hash. The `.qs` files are NOT -- qs/qs2 embed a
#' compression state that is not guaranteed byte-stable across runs, so those are
#' compared by reading both and testing `all.equal()` on the tables.
#'
#' @param batch batch id
#' @param root the screenprep checkout
#' @param scratch a directory to run into; must not be the batch directory
#' @param stages which stages to run before comparing. Starting after
#'   `parse_reads` -- e.g. `c("correct_barcodes", "tally_samples",
#'   "merge_tallies")` -- verifies from the shipped read-level outputs down,
#'   without FASTQs: the shipped `.R1.fst` and `.raw.barcode.qs` are symlinked into
#'   `scratch` as inputs, and only the files the run itself writes are compared.
#' @return a data.frame, one row per artefact, with `status` in
#'   "identical", "differs", "missing"
#' @export
verify_batch <- function(batch, root = Sys.getenv("SCREENPREP_ROOT", ""),
                         scratch = tempfile("screenprep_verify_"),
                         stages = names(STAGES)) {
  stages <- match.arg(stages, names(STAGES), several.ok = TRUE)
  cfg0 <- batch_config(batch, root = root)
  scratch <- normalizePath(scratch, mustWork = FALSE)
  real_data <- normalizePath(cfg0$data_dir)
  if (identical(scratch, real_data) ||
      identical(normalizePath(dirname(scratch), mustWork = FALSE), real_data))
    stop("screenprep: verify into a scratch directory, not the batch directory.",
         call. = FALSE)
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)

  ## Seed the inputs of the first stage run. Inputs are read from out_dir, so a run
  ## that starts partway down must find the shipped upstream files there.
  first <- match(stages[1], names(STAGES))
  seeds <- c(if (first > match("parse_reads", names(STAGES)))
               "[.](R1[.]fst|raw[.]barcode2?[.]qs)$",
             if (first > match("correct_barcodes", names(STAGES)))
               "[.]ecbarcodes[.]qs$",
             if (first > match("tally_samples", names(STAGES)))
               "^[^.]+_S[0-9]+[.]tally[.]qs$")
  seeded <- character(0)
  for (p in seeds) {
    fs <- list.files(cfg0$data_dir, pattern = p)
    file.symlink(file.path(cfg0$data_dir, fs), file.path(scratch, fs))
    seeded <- c(seeded, fs)
  }

  preprocess_batch(batch, root = root, out_dir = scratch, stages = stages,
                   validate_samples = first == 1L)

  shipped <- list.files(cfg0$data_dir,
                        pattern = "[.](R1[.]fst|tally[.]qs|ecbarcodes[.]qs)$")
  shipped <- setdiff(shipped, seeded)
  out <- lapply(shipped, function(f) {
    a <- file.path(cfg0$data_dir, f)
    b <- file.path(scratch, f)
    if (!file.exists(b)) return(data.frame(file = f, status = "missing"))
    same <- if (grepl("[.]fst$", f)) {
      identical(unname(tools::md5sum(a)), unname(tools::md5sum(b)))
    } else {
      isTRUE(all.equal(qs::qread(a), qs::qread(b)))
    }
    data.frame(file = f, status = if (same) "identical" else "differs")
  })
  res <- do.call(rbind, out)
  message("[screenprep] ", sum(res$status == "identical"), "/", nrow(res),
          " artefacts identical")
  res
}
