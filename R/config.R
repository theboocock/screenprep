## Batch configuration: the per-batch definition of an experiment, read from
## inst/batches/<batch>.yml. Everything that differed between the two original
## preprocess scripts lives in those files; everything else is in stages.R.

#' Batches this package knows how to preprocess
#'
#' @return character vector of batch ids
#' @export
list_batches <- function() {
  d <- system.file("batches", package = "screenprep")
  sort(sub("[.]yml$", "", list.files(d, pattern = "[.]yml$")))
}

#' Read and validate one batch's configuration
#'
#' @param batch batch id, e.g. "121725". See [list_batches()].
#' @param root path the batch's `data_dir` is relative to -- the screenprep checkout,
#'   whose `data/` holds the symlinked batches. Defaults to `$SCREENPREP_ROOT`.
#' @param out_dir where stages WRITE. Defaults to `data_dir`, i.e. in place, which is
#'   what a real run wants. [verify_batch()] points it at a scratch directory so a
#'   check never writes over the files it is checking against.
#' @return a list, with `data_dir`, `out_dir` and `array_file` as absolute paths
#' @export
batch_config <- function(batch, root = Sys.getenv("SCREENPREP_ROOT", ""),
                         out_dir = NULL,
                         fastq_root = Sys.getenv("SCREENPREP_FASTQ_ROOT", "")) {
  f <- system.file("batches", paste0(batch, ".yml"), package = "screenprep")
  ## An unknown batch is the error worth having. 081626 reaches here and stops,
  ## which is the whole reason these are files rather than scripts: the batch with
  ## no recorded preprocessing is now a missing config with a name, not an absence.
  if (!nzchar(f) || !file.exists(f))
    stop("screenprep: no configuration for batch '", batch, "'.\n",
         "  Known batches: ", paste(list_batches(), collapse = ", "), "\n",
         "  If this batch was preprocessed, its parameters were never written down.\n",
         "  Do not guess them: a wrong regex parses cleanly and yields garbage.",
         call. = FALSE)

  if (!nzchar(root))
    stop("screenprep: set the pipeline repository root, either as the `root` ",
         "argument or as $SCREENPREP_ROOT.", call. = FALSE)
  if (!dir.exists(root))
    stop("screenprep: root does not exist: ", root, call. = FALSE)

  cfg <- yaml::yaml.load_file(f)
  cfg$root      <- normalizePath(root)
  cfg$data_dir  <- file.path(cfg$root, cfg$data_dir)
  cfg$array_file <- file.path(cfg$root, cfg$array_file)
  ## WHERE THE FASTQs ARE. The originals globbed them out of the batch directory, but
  ## they were never kept there -- they live with the sequencing run, which each config
  ## records as `source_run` (".../bcls22/out/" on hoffman2). A local copy keeps that
  ## run layout under one root, so `fastq_root` + "bcls22/out" finds it. Unset, the batch
  ## directory is searched, as the originals did.
  cfg$fastq_dir <- if (nzchar(fastq_root)) {
    run <- sub("^.*/([^/]+/[^/]+)/?$", "\\1", cfg$source_run)
    file.path(path.expand(fastq_root), run)
  } else cfg$data_dir
  cfg$out_dir   <- if (is.null(out_dir)) cfg$data_dir else {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    normalizePath(out_dir)
  }

  need <- c("batch", "struct", "flash2", "regex", "parse", "starcode",
            "samples", "tally_experiments", "merge_experiments")
  miss <- need[!need %in% names(cfg)]
  if (length(miss))
    stop("screenprep: batch '", batch, "' config is missing: ",
         paste(miss, collapse = ", "), call. = FALSE)

  ## NUMERIC SETTINGS MUST BE NUMBERS. YAML 1.1 reads "4.0e7" (no sign on the exponent)
  ## as a STRING, and that reached ampliconParser as chunk_records = "4.0e7" and failed
  ## forty minutes in, after the merge stage. Checked here so a bad config fails on load.
  num <- list(flash2 = c("min_overlap", "max_overlap"),
              parse = c("chunk_records", "nthreads", "pigz_threads"),
              starcode = c("distance", "dominance", "threads"))
  for (sec in names(num)) for (k in num[[sec]]) {
    v <- cfg[[sec]][[k]]
    if (!is.null(v) && !is.numeric(v))
      stop("screenprep: batch '", batch, "' ", sec, "$", k, " must be a number, got \"",
           v, "\". (YAML reads 4.0e7 as text; write 40000000 or 4.0e+7.)", call. = FALSE)
  }

  cfg$sample_df <- data.frame(
    samples    = vapply(cfg$samples, `[[`, "", "name"),
    experiment = vapply(cfg$samples, `[[`, "", "experiment"),
    timepoint  = vapply(cfg$samples, `[[`, "", "timepoint"),
    stringsAsFactors = FALSE
  )
  cfg$sample_df$comment <- paste0(cfg$sample_df$experiment, "_",
                                  cfg$sample_df$timepoint)

  ## A batch whose parameters were recovered rather than transcribed says so on every
  ## load. 081626 was the case -- no preprocess script, its sample sheet read back out of
  ## its own sample.df.qs, starcode settings carried over from its siblings -- until its
  ## re-run from FASTQ reproduced the shipped tally (2026-11-13). None is unverified now.
  if (identical(cfg$verified, FALSE)) {
    assumed <- names(cfg)[vapply(cfg, function(x)
      is.list(x) && isTRUE(x$assumed), logical(1))]
    warning("screenprep: batch '", cfg$batch, "' is NOT verified. ",
            if (length(assumed))
              paste0("Assumed, not recorded: ", paste(assumed, collapse = ", "), ". ")
            else "",
            "See inst/batches/", cfg$batch, ".yml.", call. = FALSE)
  }
  cfg
}

#' Check the configured sample list against the FASTQs actually present
#'
#' The original scripts derived the sample list by globbing and, for 121725, then
#' dropped the last name positionally. Re-globbing a differently populated directory
#' would silently shift that. This compares the two and refuses to proceed on a
#' mismatch rather than preferring either.
#'
#' @param cfg a [batch_config()]
#' @return invisibly, the globbed sample names
#' @export
check_samples <- function(cfg) {
  fq <- list.files(cfg$fastq_dir, pattern = "_R\\d_001[.]fastq[.]gz$")
  if (!length(fq))
    stop("screenprep: no FASTQs in ", cfg$fastq_dir, ".\n",
         "  This batch came from ", cfg$source_run, " on hoffman2. Point ",
         "$SCREENPREP_FASTQ_ROOT at the directory holding a copy of that run.",
         call. = FALSE)

  globbed <- sort(unique(sub("_R\\d_001[.]fastq[.]gz$", "", fq)))
  listed  <- sort(cfg$sample_df$samples)
  extra   <- setdiff(globbed, listed)
  missing <- setdiff(listed, globbed)

  ## Undetermined is the one exclusion the originals made, expressed as an index.
  ## Say so explicitly instead of dropping by position.
  extra <- extra[!grepl("^Undetermined", extra)]

  if (length(missing))
    stop("screenprep: configured samples have no FASTQ: ",
         paste(missing, collapse = ", "), call. = FALSE)
  if (length(extra))
    stop("screenprep: FASTQs present that the config does not list: ",
         paste(extra, collapse = ", "), "\n",
         "  Add them to inst/batches/", cfg$batch, ".yml with their experiment and ",
         "timepoint, or say why they are excluded.", call. = FALSE)

  invisible(globbed)
}
