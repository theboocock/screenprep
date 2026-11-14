## The four stages, batch-invariant. These are the body of the two original
## preprocess scripts with the per-batch values lifted out into inst/batches/.
## The logic is unchanged, including the parts that look odd -- where it does, the
## comment says why it is kept.

#' @importFrom data.table .N :=
NULL

sample_array <- function(cfg) {
  ot <- qs2::qs_read(cfg$array_file, nthreads = 8)
  guides <- unlist(c(as.vector(ot$CBE$c.edits$guide),
                     as.vector(ot$CBE$nc.edits$guide),
                     as.vector(ot$rguides$rguides)))
  names(guides) <- NULL
  attr(ot, "uguides") <- guides
  attr(ot, "utemps")  <- ""
  attr(ot, "struct")  <- cfg$struct
  ot
}

#' Stage 1: merge R1 and R2 with FLASH2
#' @param cfg a [batch_config()]
#' @export
stage_merge_reads <- function(cfg) {
  outdir <- file.path(cfg$out_dir, "processed")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  for (s in cfg$sample_df$samples) {
    message("[screenprep/flash2] ", s)
    ampliconParser::runFlash(s, indir = paste0(cfg$fastq_dir, "/"),
                             outdir = paste0(outdir, "/"),
                             min.o = cfg$flash2$min_overlap,
                             max.o = cfg$flash2$max_overlap)
  }
  invisible(TRUE)
}

#' Stage 2: parse merged reads into per-read tables
#'
#' Writes `<sample>.R1.fst` -- one row per read, with the UMI, gRNA, structural
#' sequence and barcode pulled out by regex -- and `<sample>.raw.barcode.qs`, the
#' barcode frequency table the error-correction stage consumes.
#'
#' STREAMED, ONE CHUNK ON DISK AT A TIME (2026-11-11). ampliconParser's
#' fastq_split_regex_sf_chunked() parses in chunks but keeps every chunk as R character
#' columns and rbindlist()s them at the end, so a whole sample sits in memory as text,
#' twice; the 042326 parse reached 156 GB on a 280M-read sample and was OOM-killed.
#' Here the merged FASTQ is split into pieces of `parse$chunk_records` reads, the
#' UNCHANGED parser runs on one piece at a time, and each piece is written to disk.
#' The final table is then assembled column by column as factor codes, never as text.
#'
#' The output is the same as the one-shot version, by construction:
#'   * read_idx: the parser numbers reads from 1 within its input, so each piece's
#'     indices are shifted by the reads before it; pieces are exactly chunk_records
#'     reads, the same slices the parser itself takes.
#'   * factor levels: ampliconParser::saveFST() factors with collapse::qF(), whose
#'     levels are the sorted unique values. The sorted union of each piece's unique
#'     values is that set, sorted the same way.
#'   * barcode counts: collapse::fcount() returns values in first-appearance order with
#'     their counts, which is funique() of the factor codes plus a tabulation.
#'
#' @param cfg a [batch_config()]
#' @export
stage_parse_reads <- function(cfg) {
  labels <- strsplit(cfg$regex$labels_r1, ":")[[1]]
  for (s in cfg$sample_df$samples) {
    message("[screenprep/parse] ", s)
    ifile <- file.path(cfg$out_dir, "processed",
                       paste0(s, ".extendedFrags.fastq.gz"))
    if (!file.exists(ifile))
      stop("screenprep: no merged FASTQ for ", s, ": ", ifile,
           "\n  Run stage_merge_reads() first.", call. = FALSE)
    parse_streamed(ifile, s, labels, cfg)
  }
  invisible(TRUE)
}

## One sample: split -> parse each piece -> assemble factors -> write .R1.fst and
## .raw.<barcode>.qs. Work files go under <out_dir>/parse_tmp_<sample>/ and are removed.
parse_streamed <- function(ifile, s, labels, cfg) {
  chunk <- as.integer(cfg$parse$chunk_records)
  tmp <- file.path(cfg$out_dir, paste0("parse_tmp_", s))
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  ## 1. pieces of exactly `chunk` reads (4 lines each), compressed on the way out
  pt <- as.integer(cfg$parse$pigz_threads)
  cmd <- sprintf("pigz -dc -p %d %s | split -d -a 5 -l %.0f --filter='pigz -1 -p %d > $FILE.fastq.gz' - %s",
                 pt, shQuote(ifile), 4 * chunk, pt, shQuote(file.path(tmp, "piece_")))
  if (system(cmd) != 0) stop("screenprep: splitting ", ifile, " failed", call. = FALSE)
  pieces <- sort(list.files(tmp, pattern = "^piece_[0-9]+\\.fastq\\.gz$", full.names = TRUE))

  ## 2. parse each piece with the unchanged parser; keep only what assembly needs
  parts <- character(0); uniq <- setNames(vector("list", length(labels)), labels)
  offset <- 0L; n_rows <- 0L
  for (k in seq_along(pieces)) {
    n_k <- as.integer(system(sprintf("pigz -dc %s | wc -l", shQuote(pieces[k])), intern = TRUE)) %/% 4L
    dt <- ampliconParser::fastq_split_regex_sf_chunked(
      fq = pieces[k], regex.pattern = cfg$regex$pattern_r1, regex.labels = labels,
      chunk_records = chunk, nthreads = cfg$parse$nthreads, use_pigz = cfg$parse$use_pigz,
      pigz_threads = cfg$parse$pigz_threads, verbose = FALSE)
    data.table::set(dt, j = "read_idx", value = dt$read_idx + offset)
    for (l in labels) uniq[[l]] <- collapse::funique(c(uniq[[l]], collapse::funique(dt[[l]])))
    part <- file.path(tmp, sprintf("part_%05d.fst", k))
    fst::write_fst(dt, part, compress = 50)
    parts <- c(parts, part); n_rows <- n_rows + nrow(dt)
    message(sprintf("[screenprep/parse] %s piece %d/%d: %s reads, %s matched",
                    s, k, length(pieces), format(n_k, big.mark = ","),
                    format(nrow(dt), big.mark = ",")))
    offset <- offset + n_k
    rm(dt); invisible(gc())
  }

  ## 3. assemble: read_idx, then each label column as factor codes against the
  ##    levels collapse::qF() would have chosen for the whole column
  out <- data.table::data.table(read_idx = unlist(lapply(parts, function(p)
    fst::read_fst(p, columns = "read_idx")$read_idx), use.names = FALSE))
  for (l in labels) {
    lev <- levels(collapse::qF(uniq[[l]]))
    codes <- integer(n_rows); at <- 0L
    for (p in parts) {
      x <- fst::read_fst(p, columns = l)[[1]]
      codes[at + seq_along(x)] <- match(x, lev)
      at <- at + length(x); rm(x)
    }
    data.table::set(out, j = l, value = structure(codes, levels = lev, class = "factor"))
    uniq[[l]] <- NULL; invisible(gc())
  }

  ## barcode frequency tables, as collapse::fcount() on the text column would give
  for (ecol in intersect(c("barcode", "barcode2"), labels)) {
    f <- out[[ecol]]; codes <- unclass(f); u <- collapse::funique(codes)
    N <- tabulate(codes, nbins = nlevels(f))[u]
    N[is.na(u)] <- sum(is.na(codes))   # fcount() counts a missing value as its own row
    bcol <- data.frame(x = levels(f)[u], N = N)
    names(bcol)[1] <- ecol
    qs::qsave(bcol, file.path(cfg$out_dir, paste0(s, ".raw.", ecol, ".qs")),
              preset = "high", nthreads = 4)
  }
  fst::write_fst(out, file.path(cfg$out_dir, paste0(s, ".R1.fst")), compress = 100)
  invisible(TRUE)
}

#' Stage 3: error-correct barcodes, per experiment
#' @param cfg a [batch_config()]
#' @export
stage_correct_barcodes <- function(cfg) {
  sdf <- cfg$sample_df
  for (experiment in unique(sdf$experiment)) {
    message("[screenprep/starcode] ", experiment)
    s.sdf <- sdf$samples[sdf$experiment == experiment]
    ctables <- list()
    for (ecol in c("barcode", "barcode2")) {
      if (!isTRUE(cfg$columns[[ecol]])) next
      ctemp <- lapply(s.sdf, function(s)
        qs::qread(file.path(cfg$out_dir, paste0(s, ".raw.", ecol, ".qs")),
                  nthreads = 4))
      if (length(ctemp) > 1) {
        ctemp <- ampliconParser::sum_barcode_counts(ctemp, barcode_col = ecol,
                                                    count_col = "N")
        count_col <- "count"
      } else {
        ctemp <- data.table::as.data.table(ctemp[[1]])
        count_col <- "N"
      }
      pairs <- ampliconParser::starcode_pairmap(
        ctemp, barcode_col = "barcode", count_col = count_col,
        distance = cfg$starcode$distance, algorithm = cfg$starcode$algorithm,
        dominance = cfg$starcode$dominance, threads = cfg$starcode$threads)
      ctemp$barcode.c <-
        pairs$centroid[fastmatch::fmatch(ctemp$barcode, pairs$observed)]
      ctables[[ecol]] <- ctemp
    }
    qs::qsave(ctables,
              file.path(cfg$out_dir, paste0(experiment, ".ecbarcodes.qs")),
              preset = "high", nthreads = 8)
  }
  invisible(TRUE)
}

#' Stage 4a: tally reads per sample
#'
#' Covers `cfg$tally_experiments`, NOT every experiment in the batch. For 121725
#' that is ABE and CBE only -- see the note in its config. Widening it is a
#' deliberate act, not a tidy-up.
#'
#' @param cfg a [batch_config()]
#' @export
stage_tally_samples <- function(cfg) {
  sdf <- cfg$sample_df
  for (experiment in cfg$tally_experiments) {
    bcmaps <- qs::qread(
      file.path(cfg$out_dir, paste0(experiment, ".ecbarcodes.qs")), nthreads = 8)
    for (s in sdf$samples[sdf$experiment == experiment]) {
      message("[screenprep/tally] ", s)
      mfile <- file.path(cfg$out_dir, paste0(s, ".merged.fst"))
      efile <- file.path(cfg$out_dir, paste0(s, ".R1.fst"))
      dt <- ampliconParser::readFST(if (file.exists(mfile)) mfile else efile)

      cols <- intersect(c("barcode", "barcode2"), names(dt))
      if (length(cols)) dt <- dt[stats::complete.cases(dt[, ..cols])]
      if (isTRUE(cfg$columns$barcode))
        dt$barcode <- bcmaps$barcode$barcode.c[
          fastmatch::fmatch(dt$barcode, bcmaps$barcode$barcode)]
      if (isTRUE(cfg$columns$barcode2))
        dt$barcode2 <- bcmaps$barcode2$barcode.c[
          fastmatch::fmatch(dt$barcode2, bcmaps$barcode2$barcode)]

      bc_cols <- names(dt)[!names(dt) %in% c("read_idx", "UMI")]
      tR <- ampliconParser::tally_reads(dt, barcode_cols = bc_cols)
      qs::qsave(tR, file.path(cfg$out_dir, paste0(s, ".tally.qs")),
                preset = "high", nthreads = 8)
    }
  }
  invisible(TRUE)
}

#' Stage 4b: one wide tally per experiment
#'
#' Keeps only gRNA:barcode pairs whose consensus structural sequence matches the
#' expected one, then aggregates reads and UMIs and merges the samples wide.
#'
#' @param cfg a [batch_config()]
#' @export
stage_merge_tallies <- function(cfg) {
  ot  <- sample_array(cfg)
  sdf <- cfg$sample_df
  for (experiment in cfg$merge_experiments) {
    message("[screenprep/merge] ", experiment)
    tally.list <- list()
    for (s in sdf$samples[sdf$experiment == experiment]) {
      f <- file.path(cfg$out_dir, paste0(s, ".tally.qs"))
      if (!file.exists(f))
        stop("screenprep: ", experiment, " is in merge_experiments but ", s,
             " has no tally.\n  Either tally_experiments excludes it (check the ",
             "batch config) or an earlier stage did not run.", call. = FALSE)
      tt <- qs::qread(f, nthreads = 32)
      data.table::setDT(tt)
      tt <- good_struct_rows(tt, attr(ot, "struct"))
      ## POSITIONAL, as in the original: columns 1 and 3:5 are gRNA, barcode, reads,
      ## UMIs -- column 2 is struct, which has served its purpose above. Left
      ## positional because that is what produced the shipped tallies; if
      ## tally_reads() ever reorders its output this is where it breaks, loudly.
      tt <- tt[, c(1, 3:5)]
      tt <- tt[, .(reads = sum(reads, na.rm = TRUE),
                   UMIs  = sum(UMIs,  na.rm = TRUE)), by = .(gRNA, barcode)]
      tally.list[[s]] <- tt
      rm(tt); gc()
    }
    mt <- merge_wide(tally.list, key = c("gRNA", "barcode"),
                     value_cols = c("reads", "UMIs"))
    rm(tally.list); gc()
    qs::qsave(mt, file.path(cfg$out_dir, paste0(experiment, ".tally.qs")),
              nthreads = 8)
    rm(mt); gc()
  }
  invisible(TRUE)
}

## Rows of one sample's tally whose gRNA:barcode pair has, as its UMI-weighted modal
## struct (first 99 bases; ties to the lowest string, C locale), an expected struct.
## Same rows as ampliconParser::group_string_modes() on a pasted "gRNA:barcode" key,
## without the per-row key strings or the .SD[1L] per group.
good_struct_rows <- function(tt, structs) {
  data.table::set(tt, j = "struct", value = substr(tt$struct, 1, 99))
  cnt <- tt[!is.na(struct), .(gRNA, barcode, struct, w = UMIs)]
  cnt[is.na(w), w := 0]
  cnt <- cnt[, .(N = sum(w)), by = .(gRNA, barcode, struct)]
  data.table::setorder(cnt, gRNA, barcode, -N, struct)
  cnt <- cnt[!duplicated(cnt, by = c("gRNA", "barcode"))]
  good <- cnt[!is.na(fastmatch::fmatch(struct, structs)), .(gRNA, barcode)]
  rm(cnt)
  keep <- !is.na(good[tt, on = c("gRNA", "barcode"), which = TRUE, mult = "first"])
  tt[keep]
}

## Samples merged wide on `key`, one table per value column, 0 where a sample lacks a
## key; rows sorted and keyed on `key`, sample columns in list order. Same result as
## ampliconParser::merge_list_full_wide_split() on tables already unique on `key`,
## filled column by column instead of via one long rbindlist + dcast.
merge_wide <- function(tl, key, value_cols) {
  stopifnot(!is.null(names(tl)),
            all(vapply(tl, function(d) !anyDuplicated(d, by = key), TRUE)))
  keys <- unique(data.table::rbindlist(lapply(tl, function(d) d[, ..key])))
  data.table::setkeyv(keys, key)
  out <- stats::setNames(lapply(value_cols, function(v) data.table::copy(keys)),
                         value_cols)
  for (v in value_cols) {
    type <- if (all(vapply(tl, function(d) is.integer(d[[v]]), TRUE))) "integer" else "double"
    for (s in names(tl)) {
      d <- tl[[s]]
      col <- vector(type, nrow(keys))
      col[keys[d, on = key, which = TRUE]] <- d[[v]]
      data.table::set(out[[v]], j = s, value = col)
    }
  }
  out
}
