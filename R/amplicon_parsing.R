## Read parsing and barcode error correction.
##
## These nine functions are Joshua S. Bloom's, taken from ampliconParser
## (github.com/theboocock/ampliconParser, branch be-manuscript, commit
## a6eb3d325a051d2a9e91ea0d0344beb5716446f5) and vendored here so that screenprep
## runs without a dependency on a private repository. ampliconParser is MIT
## licensed; the copyright notice is carried in LICENSE alongside screenprep's own.
## Copyright (c) 2021 Joshua S. Bloom.
##
## They are copied verbatim apart from the `ampliconParser::` prefixes their callers
## used, which are now bare. Do not edit them to fix a screenprep problem: fix it in
## the caller, so this file stays diffable against upstream.
##
## Vendored 2026-12-14, from the PINNED commit, not the checked-out working tree --
## josh_github's tree is on `main`, which is ahead of `be-manuscript`: its tally_reads()
## has an extra is.null(umi_col) early return. Taking that one would have put newer code
## in the pipeline than the code the published tallies were built with.
##
## Verified: all nine are byte-identical in body and formals to ampliconParser 0.1 as
## installed, which is the pinned build. That is equivalence to the pinned package,
## not an end-to-end rerun of a batch.
##
## Separately, on 042326_BE/T1_29_S1.R1.fst (244,084,957 reads), readFST() and
## tally_reads() returned output identical() to upstream's, 47,052,662 tally rows. That
## run used the `main` copy, before this file was re-extracted from the pinned commit --
## so it is evidence that the main/be-manuscript divergence in tally_reads() is inert
## for the way screenprep calls it (umi_col defaults to "UMI", so the extra is.null()
## branch never fires), not evidence about the code now in this file. The code now in
## this file needs no data test: it IS the pinned code.
##
## sum_barcode_counts() and the four FASTQ-stage functions are untested on data. The
## former needs two or more tables; the latter need FASTQs, which are on hoffman2.

#' Chunked FASTQ splitter with multithreaded regex capture (stringfish)
#'
#' @description
#' Ultra-fast splitter for FASTQ/FASTQ.GZ that:
#' - optionally **decompresses with pigz**,
#' - slices input into **record-aligned chunks** using `sed` (4 lines/read),
#' - reads each chunk with **`stringfish::sf_readLines()`**,
#' - extracts **capture groups** via **`stringfish`** PCRE2/JIT in parallel,
#' - returns a single **`data.table`** with requested fields.
#'
#' This is designed for very large datasets where R I/O and regex are the bottlenecks.
#'
#' @param fq Character scalar. Path to `.fastq` or `.fastq.gz`.
#' @param regex.pattern Character scalar. A PCRE2 pattern with **two or more capture groups**.
#'   Each capture group will become a column defined by `regex.labels`.
#' @param regex.labels Character vector of **column names** matching the capture groups
#'   in `regex.pattern`, in order. 
#' @param chunk_records Integer. Number of reads to process per chunk (default `300000L`).
#'   Each read is 4 lines; chunks read `chunk_records * 4` lines.
#' @param nthreads Integer. Threads for stringfish regex operations
#'   (default: `getOption("stringfish.nthreads", parallel::detectCores()-1)`).
#' @param keep_read_id Logical. If `TRUE` (default), include a `read_id` column parsed from
#'   the FASTQ header (the line beginning with `@`).
#' @param use_pigz Logical. If `TRUE` (default) and `fq` ends with `.gz`,
#'   decompress with `pigz -dc` to a temp `.fastq` before processing.
#'   If `FALSE`, you must supply a plain `.fastq`.
#' @param pigz_threads Integer. Threads for `pigz` decompression.
#' @param verbose Logical. Emit progress messages (default `TRUE`).
#' @param keep_tmp Logical. Keep the temporary decompressed `.fastq` (debug).
#' @param keep_chunk Logical. Keep per-chunk temp files (debug).
#'
#' @return A `data.table` with columns:
#'   - `read_id` (if `keep_read_id = TRUE`),
#'   - one column per `regex.labels`, containing captured substrings.
#'
#' @details
#' **Requirements on PATH**: `wc`, `sed`, and (if `use_pigz=TRUE`) `pigz`.
#'
#' The function composes a replacement string `"$1\t$2\t...$k"` and uses
#' `stringfish::sf_gsub()` to emit a tab-delimited row per matched read, which is then
#' split once via `stringfish::sf_split()` into capture columns.
#'
#' **Performance tips**
#' - Use the smallest `regex.pattern` that uniquely captures the fields you need.
#' - Increase `chunk_records` (e.g., `1e6`) if you have ample RAM and fast I/O.
#' - Set `options(stringfish.nthreads = N)` globally if you frequently call this.
#'
#' @examples
#' \dontrun{
#' regex.pattern <- '^(.{6,12})GCAGT.*TGACC(.{20})(.*)(.{117})AGGAAACCCGT.*GGGTGCGCA(.{30})GTTTTA.AGCT.*$'
#' regex.labels  <- c('UMI','gRNA','struct','repTemp','barcode')
#'
#' dt <- fastq_split_regex_sf_chunked(
#'   fq            = "reads.fastq.gz",
#'   regex.pattern = regex.pattern,
#'   regex.labels  = regex.labels,
#'   chunk_records = 400000L,
#'   nthreads      = max(1L, parallel::detectCores(TRUE) - 1L),
#'   keep_read_id  = TRUE
#' )
#' data.table::print(dt)
#' }
#'
#' @seealso [stringfish::sf_readLines()], [stringfish::sf_grepl()], [stringfish::sf_gsub()], [stringfish::sf_split()]
#' @export
fastq_split_regex_sf_chunked <- function(
  fq,
  regex.pattern,
  regex.labels,
  chunk_records = 300000L,  # reads per chunk
  nthreads      = getOption("stringfish.nthreads",
                            max(1L, parallel::detectCores(TRUE) - 1L)),
  use_pigz      = TRUE,     # only applies to .gz
  pigz_threads  = max(1L, parallel::detectCores(TRUE) - 1L),
  verbose       = TRUE,
  keep_tmp      = FALSE,    # keep the sequences-only tmp file
  keep_chunk    = FALSE,    # keep per-chunk files
  filtered_out  = NULL      # optional path to append non-matching sequences
) {
  stopifnot(file.exists(fq), length(regex.labels) >= 1L)

  # --- 0) Settings / helpers -------------------------------------------------
  delim <- "_"
  K     <- length(regex.labels)
  regex.replacement <- paste0("$", seq_len(K), collapse = delim)

  # --- 1) Build a sequences-only temp file by streaming ONCE ----------------
  is_gz <- grepl("\\.gz$", fq, ignore.case = TRUE)
  seqs_tmp <- tempfile(fileext = ".seqs_only")
  if (verbose) message("Extracting sequence lines once to: ", seqs_tmp)

  if (is_gz) {
    if (!use_pigz) stop("Input is .gz; set use_pigz=TRUE or pre-decompress.")
    # pigz -> awk (keep only NR%4==2) -> seqs_tmp
    cmd <- sprintf(
      "pigz -dc -p %d %s | awk 'NR%%4==2 {print $0}' > %s",
      as.integer(pigz_threads), shQuote(fq), shQuote(seqs_tmp)
    )
    status <- system(cmd)
    if (status != 0) stop("pigz|awk pipeline failed with status ", status, ".")
  } else {
    # plain FASTQ: awk directly
    status <- system(sprintf(
      "awk 'NR%%4==2 {print $0}' %s > %s",
      shQuote(fq), shQuote(seqs_tmp)
    ))
    if (status != 0) stop("awk extraction failed with status ", status, ".")
  }

  on.exit({
    if (!keep_tmp && file.exists(seqs_tmp)) unlink(seqs_tmp)
  }, add = TRUE)

  # --- 2) Count reads from the sequences-only file --------------------------
  wc_out <- system2("wc", c("-l", seqs_tmp), stdout = TRUE)
  if (length(wc_out) == 0) stop("wc -l failed on sequences file.")
  n_reads <- as.integer(strsplit(trimws(wc_out), "\\s+")[[1]][1])
  if (!is.finite(n_reads) || n_reads <= 0) {
    if (verbose) message("No sequences found; returning empty table.")
    DT <- data.table::data.table(read_idx = integer())
    for (nm in regex.labels) DT[, (nm) := character()]
    return(DT[])
  }
  if (verbose) message("Detected ", format(n_reads, big.mark=","), " reads.")

  # optional filtered-out sink init
  if (!is.null(filtered_out)) {
    dir.create(dirname(filtered_out), showWarnings = FALSE, recursive = TRUE)
    file.create(filtered_out)  # truncate
  }

  anchor_pat <- {
    pat <- regex.pattern
      if (!grepl("^\\^", pat)) pat <- paste0("^", pat)
      if (!grepl("\\$$", pat)) pat <- paste0(pat, "$")
      pat
    }
  # --- 3) Chunk over the sequences-only file using sed ----------------------
  out_list  <- vector("list", max(1L, ceiling(n_reads / chunk_records)))
  out_i     <- 0L
  processed <- 0L

  repeat {
    if (processed >= n_reads) break
    take_reads <- min(chunk_records, n_reads - processed)

    # line range in the sequences-only file == read indices (1 line per read)
    start_idx <- processed + 1L
    end_idx   <- processed + take_reads

    # sed -n 'start,endp' on sequences-only file
    chunk_path <- tempfile(fileext = ".seq_chunk")
    status <- system(sprintf(
      "sed -n '%d,%dp' %s > %s",
      start_idx, end_idx, shQuote(seqs_tmp), shQuote(chunk_path)
    ))
    if (status != 0) stop("sed slice failed with status ", status, ".")

    # load chunk sequences
    sg <- stringfish::sf_readLines(chunk_path)
    matched_now <- 0L

    if (length(sg) > 0L) {
      # single join pass; match flag by delimiter presence
     # stest <- stringfish::sf_gsub(
     #   sg, regex.pattern, regex.replacement,
     #   fixed = FALSE, nthreads = nthreads
     # )
     # good_reads <- stringfish::sf_grepl(stest, delim, nthreads = nthreads)
      good_reads <- stringfish::sf_grepl(sg, anchor_pat, nthreads = nthreads)

      if (!is.null(filtered_out) && any(!good_reads)) {
        stringfish::sf_writeLines(sg[!good_reads], file = filtered_out, append = TRUE)
      }

      if (any(good_reads)) {
        # global 1-based read index for matches
        read.idx <- processed + which(good_reads)

        # extract each capture with one sf_gsub per group
        rr_tokens <- paste0("$", seq_len(K))
        out_mat   <- matrix(NA_character_, nrow = sum(good_reads), ncol = K)
        for (i in seq_len(K)) {
            out_mat[, i] <- stringfish::sf_gsub(
           sg[good_reads], anchor_pat, paste0("$", i),
           fixed = FALSE, nthreads = nthreads
          )
      #    out_mat[, i] <- stringfish::sf_gsub(
      #      sg[good_reads], regex.pattern, rr_tokens[i],
      #      fixed = FALSE, nthreads = nthreads
      #    )
        }
        colnames(out_mat) <- regex.labels

        dt <- data.table::as.data.table(out_mat)
        dt[, read_idx := as.integer(read.idx)]
        data.table::setcolorder(dt, c("read_idx", regex.labels))

        out_i <- out_i + 1L
        out_list[[out_i]] <- dt
        matched_now <- nrow(dt)
      }
    }

    if (!keep_chunk && file.exists(chunk_path)) unlink(chunk_path)

    processed <- processed + take_reads
    if (verbose) {
      pct <- sprintf("%.1f%%", 100 * processed / n_reads)
      message(sprintf(
        "[chunk %d] processed %s/%s (%s) — matched %s",
        out_i, format(processed, big.mark=","), format(n_reads, big.mark=","),
        pct, format(matched_now, big.mark=",")
      ))
    }
  }

  if (out_i == 0L) {
    DT <- data.table::data.table(read_idx = integer())
    for (nm in regex.labels) DT[, (nm) := character()]
    return(DT[])
  }

  data.table::rbindlist(out_list[seq_len(out_i)], use.names = TRUE, fill = FALSE)
}

#' Weighted per-group modes across multiple string columns (fast)
#'
#' @description
#' For each group and for each specified string column, compute the **mode** string
#' weighted by `count_col`, along with the mode tally (`*_N`), the per-group total
#' weight (`*_total`), and the mode proportion (`*_prop = N / total`).  
#' Ties are broken **deterministically** by choosing the **lexicographically smallest**
#' string among those with the maximum weighted count.
#'
#' @param dt A `data.table` or `data.frame`.
#' @param group_col Character scalar. Name of the grouping column.
#' @param count_col Character scalar. Name of the weight/count column (numeric or integer).
#'   `NA` in `count_col` are treated as 0 during aggregation.
#' @param string_cols Character vector of one or more string columns (character or factor)
#'   to analyze. If `NULL` (default), all character/factor columns except `group_col`
#'   and `count_col` are used.
#' @param na_rm Logical (default `TRUE`). If `TRUE`, ignore `NA` values in each
#'   string column when tallying totals and modes (groups with only `NA` for a
#'   column yield `NA` mode, `0` total, and `NA` proportion for that column).
#' @param out_suffix Character scalar (default `"_mode"`). Suffix appended to the
#'   mode columns. Companion columns are named `*_N`, `*_total`, and `*_prop`.
#'
#' @return A `data.table` with one row per group (`group_col`).  
#' For each `col` in `string_cols`, the table contains:
#' - `paste0(col, out_suffix)`: the mode string,
#' - `paste0(col, out_suffix, "_N")`: the mode tally (weighted count),
#' - `paste0(col, out_suffix, "_total")`: total weight per group for that column,
#' - `paste0(col, out_suffix, "_prop")`: `N / total`.
#'
#' @details
#' The computation is done **per column** using C-level `data.table` aggregations.
#' To select the winner per group, the table is ordered by group, then by
#' descending weighted count and ascending string value; the first row per group
#' is taken as the mode (deterministic and fast).
#'
#' @examples
#' library(data.table)
#' set.seed(1)
#' dt <- data.table(
#'   grp = rep(letters[1:3], each = 6),
#'   s1  = sample(c("A","B","C", NA), 18, TRUE),
#'   s2  = sample(c("X","Y", NA),     18, TRUE),
#'   n   = sample(1:5, 18, TRUE)
#' )
#'
#' # Auto-detect string columns (s1, s2) and compute weighted modes by grp
#' res <- group_string_modes(dt, group_col = "grp", count_col = "n")
#' res
#'
#' # Specify columns explicitly and keep NA strings in totals/modes
#' res2 <- group_string_modes(dt,
#'   group_col = "grp", count_col = "n",
#'   string_cols = c("s1","s2"),
#'   na_rm = FALSE
#' )
#'
#' @export
#' @import data.table
group_string_modes <- function(dt,
                               group_col,
                               count_col,
                               string_cols = NULL,
                               na_rm = TRUE,
                               out_suffix = "_mode") {
  data.table::setDT(dt)

  if (!group_col %in% names(dt)) stop("`group_col` not in dt: ", group_col)
  if (!count_col %in% names(dt)) stop("`count_col` not in dt: ", count_col)

  if (is.null(string_cols)) {
    string_cols <- setdiff(
      names(dt)[vapply(dt, function(x) is.character(x) || is.factor(x), TRUE)],
      c(group_col, count_col)
    )
  }
  if (!length(string_cols)) stop("No string columns to process (string_cols is empty).")

  # Output skeleton: one row per group (first-appearance order)
  out <- unique(dt[, .(grp = get(group_col))])

  # Pre-allocate result columns to minimize copies
  data.table::setalloccol(out, ncol(out) + length(string_cols) * 4L)

  for (col in string_cols) {
    x_all <- dt[[col]]
    w_all <- dt[[count_col]]

    ok <- if (na_rm) !is.na(x_all) else rep_len(TRUE, length(x_all))

    mode_name <- paste0(col, out_suffix)
    n_name    <- paste0(mode_name, "_N")
    tot_name  <- paste0(mode_name, "_total")
    p_name    <- paste0(mode_name, "_prop")

    # Initialize columns
    out[, (mode_name) := NA_character_]
    out[, (n_name)    := NA_real_]
    out[, (tot_name)  := 0]
    out[, (p_name)    := NA_real_]

    if (!any(ok)) next  # nothing to compute for this column

    g <- dt[[group_col]][ok]
    x <- x_all[ok]
    w <- w_all[ok]; w[is.na(w)] <- 0

    # Weighted tallies per (group, value)
    cnt <- data.table::data.table(grp = g, val = x, w = w)[
      , .(N = sum(w, na.rm = TRUE)), by = .(grp, val)
    ]

    # Total weight per group for this column
    tot <- data.table::data.table(grp = g, w = w)[
      , .(total = sum(w, na.rm = TRUE)), by = grp
    ]

    # Deterministic winner per group: order by grp, -N, val; take first row
    data.table::setorder(cnt, grp, -N, val)
    top <- cnt[, .SD[1L], by = grp][, .(grp, mode = val, modeN = N)]

    # Attach totals and compute proportion
    top <- tot[top, on = "grp"]
    top[, prop := ifelse(total > 0, as.numeric(modeN) / as.numeric(total), NA_real_)]

    # Place into output (match by group)
    ii <- match(top$grp, out$grp)
    data.table::set(out, i = ii, j = mode_name, value = as.character(top$mode))
    data.table::set(out, i = ii, j = n_name,    value = as.numeric(top$modeN))
    data.table::set(out, i = ii, j = tot_name,  value = as.numeric(top$total))
    data.table::set(out, i = ii, j = p_name,    value = top$prop)
  }

  data.table::setnames(out, "grp", group_col)
  data.table::setcolorder(out, c(group_col, setdiff(names(out), group_col)))
  out[]
}

#' Merge a list of tables by key into wide matrices (one per metric), fast
#'
#' Perform a **full join** across the union of keys from multiple sources and
#' return **wide** tables with one column per source, **filling zeros** where a
#' source lacks a key. Handles one or many value columns and is tuned to be fast
#' on large inputs (single `dcast()` and optional per-source pre-aggregation).
#'
#' @section Strategies:
#' * `"single_cast_split"` (default): one `dcast()` over all `value_cols`, then
#'   split the result into a list of wide tables (fastest overall).
#' * `"per_value_cast"`: one `dcast()` **per** value column (lower peak RAM).
#'
#' @param dt_list Named list of `data.table`/`data.frame` inputs. List names are
#'   used as source identifiers (column headers in the wide tables). If unnamed,
#'   sources are auto-named `"src01"`, `"src02"`, …
#' @param key Character vector of key column(s) to join on (supports multiple
#'   keys).
#' @param value_cols Character vector of one or more numeric columns to pivot to
#'   wide. Non-numeric values will error with the default sum aggregator.
#' @param pre_aggregate Logical (default `TRUE`). If `TRUE`, each source is
#'   pre-collapsed by `key` using `sum(…, na.rm=TRUE)` before binding—big speed
#'   and memory win when there are duplicates per key.
#' @param fill Numeric value used to fill missing (key, source) cells. Default
#'   `0`.
#' @param sep Separator used internally when forming temporary column names in
#'   `"single_cast_split"`; default `"__"`.
#' @param strategy Either `"single_cast_split"` or `"per_value_cast"`; see
#'   **Strategies**.
#' @param always_list Logical (default `TRUE`). If `FALSE` and there's a single
#'   `value_cols`, return a single `data.table` instead of a list.
#'
#' @return If `length(value_cols) == 1` and `always_list = FALSE`, a single
#'   `data.table` with columns `key`, one column per source. Otherwise a **named
#'   list** of `data.table`s, one per metric (value column). Column order is
#'   `key` then sources in the order of `names(dt_list)`.
#'
#' @examples
#' if (requireNamespace("data.table", quietly = TRUE)) {
#'   library(data.table)
#'   A <- data.table(id = c("a","b","c","a"), UMIs = c(1,2,3,4), reads = c(5,6,7,2))
#'   B <- data.table(id = c("b","c","d"),      UMIs = c(10,20,30), reads = c(8,9,10))
#'   C <- data.table(id = c("a","d"),          UMIs = c(5,7),      reads = c(11,12))
#'
#'   # One wide table per metric (fast path: single cast then split)
#'   res <- merge_list_full_wide_split(
#'     dt_list    = list(A = A, B = B, C = C),
#'     key        = "id",
#'     value_cols = c("UMIs","reads")
#'   )
#'   # res$UMIs; res$reads
#'
#'   # Single metric → return a single data.table (not a list)
#'   w <- merge_list_full_wide_split(
#'     dt_list     = list(A = A, B = B, C = C),
#'     key         = "id",
#'     value_cols  = "UMIs",
#'     always_list = FALSE
#'   )
#'   # w has columns: id, A, B, C
#' }
#'
#' @section Performance notes:
#' * **Avoids `melt()`** and repeated merges; uses `rbindlist()` + one `dcast()`.
#' * `pre_aggregate = TRUE` collapses duplicates per key within each source
#'   before the cast (usually the biggest win).
#' * `"single_cast_split"` minimizes total compute; `"per_value_cast"` reduces
#'   peak memory if you have many metrics.
#'
#' @seealso [data.table::dcast()], [data.table::rbindlist()], [data.table::setDT()]
#' @export
#'
#' @importFrom data.table setDT rbindlist dcast setkeyv setcolorder setnames
merge_list_full_wide_split <- function(dt_list,
                                       key,
                                       value_cols,
                                       pre_aggregate = TRUE,
                                       fill = 0,
                                       sep = "__",
                                       strategy = c("single_cast_split", "per_value_cast"),
                                       always_list = TRUE) {
  strategy <- match.arg(strategy)

  # quiet R CMD check for data.table NSE
  src <- NULL

  stopifnot(length(dt_list) > 0L, length(key) >= 1L, length(value_cols) >= 1L)

  # Ensure source names
  if (is.null(names(dt_list)) || any(!nzchar(names(dt_list)))) {
    names(dt_list) <- sprintf("src%02d", seq_along(dt_list))
  }
  src_names <- names(dt_list)

  # Keep only needed cols and optionally pre-aggregate
  keep <- c(key, value_cols)
  dt_list2 <- lapply(src_names, function(nm) {
    d <- dt_list[[nm]]
    if (!data.table::is.data.table(d)) data.table::setDT(d)

    miss_k <- setdiff(key, names(d))
    if (length(miss_k)) stop("Source '", nm, "' missing key(s): ", paste(miss_k, collapse = ", "))

    miss_v <- setdiff(value_cols, names(d))
    if (length(miss_v)) stop("Source '", nm, "' missing value col(s): ", paste(miss_v, collapse = ", "))

    d <- d[, ..keep]
    if (isTRUE(pre_aggregate)) {
      d <- d[, lapply(.SD, sum, na.rm = TRUE), by = key, .SDcols = value_cols]
    }
    d[, src := nm]
    d
  })

  long_all <- data.table::rbindlist(dt_list2, use.names = TRUE)

  if (length(value_cols) == 1L && !isTRUE(always_list)) {
    # Single metric: return one wide table
    wide <- data.table::dcast(
      long_all,
      formula   = stats::as.formula(paste(paste(key, collapse = " + "), "~ src")),
      value.var = value_cols[1L],
      fun.aggregate = sum,
      fill = fill
    )
    data.table::setkeyv(wide, key)
    return(wide[])
  }

  if (identical(strategy, "single_cast_split")) {
    # One cast for all metrics, then split
    wide_all <- data.table::dcast(
      long_all,
      formula   = stats::as.formula(paste(paste(key, collapse = " + "), "~ src")),
      value.var = value_cols,
      fun.aggregate = sum,
      fill = fill,
      sep = sep
    )
    data.table::setkeyv(wide_all, key)

    out <- stats::setNames(vector("list", length(value_cols)), value_cols)
    key_cols <- key

    for (v in value_cols) {
      # Columns for metric v: keys + those starting with "v<sep>"
      prefix <- paste0("^", v, sep)
      vcols  <- c(key_cols, grep(prefix, names(wide_all), value = TRUE))
      wv     <- wide_all[, ..vcols]

      # Rename "<metric>__<src>" → "<src>"
      data.table::setnames(
        wv,
        old = grep(prefix, names(wv), value = TRUE),
        new = sub(prefix, "", grep(prefix, names(wv), value = TRUE))
      )

      # Order columns as keys + sources (in dt_list order)
      ord <- c(key_cols, src_names)
      data.table::setcolorder(wv, ord[ord %in% names(wv)])
      out[[v]] <- wv[]
    }
    return(out)
  }

  # per_value_cast: lower peak RAM; one cast per metric
  out  <- stats::setNames(vector("list", length(value_cols)), value_cols)
  form <- stats::as.formula(paste(paste(key, collapse = " + "), "~ src"))
  for (v in value_cols) {
    wv <- data.table::dcast(long_all, formula = form, value.var = v,
                            fun.aggregate = sum, fill = fill)
    data.table::setkeyv(wv, key)
    data.table::setcolorder(wv, c(key, src_names[src_names %in% names(wv)]))
    out[[v]] <- wv[]
  }
  out
}

#' Read an .fst file into a data.table and convert factor columns to character
#'
#' @description
#' Loads an `.fst` file as a `data.table` and converts any **factor** columns
#' back to **character** for convenience/interoperability.
#'
#' @param fin Character scalar: path to the `.fst` file.
#'
#' @return A `data.table` with factor columns converted to character.
#'
#' @examples
#' \dontrun{
#' dt <- readFST("path/to/file.fst")
#' }
#'
#' @export
#' @import data.table
#' @importFrom fst read_fst
readFST <- function(fin) {
  dts <- fst::read_fst(fin, as.data.table = TRUE)
  fac_cols <- names(dts)[vapply(dts, is.factor, TRUE)]
  if (length(fac_cols)) {
    dts[, (fac_cols) := lapply(.SD, function(x) levels(x)[x]), .SDcols = fac_cols]
  }
  dts
}

#' Save a data table to .fst after compacting character columns to factors
#'
#' @description
#' Converts all **character** columns in `dts` to **factors** (using
#' \pkg{collapse}'s fast `qF()`), then writes the table to an `.fst` file.
#' **Note:** this function modifies `dts` **by reference** (in place).
#'
#' @param dts A `data.table` or `data.frame`. If a `data.frame` is supplied,
#'   it will be treated as a `data.table` for in-place column replacement.
#' @param fout Character scalar: output path for the `.fst` file.
#' @param compress.level Integer in `[0, 100]` (default `100`). Passed to
#'   `fst::write_fst()`; higher means smaller files but slower writes.
#'
#' @return Invisibly returns `NULL`. The result is written to `fout`.
#'
#' @details
#' Character → factor conversion shrinks file size and speeds up I/O when many
#' repeated strings are present. On read, use [`readFST()`] to restore factors
#' to character if desired.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' dt <- data.table(id = 1:5, grp = c("a","a","b","b","b"))
#' saveFST(dt, tempfile(fileext = ".fst"))
#' # dt$grp is now a factor (modified in place)
#' }
#'
#' @export
#' @import data.table
#' @importFrom collapse qF
#' @importFrom fst write_fst
saveFST <- function(dts, fout, compress.level = 100) {
  # identify character columns
  char_cols <- names(dts)[vapply(dts, is.character, TRUE)]
  if (length(char_cols)) {
    # convert characters to factors in place (passes by reference for data.table)
    data.table::setDT(dts)  # ensure data.table semantics (no copy)
    dts[, (char_cols) := lapply(.SD, collapse::qF), .SDcols = char_cols]
  }
  fst::write_fst(dts, fout, compress = compress.level)
  invisible(NULL)
}

#' Run FLASH2 to merge paired-end FASTQ reads for a single sample
#'
#' @description
#' Thin wrapper around the external **FLASH2** binary to merge paired-end reads.
#' You provide the sample name and input/output directories; the function builds
#' the R1/R2 file paths using configurable suffixes, ensures the output directory
#' exists, and invokes `flash2`. It returns the expected output file paths.
#'
#' @param sample Character scalar. Sample identifier used as the filename stem
#'   for the input FASTQs and as the output prefix (passed to `-o`).
#' @param indir Character scalar. Directory containing the input FASTQ files.
#' @param outdir Character scalar. Directory where FLASH2 outputs will be written.
#'   Created if it does not exist.
#' @param min.o Integer. Minimum required overlap length (`-m`).
#' @param max.o Integer. Maximum overlap length (`-M`).
#' @param threads Integer. Number of threads for FLASH2 (`-t`).
#' @param path.to.flash2 Character scalar. Path to the `flash2` binary
#'   (defaults to `"flash2"` on `PATH`).
#' @param R1.suffix Character scalar. Suffix appended to `sample` to form the
#'   R1 filename (default `"_R1_001.fastq.gz"`).
#' @param R2.suffix Character scalar. Suffix appended to `sample` to form the
#'   R2 filename (default `"_R2_001.fastq.gz"`).
#'
#' @return A named character vector with the main FLASH2 outputs (paths):
#' \describe{
#'   \item{`extended_fastq`}{`<outdir>/<sample>.extendedFrags.fastq.gz`}
#'   \item{`not_combined_1`}{`<outdir>/<sample>.notCombined_1.fastq.gz`}
#'   \item{`not_combined_2`}{`<outdir>/<sample>.notCombined_2.fastq.gz`}
#'   \item{`hist`}{`<outdir>/<sample>.hist`}
#'   \item{`histogram`}{`<outdir>/<sample>.histogram`}
#'   \item{`log`}{`<outdir>/<sample>.log`}
#' }
#' (Exact filenames follow FLASH2 conventions; gzip suffix is produced by
#' `--compress-prog=pigz --suffix=gz`.)
#'
#' @details
#' This wrapper **does not change the working directory**; it passes `-o <sample>`
#' and relies on FLASH2 writing outputs into `outdir` via the function’s
#' current R session cwd. To keep everything in `outdir`, we run `flash2` with
#' `stdout`/`stderr` inherited and compute output paths under `outdir`.
#'
#' The function performs basic checks:
#' - Ensures `outdir` exists (creates it if needed).
#' - Verifies that input FASTQ files exist.
#' - Verifies that `flash2` is found on `PATH` (unless you pass an absolute path).
#'
#' If `system2()` returns a non-zero status, an error is thrown.
#'
#' @section External dependency:
#' **FLASH2**: \url{https://github.com/dstreett/FLASH2}
#'
#' @examples
#' \dontrun{
#' runFlash(
#'   sample         = "mysample",
#'   indir          = "/data/fastq",
#'   outdir         = "/data/flash_out",
#'   min.o          = 15,
#'   max.o          = 250,
#'   threads        = 16,
#'   path.to.flash2 = "/usr/local/bin/flash2"
#' )
#' }
#'
#' @export
runFlash <- function(sample,
                     indir,
                     outdir,
                     min.o   = 20,
                     max.o   = 300,
                     threads = 36,
                     path.to.flash2 = "flash2",
                     R1.suffix = "_R1_001.fastq.gz",
                     R2.suffix = "_R2_001.fastq.gz"
                     ) {
  #   Basic checks
  if (!nzchar(sample)) stop("`sample` must be a non-empty string.")
  if (!dir.exists(indir)) stop("Input directory does not exist: ", indir)
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

  # Verify flash2 is available
  if (identical(Sys.which(path.to.flash2), "")) {
    stop("`flash2` binary not found: ", path.to.flash2,
         ". Provide a full path or ensure it is on PATH.")
  }

  message("Running FLASH2 for sample: ", sample)
  message("Output directory: ", outdir)

  # Input FASTQ paths
  R1.in <- file.path(indir, paste0(sample, R1.suffix))
  R2.in <- file.path(indir, paste0(sample, R2.suffix))
  if (!file.exists(R1.in)) stop("R1 FASTQ not found: ", R1.in)
  if (!file.exists(R2.in)) stop("R2 FASTQ not found: ", R2.in)

  withr::with_dir(outdir, {
  args <- c(
    "-m", as.integer(min.o),
    "-M", as.integer(max.o),
    "-t", as.integer(threads),
    "--compress-prog=pigz",
    "--suffix=gz",
    "-o", sample,
    R1.in, R2.in  # <- these can be absolute or relative
  )
  status <- system2(path.to.flash2, args = args, stdout = "", stderr = "")
  if (!identical(status, 0L)) stop("FLASH2 exited with status: ", status)
})
 
  # Construct expected output paths (per FLASH2 naming)
  outputs <- c(
    extended_fastq = file.path(outdir, paste0(sample, ".extendedFrags.fastq.gz")),
    not_combined_1 = file.path(outdir, paste0(sample, ".notCombined_1.fastq.gz")),
    not_combined_2 = file.path(outdir, paste0(sample, ".notCombined_2.fastq.gz")),
    hist           = file.path(outdir, paste0(sample, ".hist")),
    histogram      = file.path(outdir, paste0(sample, ".histogram")),
    log            = file.path(outdir, paste0(sample, ".log"))
  )

  invisible(outputs)
}

#' Expand starcode clusters into (observed -> centroid) pairs
#'
#' @import data.table
#' @description
#' Run the external **starcode** binary to cluster barcodes by Levenshtein
#' distance and return a two-column mapping: each **observed** barcode and its
#' assigned **centroid**. This wrapper:
#'
#' - Writes starcode input as either `sequence` (one per line) or
#'   `sequence <TAB> count` if a count column is provided.
#' - Calls starcode with a user-chosen algorithm and distance cutoff.
#' - Uses `--print-clusters` so the starcode output includes the third column
#'   (comma-separated **members**) and parses it **fast** using
#'   `stringfish::sf_split()`.
#' - Builds a preallocated pair table of **observed** → **centroid**.
#'
#' @param dt A `data.table::data.table` containing at least the barcode column.
#' @param barcode_col Character scalar. Name of the column in `dt` holding
#'   observed barcodes.
#' @param count_col Character scalar or `NULL`. If supplied and present in `dt`,
#'   starcode will be fed `(sequence, count)` lines (duplicate sequences are
#'   pre-aggregated by sum of counts). If `NULL`, sequences are written one per
#'   line and starcode counts duplicates internally.
#' @param distance Integer. Levenshtein distance cutoff (`-d`).
#' @param algorithm One of `"mp"` (message passing), `"spheres"` (greedy), or
#'   `"cc"` (connected components). Passed to starcode (`-s` / `-c` flags).
#' @param dominance Numeric or `NULL`. Cluster ratio `-r` for **message passing**
#'   only (ignored by other algorithms). Higher means stricter dominance.
#' @param threads Integer. Thread count for starcode (`-t`) **and** for
#'   `stringfish::sf_split()` when parsing the members column.
#' @param starcode Character scalar. Path to the **starcode** binary.
#' @param keep_tmp Logical. If `FALSE` (default) delete the temporary input and
#'   output files after parsing.
#' @param verbose Logical. Emit the starcode command being run.
#'
#' @return A `data.table::data.table` with columns:
#'   - `observed`: each member sequence (including the centroid itself),
#'   - `centroid`: the cluster centroid for that member.
#'
#' @details
#' This function requires the **starcode** binary to be available on the system
#' `PATH` (or you must provide its absolute path via `starcode`). It calls
#' starcode with `--print-clusters` to ensure the third output column is present.
#'
#' The starcode output is read using `data.table::fread()`. If the output
#' contains only two columns (centroid and cluster size), the function will still
#' work but will return only centroid self-pairs (i.e., clusters appear as
#' singletons). Normally you should see three columns when `--print-clusters`
#' is used.
#'
#' @section External dependency:
#' - **starcode**: <https://github.com/gui11aume/starcode>
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' x <- data.table(bc = c("AAAAAAAA", "AAAAAAAT", "TTTTTTTT"), n = c(1000, 5, 50))
#' pairs <- starcode_pairmap(
#'   dt          = x,
#'   barcode_col = "bc",
#'   count_col   = "n",
#'   distance    = 1,
#'   algorithm   = "mp",
#'   dominance   = 5,
#'   threads     = parallel::detectCores()
#' )
#' head(pairs)
#' }
#'
#' @seealso
#' - starcode command-line options: `-d`, `-t`, `-s`, `-c`, `-r`, `--print-clusters`
#' - `stringfish::sf_split()` for fast, parallel splitting of members
#' - `data.table::fread()` and `data.table::fwrite()` for fast I/O
#'
#' @export
starcode_pairmap <- function(
  dt,
  barcode_col,
  count_col  = NULL,
  distance   = 1L,
  algorithm  = c("mp", "spheres", "cc"),
  dominance  = NULL,   # only for "mp" (-r)
  threads    = max(1L, parallel::detectCores(TRUE) - 1L),
  starcode   = "starcode",
  keep_tmp   = FALSE,
  verbose    = TRUE
) {
  stopifnot(data.table::is.data.table(dt), barcode_col %in% names(dt))
  algorithm <- match.arg(algorithm)

  # ---- prepare input for starcode ----
  fin  <- tempfile(fileext = ".starcode.in.txt")
  fout <- tempfile(fileext = ".starcode.out.txt")

  if (!is.null(count_col) && count_col %in% names(dt)) {
    x <- dt[, .(count = sum(get(count_col), na.rm = TRUE)), by = get(barcode_col)]
    data.table::setnames(x, "get", barcode_col)
    data.table::fwrite(x[, .(seq = get(barcode_col), count)], fin,
           sep = "\t", col.names = FALSE, quote = FALSE)
  } else {
    data.table::fwrite(dt[, .(seq = get(barcode_col))], fin,
           sep = "\n", col.names = FALSE, quote = FALSE)
  }

  # ---- build & run starcode command (members included by default) ----
  args <- c("-i", shQuote(fin), "-o", shQuote(fout),
            "-d", as.integer(distance), "-t", as.integer(threads), '--print-clusters')
  if (algorithm == "spheres") args <- c(args, "-s")
  if (algorithm == "cc")      args <- c(args, "-c")
  if (algorithm == "mp" && !is.null(dominance)) args <- c(args, "-r", as.numeric(dominance))
  if (verbose) message(sprintf("Running: %s %s", starcode, paste(args, collapse = " ")))
  system2(starcode, args = args)

  # ---- parse output (2 or 3 columns) ----
 raw <- fread(fout, sep = "\t", header = FALSE, fill = TRUE, quote = "", showProgress = FALSE)
  if (ncol(raw) == 2L) {
     data.table::setnames(raw, c("centroid", "cluster_size"))
    raw[, members_csv := NA_character_]
  } else {
    # keep first 3 columns if anything extra sneaks in
    raw <- raw[, .(V1, V2, V3)]
    data.table::setnames(raw, c("centroid", "cluster_size", "members_csv"))
  }

  # 2) Identify which rows have members and split them in parallel
  has_members <- !is.na(raw$members_csv) & nzchar(raw$members_csv)
  # Parallel, fixed delimiter split; returns a list
  mem_list <- vector("list", length(raw$members_csv))
  if (any(has_members)) {
    mem_list[has_members] <- stringfish::sf_split(
      raw$members_csv[has_members],
      ",", fixed = TRUE, nthreads = threads
    )
  }

  # 3) Pre-compute sizes and pre-allocate output vectors
  #    Each cluster contributes its centroid + all members (if any).
  mem_lens <- integer(nrow(raw))
  mem_lens[has_members] <- vapply(mem_list[has_members], length, integer(1L))
  total_rows <- sum(1L + mem_lens)  # 1 for centroid + #members

  observed <- character(total_rows)
  centroid <- character(total_rows)

  # 4) Fill in a single pass
  #    a) put all centroids at the front
  k <- nrow(raw)
  observed[1:k] <- raw$centroid
  centroid[1:k] <- raw$centroid

  #    b) flatten all members and repeat their centroids appropriately
  if (any(mem_lens > 0L)) {
    # Flatten members (only those rows with members)
    flat_members <- unlist(mem_list[mem_lens > 0L], use.names = FALSE)
    observed[(k + 1L):(k + length(flat_members))] <- flat_members

    # Repeat corresponding centroids for each member group
    rep_centroids <- rep.int(raw$centroid[mem_lens > 0L], times = mem_lens[mem_lens > 0L])
    centroid[(k + 1L):(k + length(flat_members))] <- rep_centroids
  }

  mapping <- data.table::data.table(observed = observed, centroid = centroid)


  if (!keep_tmp) { unlink(fin); unlink(fout) }
  mapping[]
}

#' Sum barcode counts across multiple tables
#'
#' @import data.table
#' @param ...  Two or more data.frames/data.tables, or a single list of them.
#' @param barcode_col  Name of the barcode column in each input (default "barcode").
#' @param count_col    Name of the count column in each input (default "count").
#' @param drop_na_barcode  Drop rows with NA barcode before summing (default TRUE).
#' @param na_count_zero    Treat NA counts as zero before summing (default TRUE).
#' @param sort             If TRUE, sort result by descending count (default FALSE).
#' @return data.table with columns: barcode, count
#' @examples
#' \dontrun{
#' dt1 <- data.table(barcode=c("A","A","B"), count=c(1L,2L,3L))
#' dt2 <- data.table(barcode=c("B","C"),     count=c(5L,1L))
#' sum_barcode_counts(dt1, dt2)
#' #    barcode count
#' # 1:       A     3
#' # 2:       B     8
#' # 3:       C     1
#' }
#' @export
sum_barcode_counts <- function(...,
                               barcode_col = "barcode",
                               count_col   = "count",
                               drop_na_barcode = TRUE,
                               na_count_zero   = TRUE,
                               sort = FALSE) {
  # Accept list or dots
  args <- list(...)
  if (length(args) == 1L && is.list(args[[1L]]) && !is.data.frame(args[[1L]])) {
    dt_list <- args[[1L]]
  } else {
    dt_list <- args
  }
  if (length(dt_list) < 2L) stop("Provide two or more tables (or a list of them).")

  # helper: zero of same type
  zero_like <- function(x) {
    if (inherits(x, "integer64")) bit64::as.integer64(0)
    else if (is.integer(x)) 0L
    else 0
  }

  parts <- lapply(dt_list, function(d) {
    d <- as.data.table(d)
    if (!all(c(barcode_col, count_col) %in% names(d))) {
      stop("Input is missing required columns: ", barcode_col, " and/or ", count_col)
    }
    out <- d[, .(barcode = .subset2(.SD, barcode_col),
                 count   = .subset2(.SD, count_col)),
             .SDcols = c(barcode_col, count_col)]

    if (drop_na_barcode) out <- out[!is.na(barcode)]
    if (na_count_zero && anyNA(out$count)) out[is.na(count), count := zero_like(out$count)]
    out
  })

  all <- rbindlist(parts, use.names = TRUE, fill = FALSE)

  res <- all[, .(count = sum(count, na.rm = na_count_zero)), by = barcode]
  if (sort) setorder(res, -count)
  res[]
}

#' Tally reads and unique UMIs by one or two barcode columns (fast, collapse-based)
#'
#' @description
#' A single, flexible helper that replicates the behavior of your
#' `tallyReads.*` functions using **collapse**. It:
#' - counts total **reads** per barcode key (one or two columns), and
#' - counts **unique UMIs** per barcode key (via a nested `fcount`),
#' then left-joins the UMI tallies onto the read tallies.
#'
#' @param dt A `data.frame` or `data.table` with at least the barcode and UMI columns.
#' @param barcode_cols Character vector of length **1 or 2** naming the barcode key
#'   columns to collapse on (e.g., `c("barcode", "barcode2")` or `"barcode2"`).
#' @param umi_col Character scalar naming the UMI column (default `"UMI"`).  
#'   Set to `NULL` to skip UMI tallying and return only read counts.
#' @param read_name Output column name for read counts (default `"reads"`).
#' @param umi_name Output column name for UMI counts (default `"UMIs"`).
#' @param drop_na_keys Logical (default `FALSE`). If `TRUE`, rows with `NA` in any
#'   of `barcode_cols` are dropped before tallying.
#' @param drop_na_umi Logical (default `TRUE`). If `TRUE`, `NA` values in `umi_col`
#'   are excluded from the **unique UMI** tally.
#'
#' @return A `data.table` with one row per barcode key (one or two columns),
#'   and columns `{read_name}` and (if requested) `{umi_name}`.
#'
#' @details
#' **Reads** are computed as `collapse::fcount(dt, barcode_cols, name = read_name)`.  
#' **UMIs** are computed as the number of distinct `(barcode key + UMI)` rows:
#' `fcount(fcount(dt, barcode_cols, umi_col), barcode_cols, name = umi_name)`.
#' The UMI tallies are left-joined onto the read tallies.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' library(collapse)
#'
#' # One barcode
#' dt1 <- data.table(barcode2 = c("B","B","C","C","C"),
#'                   UMI      = c("u1","u1","u2","u3", NA))
#' tally_reads(dt1, barcode_cols = "barcode2")
#'
#' # Two barcodes
#' dt2 <- data.table(barcode = c("A","A","B","B","B"),
#'                   barcode2 = c("X","X","Y","Y","Y"),
#'                   UMI      = c("u1","u2","u1","u1","u2"))
#' tally_reads(dt2, barcode_cols = c("barcode","barcode2"))
#'
#' # Custom column names, keep NA UMIs in the distinct count
#' tally_reads(dt1, barcode_cols = "barcode2",
#'            read_name = "n_reads", umi_name = "n_umis",
#'            drop_na_umi = FALSE)
#' }
#'
#' @export
#' @importFrom collapse fcount join
tally_reads <- function(dt, barcode_cols, umi_col = "UMI",
                                      read_name = "reads", umi_name = "UMIs") {
  # reads
  r <- do.call(collapse::fcount, c(list(dt), as.list(barcode_cols), list(name = read_name)))
  # distinct (key,UMI) then count per key
  p <- do.call(collapse::fcount, c(list(dt), as.list(c(barcode_cols, umi_col))))
  u <- do.call(collapse::fcount, c(list(p),  as.list(barcode_cols), list(name = umi_name)))
  # fast path: identical key orders → no join
  if (nrow(r) == nrow(u) && all(vapply(seq_along(barcode_cols), function(i) identical(r[[barcode_cols[i]]], u[[barcode_cols[i]]]), TRUE))) {
    r[[umi_name]] <- u[[umi_name]]
    r
  } else {
    collapse::join(r, u, how = "left", on = barcode_cols)
  }
}