# ============================================================
#  DADA2 Pipeline — 16S / 12S Amplicon Analysis
# ============================================================

# ── Fix R library path (works for any user / machine) ────────
tryCatch({
  # 1. Add R_LIBS_USER if set (handles non-sudo installs)
  r_libs_user <- Sys.getenv("R_LIBS_USER", unset="")
  if (nchar(r_libs_user) > 0 && dir.exists(r_libs_user))
    .libPaths(unique(c(r_libs_user, .libPaths())))

  # 2. Scan ~/R/ for any versioned library directories
  home_dir <- Sys.getenv("HOME", unset=path.expand("~"))
  r_root   <- file.path(home_dir, "R")
  if (dir.exists(r_root)) {
    all_ver_dirs <- list.dirs(r_root, recursive=TRUE, full.names=TRUE)
    all_ver_dirs <- all_ver_dirs[grepl("/\\d+\\.\\d+$", all_ver_dirs)]
    if (length(all_ver_dirs) > 0)
      .libPaths(unique(c(all_ver_dirs, .libPaths())))
  }

  # 3. Also add ~/R/library as a fallback (simple user lib)
  simple_lib <- file.path(home_dir, "R", "library")
  if (dir.exists(simple_lib))
    .libPaths(unique(c(simple_lib, .libPaths())))

}, error=function(e) NULL)

cat("=== R Library Paths ===\n")
cat(paste(.libPaths(), collapse = "\n"), "\n\n")

suppressPackageStartupMessages({
  library(optparse)
  library(dada2)
  library(jsonlite)
})

# ── shared taxonomy helpers ────────────────────────────────────
# Rank-depth detection, version-matched species file, duplicate-Species merge
# and the SILVA 144 "--other" genus normalization live in tax_helpers.R, so a
# fix lands in this pipeline and in pacbio_pipeline.R at the same time instead
# of in whichever one happened to be open at the time.
.tax_helper_path <- local({
  a  <- commandArgs(trailingOnly = FALSE)
  fa <- a[grepl("^--file=", a)]
  sd <- if (length(fa) > 0) dirname(normalizePath(sub("^--file=", "", fa[1]), mustWork = FALSE)) else getwd()
  file.path(sd, "tax_helpers.R")
})
if (file.exists(.tax_helper_path)) source(.tax_helper_path)
has_tax_helpers <- exists("tax_add_species", mode = "function")
if (!has_tax_helpers)
  cat("[warn] tax_helpers.R not found - SILVA 144 '--other' genus names will lose their species calls\n")

# ── shared taxonomy-bar spec ───────────────────────────────────
# Label, order, stack direction and colours for taxonomy bars, kept identical
# to viz_pipeline.R's PDFs and to the interactive chart in the browser.
.plot_helper_path <- local({
  a  <- commandArgs(trailingOnly = FALSE)
  fa <- a[grepl("^--file=", a)]
  sd <- if (length(fa) > 0) dirname(normalizePath(sub("^--file=", "", fa[1]), mustWork = FALSE)) else getwd()
  file.path(sd, "plot_helpers.R")
})
if (file.exists(.plot_helper_path)) source(.plot_helper_path)
has_plot_helpers <- exists("tax_clean_labels", mode = "function")
if (!exists("perms_exact", mode = "function")) perms_exact <- function(...) 999
if (!exists("adonis_p", mode = "function")) adonis_p <- function(pm) pm

.qc_helper_path <- file.path(dirname(.plot_helper_path), "qc_helpers.R")
if (file.exists(.qc_helper_path)) source(.qc_helper_path)
has_qc_helpers <- exists("qc_recommend_trunclen", mode = "function")

# ── Load optional visualization packages ───────────────────────
# NOTE: moved up here (was previously declared much later, around the
# "Generating plots" step) because earlier code — the error-model PDF plots
# right after learnErrors() — also references has_ggplot2, but ran BEFORE
# this used to be defined, causing a silent "object 'has_ggplot2' not found"
# error (caught by tryCatch, so it just skipped the plots with no real
# warning). Defining it here makes it available to every section that needs
# it, in the correct order.
has_ggplot2  <- requireNamespace("ggplot2",  quietly=TRUE)
has_reshape2 <- requireNamespace("reshape2", quietly=TRUE)
has_vegan    <- requireNamespace("vegan",    quietly=TRUE)
has_ape      <- requireNamespace("ape",      quietly=TRUE)
has_pheatmap <- requireNamespace("pheatmap", quietly=TRUE)
has_scales   <- requireNamespace("scales",   quietly=TRUE)
if (has_ggplot2)  suppressPackageStartupMessages(library(ggplot2))
if (has_reshape2) suppressPackageStartupMessages(library(reshape2))
if (has_vegan)    suppressPackageStartupMessages(library(vegan))
if (has_ape)      suppressPackageStartupMessages(library(ape))
if (has_pheatmap) suppressPackageStartupMessages(library(pheatmap))

# ── Arguments ────────────────────────────────────────────────
option_list <- list(
  make_option("--input",         type="character"),
  make_option("--output",        type="character"),
  make_option("--marker",        type="character", default="16S"),
  make_option("--truncLen_F",    type="integer",   default=240),
  make_option("--truncLen_R",    type="integer",   default=200),
  # the form showed what each sample keeps at this truncLen and the user started with it: report, do not stop
  make_option("--trunclen_checked", type="logical", default=FALSE),
  make_option("--maxEE_F",       type="double",    default=2),
  make_option("--maxEE_R",       type="double",    default=2),
  make_option("--trimLeft_F",    type="integer",   default=0),
  make_option("--trimLeft_R",    type="integer",   default=0),
  make_option("--nbases",        type="integer",   default=100000000),
  make_option("--pool",          type="character", default="FALSE"),
  make_option("--chimeraMethod", type="character", default="consensus"),
  make_option("--taxDatabase",   type="character", default="SILVA_138"),
  make_option("--dbPath",        type="character", default=""),
  make_option("--minBoot",       type="integer",   default=50),
  # BLAST naming for fish eDNA (12S / CytB): blast_taxonomy.py against the
  # MIDORI2 + MitoFish reference (download_databases.sh --fishmito)
  make_option("--tax_method",    type="character", default="dada2"),   # dada2 | blast | both
  make_option("--blast_db",      type="character", default=""),
  make_option("--blast_limit",   type="character", default="fish"),    # fish | vertebrates | all
  make_option("--blast_ncbi",    type="character", default="TRUE"),
  make_option("--blast_id",      type="character", default="98.5,95,90,85,80"),
  make_option("--python",        type="character", default="python3"),
  make_option("--topN",          type="integer",   default=30),
  make_option("--metadata",      type="character", default=""),
  make_option("--tax4fun",       type="logical",   default=FALSE,
              help="Run Tax4Fun2 functional prediction (16S only)"),
  make_option("--tax4fun_ref",   type="character", default="",
              help="Path to Tax4Fun2_ReferenceData_v2 directory"),
  make_option("--nema_db",       type="character", default="",
              help="Path to 18S-NemaBase FASTA for nematode 18S mode"),
  make_option("--db_paths_json", type="character", default="",
              help="Path to db_paths.json for auto-detecting databases"),
  make_option("--primer_f",          type="character", default="",
              help="Forward primer sequence for cutadapt trimming (blank = skip)"),
  make_option("--primer_r",          type="character", default="",
              help="Reverse primer sequence for cutadapt trimming (blank = skip)"),
  make_option("--error_rate",        type="double",    default=0.1,
              help="cutadapt -e: fraction of mismatches allowed (default 0.1)"),
  make_option("--min_overlap",       type="integer",   default=3,
              help="cutadapt -O: minimum overlap bases (default 3)"),
  make_option("--discard_untrimmed", type="logical",   default=FALSE,
              help="Discard reads where primer was not found"),
  make_option("--single_end",        type="logical",   default=FALSE,
              help="Single-end mode: ONT R10.4+ reads (no R2, no merge step)"),
  make_option("--ont_minLen",        type="integer",   default=0,
              help="ONT mode: minimum read length to keep after filtering (bp)"),
  make_option("--ont_maxLen",        type="integer",   default=0,
              help="ONT mode: maximum read length to keep after filtering (bp)"),
  make_option("--threads",           type="integer",   default=4,
              help="Number of CPU threads for DADA2 steps (default 4; TRUE=all cores)"),
  # ── Read orientation (paired-end only) ──────────────────────
  make_option("--reorient",          type="character", default="auto",
              help="Fix mixed R1/R2 orientation before trimming: auto|TRUE|FALSE (default auto)"),
  make_option("--reorient_ambiguous", type="character", default="keep",
              help="Pairs matching neither primer: keep|drop (default keep)"),
  make_option("--reorient_min_pct",  type="double",    default=5,
              help="In auto mode, reorient only if at least this %% of pairs are flipped"),
  # ── Off-target (host / non-target Kingdom) handling ─────────
  make_option("--offtarget_warn_pct", type="double",   default=20,
              help="Warn when this %% or more of reads are non-target (Eukaryota/Mitochondria/Chloroplast)"),
  make_option("--filter_offtarget",  type="logical",   default=FALSE,
              help="Remove non-target ASVs (Eukaryota/Mitochondria/Chloroplast) before analysis"),
  # ── Negative-control decontamination ────────────────────────
  make_option("--decontam",          type="character", default="none",
              help="Reagent-contaminant removal: none|prevalence|frequency|combined"),
  make_option("--decontam_threshold", type="double",   default=0.1,
              help="decontam score threshold (default 0.1; 0.5 = more aggressive)"),
  make_option("--control_samples",   type="character", default="",
              help="Comma-separated sample IDs that are negative/blank controls")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ── Thread count ──────────────────────────────────────────────
THREADS <- if (!is.null(opt$threads) && opt$threads > 0) opt$threads else 4

# ── Single-end flag (ONT mode) ────────────────────────────────
is_single <- isTRUE(opt$single_end)

cat("=== DADA2 Pipeline Starting ===\n")
cat("Marker   :", opt$marker, "\n")
cat("Database :", opt$taxDatabase, "\n")
cat("Mode     :", if (is_single) "single-end (ONT)" else "paired-end (Illumina)", "(initial — may be overridden by manifest)\n\n")

dir.create(opt$output, showWarnings=FALSE, recursive=TRUE)

# Helper: write progress for the frontend to read
prog <- function(pct, label) {
  cat(sprintf("PROGRESS:%d|%s\n", pct, label))
  flush.console()
}

prog(2, "Pipeline initialized — loading libraries")

# ── Step 1: Find FASTQ files ─────────────────────────────────
findFASTQ <- function(dir, pats) {
  for (p in pats) {
    f <- sort(list.files(dir, pattern=p, full.names=TRUE))
    if (length(f) > 0) return(f)
  }
  return(character(0))
}

# Helper: strip the read-direction token from a FASTQ filename.
#
# The token that says "this is read 1 / read 2" only ever sits at the END of a
# FASTQ name, immediately before the extension:
#     Sample_R1.fastq.gz   Sample_R1_001.fastq.gz   Sample_1.fq.gz
# Matching "_R1" ANYWHERE in the name instead — which is what this pipeline
# used to do — silently renames any sample that is itself called R1 or R2:
# "Bacteria_R1_1.fq.gz" collapsed to "Bacteria", so two different samples could
# end up sharing one name, or one sample's forward reads could be paired with
# another sample's reverse reads. Anchor the token, and only fall back to the
# old loose rule for names where nothing matched at the end (e.g. Trim Galore's
# Sample_R1_val_1.fq.gz).
strip_read_token <- function(x) {
  y <- sub("_R?[12](_[0-9]{3})?\\.f(q|astq)(\\.gz)?$", "", x, ignore.case=TRUE)
  loose <- y == x
  if (any(loose))
    y[loose] <- sub("_R1.*|_R2.*|_1\\.(fq|fastq).*|_2\\.(fq|fastq).*", "",
                    x[loose], ignore.case=TRUE)
  sub("\\.f(q|astq)(\\.gz)?$", "", y)
}

manifest_file <- file.path(opt$input, "sample_manifest.json")
use_manifest  <- file.exists(manifest_file)

if (use_manifest) {
  # ── Manual sample↔file assignment (from frontend pairing UI) ─────────────
  # manifest.json: [{ "sample": "AC", "file1": "AC_1.fastq.gz", "file2": "AC_2.fastq.gz" }, ...]
  # file2 == "" (or absent) for that row → treated as single-end for that row.
  # Overrides --single_end / filename auto-detection entirely.
  cat("── Using manual sample/file manifest (sample_manifest.json) ──\n")
  manifest <- fromJSON(manifest_file, simplifyDataFrame = TRUE)
  if (!is.data.frame(manifest)) manifest <- as.data.frame(manifest, stringsAsFactors = FALSE)
  if (nrow(manifest) == 0) stop("sample_manifest.json is empty")

  sample_names <- as.character(manifest$sample)
  # Sanitize: sample names become filenames (e.g. <sample>_F_filt.fastq.gz),
  # so strip anything that could be interpreted as a path separator.
  sample_names_raw <- sample_names
  sample_names <- gsub("[\\\\/]+", "_", trimws(sample_names))
  changed <- sample_names_raw != sample_names
  if (any(changed))
    cat("  [WARN] sanitized sample name(s) with path separators: ",
        paste(sample_names_raw[changed], "->", sample_names[changed], collapse=", "), "\n")
  file1        <- as.character(manifest$file1)
  file2        <- if ("file2" %in% colnames(manifest)) as.character(manifest$file2) else rep("", length(file1))
  file2[is.na(file2)] <- ""

  dup_names <- unique(sample_names[duplicated(sample_names)])
  if (length(dup_names) > 0)
    stop("Duplicate sample names in manifest: ", paste(dup_names, collapse=", "))

  fnFs <- file.path(opt$input, file1)
  missing_f <- !file.exists(fnFs)
  if (any(missing_f))
    stop("Manifest file1 not found: ", paste(file1[missing_f], collapse=", "))

  has_pairs <- any(file2 != "")
  if (has_pairs) {
    if (!all(file2 != ""))
      stop("Manifest has a mix of paired and unpaired samples — either give every ",
           "sample a file2, or none. Samples missing file2: ",
           paste(sample_names[file2 == ""], collapse=", "))
    fnRs <- file.path(opt$input, file2)
    missing_r <- !file.exists(fnRs)
    if (any(missing_r))
      stop("Manifest file2 not found: ", paste(file2[missing_r], collapse=", "))
    is_single <- FALSE
    cat(sprintf("  %d sample(s), paired-end merge (manual manifest)\n\n", length(sample_names)))
  } else {
    fnRs <- character(0)
    is_single <- TRUE
    cat(sprintf("  %d sample(s), single-end / long-read (manual manifest)\n\n", length(sample_names)))
  }
} else if (is_single) {
  # ── Single-end (ONT): accept any .fastq / .fastq.gz file ───
  fnFs <- sort(list.files(opt$input,
    pattern="\\.f(q|astq)(\\.gz)?$", full.names=TRUE))
  if (length(fnFs) == 0) stop("No FASTQ files found in: ", opt$input)
  fnRs <- character(0)
  # Extract sample names — handles ONT Guppy/Dorado barcode naming:
  #   FBE77026_pass_barcode08_877a528d_...fastq.gz → barcode08
  #   barcode08.fastq.gz                           → barcode08
  raw_names <- sub("\\.fastq\\.gz$|\\.fastq$|\\.fq\\.gz$|\\.fq$", "",
                   basename(fnFs))
  sample_names <- gsub(".*_pass_(barcode\\d+)_.*", "\\1", raw_names)
  # Fallback: strip trailing _digits if still long
  still_long <- !grepl("^barcode", sample_names)
  sample_names[still_long] <- sub("_[0-9]+$", "", raw_names[still_long])
  cat("Found (single-end):", length(fnFs), "files\n")
  cat("Sample names:", paste(sample_names, collapse=", "), "\n\n")

  # ── Guard: duplicate sample names usually mean this is actually
  #    paired-end data (R1/R2 pairs) mistakenly run in ONT/single-end mode ──
  dup_names <- unique(sample_names[duplicated(sample_names)])
  if (length(dup_names) > 0) {
    cat("ERROR: Duplicate sample names after parsing:", paste(dup_names, collapse=", "), "\n")
    cat("This usually means the uploaded files are PAIRED-END (R1/R2 pairs,\n")
    cat("e.g. SampleA_1.fastq.gz + SampleA_2.fastq.gz) but the job was run in\n")
    cat("ONT / single-end mode, which strips the trailing _1/_2 as if it were\n")
    cat("noise and collapses both mates into one sample name.\n\n")
    cat("Fix: use the manual sample/file pairing option on the upload screen\n")
    cat("to assign File 1 + File 2 per sample and merge as paired-end, or\n")
    cat("create a new job WITHOUT the ONT/single-end option for this data.\n")
    stop("Duplicate sample names in single-end mode — see message above.")
  }
} else {
  # ── Paired-end (Illumina): require R1/R2 ───────────────────
  # Anchored forms first (token at the end of the name), loose form last so
  # odd layouts such as Sample_R1_val_1.fq.gz still resolve.
  patterns <- list(
    R1 = c("_R1(_[0-9]{3})?\\.f(q|astq)(\\.gz)?$", "_1\\.f(q|astq)(\\.gz)?$", "_R1.*\\.f(q|astq)(\\.gz)?$"),
    R2 = c("_R2(_[0-9]{3})?\\.f(q|astq)(\\.gz)?$", "_2\\.f(q|astq)(\\.gz)?$", "_R2.*\\.f(q|astq)(\\.gz)?$")
  )
  fnFs <- findFASTQ(opt$input, patterns$R1)
  fnRs <- findFASTQ(opt$input, patterns$R2)
  if (length(fnFs) == 0) stop("No FASTQ files found in: ", opt$input)
  cat("Found R1:", length(fnFs), "files\n")
  cat("Found R2:", length(fnRs), "files\n\n")
  sample_names <- strip_read_token(basename(fnFs))

  # ── Guards: a mis-detected pairing must never reach the pipeline ──
  # Everything downstream assumes fnFs[i] and fnRs[i] are the two mates of ONE
  # library. When that assumption breaks the run does not fail loudly — it
  # produces a plausible-looking ASV table built from mismatched reads.
  if (length(fnRs) != length(fnFs))
    stop("Found ", length(fnFs), " R1 file(s) but ", length(fnRs), " R2 file(s). ",
         "Every sample needs exactly one of each. Use the manual sample/file ",
         "pairing option on the upload screen to assign them yourself.")
  sample_names_r <- strip_read_token(basename(fnRs))
  if (!identical(sample_names, sample_names_r)) {
    # Retry with the old loose rule before giving up: some trimmers put the
    # token in the middle AND at the end (Trim Galore writes
    # Sample_R1_val_1.fq.gz / Sample_R2_val_2.fq.gz), where only stripping from
    # the first "_R1"/"_R2" makes the two sides agree.
    loose <- function(x) sub("_R1.*|_R2.*|_1\\.(fq|fastq).*|_2\\.(fq|fastq).*", "",
                             x, ignore.case=TRUE)
    lf <- loose(basename(fnFs)); lr <- loose(basename(fnRs))
    if (identical(lf, lr) && !any(duplicated(lf))) {
      cat("  [pairing] anchored token names disagreed between R1 and R2; using the\n")
      cat("            loose rule instead (looks like trimmer output).\n")
      sample_names   <- lf
      sample_names_r <- lr
    }
  }
  if (!identical(sample_names, sample_names_r)) {
    mism <- which(sample_names != sample_names_r)
    stop("R1 and R2 files do not line up. R1 file '", basename(fnFs[mism[1]]),
         "' resolves to sample '", sample_names[mism[1]], "' but the R2 file in the ",
         "same position ('", basename(fnRs[mism[1]]), "') resolves to '",
         sample_names_r[mism[1]], "'. Use the manual sample/file pairing option ",
         "on the upload screen.")
  }
  dup_names <- unique(sample_names[duplicated(sample_names)])
  if (length(dup_names) > 0)
    stop("Duplicate sample name(s) after parsing filenames: ",
         paste(dup_names, collapse=", "),
         ". Two different samples would be merged into one. Rename the files so ",
         "the read-direction token (_R1/_R2 or _1/_2) only appears at the end, ",
         "or use the manual sample/file pairing option.")
}
cat("Mode (resolved):", if (is_single) "single-end" else "paired-end", "\n\n")
prog(8, sprintf("Found %d sample(s) — ready to process", length(fnFs)))

# ── Helper: locate this script's directory (used by several steps) ──
SCRIPT_DIR <- local({
  args     <- commandArgs(trailingOnly=FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]),
                                                  mustWork=FALSE))
  else getwd()
})

# ── Step 1a (optional): Read orientation repair ───────────────
# Some libraries are sequenced with a large fraction of read pairs in the
# OPPOSITE orientation (R1 starting at the reverse primer instead of the
# forward one). DADA2's mergePairs() cannot merge those pairs — R1 and
# revcomp(R2) are biologically misaligned — and cutadapt's paired-end mode
# only searches one fixed orientation, so it leaves them untrimmed instead of
# fixing them. The result is a merge rate far below expectation with no error
# message anywhere. Swapping the two mates puts the pair back in the standard
# orientation, after which normal trimming and merging both work.
#
# Handled here (before cutadapt) rather than inside cutadapt because cutadapt
# has no paired-end "either orientation" mode.
reorient_report <- NULL
if (!is_single && nchar(opt$primer_f) > 0 && nchar(opt$primer_r) > 0 &&
    !identical(toupper(opt$reorient), "FALSE")) {

  prog(9, "Step 1/8 — Checking read orientation")
  cat("Step 1a: Read orientation check...\n")

  py_bin <- NULL
  for (cand in c("python3", "python")) {
    ok <- suppressWarnings(system(paste(shQuote(cand), "--version"),
                                  ignore.stdout=TRUE, ignore.stderr=TRUE) == 0)
    if (ok) { py_bin <- cand; break }
  }
  reorient_py <- file.path(dirname(SCRIPT_DIR), "python_scripts", "reorient_reads.py")

  if (is.null(py_bin) || !file.exists(reorient_py)) {
    cat("  [skip] orientation check unavailable",
        if (is.null(py_bin)) "(python not found)" else "(reorient_reads.py not found)", "\n\n")
  } else {
    run_reorient <- function(r1, r2, outdir, check_only) {
      args_v <- c(shQuote(reorient_py),
                  "--r1", shQuote(r1), "--r2", shQuote(r2),
                  "--primer-f", shQuote(opt$primer_f),
                  "--primer-r", shQuote(opt$primer_r),
                  "--ambiguous", shQuote(opt$reorient_ambiguous))
      if (check_only) args_v <- c(args_v, "--check", "--sample-size", "20000")
      else            args_v <- c(args_v, "--outdir", shQuote(outdir))
      out <- suppressWarnings(system(paste(shQuote(py_bin), paste(args_v, collapse=" ")),
                                     intern=TRUE, ignore.stderr=TRUE))
      tryCatch(jsonlite::fromJSON(paste(out, collapse="")), error=function(e) NULL)
    }

    # Decide using the first sample (representative of the run/library prep)
    chk <- run_reorient(fnFs[1], fnRs[1], NULL, check_only=TRUE)
    do_reorient <- FALSE
    if (is.null(chk)) {
      cat("  [warn] orientation check failed — continuing without it\n\n")
    } else {
      cat(sprintf("  Sampled %d pairs: %.1f%% forward, %.1f%% flipped, %.1f%% ambiguous\n",
                  chk$total_pairs, chk$pct_already_correct, chk$pct_flipped,
                  chk$pct_ambiguous))
      if (identical(toupper(opt$reorient), "TRUE")) {
        do_reorient <- TRUE
        cat("  reorient=TRUE — reorienting all samples\n")
      } else if (chk$pct_flipped >= opt$reorient_min_pct) {
        do_reorient <- TRUE
        cat(sprintf("  Mixed orientation detected (>= %.1f%% flipped) — reorienting\n",
                    opt$reorient_min_pct))
        cat("  NOTE: without this step these pairs would be silently lost at the merge step.\n")
      } else {
        cat("  Orientation is consistent — no reorientation needed\n")
      }
      reorient_report <- list(checked = chk, applied = do_reorient, samples = list())
    }

    if (do_reorient) {
      ro_dir <- file.path(opt$output, "reoriented")
      dir.create(ro_dir, recursive=TRUE, showWarnings=FALSE)
      newFs <- fnFs; newRs <- fnRs; n_ro <- 0
      for (i in seq_along(fnFs)) {
        res <- run_reorient(fnFs[i], fnRs[i], ro_dir, check_only=FALSE)
        if (!is.null(res) && !is.null(res$out_r1) &&
            file.exists(res$out_r1) && file.exists(res$out_r2) &&
            file.size(res$out_r1) > 0) {
          newFs[i] <- res$out_r1
          newRs[i] <- res$out_r2
          n_ro <- n_ro + 1
          reorient_report$samples[[sample_names[i]]] <- res
          cat(sprintf("    %s: %d pairs -> %d written (%.1f%% were flipped)\n",
                      sample_names[i], res$total_pairs, res$written_pairs,
                      res$pct_flipped))
        } else {
          cat(sprintf("    [warn] %s: reorientation failed — using original files\n",
                      sample_names[i]))
        }
      }
      if (n_ro > 0) {
        fnFs <- newFs; fnRs <- newRs
        cat(sprintf("  Reoriented %d/%d sample(s) — using reoriented reads downstream\n",
                    n_ro, length(fnFs)))
      }
      tryCatch(write(jsonlite::toJSON(reorient_report, auto_unbox=TRUE, null="null"),
                     file.path(opt$output, "orientation_report.json")),
               error=function(e) invisible(NULL))
    }
    cat("\n")
  }
}

# ── Step 1b (optional): Cutadapt Primer Trimming ─────────────
RC <- function(seq) {
  chartr("ACGTacgt", "TGCAtgca", paste(rev(strsplit(seq, "")[[1]]), collapse=""))
}

# system() only inherits a minimal PATH that may not include ~/.local/bin,
# where `pip install --user cutadapt` puts the binary. Without checking that
# fallback, cutadapt_ok silently comes back FALSE and primer trimming gets
# skipped with no clear error — even though cutadapt is actually installed
# and works fine for every other pipeline (Python scripts already check this
# fallback via shutil.which).
resolve_cutadapt <- function() {
  candidates <- c("cutadapt", path.expand("~/.local/bin/cutadapt"), "/usr/local/bin/cutadapt")
  for (c in candidates) {
    ok <- suppressWarnings(system(paste(shQuote(c), "--version"),
                                  ignore.stdout=TRUE, ignore.stderr=TRUE) == 0)
    if (ok) return(c)
  }
  NULL
}
CUTADAPT_BIN <- resolve_cutadapt()

if (nchar(opt$primer_f) > 0 && nchar(opt$primer_r) > 0) {
  prog(10, "Step 1/8 — Cutadapt primer trimming")
  cat("Step 1b: Primer Trimming with cutadapt...\n")
  cat("  Primer F:", opt$primer_f, "\n")
  cat("  Primer R:", opt$primer_r, "\n")
  if (is_single) cat("  Mode: single-end\n")

  cutadapt_ok <- !is.null(CUTADAPT_BIN)
  if (!cutadapt_ok) cat("  [WARN] cutadapt not found on PATH or in ~/.local/bin — skipping primer trimming\n")
  else cat("  Using cutadapt at:", CUTADAPT_BIN, "\n")

  if (cutadapt_ok) {
    primer_f_rc <- RC(opt$primer_f)
    primer_r_rc <- RC(opt$primer_r)
    cut_dir     <- file.path(opt$output, "cutadapt")
    dir.create(cut_dir, recursive=TRUE, showWarnings=FALSE)

    discard_flag <- if (isTRUE(opt$discard_untrimmed)) "--discard-untrimmed" else ""
    n_cut <- 0
    # Per-sample counts (reads in / out, primer found) for the customer report:
    # cutadapt >= 3.5 writes them with --json; older versions run as before.
    json_ok <- tryCatch(any(grepl("--json", system2(CUTADAPT_BIN, "--help", stdout = TRUE, stderr = TRUE),
                                  fixed = TRUE)), error = function(e) FALSE)
    json_flag <- function(i) if (json_ok)
      paste0("--json=", shQuote(file.path(cut_dir, paste0(sample_names[i], ".cutadapt.json")))) else ""

    if (is_single) {
      # ── Single-end cutadapt ──────────────────────────────────
      cutFs <- file.path(cut_dir, paste0(sample_names, "_cut.fastq.gz"))
      for (i in seq_along(fnFs)) {
        cmd <- paste(
          CUTADAPT_BIN,
          "-g", opt$primer_f, "-a", primer_r_rc,
          "-e", opt$error_rate,
          "-O", opt$min_overlap,
          "-n", "2",   # a read through a short amplicon holds both primers: remove both (cutadapt removes one by default)
          sprintf("-m 50 --cores=%d", THREADS),
          discard_flag, json_flag(i),
          "-o", cutFs[i],
          fnFs[i],
          "> /dev/null 2>&1"
        )
        ret <- system(cmd)
        if (ret == 0 && file.exists(cutFs[i]) && file.size(cutFs[i]) > 0) n_cut <- n_cut + 1
      }
      cat(sprintf("  cutadapt: %d/%d samples trimmed OK\n", n_cut, length(fnFs)))
      valid_cut <- file.exists(cutFs) & file.size(cutFs) > 0
      if (sum(valid_cut) > 0) {
        fnFs         <- cutFs[valid_cut]
        sample_names <- sample_names[valid_cut]
        cat("  Using cutadapt-trimmed reads for downstream steps\n\n")
      } else {
        cat("  WARNING: cutadapt produced no output — using untrimmed reads\n\n")
      }
    } else {
      # ── Paired-end cutadapt ──────────────────────────────────
      cutFs <- file.path(cut_dir, paste0(sample_names, "_F_cut.fastq.gz"))
      cutRs <- file.path(cut_dir, paste0(sample_names, "_R_cut.fastq.gz"))
      for (i in seq_along(fnFs)) {
        cmd <- paste(
          CUTADAPT_BIN,
          "-g", opt$primer_f,   "-a", primer_r_rc,
          "-G", opt$primer_r,   "-A", primer_f_rc,
          "-e", opt$error_rate,
          "-O", opt$min_overlap,
          "-n", "2",   # a read through a short amplicon holds both primers: remove both (cutadapt removes one by default)
          sprintf("-m 50 --cores=%d", THREADS),
          discard_flag, json_flag(i),
          "-o", cutFs[i], "-p", cutRs[i],
          fnFs[i], fnRs[i],
          "> /dev/null 2>&1"
        )
        ret <- system(cmd)
        if (ret == 0 && file.exists(cutFs[i]) && file.size(cutFs[i]) > 0) n_cut <- n_cut + 1
      }
      cat(sprintf("  cutadapt: %d/%d samples trimmed OK\n", n_cut, length(fnFs)))
      valid_cut <- file.exists(cutFs) & file.size(cutFs) > 0
      if (sum(valid_cut) > 0) {
        fnFs         <- cutFs[valid_cut]
        fnRs         <- cutRs[valid_cut]
        sample_names <- sample_names[valid_cut]
        cat("  Using cutadapt-trimmed reads for downstream steps\n\n")
      } else {
        cat("  WARNING: cutadapt produced no output — using untrimmed reads\n\n")
      }
    }
  } else {
    cat("  WARNING: cutadapt not found — primers NOT trimmed\n")
    cat("  Install: pip install cutadapt  (or run setup.sh)\n\n")
  }
} else {
  cat("Step 1b: No primers specified — skipping cutadapt\n\n")
}

# ── truncLen sanity check, BEFORE filterAndTrim ───────────────
# filterAndTrim() silently DROPS every read shorter than truncLen. The maximum
# usable value is a property of the trimmed reads, not 250 minus the primer
# length: on this app's own V3-V4 test library the arithmetic said 229 and the
# reads said 228, and that one base took the run from 22,607 filtered pairs to
# 1,831. Measure it here, while it is still free to fix.
if (!is_single && has_qc_helpers && length(fnFs) > 0 && length(fnRs) > 0) {
  tryCatch({
    # The detailed profile comes from the first sample that HAS reads: an empty
    # blank or NTC sorted first used to switch the whole check off silently.
    first <- NA_integer_; rF <- NULL; rR <- NULL
    for (k in head(seq_along(fnFs), 50)) {
      hF <- qc_length_hist(fnFs[k]); hR <- qc_length_hist(fnRs[k])
      rF <- qc_recommend_trunclen(hF); rR <- qc_recommend_trunclen(hR)
      if (!is.null(rF) && !is.null(rR)) { first <- k; break }
    }
    if (is.na(first)) cat("  [skip] truncLen check: none of the first samples has reads to measure\n")
    if (!is.na(first)) {
      # Remember what the READS support. The merge-ceiling QC at the end of the
      # run used to propose "250 - primer length" instead, which on this very
      # library was 233/229 against a measured maximum of 226/223 — following it
      # would have dropped two thirds of the reverse reads. One measurement, one
      # answer: everything downstream uses these.
      # The first sample alone is not the plate (phased primers leave each
      # sample its own read length): measure every sample and take the
      # highest truncLen all the healthy ones carry.
      plate <- if (length(fnFs) > 1 && exists("qc_plate_trunclen", mode = "function"))
        tryCatch(qc_plate_trunclen(fnFs, fnRs, sample_names, opt$truncLen_F, opt$truncLen_R),
                 error = function(e) { cat("  [skip] per-sample truncLen check:", e$message, "\n"); NULL })
        else NULL
      sugF <- if (!is.null(plate)) plate$suggest_F else rF$recommended
      sugR <- if (!is.null(plate)) plate$suggest_R else rR$recommended
      assign("QC_MAX_TRUNC_F", sugF, envir = globalenv())
      assign("QC_MAX_TRUNC_R", sugR, envir = globalenv())
      # What to suggest: never RAISE a side that was fine — a longer truncLen
      # changes how many reads pass maxEE. 0 (no truncation) stays 0.
      outF <- if (opt$truncLen_F > 0) min(opt$truncLen_F, sugF) else 0L
      outR <- if (opt$truncLen_R > 0) min(opt$truncLen_R, sugR) else 0L
      keepF <- qc_keep_at(hF, opt$truncLen_F)
      keepR <- qc_keep_at(hR, opt$truncLen_R)
      # The median too: with an amplicon shorter than the reads (12S Riaz ~100 bp) the max is a
      # few stray long reads, and "full-length" below means reads near that max — 95% of a handful.
      med_len <- function(h) h$len[which(cumsum(h$count) >= sum(h$count) / 2)[1]]
      cat(sprintf("  Read lengths after trimming: R1 median %d bp (max %d), R2 median %d bp (max %d)\n",
                  med_len(hF), rF$max_len, med_len(hR), rR$max_len))
      cat(sprintf("  truncLen_F=%d keeps %.1f%% of near-max-length R1 (best: %d -> %.1f%%)\n",
                  opt$truncLen_F, keepF, rF$recommended,
                  qc_keep_at(hF, rF$recommended)))
      cat(sprintf("  truncLen_R=%d keeps %.1f%% of near-max-length R2 (best: %d -> %.1f%%)\n",
                  opt$truncLen_R, keepR, rR$recommended,
                  qc_keep_at(hR, rR$recommended)))

      if (!is.null(plate)) {
        cat(sprintf("  Every sample checked (%d%s): per-sample ceilings R1 %d-%d, R2 %d-%d bp -> highest truncLen all carry F=%d R=%d\n",
                    plate$n_checked,
                    if (plate$n_skipped > 0) sprintf("; %d skipped with under %d trimmed reads", plate$n_skipped, QC_PLATE_MIN_READS) else "",
                    plate$ceil_F[1], plate$ceil_F[2], plate$ceil_R[1], plate$ceil_R[2],
                    sugF, sugR))
        if (nrow(plate$lost) > 0)
          cat(sprintf("  ** %d sample(s) would lose most of their reads at truncLen %d/%d: %s%s\n",
                      nrow(plate$lost), opt$truncLen_F, opt$truncLen_R,
                      paste(sprintf("%s (%d/%d)", head(plate$lost$sample, 8), head(plate$lost$recF, 8),
                                    head(plate$lost$recR, 8)), collapse = ", "),
                      if (nrow(plate$lost) > 8) ", ..." else ""))
        if (nrow(plate$short) > 0 && (opt$truncLen_F > 0 || opt$truncLen_R > 0))
          cat(sprintf("  ** %d sample(s) have reads far shorter than the rest of the plate (primer dimers, a failed PCR, or another amplicon?) — not used for the suggestion: %s\n",
                      nrow(plate$short), paste(head(plate$short$sample, 8), collapse = ", ")))
      }
      # Stop the run only for a real loss: a sample losing most of its reads, or
      # the worst one keeping under 80 %. One ragged sample 1 bp short of the
      # 90 % line is logged above, not worth holding the queue for two hours.
      too_high <- if (!is.null(plate))
        (opt$truncLen_F > sugF || opt$truncLen_R > sugR) &&
          (nrow(plate$lost) > 0 || min(plate$worst_F$keepF, plate$worst_R$keepR) < 80)
        else opt$truncLen_F > sugF || opt$truncLen_R > sugR
      if (!too_high && (opt$truncLen_F > sugF || opt$truncLen_R > sugR))
        cat(sprintf("  note: truncLen %d/%d is a little above what every sample carries (%d/%d); the worst sample still keeps %.1f%% / %.1f%%\n",
                    opt$truncLen_F, opt$truncLen_R, sugF, sugR, plate$worst_F$keepF, plate$worst_R$keepR))
      if (too_high && isTRUE(opt$trunclen_checked)) {
        cat(sprintf("  note: truncLen %d/%d is above what every sample carries (%d/%d); it was accepted before the start, so the run goes on\n",
                    opt$truncLen_F, opt$truncLen_R, sugF, sugR))
        too_high <- FALSE
      }
      if (too_high) {
        # keep_pct is the WORST healthy sample's share when every sample was
        # measured: a plate where one sample keeps 99% and 94 keep 0% must not
        # read as "keeps 99%".
        side <- function(cur, rec, h, sug, w, wk) list(
          current      = cur,
          recommended  = sug,
          keep_pct     = if (!is.null(w)) w[[wk]] else qc_keep_at(h, cur),
          keep_pct_rec = qc_keep_at(h, sug),
          worst_sample = if (!is.null(w)) w$sample else sample_names[first],
          max_len      = rec$max_len,
          n_reads      = rec$n_reads,
          profile      = rec$profile
        )
        MIN_OVERLAP <- 12
        chk <- list(
          type                = "trunclen_too_high",
          forward             = side(opt$truncLen_F, rF, hF, sugF, plate$worst_F, "keepF"),
          reverse             = side(opt$truncLen_R, rR, hR, sugR, plate$worst_R, "keepR"),
          suggest_F           = outF,
          suggest_R           = outR,
          ceiling_current     = if (opt$truncLen_F > 0 && opt$truncLen_R > 0) opt$truncLen_F + opt$truncLen_R - MIN_OVERLAP else NULL,
          ceiling_recommended = if (outF > 0 && outR > 0) outF + outR - MIN_OVERLAP else NULL,
          # the samples that set the suggestion: following it to rescue them lowers
          # the longest amplicon that can merge for EVERY sample
          set_by_F            = I(if (!is.null(plate) && outF < opt$truncLen_F) head(plate$set_by_F, 10) else character(0)),
          set_by_R            = I(if (!is.null(plate) && outR < opt$truncLen_R) head(plate$set_by_R, 10) else character(0)),
          sample              = sample_names[first],
          samples_checked     = if (!is.null(plate)) plate$n_checked else 1L,
          samples_lost_n      = if (!is.null(plate)) nrow(plate$lost) else 0L,
          samples_lost        = if (!is.null(plate) && nrow(plate$lost) > 0)
                                  lapply(seq_len(min(30L, nrow(plate$lost))), function(i)
                                    list(sample = plate$lost$sample[i], F = plate$lost$recF[i],
                                         R = plate$lost$recR[i])) else list(),
          short_libraries     = I(if (!is.null(plate)) head(plate$short$sample, 30) else character(0)),
          short_libraries_n   = if (!is.null(plate)) nrow(plate$short) else 0L
        )
        cat("\n")
        cat("  +- TRUNCLEN TOO HIGH -------------------------------------\n")
        cat(sprintf("  | truncLen_F=%d would discard %.1f%% of forward reads%s\n",
                    opt$truncLen_F, 100 - chk$forward$keep_pct,
                    if (!is.null(plate)) paste0(" of ", chk$forward$worst_sample) else ""))
        cat(sprintf("  | truncLen_R=%d would discard %.1f%% of reverse reads%s\n",
                    opt$truncLen_R, 100 - chk$reverse$keep_pct,
                    if (!is.null(plate)) paste0(" of ", chk$reverse$worst_sample) else ""))
        if (chk$samples_lost_n > 0)
          cat(sprintf("  | %d of %d samples would lose most of their reads\n",
                      chk$samples_lost_n, chk$samples_checked))
        cat(sprintf("  | Use truncLen_F=%d truncLen_R=%d instead%s\n", outF, outR,
                    if (!is.null(chk$ceiling_recommended)) sprintf(" (merge ceiling %d bp)", chk$ceiling_recommended) else ""))
        if (!is.null(chk$ceiling_recommended) && !is.null(chk$ceiling_current) &&
            chk$ceiling_recommended < chk$ceiling_current)
          cat(sprintf("  | That lowers the longest amplicon that can merge from %d to %d bp for EVERY sample:\n  |   check it still covers the amplicon before following it.\n",
                      chk$ceiling_current, chk$ceiling_recommended))
        cat("  +----------------------------------------------------------\n\n")
        cat(sprintf("CHECKPOINT:trunclen|%s\n", toJSON(chk, auto_unbox=TRUE, na="null", null="null")))
        flush.console()
        write(toJSON(chk, auto_unbox=TRUE, na="null", null="null"), file.path(opt$output, "checkpoint.json"))

        signal_file <- file.path(opt$output, "checkpoint_signal")
        cat("  [checkpoint] Waiting for user decision on truncLen...\n"); flush.console()
        waited <- 0
        while (!file.exists(signal_file) && waited < 7200) { Sys.sleep(2); waited <- waited + 2 }
        if (!file.exists(signal_file))
          stop("Checkpoint timed out - no user response after 2 hours")
        if (trimws(readLines(signal_file, warn=FALSE)[1]) == "abort")
          stop("User chose to abort and adjust truncLen")
        file.remove(signal_file)
        cat("  [checkpoint] User chose to continue with the current truncLen.\n"); flush.console()
      }
    }
  }, error = function(e) {
    if (grepl("^User chose to abort|^Checkpoint timed out", e$message)) stop(e)
    cat("  [skip] truncLen check:", e$message, "\n")
  })
}

# ── Step 2: Filter & Trim ─────────────────────────────────────
prog(12, "Step 1/8 — Filtering and trimming reads")
cat("Step 1/5: Filter & Trim...\n")
filtFs <- file.path(opt$output, "filtered", paste0(sample_names, "_F_filt.fastq.gz"))
names(filtFs) <- sample_names

if (is_single) {
  # ── Single-end filterAndTrim (ONT long-read mode) ─────────────
  # ONT amplicon reads vary in length and carry far higher (mostly
  # indel-driven) error rates than Illumina, so a hard truncLen cutoff
  # combined with a strict Illumina-style maxEE throws away almost all
  # reads. Instead: filter by expected length range (minLen/maxLen) and
  # do NOT truncate to a fixed position. Indel-heavy errors are handled
  # later at the dada() step via BAND_SIZE/HOMOPOLYMER_GAP_PENALTY.
  ont_minLen <- if (!is.null(opt$ont_minLen) && opt$ont_minLen > 0) opt$ont_minLen else 50
  ont_maxLen <- if (!is.null(opt$ont_maxLen) && opt$ont_maxLen > 0) opt$ont_maxLen else Inf
  cat(sprintf("  [ONT mode] length filter: %d-%d bp (no truncLen), maxEE=%.1f\n",
              ont_minLen, ont_maxLen, opt$maxEE_F))
  out <- filterAndTrim(
    fnFs, filtFs,
    minLen = ont_minLen, maxLen = ont_maxLen,
    trimLeft = opt$trimLeft_F,
    maxN=0, maxEE=opt$maxEE_F,
    truncQ=2, rm.phix=FALSE, compress=TRUE, multithread=THREADS
  )
  filtRs <- character(0)
} else {
  # ── Paired-end filterAndTrim ─────────────────────────────────
  filtRs <- file.path(opt$output, "filtered", paste0(sample_names, "_R_filt.fastq.gz"))
  names(filtRs) <- sample_names
  out <- filterAndTrim(
    fnFs, filtFs, fnRs, filtRs,
    truncLen   = c(opt$truncLen_F, opt$truncLen_R),
    trimLeft   = c(opt$trimLeft_F, opt$trimLeft_R),
    maxN=0, maxEE=c(opt$maxEE_F, opt$maxEE_R),
    truncQ=2, rm.phix=TRUE, compress=TRUE, multithread=THREADS
  )
}
cat("  Done. Reads passing filter:", sum(out[,2]), "\n\n")
prog(28, sprintf("Filter & Trim done — %d reads passed", sum(out[,2])))

# ── Save trimmed FastQ files → output_dir/Trim_seq/ ───────────
tryCatch({
  trim_dir <- file.path(opt$output, "Trim_seq")
  dir.create(trim_dir, showWarnings=FALSE, recursive=TRUE)
  for (i in seq_along(filtFs)) {
    if (file.exists(filtFs[i])) {
      file.copy(filtFs[i],
        file.path(trim_dir, paste0(sample_names[i], "_R1.trim.fastq.gz")),
        overwrite=TRUE)
    }
  }
  if (!is_single) {
    for (i in seq_along(filtRs)) {
      if (file.exists(filtRs[i])) {
        file.copy(filtRs[i],
          file.path(trim_dir, paste0(sample_names[i], "_R2.trim.fastq.gz")),
          overwrite=TRUE)
      }
    }
  }
  cat("  Trimmed FastQ saved to Trim_seq/\n")
}, error=function(e) cat("  [skip] Trim_seq copy:", e$message, "\n"))

# ── Drop samples that lost every read at the filter ───────────
# filterAndTrim() does not write an output file for a sample whose reads all
# fail ("The filter removed all reads: ... not written"), but filtFs/filtRs
# still hold those paths. derepFastq() then aborts the whole job with
# "Not all provided files exist." — one dead sample throws away a run whose
# other samples were perfectly fine, after the error model has already been
# learned. Drop the dead ones here, keeping every parallel vector
# (out / filtFs / filtRs / sample_names) aligned, and carry on with the rest.
.alive <- file.exists(filtFs)
if (!is_single && length(filtRs) == length(filtFs))
  .alive <- .alive & file.exists(filtRs)
if (!all(.alive)) {
  .dead <- sample_names[!.alive]
  cat(sprintf("\n  [!] %d of %d sample(s) had NO reads pass the filter and are dropped from this run:\n",
              sum(!.alive), length(.alive)))
  cat("      ", paste(.dead, collapse=", "), "\n", sep="")
  cat("      Usual causes, most likely first:\n")
  cat("        1. truncLen is longer than that sample's reads\n")
  cat("        2. the Step 1 primers do not match that library, or its R1/R2\n")
  cat("           files were paired with the wrong mate, so cutadapt emptied it\n")
  cat("        3. maxEE too strict for that sample's quality\n")
  cat(sprintf("ZERO_READ_SAMPLES:%s\n",
              toJSON(list(samples=.dead, dropped=sum(!.alive), kept=sum(.alive)),
                     auto_unbox=TRUE)))
  if (!any(.alive))
    stop("Every sample lost all of its reads at the filtering step — nothing left ",
         "to denoise. Check truncLen against the actual read lengths and the ",
         "Step 1 primer settings.")
  if (!is.null(out) && nrow(out) == length(filtFs))
    out <- out[.alive, , drop=FALSE]
  if (!is_single && length(filtRs) == length(.alive))
    filtRs <- filtRs[.alive]
  filtFs       <- filtFs[.alive]
  sample_names <- sample_names[.alive]
  cat(sprintf("      Continuing with %d sample(s): %s\n\n",
              length(sample_names), paste(sample_names, collapse=", ")))
}

# ── Step 3: Learn Error Rates ─────────────────────────────────
prog(32, "Step 2/8 — Learning error rates (this takes a while...)")
cat("Step 2/5: Learning Error Rates...\n")

# WORKAROUND: dada2's learnErrors(nbases=...) does not reliably honor the
# nbases cutoff — this is a well-documented, long-standing upstream bug
# (dada2 GitHub issues #954 and #2054: users report the exact same huge
# base/sample count no matter what nbases is set to, sometimes billions of
# bases from a single file). We confirmed this on our own data: setting
# "Bases to Learn From" to 10M vs 100M made literally zero difference — same
# 26 samples / 115,166,400 bases used both times. Since we can't fix dada2
# itself, we work around it by choosing our own subset of *files* to hand to
# learnErrors() in the first place, so it physically cannot read more than
# intended — regardless of whether its own internal cutoff logic works.
select_files_for_nbases <- function(files, reads_out, read_len, nbases, outlier_mult=20) {
  # `files` and `reads_out` must already be positionally aligned (same order,
  # same length, straight from filterAndTrim's own output). Apply one boolean
  # mask to both together — never filter+reindex them separately, or a
  # zero-read sample sitting in the middle of the list will silently
  # misalign every entry after it.
  keep      <- file.exists(files)
  files     <- files[keep]
  reads_out <- reads_out[keep]
  if (length(files) == 0) return(files)
  reads_out[is.na(reads_out)] <- 0

  # Skip extreme outlier samples for error-LEARNING purposes only — they are
  # still processed normally everywhere else in the pipeline, this only
  # affects which files feed the error MODEL. A single sample that dwarfs
  # every other sample (e.g. one huge library sitting next to many small
  # ones) forces learnErrors() to swallow it whole just to reach *any*
  # nbases target, defeating the point of the setting entirely. dada2's
  # error model represents the *sequencing run's* error characteristics, not
  # any one sample's biology — using a representative subset (excluding
  # wildly oversized outliers) is standard DADA2 practice, not a shortcut.
  pos <- reads_out[reads_out > 0]
  if (length(pos) >= 3) {
    med <- stats::median(pos)
    normal <- reads_out > 0 & reads_out <= outlier_mult * med
    if (any(normal) && !all(normal)) {
      files_n     <- files[normal]
      reads_out_n <- reads_out[normal]
      cum_n <- cumsum(pmax(reads_out_n, 0) * max(read_len, 1))
      # Only take this path if the non-outlier samples alone can reach a
      # reasonable fraction of the target — otherwise they're too sparse to
      # be a fair substitute, so fall through to the full pool below.
      if (length(cum_n) > 0 && max(cum_n) >= nbases * 0.1) {
        n_skip <- sum(!normal)
        cat(sprintf("  [nbases pre-select] skipping %d outlier sample(s) (>%.0fx median reads) — using %d representative sample(s) totaling ~%.0f bases instead\n",
                    n_skip, outlier_mult, length(files_n), max(cum_n)))
        n_needed <- which(cum_n >= nbases)[1]
        if (is.na(n_needed)) n_needed <- length(files_n)
        return(files_n[seq_len(n_needed)])
      }
    }
  }

  cum <- cumsum(pmax(reads_out, 0) * max(read_len, 1))
  n_needed <- which(cum >= nbases)[1]
  if (is.na(n_needed)) n_needed <- length(files)  # target never reached — use everything available
  files[seq_len(n_needed)]
}

reads_out_vec <- if (!is.null(out) && ncol(out) >= 2 && nrow(out) == length(filtFs)) {
  out[, 2]
} else {
  rep(NA, length(filtFs))  # shape mismatch — fall back to "use everything" below
}
# Paired-end: filterAndTrim truncates to an exact length, so truncLen is a precise
# per-read base estimate. Single-end/ONT mode isn't truncated to a fixed length, so
# use the midpoint of the configured min/max length filter as a rough proxy instead.
readLen_F <- if (is_single) {
  ont_max_est <- if (is.finite(ont_maxLen)) ont_maxLen else 2000
  (ont_minLen + ont_max_est) / 2
} else opt$truncLen_F

# Debug visibility: confirm reads_out_vec actually carries real per-sample counts
# (not silently falling back to all-NA/0, which would force n_needed to always
# equal "every file that exists" regardless of the nbases target).
cat(sprintf("  [nbases pre-select] read_len_est=%.0f  reads_out: n=%d sum=%.0f min=%.0f median=%.0f max=%.0f  (%d/%d NA)\n",
            readLen_F, length(reads_out_vec), sum(reads_out_vec, na.rm=TRUE),
            suppressWarnings(min(reads_out_vec, na.rm=TRUE)),
            stats::median(reads_out_vec, na.rm=TRUE),
            suppressWarnings(max(reads_out_vec, na.rm=TRUE)),
            sum(is.na(reads_out_vec)), length(reads_out_vec)))

filtFs_for_err <- select_files_for_nbases(filtFs, reads_out_vec, readLen_F, opt$nbases)
cat(sprintf("  Using %d/%d sample file(s) to reach the ~%.0f bases target for error learning\n",
            length(filtFs_for_err), length(filtFs), opt$nbases))
errF <- learnErrors(filtFs_for_err, nbases=opt$nbases, multithread=THREADS)
if (!is_single) {
  filtRs_for_err <- select_files_for_nbases(filtRs, reads_out_vec, opt$truncLen_R, opt$nbases)
  errR <- learnErrors(filtRs_for_err, nbases=opt$nbases, multithread=THREADS)
}
cat("  Done.\n\n")

# ── Save Error Model plots → output_dir/Dada2/ ────────────────
tryCatch({
  dada2_dir <- file.path(opt$output, "Dada2")
  dir.create(dada2_dir, showWarnings=FALSE, recursive=TRUE)
  if (has_ggplot2) {
    p_errF <- dada2::plotErrors(errF, nominalQ=TRUE)
    ggplot2::ggsave(file.path(dada2_dir, "ErrorModel_R1.pdf"),
                    p_errF, width=10, height=8, device="pdf")
    if (!is_single) {
      p_errR <- dada2::plotErrors(errR, nominalQ=TRUE)
      ggplot2::ggsave(file.path(dada2_dir, "ErrorModel_R2.pdf"),
                      p_errR, width=10, height=8, device="pdf")
      cat("  ErrorModel_R1.pdf + ErrorModel_R2.pdf saved to Dada2/\n")
    } else {
      cat("  ErrorModel_R1.pdf saved to Dada2/\n")
    }
  }
}, error=function(e) cat("  [skip] Error model plots:", e$message, "\n"))

# ── Step 4: Denoise ───────────────────────────────────────────
prog(48, "Step 3/8 — Denoising & ASV inference")
cat("Step 3/5: Denoising (DADA2 Inference)...\n")

# WORKAROUND: unlike error-LEARNING above, every sample here still needs its
# own ASVs — we can't just skip a big one. But derepFastq()/dada() have no
# built-in cap on reads-per-sample, and both scale with read count AND
# unique-sequence count. A single wildly oversized sample (e.g. one library
# sequenced 20-50x deeper than the rest of the batch — we've seen a sample
# in this pipeline with >1M reads / ~790K unique sequences, i.e. >75%
# uniqueness, vs. a typical sample's few thousand uniques) can stall the
# whole run for many hours on that one file alone while every other sample
# finishes in seconds (matches the low, single-core-pegged CPU% observed
# live: 35 samples done, 1 giant one still grinding through derep/dada()).
# Subsampling any such sample down to a generous cap before denoising keeps
# its ASV composition/proportions essentially unchanged (same statistical
# logic as rarefaction — a large-enough random subset represents the same
# underlying sequence distribution) while bounding worst-case runtime. The
# full, uncapped reads are still what's saved to Trim_seq/ for the user —
# only what feeds derepFastq()/dada() below is capped.
# NOTE on the cap value: 1M raw reads is NOT, by itself, a lot of data — the
# real cost driver is dada()'s own partitioning algorithm, whose runtime
# scales worse than linearly with the number of UNIQUE sequences (not raw
# read count). A 75%+ uniqueness ratio (791K uniques from 1.05M reads, vs. a
# few thousand uniques for a normal sample) is itself unusual for real
# amplicon data and is what actually explains a 10+ hour stall — subsampling
# reads reduces the unique-sequence count roughly proportionally (a sample
# this noisy stays noisy at any depth), so the cap is set low enough (100K,
# not just "a bit less than 1M") to reliably keep the resulting unique-count
# in a tractable range rather than merely delaying the same problem.
MAX_READS_PER_SAMPLE_DENOISE <- 100000
cap_sample_for_denoise <- function(pathF, pathR, max_reads) {
  if (!file.exists(pathF) || !requireNamespace("ShortRead", quietly=TRUE))
    return(list(F=pathF, R=pathR, capped=FALSE))
  fqF <- ShortRead::readFastq(pathF)
  n <- length(fqF)
  if (n <= max_reads) return(list(F=pathF, R=pathR, capped=FALSE))
  set.seed(42)
  keep <- sort(sample.int(n, max_reads))
  outF <- sub("\\.fastq\\.gz$", "_capped.fastq.gz", pathF)
  ShortRead::writeFastq(fqF[keep], outF, compress=TRUE, mode="w")
  result <- list(F=outF, R=pathR, capped=TRUE, n_before=n, n_after=max_reads)
  if (!is.null(pathR) && length(pathR) > 0 && !is.na(pathR) && file.exists(pathR)) {
    fqR <- ShortRead::readFastq(pathR)
    if (length(fqR) == n) {
      outR <- sub("\\.fastq\\.gz$", "_capped.fastq.gz", pathR)
      ShortRead::writeFastq(fqR[keep], outR, compress=TRUE, mode="w")
      result$R <- outR
    }
  }
  result
}
if (exists("reads_out_vec") && length(reads_out_vec) == length(filtFs)) {
  for (.i in seq_along(filtFs)) {
    if (!is.na(reads_out_vec[.i]) && reads_out_vec[.i] > MAX_READS_PER_SAMPLE_DENOISE) {
      .pathR <- if (!is_single && length(filtRs) >= .i) filtRs[.i] else NULL
      .capped <- tryCatch(
        cap_sample_for_denoise(filtFs[.i], .pathR, MAX_READS_PER_SAMPLE_DENOISE),
        error=function(e) { cat("  [denoise cap] skipped (error):", e$message, "\n"); list(capped=FALSE) }
      )
      if (isTRUE(.capped$capped)) {
        cat(sprintf("  [denoise cap] %s: %d -> %d reads (capped to bound denoising runtime)\n",
                    sample_names[.i], .capped$n_before, .capped$n_after))
        filtFs[.i] <- .capped$F
        if (!is_single && !is.null(.capped$R)) filtRs[.i] <- .capped$R
      }
    }
  }
}

pool_val <- if (opt$pool == "TRUE") TRUE else if (opt$pool == "FALSE") FALSE else "pseudo"
derepFs  <- derepFastq(filtFs)
if (!is.list(derepFs)) derepFs <- setNames(list(derepFs), sample_names)
names(derepFs) <- sample_names
if (is_single) {
  # ONT reads: BAND_SIZE widens the alignment band and
  # HOMOPOLYMER_GAP_PENALTY=-1 relaxes the indel penalty in homopolymer
  # runs — both needed because ONT errors are predominantly indels,
  # unlike Illumina's substitution-dominated error profile.
  cat("  [ONT mode] dada() using BAND_SIZE=32, HOMOPOLYMER_GAP_PENALTY=-1 (indel-tolerant)\n")
  dadaFs <- dada(derepFs, err=errF, pool=pool_val, multithread=THREADS,
                 BAND_SIZE=32, HOMOPOLYMER_GAP_PENALTY=-1)
} else {
  dadaFs <- dada(derepFs, err=errF, pool=pool_val, multithread=THREADS)
}
if (inherits(dadaFs, "dada")) dadaFs <- setNames(list(dadaFs), sample_names)

if (!is_single) {
  derepRs <- derepFastq(filtRs)
  if (!is.list(derepRs)) derepRs <- setNames(list(derepRs), sample_names)
  names(derepRs) <- sample_names
  dadaRs <- dada(derepRs, err=errR, pool=pool_val, multithread=THREADS)
  if (inherits(dadaRs, "dada")) dadaRs <- setNames(list(dadaRs), sample_names)
}
cat("  Done.\n\n")

# ── Step 5: Sequence Table & Chimera ─────────────────────────
prog(65, "Step 4/8 — Building sequence table & removing chimeras")
cat("Step 4/5: Sequence Table & Chimera Removal...\n")

if (is_single) {
  # Single-end: build sequence table directly from dadaFs (no merge)
  seqtab <- makeSequenceTable(dadaFs)
} else {
  mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=FALSE)
  if (is.data.frame(mergers)) mergers <- setNames(list(mergers), sample_names)
  seqtab <- makeSequenceTable(mergers)
}
seqtab_nochim <- removeBimeraDenovo(seqtab, method=opt$chimeraMethod, multithread=THREADS)
cat("  ASVs after chimera removal:", ncol(seqtab_nochim), "\n\n")

# ── Read tracking (early) for checkpoint evaluation ───────────
if (is_single) {
  track_early <- cbind(
    out,
    sapply(dadaFs, function(d) sum(d$denoised)),
    rowSums(seqtab_nochim)
  )
  colnames(track_early) <- c("input","filtered","denoised","nonchim")
} else {
  track_early <- cbind(
    out,
    sapply(dadaFs, function(d) sum(d$denoised)),
    sapply(dadaRs, function(d) sum(d$denoised)),
    sapply(mergers, function(m) sum(m$abundance[m$accept])),
    rowSums(seqtab_nochim)
  )
  colnames(track_early) <- c("input","filtered","denoisedF","denoisedR","merged","nonchim")
}
rownames(track_early) <- sample_names

# ── CHECKPOINT: warn if reads are very low ────────────────────
# Single-end (ONT) mode: skip checkpoint entirely.
# nonchim/input ratio is always low for ONT because input contains
# many variable-quality reads that are expected to be filtered out.
# The relevant check for ONT is nonchim/filtered, not nonchim/input.
if (is_single) {
  nonchim_of_filtered <- mean(track_early[,"nonchim"] /
                              pmax(track_early[,"filtered"], 1) * 100)
  cat(sprintf("  [ONT single-end] nonchim/filtered: %.1f%%\n", nonchim_of_filtered))
  cat(sprintf("  [ONT single-end] nonchim/input:    %.1f%% (expected low — skipping checkpoint)\n",
      mean(track_early[,"nonchim"] / pmax(track_early[,"input"], 1) * 100)))
  merged_pct  <- 100
  nonchim_pct <- 100  # skip checkpoint for single-end ONT
} else {
  merged_pct  <- mean(track_early[,"merged"]  / pmax(track_early[,"input"], 1) * 100)
  nonchim_pct <- mean(track_early[,"nonchim"] / pmax(track_early[,"input"], 1) * 100)
}

if (merged_pct < 10 || nonchim_pct < 10) {
  track_list <- lapply(seq_len(nrow(track_early)), function(i) {
    as.list(track_early[i,])
  })
  names(track_list) <- rownames(track_early)
  checkpoint_data <- list(
    type        = "low_merge_rate",
    merged_pct  = round(merged_pct,  2),
    nonchim_pct = round(nonchim_pct, 2),
    n_samples   = nrow(track_early),
    track       = track_list
  )
  cat(sprintf("CHECKPOINT:low_merge|%s\n",
      toJSON(checkpoint_data, auto_unbox=TRUE)))
  flush.console()

  # Write checkpoint file for reference
  write(toJSON(checkpoint_data, auto_unbox=TRUE),
        file.path(opt$output, "checkpoint.json"))

  # Wait for signal file (up to 2 hours)
  signal_file <- file.path(opt$output, "checkpoint_signal")
  cat("  [checkpoint] Waiting for user decision (merged: ",
      round(merged_pct,1), "%, nonchim: ", round(nonchim_pct,1), "%)...\n", sep="")
  flush.console()
  waited <- 0
  while (!file.exists(signal_file) && waited < 7200) {
    Sys.sleep(2); waited <- waited + 2
  }
  if (!file.exists(signal_file)) {
    stop("Checkpoint timed out — no user response after 2 hours")
  }
  signal <- trimws(readLines(signal_file, warn=FALSE)[1])
  if (signal == "abort") {
    stop("User chose to abort and adjust settings")
  }
  cat("  [checkpoint] User chose to continue. Proceeding...\n")
  flush.console()
}

# ── Step 6: Taxonomy ──────────────────────────────────────────
prog(78, sprintf("Step 5/8 — Taxonomic assignment (%d ASVs)", ncol(seqtab_nochim)))
cat("Step 5/5: Taxonomic Assignment...\n")
tax <- NULL

db_path <- opt$dbPath
cat("  dbPath received:", if (nchar(db_path) > 0) db_path else "(empty)", "\n")

if (db_path == "" || !file.exists(db_path)) {
  # Reaching here means the backend sent no database, which after v2.8.5 should
  # not happen — /run resolves and validates it, or refuses the job. Keep a
  # fallback for direct command-line use, but make it a careful one: search
  # RECURSIVELY (the trainsets live in databases/SILVA/, and a top-level-only
  # scan is how an EMU species_taxid.fasta got picked as a 16S reference), take
  # only files that look like trainsets, and refuse to guess if none is found.
  cat("  No database given — searching for a trainset...\n")
  args      <- commandArgs(trailingOnly=FALSE)
  file_arg  <- args[grepl("^--file=", args)]
  script_dir <- if (length(file_arg) > 0)
    dirname(sub("^--file=", "", file_arg[1]))
  else
    dirname(normalizePath(sys.frame(1)$ofile, mustWork=FALSE))
  db_dir <- file.path(dirname(script_dir), "databases")
  cat("  Looking in:", db_dir, "(recursively)\n")

  db_files <- list.files(db_dir, pattern="\\.fa(sta)?(\\.gz)?$",
                         full.names=TRUE, recursive=TRUE, ignore.case=TRUE)
  cat("  Found", length(db_files), "FASTA file(s)\n")

  bn <- tolower(basename(db_files))
  is_species_name <- grepl("assignspecies|assign_species|species_taxid", bn)
  is_trainset     <- grepl("trainset|train_set|nr99", bn) & !is_species_name
  togenus_files   <- db_files[is_trainset & grepl("togenus", bn)]
  train_files     <- db_files[is_trainset]

  if (length(togenus_files) > 0) {
    db_path <- sort(togenus_files)[1]
    cat("  Selected toGenus trainset:", basename(db_path), "\n")
  } else if (length(train_files) > 0) {
    db_path <- sort(train_files)[1]
    cat("  Selected trainset:", basename(db_path), "\n")
  } else {
    # Never "use the first available file". An arbitrary FASTA used as a
    # taxonomy reference produces confidently-wrong names and no error.
    stop("No taxonomy trainset found under ", db_dir,
         " (looked for *trainset*/*train_set*/*nr99* FASTA files, recursively). ",
         "Select a database in Step 5 - Taxonomy Classification.")
  }
}

cat("  Using database:", basename(db_path), "\n")

# Is this file actually a taxonomy TRAINSET? Decided from the file's own
# headers, not its name — a renamed assignSpecies file used to sail straight
# into assignTaxonomy(), which then produced a completed run with no taxonomy
# at all: no taxonomy_table.csv, no r_tables/, and a confusing
# "BIOM file not found" from the visualisation step eight minutes later. And a
# real toSpecies TRAINSET used to be rejected for having "toSpecies" in its
# name. Both are the same mistake in opposite directions.
db_info <- if (has_tax_helpers && file.exists(db_path)) tax_inspect_reference(db_path) else NULL
is_species_file <- if (!is.null(db_info)) {
  identical(db_info$kind, "species_assignment")
} else {
  grepl("assignSpecies|species_assignment", basename(db_path), ignore.case=TRUE)
}

if (!is.null(db_path) && db_path != "" && file.exists(db_path)) {
  if (is_species_file) {
    cat("\n")
    cat("  +- WRONG KIND OF REFERENCE FILE ---------------------------\n")
    cat(sprintf("  | %s\n", basename(db_path)))
    cat("  | Its headers look like 'ACCESSION Genus species' with no\n")
    cat("  | ';'-separated lineage, so this is an assignSpecies file:\n")
    cat("  | it carries species labels only, with no Domain..Genus\n")
    cat("  | hierarchy for assignTaxonomy() to use.\n")
    cat("  |\n")
    cat("  | Pick the TRAINSET instead (e.g. *_toGenus_trainset.fa.gz).\n")
    cat("  | The species file is found automatically from the same\n")
    cat("  | folder — you never select it yourself.\n")
    cat("  +----------------------------------------------------------\n\n")
    stop("Taxonomy database is an assignSpecies file, not a trainset: ",
         basename(db_path), ". Select the *_toGenus_trainset file instead.")
  } else {
    gc(verbose=FALSE)
    cat("  Memory freed — starting taxonomy assignment...\n")

    mem_free_gb <- tryCatch({
      as.numeric(system("awk '/MemAvailable/ {printf \"%.1f\", $2/1048576}' /proc/meminfo",
                        intern=TRUE))
    }, error=function(e) NA)
    use_threads <- if (!is.na(mem_free_gb) && mem_free_gb < 8) {
      cat(sprintf("  Available RAM: %.1f GB — using single thread to reduce peak memory.\n",
                  mem_free_gb))
      FALSE
    } else {
      cat(sprintf("  Available RAM: %.1f GB — using multi-thread.\n",
                  if (is.na(mem_free_gb)) 99 else mem_free_gb))
      TRUE
    }

    # ── Match rank NAMES to the trainset's actual rank DEPTH ─────────────
    # assignTaxonomy() labels levels positionally from taxLevels, whose default
    # is Kingdom..Species (7). SILVA 138.x fits that. SILVA 144 does not: under
    # the LPSN scheme it inserts a Kingdom rank between Domain and Phylum
    #   Bacteria > Pseudomonadati > Pseudomonadota > Alphaproteobacteria > ...
    # so with the default names every rank below Domain is labelled one level
    # too high — families land in the "Genus" column and the real genus falls off
    # the end entirely. Nothing errors; the table just silently means something
    # other than what its headers say. Count the levels in the reference itself
    # and name them accordingly.
    # Take the MAXIMUM depth over many headers, not the first one: lineages that
    # stop early are common (SILVA 144's own first records are truncated at
    # family), so a single header under-reports the reference's real depth and
    # would pick the wrong set of rank names.
    detect_db_depth <- function(p, n_headers = 3000) {
      tryCatch({
        con <- if (grepl("\\.gz$", p)) gzfile(p, "rt") else file(p, "rt")
        on.exit(close(con), add=TRUE)
        seen <- 0L; best <- 0L
        while (seen < n_headers) {
          chunk <- readLines(con, n = 2000, warn = FALSE)
          if (length(chunk) == 0) break
          hdrs <- chunk[startsWith(chunk, ">")]
          if (length(hdrs) > 0) {
            d <- vapply(hdrs, function(h) {
              parts <- trimws(strsplit(sub("^>", "", h), ";")[[1]])
              sum(nzchar(parts))
            }, integer(1))
            best <- max(best, max(d)); seen <- seen + length(hdrs)
          }
        }
        if (best > 0L) best else NA_integer_
      }, error=function(e) NA_integer_)
    }
    # Rank names come from the reference's own headers (tax_helpers.R): depth AND
    # whether the last level is a species binomial. Naming by filename alone
    # mislabelled SILVA's 7-level "wSpecies" file (Kingdom..Species) as
    # Domain..Genus, shifting every rank by one, and gave PR2's 9 levels the
    # wrong names. The inline fallback below is only for a missing helper file.
    db_depth <- if (has_tax_helpers) NA_integer_ else detect_db_depth(db_path)
    tax_levels <- if (has_tax_helpers) tax_pick_levels(db_path) else NULL
    if (!has_tax_helpers && !is.na(db_depth)) {
      is_to_species <- grepl("tospecies", basename(db_path), ignore.case=TRUE)
      tax_levels <- if (db_depth >= 7 && !is_to_species) {
        # extra Kingdom rank (SILVA 144 / LPSN style)
        c("Domain","Kingdom","Phylum","Class","Order","Family","Genus")[1:min(db_depth,7)]
      } else if (db_depth == 6) {
        c("Kingdom","Phylum","Class","Order","Family","Genus")
      } else {
        c("Kingdom","Phylum","Class","Order","Family","Genus","Species")[1:min(db_depth,7)]
      }
      cat(sprintf("  Reference has %d rank level(s) → %s\n",
                  db_depth, paste(tax_levels, collapse=", ")))
      if (db_depth >= 7 && !is_to_species)
        cat("  (extra Kingdom rank detected — SILVA 144 / LPSN naming)\n")
    } else if (!has_tax_helpers) {
      cat("  [warn] Could not read rank depth from the reference — using DADA2 defaults\n")
    }

    # assignTaxonomy() classifies by bootstrapping — 100 resamplings of each
    # sequence's k-mers — and without a seed the RNG state differs between runs.
    # Running the SAME reads against the SAME database twice moved 39 ASVs
    # (457 reads) at genus level on our own V3-V4 data, which is small but is
    # exactly the kind of drift that makes two reports disagree for no reason a
    # customer could ever be told. Seed it so a run can be reproduced exactly.
    TAX_SEED <- 100L
    set.seed(TAX_SEED)
    cat(sprintf("  Bootstrap seed: %d (taxonomy is reproducible run to run)\n", TAX_SEED))

    tryCatch({
      tax <- if (!is.null(tax_levels))
        assignTaxonomy(seqtab_nochim, db_path, minBoot=opt$minBoot,
                       taxLevels=tax_levels, multithread=use_threads, verbose=FALSE)
      else
        assignTaxonomy(seqtab_nochim, db_path, minBoot=opt$minBoot,
                       multithread=use_threads, verbose=FALSE)
      cat("  Taxonomy assigned successfully.\n\n")
      db_dir2       <- dirname(db_path)
      sp_candidates <- list.files(db_dir2,
                                  pattern="(assignspecies|species_assignment|_species)\\.?.*\\.fa(sta)?(\\.gz)?$",
                                  full.names=TRUE, ignore.case=TRUE)
      if (length(sp_candidates) > 0) {
        # ── Match the species file to the trainset VERSION ──────────────
        # Picking sp_candidates[1] blindly pairs whichever file the directory
        # listing happens to return first with the trainset, which silently
        # mixes reference versions when more than one is installed (e.g. a
        # v138.2 trainset paired with a leftover v138.1 species file).
        # addSpecies() is exact-match so a mismatch is not fatal, but it does
        # mean the species names come from a different reference build than
        # the genus calls — so prefer an exact version match and say plainly
        # in the log when one could not be found.
        db_version <- function(f) {
          n <- tolower(basename(f))
          m <- regmatches(n, regexpr("v[0-9]+(\\.[0-9]+)*", n))       # SILVA: v138.2
          if (length(m) > 0) return(sub("^v", "", m[1]))
          m <- regmatches(n, regexpr("_r[0-9]+", n))                   # GTDB: _r220
          if (length(m) > 0) return(sub("^_r", "r", m[1]))
          NA_character_
        }
        train_ver <- db_version(db_path)
        sp_vers   <- vapply(sp_candidates, db_version, character(1))
        sp_file   <- NULL
        if (!is.na(train_ver)) {
          exact <- sp_candidates[!is.na(sp_vers) & sp_vers == train_ver]
          if (length(exact) > 0) sp_file <- exact[1]
        }
        if (is.null(sp_file)) {
          sp_file <- sp_candidates[1]
          if (!is.na(train_ver) && length(sp_candidates) > 1) {
            cat(sprintf("  [WARN] No species file matching trainset version '%s'.\n", train_ver))
            cat(sprintf("         Using '%s' (version '%s') — species names come from a\n",
                        basename(sp_file),
                        if (is.na(sp_vers[1])) "unknown" else sp_vers[1]))
            cat("         different reference build than the genus assignments.\n")
            cat("         Available:", paste(basename(sp_candidates), collapse=", "), "\n")
          }
        } else if (length(sp_candidates) > 1) {
          cat(sprintf("  Version-matched species file (trainset v%s) out of %d candidates\n",
                      train_ver, length(sp_candidates)))
        }
        cat("  Species file :", sp_file, "\n")     # read back by provenance.py
        tryCatch({
          # ── Species assignment in a SEPARATE R process ──────────────────
          # assignTaxonomy() and addSpecies() never need their references at the
          # same moment, but inline they hold them at the same moment anyway:
          # R does not return freed memory to the OS, so the trainset is still
          # resident when the species file loads and peak becomes the SUM of the
          # two. With SILVA 144 (191.8 MB trainset + 141.3 MB species file) that
          # sum does not fit on an 8 GB laptop, and the run slows to a crawl in
          # garbage collection — measured, three times slower than v138.2 for a
          # reference only 1.4x larger.
          #
          # A child process starts with an empty heap and gives it all back on
          # exit, so peak is max(trainset, species) instead of the sum. If the
          # child cannot run for any reason we do it inline, exactly as before —
          # a missing species column is a far worse outcome than a slow one.
          sp_done <- FALSE
          sp_gave_up <- FALSE
          sp_script <- file.path(SCRIPT_DIR, "add_species.R")
          if (file.exists(sp_script) && exists("tax_species_child", mode="function")) {
            # tempdir(), not opt$output: these are scratch, and anything left in
            # the output folder ends up in what the customer receives. on.exit()
            # is not an option here — this runs at top level, where R accepts the
            # call and silently never fires it.
            sp_in  <- file.path(tempdir(), "tax_in.rds")
            sp_out <- file.path(tempdir(), "tax_out.rds")
            tryCatch({
              cat("  Running species assignment in a separate process to free the trainset...\n")
              flush.console()
              t0  <- Sys.time()
              # tax_species_child() runs it, retries a killed child with chunks,
              # and decides whether an inline retry is safe. See tax_helpers.R.
              res <- tax_species_child(tax, sp_file, sp_script,
                                       file.path(SCRIPT_DIR, "tax_helpers.R"), sp_in, sp_out)
              sp_done    <- isTRUE(res$done)
              sp_gave_up <- isTRUE(res$gave_up)
              if (sp_done) {
                tax <- res$tax
                cat(sprintf("  Species step took %.1f min\n",
                            as.numeric(difftime(Sys.time(), t0, units="mins"))))
              }
            }, error=function(e) cat("  [warn] species subprocess failed:", e$message,
                                     "- retrying inline\n"))
            suppressWarnings(file.remove(sp_in, sp_out))
          }

          if (!sp_done && !sp_gave_up) {
            # Inline fallback: the child never ran, or exited for a reason that
            # has nothing to do with memory. Never after a child was killed —
            # see tax_species_child(). tax_add_species() also strips SILVA 144's
            # "--other" genus suffix, which DADA2's matchGenera() would treat as
            # a genus mismatch and use to discard species that matched at 100%.
            if (has_tax_helpers) {
              tax <- tax_add_species(tax, sp_file)
            } else {
              gc(verbose=FALSE)
              tax <- addSpecies(tax, sp_file)
              dup_sp <- which(colnames(tax) == "Species")
              if (length(dup_sp) > 1) {
                filled  <- vapply(dup_sp, function(i) sum(!is.na(tax[, i])), integer(1))
                keep_sp <- dup_sp[which.max(filled)]
                drop_sp <- setdiff(dup_sp, keep_sp)
                cat(sprintf("  Merged %d duplicate 'Species' column(s); kept the one with %d assignment(s)\n",
                            length(drop_sp), max(filled)))
                tax <- tax[, -drop_sp, drop=FALSE]
              }
            }
          }
          # custom_report.py reads this line back and puts the file in the
          # methods paragraph. A run that gave up has no Species column, so
          # printing it here would make the report claim an assignment that
          # never happened.
          if (sp_gave_up) cat("  Species not assigned — genus-level table kept\n\n")
          else            cat("  Species added from:", basename(sp_file), "\n\n")
        }, error=function(e) cat("  Species assignment skipped:", e$message, "\n\n"))
      }
    }, error=function(e) {
      msg <- e$message
      if (grepl("cannot allocate|out of memory|memory exhausted", msg, ignore.case=TRUE)) {
        cat("  [MEMORY ERROR] Not enough RAM to load the taxonomy database.\n")
        cat("  Try: sudo fallocate -l 16G /swapfile && sudo mkswap /swapfile && sudo swapon /swapfile\n")
        cat("  Error detail:", msg, "\n\n")
      } else {
        cat("  Taxonomy warning:", msg, "\n\n")
      }
    })
  }
} else if (opt$marker %in% c("18S","18S-nema","nematode")) {
  # ── Nematode 18S: auto-detect NemaBase / PR2 database ────────
  cat("  Marker is 18S/nematode — searching NemaBase / PR2...\n")
  nema_db <- opt$nema_db
  if (nchar(nema_db) == 0 || !file.exists(nema_db)) {
    json_path <- opt$db_paths_json
    if (nchar(json_path) == 0)
      json_path <- path.expand("~/r16s-app/backend/databases/db_paths.json")
    if (file.exists(json_path)) {
      db_json <- tryCatch(jsonlite::fromJSON(json_path), error=function(e) list())
      if (!is.null(db_json$NemaBase_18S) && file.exists(db_json$NemaBase_18S))
        nema_db <- db_json$NemaBase_18S
      else if (!is.null(db_json$PR2_18S) && file.exists(db_json$PR2_18S))
        nema_db <- db_json$PR2_18S
    }
  }
  if (nchar(nema_db) > 0 && file.exists(nema_db)) {
    cat("  Using 18S database:", nema_db, "\n")
    tryCatch({
      tax <- assignTaxonomy(seqtab_nochim, nema_db, minBoot=opt$minBoot,
                            multithread=THREADS, verbose=FALSE)
      cat("  18S taxonomy assigned.\n\n")
    }, error=function(e) cat("  18S taxonomy error:", e$message, "\n"))
  } else {
    cat("  No NemaBase/PR2 database found. Run download_databases.sh\n\n")
  }
} else {
  cat("  No database file found — skipping taxonomy assignment.\n\n")
}

# ── BLAST naming (12S / CytB fish eDNA) ───────────────────────────────────────
# DADA2's naive-Bayes call is kept (taxonomy_table_dada2.csv); the BLAST call
# replaces `tax` before any table or plot is made, so every output uses it. Any
# failure leaves the DADA2 names in place and says so — never a failed run.
if (opt$tax_method %in% c("blast", "both")) {
  cat("  BLAST naming:", if (nzchar(opt$blast_db)) basename(opt$blast_db) else "(no reference)", "\n")
  if (!is.null(tax))
    tryCatch(write.csv(as.data.frame(tax), file.path(opt$output, "taxonomy_table_dada2.csv")),
             error = function(e) NULL)
  dir.create(file.path(opt$output, "blast"), showWarnings = FALSE)
  RANKS_BT <- c("Phylum","Class","Order","Family","Genus","Species")
  bt <- tryCatch({
    if (!(opt$blast_limit %in% c("fish", "vertebrates", "all")))
      stop("blast_limit must be fish, vertebrates or all")
    if (!grepl("^[0-9.]+(,[0-9.]+){4}$", opt$blast_id))
      stop("blast_id must be five % identities: species,genus,family,order,class")
    if (!nzchar(opt$blast_db) || !file.exists(opt$blast_db))
      stop("BLAST reference not installed — run: bash ~/r16s-app/download_databases.sh --fishmito")
    seqs   <- colnames(seqtab_nochim)
    bdir   <- file.path(opt$output, "blast")
    dir.create(bdir, showWarnings = FALSE)
    asv_fa <- file.path(bdir, "asv.fasta")
    writeLines(paste0(">q", seq_along(seqs), "\n", seqs), asv_fa)
    bt_py  <- file.path(dirname(SCRIPT_DIR), "blast_taxonomy.py")
    rc <- system2(opt$python, c(shQuote(bt_py), "--asv_fasta", shQuote(asv_fa), "--db", shQuote(opt$blast_db),
                               "--limit", shQuote(opt$blast_limit),
                               "--ncbi", if (toupper(opt$blast_ncbi) %in% c("TRUE", "ON", "1")) "on" else "off",
                               "--id", shQuote(opt$blast_id), "--threads", opt$threads, "--out", shQuote(bdir)))
    if (rc != 0) stop(sprintf("blast_taxonomy.py exited %d", rc))
    bt_tab <- read.csv(file.path(bdir, "taxonomy_blast.csv"), stringsAsFactors = FALSE, check.names = FALSE)
    bt_tab <- bt_tab[match(seqs, bt_tab$sequence), , drop = FALSE]
    cols <- if (!is.null(tax)) colnames(tax) else RANKS_BT
    # The DADA2 table's ranks must hold the BLAST ranks; a reference with other rank
    # names (or too few) gets the BLAST ranks themselves rather than a half-empty table.
    if (length(intersect(cols, RANKS_BT)) < 5) cols <- RANKS_BT
    m <- matrix(NA_character_, nrow = length(seqs), ncol = length(cols), dimnames = list(seqs, cols))
    for (r in intersect(cols, names(bt_tab))) {
      v <- as.character(bt_tab[[r]]); v[is.na(v) | !nzchar(v)] <- NA_character_; m[, r] <- v
    }
    # Kingdom / Domain columns of a 7-rank reference: every BLAST-named ASV is eukaryotic
    # (mitochondrial reference); an unnamed one stays NA.
    for (k in intersect(cols, c("Kingdom", "Domain")))
      m[, k] <- ifelse(!is.na(m[, "Phylum"]), "Eukaryota", NA_character_)
    cat(sprintf("  BLAST: %d of %d ASVs named to species\n", sum(!is.na(m[, ncol(m)])), nrow(m)))
    m
  }, error = function(e) {
    cat("  [warn] BLAST naming not used:", conditionMessage(e), "— keeping the DADA2 names\n")
    tryCatch(writeLines(conditionMessage(e), file.path(opt$output, "blast", "BLAST_SKIPPED.txt")),
             error = function(e2) NULL)
    NULL
  })
  if (!is.null(bt)) tax <- bt
}

# A run whose taxonomy failed used to finish as "Complete" with an empty
# taxonomy: every chart and report then showed one "Unclassified" block, and
# nothing said why. Stop here with the reason instead, keeping the denoised
# table (seqtab_nochim.rds) so the work up to this point is not lost.
if (is.null(tax)) {
  tryCatch(saveRDS(seqtab_nochim, file.path(opt$output, "seqtab_nochim.rds")),
           error = function(e) NULL)
  stop(paste0("Taxonomic assignment produced no result (database: ",
              if (nchar(opt$dbPath) > 0) opt$dbPath else "none", "). ",
              "See the taxonomy messages above — usually the database file is missing, ",
              "unreadable, or memory ran out while loading it."))
}

# PR2 (18S eukaryotes): a name PR2 gives a rank it leaves undefined ("Chlorophyta_X", "_XX")
# and "Genus_sp." are not taxa — set to NA so every table and figure shows them as
# "<higher rank> unidentified"; species "Genus_epithet" are written "Genus epithet".
if (!is.null(tax) && any(c("Supergroup", "Subdivision") %in% colnames(tax))) {
  ph <- grepl("_X+$", tax) | grepl("_sp\\.?$", tax, ignore.case = TRUE)
  tax[ph] <- NA
  if ("Species" %in% colnames(tax)) tax[, "Species"] <- gsub("_", " ", tax[, "Species"])
  cat(sprintf("  PR2 names: %d placeholder name(s) ('_X', 'Genus_sp.') set to NA\n", sum(ph, na.rm = TRUE)))
}

# ═══════════════════════════════════════════════════════════════
#  POST-TAXONOMY QC — off-target (host) detection + decontamination
# ═══════════════════════════════════════════════════════════════
# Reads per sample BEFORE any ASV-level filtering. read_tracking's "nonchim"
# column must keep meaning "reads surviving chimera removal" even when the
# steps below drop ASVs, otherwise the tracking table silently changes
# definition depending on which options were enabled.
nonchim_prefilter <- rowSums(seqtab_nochim)
sample_names_all  <- sample_names   # before decontam may drop control samples
qc_report <- list()

# ── Off-target / host contamination ──────────────────────────
# "Universal" primers are not perfectly specific: 16S primers routinely
# co-amplify host mitochondrial and chloroplast rRNA, and with animal tissue
# they can pull in host nuclear/mitochondrial rDNA that SILVA can only place
# as Kingdom=Eukaryota with every lower rank NA. Those reads are real
# sequence, they pass every quality filter, and they inflate the read count
# while contributing nothing to the microbial profile — so without an
# explicit check the only symptom is a stubbornly high "Unclassified" bar
# that looks like a database problem rather than a primer-specificity one.
if (!is.null(tax)) {
  tryCatch({
    asv_reads_qc <- colSums(seqtab_nochim)
    total_qc     <- sum(asv_reads_qc)
    king_col <- which(colnames(tax) %in% c("Kingdom","Domain"))
    fam_col  <- which(colnames(tax) == "Family")
    ord_col  <- which(colnames(tax) == "Order")

    kingdom_vec <- if (length(king_col) > 0) tax[, king_col[1]] else rep(NA_character_, nrow(tax))
    family_vec  <- if (length(fam_col)  > 0) tax[, fam_col[1]]  else rep(NA_character_, nrow(tax))
    order_vec   <- if (length(ord_col)  > 0) tax[, ord_col[1]]  else rep(NA_character_, nrow(tax))

    target_kingdoms <- if (opt$marker %in% c("18S","18S-nema","nematode","12S","COX1"))
      c("Eukaryota") else c("Bacteria","Archaea")

    is_offtarget_kingdom <- !is.na(kingdom_vec) & !(kingdom_vec %in% target_kingdoms)
    # Scan EVERY rank for the organelle labels, not just Family/Order. Which
    # column they land in depends on how deep the reference's ranks go: with
    # SILVA 138.x "Mitochondria" is a Family, but under SILVA 144's extra
    # Kingdom rank the same label shifts a column across. Checking two fixed
    # columns reported 0% off-target on a sample that was in fact 42%
    # mitochondrial — the single most important number on the whole run.
    organelle_labels <- c("Mitochondria","Chloroplast")
    is_organelle <- Reduce(`|`, lapply(seq_len(ncol(tax)), function(j) {
      v <- tax[, j]
      !is.na(v) & v %in% organelle_labels
    }), init = rep(FALSE, nrow(tax)))
    # A reference without a Kingdom/Domain rank (MIDORI2 starts at phylum) was reported as
    # "100% no kingdom assigned"; its top rank is what says whether an ASV was named at all.
    top_rank <- if (length(king_col) > 0) colnames(tax)[king_col[1]] else colnames(tax)[1]
    top_vec  <- if (length(king_col) > 0) kingdom_vec else tax[, 1]
    is_unassigned <- is.na(top_vec)
    is_offtarget  <- is_offtarget_kingdom | is_organelle

    kingdom_tbl <- tapply(asv_reads_qc,
                          ifelse(is.na(top_vec), "Unassigned", top_vec), sum)
    cat(sprintf("── Taxonomy QC: reads by %s ──────────────────────────────\n", top_rank))
    for (k in names(sort(kingdom_tbl, decreasing=TRUE))) {
      cat(sprintf("  %-14s %8d reads  (%5.1f%%)\n", k, kingdom_tbl[[k]],
                  kingdom_tbl[[k]] / max(total_qc, 1) * 100))
    }
    off_reads   <- sum(asv_reads_qc[is_offtarget])
    org_reads   <- sum(asv_reads_qc[is_organelle])
    unass_reads <- sum(asv_reads_qc[is_unassigned])
    off_pct     <- off_reads   / max(total_qc, 1) * 100
    org_pct     <- org_reads   / max(total_qc, 1) * 100
    unass_pct   <- unass_reads / max(total_qc, 1) * 100

    cat(sprintf("  Non-target (off-target kingdom + organelle): %d reads (%.1f%%)\n",
                off_reads, off_pct))
    cat(sprintf("  Organelle (Mitochondria/Chloroplast):        %d reads (%.1f%%)\n",
                org_reads, org_pct))
    cat(sprintf("  No %-9s assigned:                       %d reads (%.1f%%)\n",
                tolower(top_rank), unass_reads, unass_pct))

    if (off_pct >= opt$offtarget_warn_pct) {
      cat("\n  [WARNING] A large share of reads are NOT from the target group.\n")
      cat("  This is a primer-specificity problem, not a database problem:\n")
      cat("  the primers co-amplified host or organelle DNA, so those reads\n")
      cat("  cannot be classified further no matter which reference is used.\n")
      cat("  Options: (1) re-run with 'Remove non-target ASVs' enabled to drop\n")
      cat("  them, (2) use host-blocking primers (PNA clamp) at the PCR step,\n")
      cat("  or (3) accept the lower effective depth for the microbial fraction.\n")
      cat(sprintf("OFFTARGET_WARN:%s\n",
          toJSON(list(pct=round(off_pct,2), reads=off_reads,
                      organelle_pct=round(org_pct,2),
                      unassigned_pct=round(unass_pct,2)), auto_unbox=TRUE)))
    }
    cat("\n")

    qc_report$kingdom_reads <- as.list(kingdom_tbl)
    qc_report$offtarget     <- list(
      reads = off_reads, pct = round(off_pct, 2),
      organelle_reads = org_reads, organelle_pct = round(org_pct, 2),
      unassigned_reads = unass_reads, unassigned_pct = round(unass_pct, 2),
      target_kingdoms = target_kingdoms,
      warn_threshold_pct = opt$offtarget_warn_pct,
      warned = off_pct >= opt$offtarget_warn_pct,
      removed = FALSE
    )

    # ── Optional removal ────────────────────────────────────────
    if (isTRUE(opt$filter_offtarget) && any(is_offtarget)) {
      keep <- !is_offtarget
      if (sum(keep) == 0) {
        cat("  [skip] Removing non-target ASVs would leave nothing — keeping all.\n\n")
      } else {
        n_before <- ncol(seqtab_nochim)
        seqtab_nochim <- seqtab_nochim[, keep, drop=FALSE]
        tax           <- tax[keep, , drop=FALSE]
        cat(sprintf("  Removed %d non-target ASV(s) (%d reads); %d ASVs remain.\n\n",
                    n_before - sum(keep), off_reads, sum(keep)))
        qc_report$offtarget$removed     <- TRUE
        qc_report$offtarget$asvs_removed <- n_before - sum(keep)
      }
    }
  }, error=function(e) cat("  [skip] Taxonomy QC:", e$message, "\n\n"))
}

# ── decontam: remove reagent/kit contaminants using controls ──
# Low-biomass samples are routinely dominated by DNA that came from the
# extraction kit and PCR reagents rather than the specimen (Sphingomonas,
# Ralstonia, Methylobacterium and friends). The only way to tell those apart
# from real low-abundance taxa is a blank/negative control processed
# alongside the samples, so this only runs when the user marks one.
if (!identical(opt$decontam, "none") && nchar(trimws(opt$control_samples)) > 0) {
  cat("── decontam: reagent contaminant removal ──────────────────────\n")
  tryCatch({
    if (!requireNamespace("decontam", quietly=TRUE)) {
      cat("  [skip] decontam package not installed.\n")
      cat("  Install: Rscript -e \"BiocManager::install('decontam')\"\n\n")
    } else {
      ctrl_ids <- trimws(strsplit(opt$control_samples, ",")[[1]])
      ctrl_ids <- ctrl_ids[nchar(ctrl_ids) > 0]
      is_neg     <- rownames(seqtab_nochim) %in% ctrl_ids
      # Capture the names now — seqtab_nochim gets subset further down, after
      # which rownames(...)[is_neg] no longer lines up and the report would
      # record the controls as empty.
      ctrl_names <- rownames(seqtab_nochim)[is_neg]
      cat("  Negative controls:", paste(ctrl_names, collapse=", "), "\n")

      if (sum(is_neg) == 0) {
        cat("  [skip] None of the named controls match a sample in this run.\n")
        cat("  Named:", paste(ctrl_ids, collapse=", "), "\n")
        cat("  Samples:", paste(rownames(seqtab_nochim), collapse=", "), "\n\n")
      } else if (sum(!is_neg) == 0) {
        cat("  [skip] Every sample is marked as a control — nothing left to clean.\n\n")
      } else {
        method <- if (opt$decontam %in% c("prevalence","frequency","combined"))
          opt$decontam else "prevalence"
        if (method != "prevalence") {
          cat(sprintf("  Note: '%s' needs DNA concentrations; using 'prevalence'.\n", method))
          method <- "prevalence"
        }
        ctm <- decontam::isContaminant(seqtab_nochim, neg=is_neg,
                                       method=method, threshold=opt$decontam_threshold)
        n_contam <- sum(ctm$contaminant, na.rm=TRUE)
        contam_reads <- sum(colSums(seqtab_nochim)[which(ctm$contaminant)])
        cat(sprintf("  Flagged %d contaminant ASV(s) (%d reads) at threshold %.2f\n",
                    n_contam, contam_reads, opt$decontam_threshold))

        if (n_contam > 0 && !is.null(tax)) {
          cg <- tax[which(ctm$contaminant), which(colnames(tax) == "Genus")]
          cg <- unique(cg[!is.na(cg)])
          if (length(cg) > 0)
            cat("  Contaminant genera:", paste(head(cg, 15), collapse=", "),
                if (length(cg) > 15) sprintf("(+%d more)", length(cg) - 15) else "", "\n")
        }

        tryCatch(write.csv(ctm, file.path(opt$output, "decontam_scores.csv")),
                 error=function(e) invisible(NULL))

        keep_c <- !(ctm$contaminant %in% TRUE)
        # Drop the control samples too — they exist to calibrate the filter,
        # not to be analysed as if they were specimens.
        if (sum(keep_c) > 0) {
          seqtab_nochim <- seqtab_nochim[!is_neg, keep_c, drop=FALSE]
          if (!is.null(tax)) tax <- tax[keep_c, , drop=FALSE]
          # Some ASVs may now be absent from every remaining sample
          nonzero <- colSums(seqtab_nochim) > 0
          if (any(!nonzero) && sum(nonzero) > 0) {
            seqtab_nochim <- seqtab_nochim[, nonzero, drop=FALSE]
            if (!is.null(tax)) tax <- tax[nonzero, , drop=FALSE]
          }
          sample_names      <- rownames(seqtab_nochim)
          cat(sprintf("  Removed %d contaminant ASV(s) and %d control sample(s).\n",
                      n_contam, sum(is_neg)))
          cat(sprintf("  Remaining: %d samples x %d ASVs\n\n",
                      nrow(seqtab_nochim), ncol(seqtab_nochim)))
          qc_report$decontam <- list(method=method, threshold=opt$decontam_threshold,
                                     contaminant_asvs=n_contam,
                                     contaminant_reads=contam_reads,
                                     controls=ctrl_names,
                                     applied=TRUE)
        } else {
          cat("  [skip] Every ASV was flagged — threshold is too aggressive.\n\n")
        }
      }
    }
  }, error=function(e) cat("  [skip] decontam:", e$message, "\n\n"))
}

if (length(qc_report) > 0) {
  tryCatch(write(toJSON(qc_report, auto_unbox=TRUE, null="null"),
                 file.path(opt$output, "qc_report.json")),
           error=function(e) invisible(NULL))
}

# ── Save Results ──────────────────────────────────────────────
prog(88, "Step 6/8 — Saving results & CSV tables...")
cat("Saving results...\n")

# ASV table
asv_df          <- as.data.frame(t(seqtab_nochim))
asv_df$sequence <- rownames(asv_df)
write.csv(asv_df, file.path(opt$output, "asv_table.csv"), row.names=FALSE)

# Read tracking
# "nonchim" uses the counts captured BEFORE the QC steps above, so the column
# keeps meaning "reads surviving chimera removal" regardless of whether
# off-target filtering or decontam was enabled. When those steps did drop
# something, an extra "after_qc" column reports what is actually left, rather
# than quietly redefining "nonchim".
if (is_single) {
  track <- cbind(
    out,
    sapply(dadaFs, function(d) sum(d$denoised)),
    nonchim_prefilter
  )
  colnames(track) <- c("input","filtered","denoised","nonchim")
} else {
  track <- cbind(
    out,
    sapply(dadaFs, function(d) sum(d$denoised)),
    sapply(dadaRs, function(d) sum(d$denoised)),
    sapply(mergers, function(m) sum(m$abundance[m$accept])),
    nonchim_prefilter
  )
  colnames(track) <- c("input","filtered","denoisedF","denoisedR","merged","nonchim")
}
rownames(track) <- sample_names_all

after_qc <- rowSums(seqtab_nochim)
if (!identical(as.numeric(after_qc[sample_names_all]),
               as.numeric(track[, "nonchim"])) ||
    length(after_qc) != length(sample_names_all)) {
  track <- cbind(track, after_qc = as.numeric(after_qc[sample_names_all]))
  rownames(track) <- sample_names_all
}
write.csv(as.data.frame(track), file.path(opt$output, "read_tracking.csv"))

# Taxonomy table + summary JSON
tax_summary_list <- list()
if (!is.null(tax)) {
  write.csv(as.data.frame(tax), file.path(opt$output, "taxonomy_table.csv"))
  # colSums(seqtab_nochim) = reads per ASV — matches tax rows (ASVs)
  asv_counts <- colSums(seqtab_nochim)
  for (lvl in c("Phylum","Class","Order","Family","Genus")) {
    col_idx <- which(colnames(tax) == lvl)
    if (length(col_idx) > 0) {
      taxon_vec <- tax[, col_idx]
      not_na    <- !is.na(taxon_vec) & taxon_vec != ""
      if (sum(not_na) == 0) next
      tbl   <- sort(tapply(asv_counts[not_na], taxon_vec[not_na], sum), decreasing=TRUE)
      total <- sum(tbl)
      tax_summary_list[[lvl]] <- lapply(names(tbl), function(n) {
        list(name=n, abundance=round(as.numeric(tbl[n])/total*100, 2))
      })
    }
  }
  write(toJSON(tax_summary_list, auto_unbox=TRUE),
        file.path(opt$output, "taxonomy_summary.json"))
}

# Summary JSON
summary_data <- list(
  marker       = opt$marker,
  database     = opt$taxDatabase,
  n_samples    = nrow(seqtab_nochim),
  n_asvs       = ncol(seqtab_nochim),
  total_reads  = sum(seqtab_nochim),
  has_taxonomy = !is.null(tax),
  output_files = list.files(opt$output, full.names=FALSE),
  status       = "completed"
)
write(toJSON(summary_data, auto_unbox=TRUE), file.path(opt$output, "summary.json"))

# ── The community only, from here on ─────────────────────────────────────────
# asv_table.csv and taxonomy_table.csv above hold every ASV. The figures, diversity and tests below are of the
# community, as in the report: host organelle and off-target ASVs are set aside (tax_set_aside, plot_helpers.R).
seqtab_every <- seqtab_nochim
names_every  <- sample_names
if (!is.null(tax) && exists("tax_set_aside", mode="function")) {
  tryCatch({
    off_ <- tax_set_aside(tax, opt$marker)
    tax_set_aside_mark(opt$output, sum(off_))
    if (any(off_)) {
      st_   <- seqtab_nochim[, !off_, drop=FALSE]
      gone_ <- rownames(st_)[rowSums(st_) == 0]
      cat(sprintf("Set aside from the figures: %d host organelle / off-target ASVs, %.0f reads (%.1f%%)\n",
                  sum(off_), sum(seqtab_nochim) - sum(st_), 100 * (1 - sum(st_) / max(1, sum(seqtab_nochim)))))
      if (length(gone_)) {
        cat("  Left out of the figures, nothing but host / off-target reads:", paste(gone_, collapse=", "), "\n")
        st_ <- st_[!(rownames(st_) %in% gone_), , drop=FALSE]
      }
      if (nrow(st_) > 0) {
        tax           <- tax[!off_, , drop=FALSE]
        seqtab_nochim <- st_
        sample_names  <- rownames(st_)
      }
    }
  }, error=function(e) cat("  [skip] setting host reads aside:", e$message, "\n"))
}

prog(92, "Step 7/8 — Generating taxonomy & report plots...")
cat("Generating plots...\n")
# (has_ggplot2/has_reshape2/has_vegan/has_ape/has_pheatmap/has_scales are
# declared near the top of the script now — see the note there.)

# ── Palette helpers ────────────────────────────────────────────
palette20 <- c("#e74c3c","#e67e22","#f1c40f","#2ecc71","#1abc9c",
               "#3498db","#9b59b6","#e91e63","#00bcd4","#8bc34a",
               "#ff5722","#607d8b","#795548","#ffc107","#03a9f4",
               "#4caf50","#673ab7","#ff9800","#009688","#9e9e9e")

# Extended palette for large taxon sets (top 50)
make_pal <- function(n) {
  base <- c(palette20,
            "#a52a2a","#5f9ea0","#d2691e","#6495ed","#dc143c",
            "#00ced1","#ff8c00","#9400d3","#32cd32","#ff1493",
            "#1e90ff","#ffd700","#adff2f","#ff6347","#40e0d0",
            "#ee82ee","#f5deb3","#00ff7f","#87ceeb","#dda0dd",
            "#b0c4de","#ffb6c1","#7b68ee","#20b2aa","#f08080",
            "#e0ffff","#fafad2","#d3d3d3","#90ee90","#ffb347")
  pal <- rep(base, length.out=n)
  pal[seq_len(n)]
}

n_samp    <- nrow(seqtab_nochim)
track_cols <- setNames(make_pal(length(names_every)), names_every)    # read tracking shows every sample
samp_cols  <- track_cols[sample_names]

# ── Load metadata (if provided) ────────────────────────────────
meta_df   <- NULL
group_vec <- NULL   # named char vector: sample → primary group value
group_pal <- NULL   # named colour vector: primary group → colour
grp_col   <- NULL   # column name of primary group

if (!is.null(opt$metadata) && nchar(opt$metadata) > 0 && file.exists(opt$metadata)) {
  tryCatch({
    meta_df <- read.csv(opt$metadata, stringsAsFactors=FALSE)
    sid_col <- names(meta_df)[tolower(names(meta_df)) %in% c("sampleid","sample_id","sample","#sampleid")][1]
    if (!is.na(sid_col)) {
      rownames(meta_df) <- trimws(as.character(meta_df[[sid_col]]))
      meta_df <- meta_df[sample_names, , drop=FALSE]
    } else {
      rownames(meta_df) <- sample_names
    }
    grp_col <- names(meta_df)[tolower(names(meta_df)) %in% c("group","treatment","grp")][1]
    if (!is.na(grp_col)) {
      grp_vals <- trimws(as.character(meta_df[[grp_col]]))
      grp_vals[is.na(grp_vals)] <- ""
      if (any(nchar(grp_vals) > 0)) {
        group_vec <- setNames(grp_vals, sample_names)
        groups    <- unique(group_vec[nchar(group_vec) > 0])
        group_pal <- setNames(palette20[seq_along(groups)], groups)
        cat("  Metadata loaded:", nrow(meta_df), "samples,",
            length(groups), "group(s):", paste(groups, collapse=", "), "\n")
      } else {
        cat("  Metadata loaded but no Group values — using sample colours.\n")
      }
    } else {
      cat("  Metadata loaded but no Group column — using sample colours.\n")
    }
  }, error=function(e) cat("  [metadata] Could not load:", e$message, "\n"))
} else {
  cat("  No metadata provided — all samples treated as one group.\n")
}

# ── Detect ALL categorical metadata columns ────────────────────
# meta_cols: named list col_name → named char vector (sample → value)
# meta_pals: named list col_name → named colour vector (group → colour)
meta_cols <- list()
meta_pals <- list()

if (!is.null(meta_df)) {
  skip_pat <- c("sampleid","sample_id","sample","#sampleid")
  for (i in seq_along(names(meta_df))) {
    col <- names(meta_df)[i]
    if (tolower(col) %in% skip_pat) next
    vals <- trimws(as.character(meta_df[[col]]))
    vals[vals == "NA" | is.na(vals)] <- ""
    n_uniq <- length(unique(vals[nchar(vals) > 0]))
    # Keep as grouping if 2–20 unique values and not all unique (i.e., not a row-ID).
    #
    # The "not all unique" rule is there to reject ID-like and free-text columns
    # we are only GUESSING are groupings. It must not reject the column the user
    # explicitly named Group/Treatment/Grp: a one-sample-per-group design (four
    # samples, four conditions — U2BI-139) is a real design, and under the old
    # rule n_uniq == n_samp silently dropped it, so the group-mean stacked bars,
    # prevalence-by-group, annotated taxonomy heatmaps and per-column PCoA were
    # all skipped for exactly the grouping the user had asked for. A declared
    # column is a declaration; the heuristic stays in force for every other one.
    #
    # This does not make a test appear: perm_feasible() still refuses PERMANOVA
    # and betadisper at one sample per group, and beta_stats.txt still says so.
    is_declared <- !is.na(grp_col) && identical(col, grp_col)
    if (n_uniq >= 2 && n_uniq <= 20 && (n_uniq < n_samp || is_declared)) {
      gv  <- setNames(vals, sample_names)
      lvs <- unique(gv[nchar(gv) > 0])
      # Offset colours so each column gets a visually distinct palette
      offset <- (length(meta_cols) * 7) %% length(palette20)
      gp <- setNames(palette20[(seq_along(lvs) + offset - 1) %% length(palette20) + 1], lvs)
      meta_cols[[col]] <- gv
      meta_pals[[col]] <- gp
      cat("  Grouping column detected:", col, "(", n_uniq, "levels:", paste(lvs, collapse=", "), ")\n")
    }
  }
  cat("  Total grouping columns:", length(meta_cols), "\n")
}

# Helper: colour per sample (by primary group if available, else by sample)
point_col <- if (!is.null(group_vec) && !is.null(group_pal)) {
  gv_clean <- group_vec
  gv_clean[!gv_clean %in% names(group_pal)] <- names(group_pal)[1]
  setNames(group_pal[gv_clean], sample_names)
} else {
  samp_cols
}

# ═══════════════════════════════════════════════════════════════
#  HELPER FUNCTIONS
# ═══════════════════════════════════════════════════════════════

# Build sample × taxon relative-abundance matrix (%) — top_n taxa
make_tax_mat <- function(level, top_n=50) {
  if (is.null(tax)) return(NULL)
  col_idx <- which(colnames(tax) == level)
  if (length(col_idx) == 0) return(NULL)
  taxa_vec <- tax[, col_idx]
  taxa_vec <- if (has_plot_helpers) tax_clean_labels(taxa_vec) else {
    v <- sub("^[a-z]__", "", as.character(taxa_vec))
    v[is.na(v) | trimws(v) == ""] <- "Unclassified"; v
  }
  taxa_uniq <- unique(taxa_vec)
  mat <- sapply(taxa_uniq, function(t)
    rowSums(seqtab_nochim[, taxa_vec == t, drop=FALSE]))
  if (is.null(dim(mat))) mat <- matrix(mat, nrow=1, dimnames=list(sample_names, taxa_uniq))
  mat <- mat[, order(colSums(mat), decreasing=TRUE), drop=FALSE]
  if (ncol(mat) > top_n) {
    other <- rowSums(mat[, (top_n+1):ncol(mat), drop=FALSE])
    mat   <- cbind(mat[, 1:top_n, drop=FALSE], Other=other)
  }
  pct <- sweep(mat, 1, rowSums(mat), "/") * 100
  pct[is.nan(pct)] <- 0
  pct
}

# Stacked bar plot (ggplot2 or base-R fallback)
tax_stacked_bar <- function(pct_mat, title_str, outfile,
                             x_labels=NULL, x_title="Sample") {
  if (is.null(pct_mat)) return(invisible(NULL))
  n_taxa <- ncol(pct_mat)
  n_x    <- nrow(pct_mat)
  # Columns already arrive ordered by decreasing abundance with "Other" last,
  # which is the shared draw order; only the colours and the stack direction
  # needed to change to match the interactive chart.
  cols_t <- if (has_plot_helpers) unname(tax_colors(colnames(pct_mat))) else make_pal(n_taxa)
  if (is.null(x_labels)) x_labels <- rownames(pct_mat)

  if (has_ggplot2 && has_reshape2) {
    df <- as.data.frame(pct_mat)
    df[[x_title]] <- factor(x_labels, levels=x_labels)
    long <- reshape2::melt(df, id.vars=x_title, variable.name="Taxon", value.name="Pct")
    long$Taxon <- factor(long$Taxon, levels=colnames(pct_mat))
    p <- ggplot2::ggplot(long, ggplot2::aes(x=.data[[x_title]], y=Pct, fill=Taxon)) +
      # reverse=TRUE puts the FIRST level at the bottom. ggplot2 defaults to the
      # first level on top, Plotly to the first trace on the bottom — without
      # this the PDF is a vertical mirror of the same chart on screen.
      ggplot2::geom_bar(stat="identity", position=ggplot2::position_stack(reverse=TRUE)) +
      ggplot2::scale_fill_manual(values=setNames(cols_t, colnames(pct_mat))) +
      ggplot2::guides(fill=ggplot2::guide_legend(reverse=TRUE)) +
      ggplot2::labs(title=title_str, x=x_title, y="Relative Abundance (%)") +
      ggplot2::theme_bw(base_size=11) +
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45, hjust=1),
                     legend.text=ggplot2::element_text(size=7),
                     legend.key.size=ggplot2::unit(0.35,"cm"),
                     legend.title=ggplot2::element_text(size=9))
    w <- max(7, n_x * 1.1 + 4)
    h <- max(6, ceiling(n_taxa / 4) * 0.4 + 5)
    ggplot2::ggsave(outfile, p, width=w, height=h, device="pdf", limitsize=FALSE)
  } else {
    w <- max(9, n_x * 1.1 + 4)
    pdf(outfile, width=w, height=6)
    par(mar=c(8, 5, 3, max(8, max(nchar(colnames(pct_mat))) * 0.5)), xpd=TRUE)
    barplot(t(pct_mat), beside=FALSE, col=cols_t, border=NA,
            main=title_str, ylab="Relative Abundance (%)",
            names.arg=x_labels, las=2, cex.names=0.8, ylim=c(0,100))
    legend(par("usr")[2]*1.02, par("usr")[4], legend=rev(colnames(pct_mat)),
           fill=rev(cols_t), bty="n", cex=0.65, xpd=TRUE)
    dev.off()
  }
  cat("  ", basename(outfile), "\n", sep="")
}

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 1 — READ TRACKING LINE PLOT
# ═══════════════════════════════════════════════════════════════
tryCatch({
  track_df   <- as.data.frame(track)
  step_names <- colnames(track_df)

  if (has_ggplot2 && has_reshape2) {
    df <- track_df; df$Sample <- rownames(df)
    long <- reshape2::melt(df, id.vars="Sample", variable.name="Step", value.name="Reads")
    long$Step <- factor(long$Step, levels=step_names)
    p <- ggplot2::ggplot(long, ggplot2::aes(x=Step, y=Reads, group=Sample, colour=Sample)) +
      ggplot2::geom_line(linewidth=1) +
      ggplot2::geom_point(size=3) +
      ggplot2::scale_colour_manual(values=track_cols) +
      ggplot2::labs(title="Read Counts Through Pipeline Steps",
                    x="Pipeline Step", y="Number of Reads") +
      ggplot2::theme_bw(base_size=11) +
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=30, hjust=1))
    ggplot2::ggsave(file.path(opt$output, "read_tracking_plot.pdf"),
                    p, width=9, height=5, device="pdf")
  } else {
    pdf(file.path(opt$output, "read_tracking_plot.pdf"), width=9, height=5)
    par(mar=c(7,5,3,2))
    matplot(t(track_df), type="b", lty=1, pch=16, lwd=2, col=track_cols, xaxt="n",
            main="Read Counts Through Pipeline Steps",
            ylab="Number of Reads", xlab="")
    axis(1, at=seq_along(step_names), labels=step_names, las=2, cex.axis=0.85)
    if (n_samp > 1) legend("topright", legend=sample_names,
                            col=track_cols, lty=1, lwd=2, pch=16, bty="n", cex=0.8)
    dev.off()
  }
  cat("  read_tracking_plot.pdf\n")
}, error=function(e) cat("  [skip] read_tracking plot:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 2 — QC READ-COUNT BOXPLOT
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (n_samp >= 3) {
    track_df2 <- as.data.frame(track)
    if (has_ggplot2 && has_reshape2) {
      df <- track_df2; df$Sample <- rownames(df)
      long <- reshape2::melt(df, id.vars="Sample", variable.name="Step", value.name="Reads")
      long$Step <- factor(long$Step, levels=colnames(track_df2))
      long$SampleCol <- track_cols[long$Sample]
      p <- ggplot2::ggplot(long, ggplot2::aes(x=Step, y=Reads)) +
        ggplot2::geom_boxplot(fill="#3b82f620", outlier.shape=NA) +
        ggplot2::geom_jitter(ggplot2::aes(colour=Sample), width=0.15, size=2.5) +
        ggplot2::scale_colour_manual(values=track_cols) +
        ggplot2::scale_y_continuous(
          labels = if (has_scales) scales::label_comma() else function(x) format(x, big.mark=",", scientific=FALSE)
        ) +
        ggplot2::labs(title="Read Count Distribution Per Pipeline Step",
                      x="Pipeline Step", y="Read Count") +
        ggplot2::theme_bw(base_size=11) +
        ggplot2::theme(axis.text.x=ggplot2::element_text(angle=30, hjust=1))
      ggplot2::ggsave(file.path(opt$output, "qc_readcount_boxplot.pdf"),
                      p, width=9, height=5, device="pdf")
      cat("  qc_readcount_boxplot.pdf\n")
    }
  }
}, error=function(e) cat("  [skip] QC boxplot:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 3 — ASV LENGTH DISTRIBUTION
# ═══════════════════════════════════════════════════════════════
tryCatch({
  seq_lens <- nchar(colnames(seqtab_nochim))
  med_len  <- median(seq_lens)

  if (has_ggplot2) {
    df <- data.frame(Length=seq_lens)
    p  <- ggplot2::ggplot(df, ggplot2::aes(x=Length)) +
      ggplot2::geom_histogram(bins=50, fill="#3b82f6", colour="white", linewidth=0.3) +
      ggplot2::geom_vline(xintercept=med_len, colour="#ef4444", linetype="dashed", linewidth=1) +
      ggplot2::annotate("text", x=med_len+2, y=Inf,
                        label=paste("Median:", med_len, "bp"),
                        colour="#ef4444", vjust=2, hjust=0, size=3.5) +
      ggplot2::labs(title="ASV Length Distribution",
                    x="Sequence Length (bp)", y="Number of ASVs") +
      ggplot2::theme_bw(base_size=11)
    ggplot2::ggsave(file.path(opt$output, "asv_length_distribution.pdf"),
                    p, width=7, height=4, device="pdf")
  } else {
    pdf(file.path(opt$output, "asv_length_distribution.pdf"), width=7, height=4)
    par(mar=c(4,4,3,1))
    hist(seq_lens, breaks=50, main="ASV Length Distribution",
         xlab="Sequence Length (bp)", ylab="Number of ASVs",
         col="#3b82f6", border="white", las=1)
    abline(v=med_len, col="#ef4444", lwd=2, lty=2)
    legend("topright", legend=paste("Median:", med_len, "bp"),
           col="#ef4444", lty=2, lwd=2, bty="n")
    dev.off()
  }
  cat("  asv_length_distribution.pdf\n")
}, error=function(e) cat("  [skip] ASV length:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  MERGE-CEILING QC — is truncLen clipping the amplicon?
#
#  mergePairs() needs minOverlap (12) bases of overlap, so the longest insert
#  that can possibly merge is truncLen_F + truncLen_R - 12. Anything longer is
#  silently discarded: no error, no warning, just missing reads. The tell is
#  that the longest surviving ASV lands exactly on that number.
#
#  This cost a real V3-V4 run twice. At 230/200 the ceiling was 418 and the
#  longest ASV was 418 — a standard ~429 bp V3-V4 insert could not merge AT
#  ALL, so only short host-mitochondrial amplicons got through and the sample
#  looked like it was mostly dog DNA. At 230/225 the ceiling moved to 443 and
#  the longest ASV was 443, still pinned.
#
#  filterAndTrim() also DISCARDS any read shorter than truncLen, so the window
#  has a floor as well: an ASV set whose minimum equals truncLen_F is being cut
#  from below. Both edges are checked here.
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (exists("seqtab_nochim") && !is.null(seqtab_nochim) && ncol(seqtab_nochim) > 0 &&
      opt$truncLen_F > 0 && opt$truncLen_R > 0) {
    MIN_OVERLAP <- 12
    lens    <- nchar(colnames(seqtab_nochim))
    abund   <- colSums(seqtab_nochim)
    ceil    <- opt$truncLen_F + opt$truncLen_R - MIN_OVERLAP
    floor_  <- opt$truncLen_F
    TOL     <- 2
    hit_top <- max(lens) >= ceil - TOL
    hit_bot <- min(lens) <= floor_ + TOL

    if (hit_top || hit_bot) {
      near_top <- sum(abund[lens >= ceil - 10])
      pct_top  <- 100 * near_top / sum(abund)
      cat("\n")
      cat("  ┌─ MERGE-CEILING WARNING ─────────────────────────────────────\n")
      cat(sprintf("  │ truncLen  F=%d  R=%d  ->  mergeable range %d - %d bp\n",
                  opt$truncLen_F, opt$truncLen_R, floor_, ceil))
      cat(sprintf("  │ ASVs observed                      %d - %d bp\n", min(lens), max(lens)))
      if (hit_top)
        cat(sprintf("  │ ** longest ASV sits ON the ceiling — longer amplicons\n  │    could not merge and were discarded (%.0f reads, %.1f%%,\n  │    are within 10 bp of the edge)\n",
                    near_top, pct_top))
      if (hit_bot)
        cat("  │ ** shortest ASV sits ON truncLen_F — reads shorter than\n  │    this were dropped by filterAndTrim()\n")
      # The highest truncLen this library can actually carry. Measured from the
      # trimmed reads by the truncLen QC at the start of the run; the old
      # "250 - primer length" arithmetic is only a fallback for runs where that
      # measurement did not happen (single-end, or qc_helpers.R missing), and it
      # is labelled as an estimate so nobody acts on it as if it were measured.
      measured <- exists("QC_MAX_TRUNC_F") && exists("QC_MAX_TRUNC_R")
      if (measured) {
        max_f <- get("QC_MAX_TRUNC_F"); max_r <- get("QC_MAX_TRUNC_R")
        src   <- "measured from the trimmed reads"
      } else {
        max_f <- 250 - nchar(opt$primer_f); max_r <- 250 - nchar(opt$primer_r)
        src   <- "ESTIMATED from read length minus primer length — not measured"
      }
      best_ceil <- max_f + max_r - MIN_OVERLAP
      at_max    <- best_ceil <= ceil

      if (measured && best_ceil < ceil) {
        # truncLen was kept above what every sample carries (Continue anyway at
        # the truncLen checkpoint): raising it is not the fix, it drops samples
        cat(sprintf("  │ truncLen F=%d R=%d is ABOVE what every sample carries (F=%d R=%d, %s):\n",
                    opt$truncLen_F, opt$truncLen_R, max_f, max_r, src))
        cat("  │    the samples with shorter reads were dropped at filtering. Raising it\n  │    would drop more; the amplicon is longer than those samples' reads can span.\n")
      } else if (at_max) {
        cat(sprintf("  │ truncLen is already at this library's maximum (%s):\n  │    F=%d R=%d -> ceiling %d bp. It CANNOT be raised.\n",
                    src, max_f, max_r, best_ceil))
        cat("  │ The amplicon is simply longer than these reads can span.\n")
        cat("  │ Fixing it needs a shorter amplicon or longer reads — not a\n  │    settings change. Report the clipping as a known limit.\n")
      } else {
        cat(sprintf("  │ Highest truncLen this library supports (%s):\n  │    truncLen_F=%d truncLen_R=%d -> ceiling %d bp.\n",
                    src, max_f, max_r, best_ceil))
        cat("  │ Raising truncLen_R usually needs maxEE_R raised too, since\n  │    the last bases of R2 are the lowest quality.\n")
      }
      cat("  └─────────────────────────────────────────────────────────────\n\n")
      cat(sprintf(paste0('MERGE_CEILING_WARN: {"truncLen_F":%d,"truncLen_R":%d,"ceiling":%d,',
                         '"floor":%d,"max_asv":%d,"min_asv":%d,"clipped_top":%s,"clipped_bottom":%s,',
                         '"near_edge_reads":%d,"near_edge_pct":%.2f,"suggest_F":%d,"suggest_R":%d,',
                         '"suggest_ceiling":%d,"at_max":%s,"measured":%s}\n'),
                  opt$truncLen_F, opt$truncLen_R, ceil, floor_, max(lens), min(lens),
                  tolower(as.character(hit_top)), tolower(as.character(hit_bot)),
                  round(near_top), pct_top, max_f, max_r, best_ceil,
                  tolower(as.character(at_max)), tolower(as.character(measured))))
    } else {
      cat(sprintf("  Merge window OK: ASVs %d-%d bp sit inside the %d-%d bp window\n",
                  min(lens), max(lens), floor_, ceil))
    }
  }
}, error=function(e) cat("  [skip] merge-ceiling QC:", e$message, "\n"))

prog(95, "Step 8/8 — Diversity & statistical analyses...")

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 4 — ALPHA DIVERSITY
# ═══════════════════════════════════════════════════════════════
tryCatch({
  chao1 <- apply(seqtab_nochim, 1, function(x) {
    s <- sum(x > 0); f1 <- sum(x == 1); f2 <- sum(x == 2)
    if (f2 > 0) s + f1^2/(2*f2) else s + f1*(f1-1)/2
  })
  shannon <- apply(seqtab_nochim, 1, function(x) {
    p <- x[x > 0] / sum(x); -sum(p * log(p))
  })
  simpson <- 1 - apply(seqtab_nochim, 1, function(x) {
    p <- x / sum(x); sum(p^2)
  })
  alpha_df <- data.frame(
    Sample     = sample_names,
    TotalReads = as.integer(rowSums(seqtab_nochim)),
    Observed   = as.integer(rowSums(seqtab_nochim > 0)),
    Chao1      = round(chao1, 2),
    Shannon    = round(shannon, 4),
    Simpson    = round(simpson, 4),
    stringsAsFactors = FALSE
  )
  write.csv(alpha_df, file.path(opt$output, "alpha_diversity.csv"), row.names=FALSE)

  if (has_ggplot2 && has_reshape2) {
    long <- reshape2::melt(alpha_df[, c("Sample","Observed","Chao1","Shannon","Simpson")],
                           id.vars="Sample", variable.name="Metric", value.name="Value")
    long$Sample <- factor(long$Sample, levels=sample_names)

    # Use boxplot if metadata groups exist, else per-sample bar chart
    if (!is.null(group_vec) && !is.null(group_pal)) {
      long$Group <- factor(group_vec[as.character(long$Sample)], levels=names(group_pal))
      p <- ggplot2::ggplot(long, ggplot2::aes(x=Group, y=Value, fill=Group)) +
        ggplot2::geom_boxplot(alpha=0.7, outlier.shape=NA) +
        ggplot2::geom_jitter(ggplot2::aes(colour=Group), width=0.18, size=2.5, alpha=0.85) +
        ggplot2::scale_fill_manual(values=group_pal) +
        ggplot2::scale_colour_manual(values=group_pal) +
        ggplot2::facet_wrap(~Metric, scales="free_y", ncol=2) +
        ggplot2::labs(title=sprintf("Alpha Diversity by %s", grp_col),
                      x=grp_col, y="Value") +
        ggplot2::theme_bw(base_size=11) +
        ggplot2::theme(axis.text.x=ggplot2::element_text(angle=30, hjust=1),
                       legend.position="none")
    } else {
      # No groups — single boxplot per metric showing distribution across all samples
      # with coloured jitter dots so individual samples are still identifiable
      p <- ggplot2::ggplot(long, ggplot2::aes(x=Metric, y=Value)) +
        ggplot2::geom_boxplot(fill="#93c5fd", colour="#1e40af",
                              alpha=0.6, outlier.shape=NA, width=0.45) +
        ggplot2::geom_jitter(ggplot2::aes(colour=Sample),
                             width=0.15, size=3, alpha=0.9) +
        ggplot2::scale_colour_manual(values=samp_cols) +
        ggplot2::facet_wrap(~Metric, scales="free_y", ncol=2) +
        ggplot2::labs(title="Alpha Diversity Metrics",
                      x="", y="Value", colour="Sample") +
        ggplot2::theme_bw(base_size=11) +
        ggplot2::theme(axis.text.x=ggplot2::element_blank(),
                       axis.ticks.x=ggplot2::element_blank(),
                       legend.position="right")
    }
    ggplot2::ggsave(file.path(opt$output, "alpha_diversity.pdf"),
                    p, width=9, height=7, device="pdf")
  } else {
    pdf(file.path(opt$output, "alpha_diversity.pdf"), width=11, height=6)
    par(mfrow=c(1,4), mar=c(7,4,3,1))
    for (metric in c("Observed","Chao1","Shannon","Simpson")) {
      barplot(alpha_df[[metric]], names.arg=alpha_df$Sample,
              col=samp_cols, border=NA, main=metric, ylab=metric, las=2, cex.names=0.8)
    }
    dev.off()
  }
  cat("  alpha_diversity.pdf + alpha_diversity.csv\n")
}, error=function(e) cat("  [skip] alpha diversity:", e$message, "\n"))

# ── ALPHA STATS: Pairwise Wilcoxon + BH correction ─────────────
tryCatch({
  gv_alpha <- if (!is.null(group_vec)) group_vec else NULL
  if (!is.null(gv_alpha) && length(unique(gv_alpha[sample_names])) >= 2) {
    grps_alpha <- factor(gv_alpha[sample_names])
    wilcox_list <- lapply(c("Observed","Chao1","Shannon","Simpson"), function(metric) {
      if (!metric %in% colnames(alpha_df)) return(NULL)
      vals <- setNames(alpha_df[[metric]], alpha_df$Sample)
      tryCatch({
        wt <- pairwise.wilcox.test(vals, grps_alpha, p.adjust.method="BH")
        p_mat <- wt$p.value
        rows <- rownames(p_mat); cols <- colnames(p_mat)
        do.call(rbind, lapply(seq_along(rows), function(i)
          do.call(rbind, lapply(seq_along(cols), function(j) {
            v <- p_mat[i, j]
            if (is.na(v)) return(NULL)
            data.frame(metric=metric, group1=rows[i], group2=cols[j],
                       p.adj=round(v,6), stringsAsFactors=FALSE)
          }))
        ))
      }, error=function(e) NULL)
    })
    wilcox_all <- do.call(rbind, Filter(Negate(is.null), wilcox_list))
    if (!is.null(wilcox_all) && nrow(wilcox_all) > 0) {
      write.csv(wilcox_all,
                file.path(opt$output, "alpha_diversity_stats.csv"), row.names=FALSE)
      cat("  alpha_diversity_stats.csv\n")
    }
  }
}, error=function(e) cat("  [skip] Wilcoxon alpha:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 5 — RAREFACTION CURVES (overall, coloured by sample)
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (has_vegan && n_samp >= 2) {
    min_reads <- min(rowSums(seqtab_nochim))
    step_size <- max(1, floor(min_reads / 100))

    pdf(file.path(opt$output, "rarefaction_curves.pdf"), width=9, height=6)
    vegan::rarecurve(seqtab_nochim, step=step_size, col=point_col,
                     lwd=2, label=(n_samp <= 12),
                     main="Rarefaction Curves", xlab="Reads Sampled", ylab="Observed ASVs")
    abline(v=min_reads, lty=2, col="gray50")
    legend("bottomright", paste("Min depth:", min_reads),
           lty=2, col="gray50", bty="n", cex=0.9)
    dev.off()
    cat("  rarefaction_curves.pdf\n")
  }
}, error=function(e) cat("  [skip] rarefaction:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 6 — TAXONOMY STACKED BARS (top N per-sample + per-group)
# ═══════════════════════════════════════════════════════════════
top_n_taxa <- as.integer(opt$topN)   # 30 / 50 / 100 from UI
if (!is.null(tax)) {
  for (lvl in c("Phylum","Class","Order","Family","Genus","Species")) {
    tryCatch({
      m <- make_tax_mat(lvl, top_n=top_n_taxa)
      if (is.null(m)) next
      out_f <- file.path(opt$output, paste0("taxonomy_", tolower(lvl), ".pdf"))
      tax_stacked_bar(m,
                      title_str = sprintf("Relative Abundance — Top %d %s (per sample)", top_n_taxa, lvl),
                      outfile   = out_f)
      write.csv(as.data.frame(m),
                file.path(opt$output, paste0("taxonomy_", tolower(lvl), ".csv")))
    }, error=function(e) cat("  [skip] taxonomy", lvl, ":", e$message, "\n"))
  }
}

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 7 — BETA DIVERSITY (PCoA / UPGMA / Heatmap / PERMANOVA)
# ═══════════════════════════════════════════════════════════════
# tryCatch()'s expression runs in THIS frame, so the per-sample vectors narrowed
# below would stay narrowed for every later section. They are put back after it.
.bd_was <- list(sn = sample_names, ns = n_samp,
                sc = if (exists("samp_cols")) samp_cols else NULL,
                gv = if (exists("group_vec")) group_vec else NULL)
tryCatch({
  # A sample that kept no reads divides by zero here, and the whole row of
  # relative abundances becomes NaN: vegdist() then stops with "missing values
  # are not allowed" and the error is caught at the bottom of this block, so
  # ONE empty sample silently removes every beta-diversity figure from the
  # report — PCoA, NMDS, UPGMA, the heatmap and PERMANOVA — and the distance
  # matrix the dendrogram and the NJ tree fall back on. A 176-sample run where
  # 90 libraries failed lost all of it and said only "[skip] beta diversity".
  # An empty sample has no community to compare, so it is left out by name.
  bd_keep  <- rowSums(seqtab_nochim) > 0
  bd_names <- rownames(seqtab_nochim)[bd_keep]
  if (any(!bd_keep))
    cat(sprintf("  [beta] %d sample(s) kept no reads and are left out of the distances: %s\n",
                sum(!bd_keep), paste(rownames(seqtab_nochim)[!bd_keep], collapse=", ")))
  if (sum(bd_keep) >= 3 && has_vegan) {
    seqtab_bd    <- seqtab_nochim[bd_keep, , drop=FALSE]
    sample_names <- bd_names                     # everything below is per-sample
    n_samp       <- length(bd_names)
    if (exists("samp_cols") && !is.null(samp_cols))  samp_cols  <- samp_cols[bd_names]
    if (exists("group_vec") && !is.null(group_vec))  group_vec  <- group_vec[bd_names]
    rel_ab  <- seqtab_bd / rowSums(seqtab_bd)
    bc_dist <- vegan::vegdist(rel_ab, method="bray")

    # ── 7a. PCoA — coloured by each metadata column ─────────────
    if (has_ape) {
      pcoa_res <- ape::pcoa(bc_dist)
      ax1    <- pcoa_res$values$Relative_eig[1] * 100
      ax2    <- pcoa_res$values$Relative_eig[2] * 100
      scores <- pcoa_res$vectors[, 1:min(2, ncol(pcoa_res$vectors)), drop=FALSE]

      # Default PCoA (by sample or primary group)
      pcoa_colour <- if (!is.null(group_vec)) group_vec else sample_names
      pcoa_pal    <- if (!is.null(group_pal)) group_pal else samp_cols

      if (has_ggplot2) {
        df_pc <- data.frame(PC1=scores[,1], PC2=scores[,2],
                            Sample=sample_names,
                            Group=factor(pcoa_colour))
        p <- ggplot2::ggplot(df_pc, ggplot2::aes(x=PC1, y=PC2, colour=Group, label=Sample)) +
          ggplot2::geom_point(size=4) +
          ggplot2::geom_text(vjust=-0.8, size=3) +
          ggplot2::scale_colour_manual(values=pcoa_pal) +
          ggplot2::labs(title="PCoA — Bray-Curtis Distance",
                        x=sprintf("PC1 (%.1f%%)", ax1),
                        y=sprintf("PC2 (%.1f%%)", ax2),
                        colour=if (!is.null(group_vec)) "Group" else "Sample") +
          ggplot2::theme_bw(base_size=11)
        ggplot2::ggsave(file.path(opt$output, "beta_pcoa.pdf"),
                        p, width=7, height=6, device="pdf")
      } else {
        pdf(file.path(opt$output, "beta_pcoa.pdf"), width=7, height=6)
        par(mar=c(5,5,3,7))
        plot(scores[,1], scores[,2], col=pcoa_pal[pcoa_colour], pch=16, cex=2,
             main="PCoA — Bray-Curtis Distance",
             xlab=sprintf("PC1 (%.1f%%)", ax1), ylab=sprintf("PC2 (%.1f%%)", ax2))
        text(scores[,1], scores[,2], labels=sample_names, pos=3, cex=0.8)
        if (!is.null(group_pal)) legend("topright", legend=names(pcoa_pal), fill=pcoa_pal, bty="n")
        dev.off()
      }
      cat("  beta_pcoa.pdf\n")

      # Additional PCoA per extra metadata column
      if (has_ggplot2 && length(meta_cols) > 0) {
        for (col_name in names(meta_cols)) {
          tryCatch({
            gv  <- meta_cols[[col_name]]
            gp  <- meta_pals[[col_name]]
            grps <- unique(gv[nchar(gv) > 0])
            grp_factor <- factor(gv[sample_names], levels=grps)
            df_pc2 <- data.frame(PC1=scores[,1], PC2=scores[,2],
                                 Sample=sample_names, Group=grp_factor)
            p2 <- ggplot2::ggplot(df_pc2, ggplot2::aes(x=PC1, y=PC2, colour=Group, label=Sample)) +
              ggplot2::geom_point(size=4) +
              ggplot2::geom_text(vjust=-0.8, size=3) +
              ggplot2::scale_colour_manual(values=gp) +
              ggplot2::labs(title=sprintf("PCoA — Bray-Curtis (coloured by %s)", col_name),
                            x=sprintf("PC1 (%.1f%%)", ax1),
                            y=sprintf("PC2 (%.1f%%)", ax2), colour=col_name) +
              ggplot2::theme_bw(base_size=11)
            safe_col <- gsub("[^a-zA-Z0-9]", "_", col_name)
            ggplot2::ggsave(file.path(opt$output, sprintf("beta_pcoa_%s.pdf", safe_col)),
                            p2, width=7, height=6, device="pdf")
            cat("  beta_pcoa_", safe_col, ".pdf\n", sep="")
          }, error=function(e) cat("  [skip] PCoA", col_name, ":", e$message, "\n"))
        }
      }
    }

    # ── 7b. UPGMA Dendrogram (colored by each metadata group) ────
    hc <- hclust(bc_dist, method="average")

    # Export distance matrix CSV
    dist_csv_path <- file.path(opt$output, "bray_curtis_distance_matrix.csv")
    write.csv(as.matrix(bc_dist), dist_csv_path)
    cat("  bray_curtis_distance_matrix.csv\n")

    # Default UPGMA (colored by primary group or all-black)
    upgma_dir <- file.path(opt$output, "UPGMA")
    dir.create(upgma_dir, showWarnings=FALSE, recursive=TRUE)

    if (has_ggplot2 && has_ape) {
      make_upgma_tree <- function(hc_obj, tip_colors, group_vec_col, col_name, out_prefix) {
        tryCatch({
          phylo_obj <- ape::as.phylo(hc_obj)
          tip_order <- phylo_obj$tip.label
          tip_col_vec <- tip_colors[tip_order]
          tip_col_vec[is.na(tip_col_vec)] <- "#444444"

          grp_vals <- group_vec_col[tip_order]
          uniq_grps <- unique(grp_vals[nchar(grp_vals) > 0])
          grp_pal_local <- tip_colors[uniq_grps]
          grp_pal_local <- grp_pal_local[!is.na(grp_pal_local)]

          w <- max(7, length(tip_order) * 0.22 + 4)
          h <- max(6, length(tip_order) * 0.28 + 2)

          # PDF
          pdf(file.path(upgma_dir, paste0(out_prefix, ".pdf")), width=w, height=h)
          par(mar=c(4, 2, 4, 8))
          plot(phylo_obj, type="phylogram", tip.color=tip_col_vec,
               cex=0.8, label.offset=0.002,
               main=sprintf("UPGMA tree colored by %s", col_name))
          if (length(grp_pal_local) > 0) {
            legend("bottomright", legend=names(grp_pal_local),
                   col=grp_pal_local, pch=19, bty="n", cex=0.8,
                   title=col_name, xpd=TRUE)
          }
          dev.off()
          cat("  UPGMA/", out_prefix, ".pdf\n", sep="")

          # Save tip colors CSV
          tc_df <- data.frame(Sample=tip_order, Group=grp_vals[tip_order],
                              Color=tip_col_vec, stringsAsFactors=FALSE)
          write.csv(tc_df, file.path(upgma_dir, paste0("tip_colors_", out_prefix, ".csv")),
                    row.names=FALSE)
        }, error=function(e) cat("  [skip] UPGMA", col_name, ":", e$message, "\n"))
      }

      if (length(meta_cols) > 0) {
        for (col_name in names(meta_cols)) {
          gv <- meta_cols[[col_name]]
          gp <- meta_pals[[col_name]]
          tip_cols_mc <- setNames(sapply(sample_names, function(s) {
            g <- gv[s]
            if (!is.na(g) && nchar(g) > 0 && g %in% names(gp)) gp[[g]] else "#888888"
          }), sample_names)
          safe_col <- gsub("[^a-zA-Z0-9]", "_", col_name)
          make_upgma_tree(hc, tip_cols_mc, gv, col_name, safe_col)
        }
      } else {
        # No metadata — plain dendrogram
        tryCatch({
          phylo_obj <- ape::as.phylo(hc)
          pdf(file.path(upgma_dir, "UPGMA_all_samples.pdf"),
              width=max(7, n_samp*0.22+4), height=max(6, n_samp*0.28+2))
          par(mar=c(4,2,4,2))
          plot(phylo_obj, type="phylogram", cex=0.8, label.offset=0.002,
               main="UPGMA Dendrogram — Bray-Curtis")
          dev.off()
          cat("  UPGMA/UPGMA_all_samples.pdf\n")
        }, error=function(e) cat("  [skip] UPGMA plain:", e$message, "\n"))
      }
    } else {
      # Fallback: base R dendrogram
      pdf(file.path(upgma_dir, "UPGMA_dendrogram.pdf"),
          width=max(7, n_samp*0.8+2), height=5)
      par(mar=c(5, 4, 3, 1))
      plot(as.dendrogram(hc), main="UPGMA Dendrogram — Bray-Curtis",
           ylab="Distance", hang=-1, las=2)
      dev.off()
      cat("  UPGMA/UPGMA_dendrogram.pdf\n")
    }
    # Also keep a top-level file for backward compat
    file.copy(if (length(meta_cols) > 0)
      file.path(upgma_dir, paste0(gsub("[^a-zA-Z0-9]","_",names(meta_cols)[1]), ".pdf"))
      else file.path(upgma_dir, "UPGMA_all_samples.pdf"),
      file.path(opt$output, "beta_upgma.pdf"), overwrite=TRUE)

    # ── 7c. Beta-diversity distance heatmap ──────────────────────
    dist_mat <- as.matrix(bc_dist)
    if (has_pheatmap && length(meta_cols) > 0) {
      ann_col <- do.call(data.frame, c(
        lapply(meta_cols, function(gv) factor(gv[sample_names])),
        list(stringsAsFactors=FALSE, row.names=sample_names)
      ))
      names(ann_col) <- names(meta_cols)
      ann_colors <- setNames(lapply(names(meta_cols), function(cn) {
        gp <- meta_pals[[cn]]
        gp[names(gp) %in% unique(ann_col[[cn]])]
      }), names(meta_cols))
      pheatmap::pheatmap(
        dist_mat,
        annotation_col    = ann_col,
        annotation_row    = ann_col,
        annotation_colors = ann_colors,
        color             = colorRampPalette(c("#ffffff","#3b82f6","#1e3a8a"))(50),
        main              = "Bray-Curtis Distance Heatmap",
        fontsize          = 8,
        filename          = file.path(opt$output, "beta_heatmap.pdf"),
        width             = max(5, n_samp*0.6+4),
        height            = max(5, n_samp*0.6+4)
      )
    } else if (has_pheatmap) {
      pheatmap::pheatmap(
        dist_mat,
        color    = colorRampPalette(c("#ffffff","#3b82f6","#1e3a8a"))(50),
        main     = "Bray-Curtis Distance Heatmap",
        fontsize = 8,
        filename = file.path(opt$output, "beta_heatmap.pdf"),
        width    = max(5, n_samp*0.6+2),
        height   = max(5, n_samp*0.6+2)
      )
    } else {
      pdf(file.path(opt$output, "beta_heatmap.pdf"),
          width=max(5, n_samp*0.6+2), height=max(5, n_samp*0.6+2))
      image(dist_mat, main="Bray-Curtis Distance Heatmap",
            col=colorRampPalette(c("white","#3b82f6","#1e3a8a"))(50), axes=FALSE)
      axis(1, at=seq(0,1,len=n_samp), labels=rownames(dist_mat), las=2, cex.axis=0.8)
      axis(2, at=seq(0,1,len=n_samp), labels=rownames(dist_mat), las=2, cex.axis=0.8)
      dev.off()
    }
    cat("  beta_heatmap.pdf\n")

    # ── 7d. PERMANOVA + beta dispersion ──────────────────────────
    # A design can have two or more groups and still make these tests
    # meaningless. With one sample per group, adonis2() has no residual degrees
    # of freedom: it prints R2 = 1, F blank, no p-value, and betadisper returns
    # a table of NaN. That is not a null result — it is arithmetic with nothing
    # in it, and it looks exactly like a real table to anyone reading the
    # output. A customer report went out this month only because the degenerate
    # table was spotted and removed by hand. Decide here instead.
    perm_feasible <- function(gv) {
      gv   <- gv[!is.na(gv) & nchar(gv) > 0]
      n    <- length(gv); grps <- table(gv); k <- length(grps)
      if (k < 2)
        return(list(perm=FALSE, disp=FALSE,
                    why=sprintf("only %d group(s) with metadata — at least 2 are needed", k)))
      if (n - k < 1)
        return(list(perm=FALSE, disp=FALSE,
                    why=sprintf(paste0("%d sample(s) across %d group(s) leaves 0 residual degrees of ",
                                       "freedom. adonis2() would report R2 = 1 with no test statistic ",
                                       "and betadisper() would return NaN. At least one group needs ",
                                       "more than one sample."), n, k)))
      if (min(grps) < 2)
        return(list(perm=TRUE, disp=FALSE,
                    why=sprintf(paste0("beta dispersion needs at least 2 samples in every group; ",
                                       "the smallest group here has %d"), min(grps))))
      list(perm=TRUE, disp=TRUE, why="")
    }

    tryCatch({
      sink(file.path(opt$output, "beta_stats.txt"))
      cat("=== Beta Diversity Statistics ===\n\n")
      cat("Bray-Curtis distance matrix:\n")
      print(round(dist_mat, 4))
      run_block <- function(gv, label) {
        v <- perm_feasible(gv)
        if (!v$perm) {
          cat(sprintf("\n\n=== %s ===\n", label))
          cat(sprintf("Not tested: %s\n", v$why))
          cat("The distance matrix above is descriptive and remains valid.\n")
          return(invisible(NULL))
        }
        # samples without a group are not a group of their own
        if (!is.null(names(gv)) && all(rownames(dist_mat) %in% names(gv))) gv <- gv[rownames(dist_mat)]
        in_ <- !is.na(gv) & nchar(gv) > 0
        bc_dist <- as.dist(dist_mat[in_, in_, drop=FALSE])
        grp_factor <- factor(gv[in_])
        if (any(!in_)) cat(sprintf("\n\n%s: %d sample(s) without a value left out.", label, sum(!in_)))
        cat(sprintf("\n\n=== PERMANOVA (vegan::adonis2) — %s ===\n", label))
        print(adonis_p(vegan::adonis2(bc_dist ~ grp_factor, permutations=perms_exact(grp_factor))))
        if (v$disp) {
          cat(sprintf("\n=== Beta Dispersion (vegan::betadisper) — %s ===\n", label))
          print(vegan::permutest(vegan::betadisper(bc_dist, grp_factor), permutations=999))
        } else {
          cat(sprintf("\nBeta dispersion not tested: %s\n", v$why))
        }
      }
      if (length(meta_cols) > 0) {
        for (col_name in names(meta_cols)) run_block(meta_cols[[col_name]], sprintf("%s effect", col_name))
      } else if (!is.null(group_vec)) {
        run_block(group_vec, "Group effect")
      } else {
        cat("\n\nNot tested: no grouping column in the metadata.\n")
        cat("The distance matrix above is descriptive and remains valid.\n")
      }
      sink()
      cat("  beta_stats.txt\n")
    }, error=function(e) { if (sink.number() > 0) sink(); cat("  [skip] PERMANOVA:", e$message, "\n") })
  }
}, error=function(e) cat("  [skip] beta diversity:", e$message, "\n"))
sample_names <- .bd_was$sn
n_samp       <- .bd_was$ns
if (!is.null(.bd_was$sc)) samp_cols <- .bd_was$sc
if (!is.null(.bd_was$gv)) group_vec <- .bd_was$gv
rm(.bd_was)

# ── BETA EXTRA: Jaccard NMDS ────────────────────────────────────
tryCatch({
  if (n_samp >= 3 && has_vegan) {
    rel_ab_jacc <- seqtab_nochim / rowSums(seqtab_nochim)
    jacc_dist   <- vegan::vegdist(rel_ab_jacc, method="jaccard", binary=TRUE)
    set.seed(42)
    nmds_jacc   <- vegan::metaMDS(as.matrix(jacc_dist), k=2, trymax=50, trace=FALSE)
    nmds_df     <- as.data.frame(nmds_jacc$points)
    colnames(nmds_df) <- c("NMDS1","NMDS2")
    nmds_df$Sample <- rownames(nmds_df)
    if (has_ggplot2) {
      nmds_df$Group <- factor(if (!is.null(group_vec)) group_vec[nmds_df$Sample]
                               else rep("All", nrow(nmds_df)))
      pal_jacc <- if (!is.null(group_pal)) group_pal else samp_cols
      p_jacc <- ggplot2::ggplot(nmds_df,
                  ggplot2::aes(x=NMDS1, y=NMDS2, colour=Group, label=Sample)) +
        ggplot2::geom_point(size=4) +
        ggplot2::geom_text(vjust=-0.8, size=3) +
        ggplot2::scale_colour_manual(values=pal_jacc) +
        ggplot2::annotate("text", x=-Inf, y=Inf, hjust=-0.1, vjust=1.5,
                          label=sprintf("stress = %.4f", nmds_jacc$stress), size=3.5) +
        ggplot2::labs(title="NMDS — Binary Jaccard Distance") +
        ggplot2::theme_bw(base_size=11)
      ggplot2::ggsave(file.path(opt$output, "beta_nmds_jaccard.pdf"),
                      p_jacc, width=7, height=6, device="pdf")
    } else {
      pdf(file.path(opt$output, "beta_nmds_jaccard.pdf"), width=7, height=6)
      plot(nmds_jacc$points, pch=16, col=samp_cols, cex=2,
           main=sprintf("NMDS — Binary Jaccard (stress=%.4f)", nmds_jacc$stress))
      text(nmds_jacc$points, labels=sample_names, pos=3, cex=0.8)
      dev.off()
    }
    cat("  beta_nmds_jaccard.pdf\n")
  }
}, error=function(e) cat("  [skip] Jaccard NMDS:", e$message, "\n"))

# ── BETA EXTRA: Pairwise PERMANOVA ─────────────────────────────
tryCatch({
  if (n_samp >= 4 && has_vegan) {
    gv_beta <- if (length(meta_cols) > 0) meta_cols[[1]] else
               if (!is.null(group_vec)) setNames(group_vec, sample_names) else NULL
    if (!is.null(gv_beta)) {
      gv_vals <- gv_beta[sample_names]
      grps    <- unique(gv_vals[!is.na(gv_vals) & nchar(gv_vals) > 0])
      if (length(grps) >= 2) {
        rel_ab_pw <- seqtab_nochim / rowSums(seqtab_nochim)
        bc_dist_pw <- vegan::vegdist(rel_ab_pw, method="bray")
        pairs <- combn(grps, 2, simplify=FALSE)
        pw_rows <- do.call(rbind, lapply(pairs, function(pair) {
          subs <- names(gv_vals)[gv_vals %in% pair]
          if (length(subs) < 4) return(NULL)
          sub_d <- as.dist(as.matrix(bc_dist_pw)[subs, subs])
          sub_g <- factor(gv_vals[subs])
          tryCatch({
            pm <- adonis_p(vegan::adonis2(sub_d ~ sub_g, permutations=perms_exact(sub_g)))
            data.frame(group1=pair[1], group2=pair[2],
                       R2=round(pm$R2[1],4), F.stat=round(pm$F[1],4),
                       p=pm$`Pr(>F)`[1], p.adj=NA_real_,
                       stringsAsFactors=FALSE)
          }, error=function(e) NULL)
        }))
        if (!is.null(pw_rows) && nrow(pw_rows) > 0) {
          pw_rows$p.adj <- p.adjust(pw_rows$p, method="BH")
          write.csv(pw_rows, file.path(opt$output, "beta_pairwise_permanova.csv"),
                    row.names=FALSE)
          cat("  beta_pairwise_permanova.csv\n")
        }
      }
    }
  }
}, error=function(e) cat("  [skip] Pairwise PERMANOVA:", e$message, "\n"))

# ── BETA EXTRA: ANOSIM (global + pairwise) ─────────────────────
tryCatch({
  if (n_samp >= 3 && has_vegan) {
    gv_anosim <- if (length(meta_cols) > 0) meta_cols[[1]] else
                 if (!is.null(group_vec)) setNames(group_vec, sample_names) else NULL
    if (!is.null(gv_anosim)) {
      gv_vals_a <- gv_anosim[sample_names]
      in_a      <- !is.na(gv_vals_a) & nchar(gv_vals_a) > 0          # samples without a group are not a group
      grp_fac_a <- factor(gv_vals_a[in_a])
      if (nlevels(grp_fac_a) >= 2) {
        rel_ab_an  <- seqtab_nochim / rowSums(seqtab_nochim)
        bc_dist_an <- vegan::vegdist(rel_ab_an, method="bray")
        sink_path  <- file.path(opt$output, "beta_anosim.txt")
        sink(sink_path)
        cat("=== ANOSIM (Bray-Curtis) ===\n\n")
        anosi_res <- vegan::anosim(as.dist(as.matrix(bc_dist_an)[in_a, in_a]), grp_fac_a, permutations=999)
        print(anosi_res)
        cat("\n=== Pairwise ANOSIM ===\n")
        grps_a <- unique(gv_vals_a[!is.na(gv_vals_a) & nchar(gv_vals_a) > 0])
        sink()   # close before loop to avoid nested sink issues
        pw_anosim <- do.call(rbind, lapply(combn(grps_a, 2, simplify=FALSE), function(pair) {
          subs <- names(gv_vals_a)[gv_vals_a %in% pair]
          if (length(subs) < 4) return(NULL)
          sub_d <- as.dist(as.matrix(bc_dist_an)[subs, subs])
          sub_g <- factor(gv_vals_a[subs])
          tryCatch({
            an <- vegan::anosim(sub_d, sub_g, permutations=999)
            data.frame(group1=pair[1], group2=pair[2],
                       R=round(an$statistic,4), p=an$signif,
                       stringsAsFactors=FALSE)
          }, error=function(e) NULL)
        }))
        if (!is.null(pw_anosim) && nrow(pw_anosim) > 0) {
          pw_anosim$p.adj <- p.adjust(pw_anosim$p, method="BH")
          # Append pairwise results to text file
          write("\n=== Pairwise ANOSIM (BH-corrected) ===", sink_path, append=TRUE)
          write(capture.output(print(pw_anosim)), sink_path, append=TRUE)
          write.csv(pw_anosim, file.path(opt$output, "beta_anosim_pairwise.csv"),
                    row.names=FALSE)
          cat("  beta_anosim_pairwise.csv\n")
        }
        cat("  beta_anosim.txt\n")
      }
    }
  }
}, error=function(e) {
  if (sink.number() > 0) sink()
  cat("  [skip] ANOSIM:", e$message, "\n")
})

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 7b — DESeq2 Differential Abundance
# ═══════════════════════════════════════════════════════════════
tryCatch({
  has_phyloseq_da <- requireNamespace("phyloseq", quietly=TRUE)
  has_deseq2      <- requireNamespace("DESeq2",   quietly=TRUE)
  gv_da <- if (!is.null(group_vec)) group_vec else NULL
  if (has_phyloseq_da && has_deseq2 && !is.null(gv_da) &&
      length(unique(gv_da[sample_names])) >= 2 && n_samp >= 4) {

    suppressPackageStartupMessages({
      library(phyloseq); library(DESeq2)
    })
    cat("[DESeq2] Building phyloseq...\n")

    # Build phyloseq from seqtab_nochim
    OTU_ps  <- phyloseq::otu_table(t(seqtab_nochim), taxa_are_rows=TRUE)
    meta_ps <- data.frame(Group=factor(gv_da[sample_names]), row.names=sample_names)
    SAMP_ps <- phyloseq::sample_data(meta_ps)
    if (!is.null(tax)) {
      TAX_ps <- phyloseq::tax_table(as.matrix(tax))
      ps_da  <- phyloseq::phyloseq(OTU_ps, TAX_ps, SAMP_ps)
    } else {
      ps_da  <- phyloseq::phyloseq(OTU_ps, SAMP_ps)
    }

    # Collapse at genus if rank available
    if (!is.null(tax) && "Genus" %in% colnames(tax)) {
      ps_da <- phyloseq::tax_glom(ps_da, taxrank="Genus", NArm=FALSE)
    }

    # Filter: remove features with >90% zeros
    ps_filt <- phyloseq::prune_taxa(
      rowSums(phyloseq::otu_table(ps_da) == 0) <
        ncol(phyloseq::otu_table(ps_da)) * 0.9,
      ps_da
    )
    if (phyloseq::ntaxa(ps_filt) < 2) stop("Too few taxa after filtering for DESeq2")

    cat(sprintf("[DESeq2] %d taxa × %d samples\n",
                phyloseq::ntaxa(ps_filt), phyloseq::nsamples(ps_filt)))

    ps_ds <- phyloseq::phyloseq_to_deseq2(ps_filt, ~ Group)
    ds    <- DESeq2::estimateSizeFactors(ps_ds, type="poscounts")
    ds    <- DESeq2::DESeq(ds, test="Wald", fitType="parametric", quiet=TRUE)
    res   <- DESeq2::results(ds, alpha=0.05)
    res_df <- as.data.frame(res)
    res_df$taxon <- rownames(res_df)

    # Annotate labels
    if (!is.null(tax) && "Genus" %in% colnames(tax)) {
      lab <- tax[res_df$taxon, "Genus"]
      lab[is.na(lab) | lab == ""] <- res_df$taxon[is.na(lab) | lab == ""]
    } else {
      lab <- res_df$taxon
    }
    res_df$label <- sub("^[a-z]__", "", lab)
    res_df       <- res_df[order(res_df$padj, na.last=NA), ]

    write.csv(res_df, file.path(opt$output, "deseq2_results.csv"), row.names=FALSE)
    cat("  deseq2_results.csv\n")

    if (has_ggplot2) {
      # ── Volcano ──
      vdf <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
      vdf$Significant   <- vdf$padj < 0.05
      vdf$neg_log10_p   <- -log10(vdf$padj + 1e-300)
      top_lab_df        <- head(vdf[vdf$Significant, ], 15)

      p_volc <- ggplot2::ggplot(vdf,
                  ggplot2::aes(x=log2FoldChange, y=neg_log10_p, colour=Significant)) +
        ggplot2::geom_point(alpha=0.7, size=2) +
        ggplot2::scale_colour_manual(values=c("grey60","#ef4444")) +
        ggplot2::geom_hline(yintercept=-log10(0.05), linetype=2, colour="#6b7280") +
        ggplot2::geom_vline(xintercept=0,            linetype=2, colour="#6b7280") +
        ggplot2::labs(title="DESeq2 — Differential Abundance",
                      x="Log2 Fold Change", y="-log10(padj)") +
        ggplot2::theme_bw(base_size=11)
      if (requireNamespace("ggrepel", quietly=TRUE) && nrow(top_lab_df) > 0)
        p_volc <- p_volc + ggrepel::geom_text_repel(
          data=top_lab_df,
          ggplot2::aes(label=label), size=2.8, show.legend=FALSE)
      ggplot2::ggsave(file.path(opt$output, "deseq2_volcano.pdf"),
                      p_volc, width=8, height=6, device="pdf")
      cat("  deseq2_volcano.pdf\n")

      # ── Heatmap of top 20 ──
      sig_taxa <- head(res_df$taxon, 20)
      if (length(sig_taxa) >= 2 && has_pheatmap) {
        ps_rel  <- phyloseq::transform_sample_counts(ps_da,
                     function(x) x / sum(x) * 100)
        ps_sig  <- phyloseq::prune_taxa(
                     intersect(sig_taxa, phyloseq::taxa_names(ps_rel)), ps_rel)
        mat     <- as.matrix(phyloseq::otu_table(ps_sig))
        if (!phyloseq::taxa_are_rows(ps_sig)) mat <- t(mat)

        if (!is.null(tax) && "Genus" %in% colnames(tax)) {
          rl <- sub("^[a-z]__", "", tax[rownames(mat), "Genus"])
          rl[is.na(rl) | rl == ""] <- rownames(mat)[is.na(rl) | rl == ""]
          rownames(mat) <- rl
        }

        ann_col_da <- data.frame(
          Group = meta_ps[colnames(mat), "Group"],
          row.names = colnames(mat)
        )
        n_lvl    <- nlevels(ann_col_da$Group)
        grp_pal_da <- if (!is.null(group_pal)) group_pal[seq_len(n_lvl)] else
                        setNames(scales::hue_pal()(n_lvl), levels(ann_col_da$Group))

        # Phylum annotation if available
        if (!is.null(tax) && "Phylum" %in% colnames(tax)) {
          matched <- intersect(sig_taxa, rownames(tax))
          phy_vec <- sub("^[a-z]__", "", tax[matched, "Phylum"])
          phy_vec[is.na(phy_vec)] <- "Unknown"
          phy_uniq <- unique(phy_vec)
          n_phy    <- length(phy_uniq)
          phy_cols <- if (requireNamespace("RColorBrewer", quietly=TRUE))
            setNames(RColorBrewer::brewer.pal(max(3, min(n_phy,12)),"Paired")[seq_len(n_phy)], phy_uniq)
          else setNames(scales::hue_pal()(n_phy), phy_uniq)
          ann_row_da <- data.frame(Phylum=phy_vec, row.names=rownames(mat)[seq_along(phy_vec)])
          ann_colors_da <- list(Group=grp_pal_da, Phylum=phy_cols)
        } else {
          ann_row_da    <- NULL
          ann_colors_da <- list(Group=grp_pal_da)
        }

        pheatmap::pheatmap(
          mat,
          scale             = "row",
          annotation_col    = ann_col_da,
          annotation_row    = ann_row_da,
          annotation_colors = ann_colors_da,
          color             = colorRampPalette(c("#3b82f6","white","#ef4444"))(100),
          main              = "DESeq2 — Top 20 Differential Taxa (row-scaled %)",
          fontsize          = 8,
          filename          = file.path(opt$output, "deseq2_heatmap.pdf"),
          width             = max(7, n_samp * 0.5 + 4),
          height            = max(6, length(sig_taxa) * 0.4 + 3)
        )
        cat("  deseq2_heatmap.pdf\n")
      }
    }

  } else {
    cat("  [DESeq2] Skipped (needs DESeq2 + phyloseq + >=2 groups + >=4 samples)\n")
  }
}, error=function(e) cat("  [skip] DESeq2:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 8 — PREVALENCE vs MEAN ABUNDANCE (Genus, all samples)
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (!is.null(tax) && n_samp >= 2) {
    col_idx <- which(colnames(tax) == "Genus")
    if (length(col_idx) > 0) {
      taxa_vec  <- sub("^[a-z]__", "", tax[, col_idx])
      taxa_vec[is.na(taxa_vec) | taxa_vec == ""] <- "Unclassified"
      rel_ab    <- sweep(seqtab_nochim, 1, rowSums(seqtab_nochim), "/")
      taxa_uniq <- unique(taxa_vec)
      mat_genus <- sapply(taxa_uniq, function(t)
        rowSums(rel_ab[, taxa_vec == t, drop=FALSE]))
      if (is.null(dim(mat_genus)))
        mat_genus <- matrix(mat_genus, nrow=1, dimnames=list(sample_names, taxa_uniq))

      prev    <- colMeans(mat_genus > 0) * 100
      mean_ab <- colMeans(mat_genus) * 100
      pv_df   <- data.frame(Genus=taxa_uniq, Prevalence=prev,
                             MeanRelAbundance=mean_ab, stringsAsFactors=FALSE)

      if (has_ggplot2) {
        top_label <- head(taxa_uniq[order(mean_ab, decreasing=TRUE)], 10)
        pv_df$Label <- ifelse(pv_df$Genus %in% top_label, pv_df$Genus, "")
        p <- ggplot2::ggplot(pv_df[pv_df$MeanRelAbundance > 0, ],
                             ggplot2::aes(x=MeanRelAbundance, y=Prevalence, label=Label)) +
          ggplot2::geom_point(alpha=0.6, colour="#3b82f6", size=2.5) +
          ggplot2::geom_text(size=2.8, vjust=-0.6, colour="#1e293b") +
          ggplot2::scale_x_log10() +
          ggplot2::labs(title="Prevalence vs Mean Relative Abundance (Genus)",
                        x="Mean Relative Abundance (%, log scale)",
                        y="Prevalence (% samples)") +
          ggplot2::theme_bw(base_size=11)
        ggplot2::ggsave(file.path(opt$output, "prevalence_abundance.pdf"),
                        p, width=8, height=6, device="pdf")
      } else {
        pdf(file.path(opt$output, "prevalence_abundance.pdf"), width=8, height=6)
        par(mar=c(5,5,3,2))
        plot(mean_ab, prev, log="x", pch=16, col="#3b82f680", cex=1.5,
             main="Prevalence vs Mean Relative Abundance (Genus)",
             xlab="Mean Relative Abundance (%, log scale)",
             ylab="Prevalence (% samples)")
        top10 <- order(mean_ab, decreasing=TRUE)[1:min(10, length(mean_ab))]
        text(mean_ab[top10], prev[top10], labels=taxa_uniq[top10], pos=3, cex=0.7)
        dev.off()
      }
      cat("  prevalence_abundance.pdf\n")
    }
  }
}, error=function(e) cat("  [skip] prevalence plot:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 9 — OBSERVED ASVs PER SAMPLE
# ═══════════════════════════════════════════════════════════════
tryCatch({
  obs <- rowSums(seqtab_nochim > 0)
  if (has_ggplot2) {
    df <- data.frame(Sample=factor(sample_names, levels=sample_names),
                     ASVs=as.integer(obs))
    p  <- ggplot2::ggplot(df, ggplot2::aes(x=Sample, y=ASVs, fill=Sample)) +
      ggplot2::geom_bar(stat="identity") +
      ggplot2::scale_fill_manual(values=point_col) +
      ggplot2::labs(title="Observed ASVs per Sample", x="Sample", y="Observed ASVs") +
      ggplot2::theme_bw(base_size=11) +
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45, hjust=1),
                     legend.position="none")
    ggplot2::ggsave(file.path(opt$output, "observed_asvs.pdf"),
                    p, width=max(5, n_samp*0.8+2), height=5, device="pdf")
  } else {
    pdf(file.path(opt$output, "observed_asvs.pdf"), width=max(5, n_samp*0.8+2), height=5)
    par(mar=c(7,5,3,2))
    barplot(obs, names.arg=sample_names, col=point_col, border=NA,
            main="Observed ASVs per Sample", ylab="Observed ASVs", las=2, cex.names=0.85)
    dev.off()
  }
  cat("  observed_asvs.pdf\n")
}, error=function(e) cat("  [skip] observed ASVs:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 10 — GROUP MEAN STACKED BARS (per metadata col × level)
# ═══════════════════════════════════════════════════════════════
if (length(meta_cols) > 0 && !is.null(tax)) {
  cat("Generating group mean stacked bars...\n")
  for (col_name in names(meta_cols)) {
    gv   <- meta_cols[[col_name]]
    grps <- unique(gv[nchar(gv) > 0])
    if (length(grps) < 2) next
    safe_col <- gsub("[^a-zA-Z0-9]", "_", col_name)

    for (lvl in c("Phylum","Class","Order","Family","Genus")) {
      tryCatch({
        col_idx <- which(colnames(tax) == lvl)
        if (length(col_idx) == 0) next

        taxa_vec  <- sub("^[a-z]__", "", tax[, col_idx])
        taxa_vec[is.na(taxa_vec) | taxa_vec == ""] <- "Unclassified"
        rel_ab    <- sweep(seqtab_nochim, 1, rowSums(seqtab_nochim), "/") * 100
        taxa_uniq <- unique(taxa_vec)

        mat <- sapply(taxa_uniq, function(t)
          rowSums(rel_ab[, taxa_vec == t, drop=FALSE]))
        if (is.null(dim(mat)))
          mat <- matrix(mat, nrow=1, dimnames=list(sample_names, taxa_uniq))

        # Mean abundance per group
        grp_mat <- do.call(rbind, lapply(grps, function(g) {
          idx <- which(gv == g)
          if (length(idx) == 0) return(rep(0, ncol(mat)))
          if (length(idx) == 1) return(mat[idx, ])
          colMeans(mat[idx, , drop=FALSE])
        }))
        rownames(grp_mat) <- grps

        # Top N by overall mean (uses opt$topN from UI)
        top_n  <- min(top_n_taxa, ncol(grp_mat))
        ord    <- order(colMeans(grp_mat), decreasing=TRUE)
        if (ncol(grp_mat) > top_n) {
          other  <- rowSums(grp_mat[, ord[(top_n+1):ncol(grp_mat)], drop=FALSE])
          grp_mat <- cbind(grp_mat[, ord[1:top_n], drop=FALSE], Other=other)
        } else {
          grp_mat <- grp_mat[, ord, drop=FALSE]
        }

        out_f <- file.path(opt$output,
                           sprintf("group_mean_%s_%s.pdf", safe_col, tolower(lvl)))
        tax_stacked_bar(
          grp_mat,
          title_str = sprintf("Mean Relative Abundance by %s — Top %d %s",
                               col_name, top_n_taxa, lvl),
          outfile   = out_f,
          x_title   = col_name
        )
      }, error=function(e) cat("  [skip] group mean", col_name, lvl, ":", e$message, "\n"))
    }
  }
}

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 11 — TAXONOMY HEATMAPS WITH METADATA ANNOTATION
# ═══════════════════════════════════════════════════════════════
if (!is.null(tax) && has_pheatmap) {
  cat("Generating taxonomy heatmaps...\n")

  # Build annotation dataframe from all metadata columns
  ann_col_hm    <- NULL
  ann_colors_hm <- list()
  if (length(meta_cols) > 0) {
    ann_col_hm <- data.frame(
      lapply(meta_cols, function(gv) factor(gv[sample_names])),
      row.names = sample_names, stringsAsFactors = FALSE
    )
    names(ann_col_hm) <- names(meta_cols)
    for (cn in names(meta_cols)) {
      gp <- meta_pals[[cn]]
      lvs <- levels(ann_col_hm[[cn]])
      ann_colors_hm[[cn]] <- gp[lvs[lvs %in% names(gp)]]
    }
  }

  for (hm_lvl in c("Genus","Family","Phylum")) {
    tryCatch({
      col_idx_hm <- which(colnames(tax) == hm_lvl)
      if (length(col_idx_hm) == 0) next

      tv <- sub("^[a-z]__", "", tax[, col_idx_hm])
      tv[is.na(tv) | tv == ""] <- "Unclassified"
      rel_hm <- sweep(seqtab_nochim, 1, rowSums(seqtab_nochim), "/") * 100
      tu <- unique(tv)
      mat_hm <- sapply(tu, function(t) rowSums(rel_hm[, tv == t, drop=FALSE]))
      if (is.null(dim(mat_hm)))
        mat_hm <- matrix(mat_hm, nrow=1, dimnames=list(sample_names, tu))

      top_n_hm <- if (hm_lvl == "Phylum") min(top_n_taxa, ncol(mat_hm)) else min(top_n_taxa, ncol(mat_hm))
      top_taxa_hm <- names(sort(colMeans(mat_hm), decreasing=TRUE))[1:top_n_hm]
      heat_mat_hm <- t(mat_hm[, top_taxa_hm, drop=FALSE])   # taxa × samples

      # ── Guards for degenerate matrices ──────────────────────────────
      # pheatmap fails with "'from' must be a finite number" when it tries to
      # build colour breaks from a matrix that is entirely NaN. That happens
      # with scale="row" on a single sample: every row has sd 0, so every
      # scaled value is NaN. Clustering likewise needs >= 2 rows/columns.
      heat_mat_hm <- heat_mat_hm[, colSums(is.finite(heat_mat_hm)) > 0, drop=FALSE]
      heat_mat_hm <- heat_mat_hm[rowSums(is.finite(heat_mat_hm)) > 0, , drop=FALSE]
      if (nrow(heat_mat_hm) < 2 || ncol(heat_mat_hm) < 1) {
        cat("  [skip] heatmap ", hm_lvl, ": not enough data (",
            nrow(heat_mat_hm), " taxa x ", ncol(heat_mat_hm), " samples)\n", sep="")
        next
      }
      row_var  <- apply(heat_mat_hm, 1, function(r) stats::sd(r, na.rm=TRUE))
      hm_scale <- if (ncol(heat_mat_hm) >= 3 && any(is.finite(row_var) & row_var > 0))
        "row" else "none"
      if (hm_scale == "row") {
        # drop constant rows — they scale to NaN and poison the break calculation
        heat_mat_hm <- heat_mat_hm[is.finite(row_var) & row_var > 0, , drop=FALSE]
        if (nrow(heat_mat_hm) < 2) hm_scale <- "none"
      }
      cluster_rows_hm <- nrow(heat_mat_hm) >= 3
      cluster_cols_hm <- ncol(heat_mat_hm) >= 3
      top_n_hm <- nrow(heat_mat_hm)

      hm_colors <- switch(hm_lvl,
        Genus   = colorRampPalette(c("#f0f4ff","#3b82f6","#1e1b4b"))(100),
        Family  = colorRampPalette(c("#fff7ed","#f97316","#431407"))(100),
        Phylum  = colorRampPalette(c("#f0fff4","#22c55e","#14532d"))(100)
      )
      hm_title <- sprintf("Top %d %s — Relative Abundance Heatmap", top_n_hm, hm_lvl)
      hm_file  <- file.path(opt$output, sprintf("taxonomy_heatmap_%s.pdf", tolower(hm_lvl)))
      hm_w     <- max(8, n_samp * 0.6 + 4 + length(meta_cols) * 0.8)
      hm_h     <- max(8, top_n_hm * 0.35 + 3)

      pheatmap::pheatmap(
        heat_mat_hm,
        annotation_col    = ann_col_hm,
        annotation_colors = if (length(ann_colors_hm) > 0) ann_colors_hm else NULL,
        color             = hm_colors,
        scale             = hm_scale,
        cluster_rows      = cluster_rows_hm,
        cluster_cols      = cluster_cols_hm,
        clustering_distance_rows = "euclidean",
        clustering_distance_cols = "euclidean",
        main              = hm_title,
        fontsize_row      = max(5, min(9, 200/top_n_hm)),
        fontsize_col      = 8,
        filename          = hm_file,
        width             = hm_w,
        height            = hm_h
      )
      cat("  ", basename(hm_file), "\n", sep="")
    }, error=function(e) cat("  [skip] heatmap", hm_lvl, ":", e$message, "\n"))
  }
}

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 12 — GROUPED ALPHA DIVERSITY BOXPLOTS
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (length(meta_cols) > 0 && has_ggplot2 && has_reshape2 &&
      file.exists(file.path(opt$output, "alpha_diversity.csv"))) {
    cat("Generating grouped alpha boxplots...\n")
    alpha_df2 <- read.csv(file.path(opt$output, "alpha_diversity.csv"),
                          stringsAsFactors=FALSE)

    for (col_name in names(meta_cols)) {
      gv <- meta_cols[[col_name]]
      gp <- meta_pals[[col_name]]
      grps <- unique(gv[nchar(gv) > 0])
      if (length(grps) < 2) next

      alpha_df2[["Group_"]] <- gv[alpha_df2$Sample]
      alpha_df2[["Group_"]][is.na(alpha_df2[["Group_"]])] <- ""
      sub_df <- alpha_df2[nchar(alpha_df2[["Group_"]]) > 0, ]
      sub_df[["Group_"]] <- factor(sub_df[["Group_"]], levels=grps)

      long <- reshape2::melt(
        sub_df[, c("Sample","Group_","Observed","Chao1","Shannon","Simpson")],
        id.vars = c("Sample","Group_"),
        variable.name = "Metric", value.name = "Value"
      )

      safe_col <- gsub("[^a-zA-Z0-9]", "_", col_name)
      out_f    <- file.path(opt$output, sprintf("alpha_boxplot_%s.pdf", safe_col))

      p <- ggplot2::ggplot(long, ggplot2::aes(x=Group_, y=Value, fill=Group_)) +
        ggplot2::geom_boxplot(alpha=0.7, outlier.shape=NA) +
        ggplot2::geom_jitter(ggplot2::aes(colour=Group_), width=0.18, size=2.5, alpha=0.85) +
        ggplot2::scale_fill_manual(values=gp) +
        ggplot2::scale_colour_manual(values=gp) +
        ggplot2::facet_wrap(~Metric, scales="free_y", ncol=2) +
        ggplot2::labs(title=sprintf("Alpha Diversity by %s", col_name),
                      x=col_name, y="Value") +
        ggplot2::theme_bw(base_size=11) +
        ggplot2::theme(axis.text.x=ggplot2::element_text(angle=30, hjust=1),
                       legend.position="none")
      ggplot2::ggsave(out_f, p,
                      width=max(8, length(grps)*1.8+3), height=8, device="pdf")
      cat("  ", basename(out_f), "\n", sep="")
    }
  }
}, error=function(e) cat("  [skip] grouped alpha boxplots:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 13 — GROUPED RAREFACTION CURVES (coloured by group)
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (has_vegan && length(meta_cols) > 0 && n_samp >= 2) {
    cat("Generating grouped rarefaction curves...\n")
    min_reads <- min(rowSums(seqtab_nochim))
    step_size <- max(1, floor(min_reads / 100))

    for (col_name in names(meta_cols)) {
      gv   <- meta_cols[[col_name]]
      gp   <- meta_pals[[col_name]]
      grps <- unique(gv[nchar(gv) > 0])
      if (length(grps) < 2) next

      cols_samp <- setNames(sapply(sample_names, function(s) {
        g <- gv[s]
        if (nchar(g) > 0 && g %in% names(gp)) gp[[g]] else "#aaaaaa"
      }), sample_names)

      safe_col <- gsub("[^a-zA-Z0-9]", "_", col_name)
      out_f    <- file.path(opt$output, sprintf("rarefaction_%s.pdf", safe_col))

      pdf(out_f, width=9, height=6)
      vegan::rarecurve(seqtab_nochim, step=step_size, col=cols_samp, lwd=2,
                       label=(n_samp <= 12),
                       main=sprintf("Rarefaction Curves — coloured by %s", col_name),
                       xlab="Reads Sampled", ylab="Observed ASVs")
      abline(v=min_reads, lty=2, col="gray50")
      legend("bottomright", legend=grps, col=gp[grps], lty=1, lwd=2,
             bty="n", cex=0.9, title=col_name)
      dev.off()
      cat("  ", basename(out_f), "\n", sep="")
    }
  }
}, error=function(e) cat("  [skip] grouped rarefaction:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 14 — PREVALENCE BY GROUP (faceted per metadata col)
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (!is.null(tax) && n_samp >= 2 && has_ggplot2 && length(meta_cols) > 0) {
    cat("Generating prevalence by group plots...\n")
    col_idx_pv <- which(colnames(tax) == "Genus")
    if (length(col_idx_pv) > 0) {
      tv_pv  <- sub("^[a-z]__", "", tax[, col_idx_pv])
      tv_pv[is.na(tv_pv) | tv_pv == ""] <- "Unclassified"
      rel_pv <- sweep(seqtab_nochim, 1, rowSums(seqtab_nochim), "/")
      tu_pv  <- unique(tv_pv)
      mat_pv <- sapply(tu_pv, function(t) rowSums(rel_pv[, tv_pv == t, drop=FALSE]))
      if (is.null(dim(mat_pv)))
        mat_pv <- matrix(mat_pv, nrow=1, dimnames=list(sample_names, tu_pv))

      for (col_name in names(meta_cols)) {
        tryCatch({
          gv   <- meta_cols[[col_name]]
          gp   <- meta_pals[[col_name]]
          grps <- unique(gv[nchar(gv) > 0])
          if (length(grps) < 2) next

          prev_list <- lapply(grps, function(g) {
            idx <- which(gv == g)
            if (length(idx) == 0) return(NULL)
            sub_mat <- mat_pv[idx, , drop=FALSE]
            if (is.null(dim(sub_mat))) sub_mat <- matrix(sub_mat, nrow=1)
            data.frame(
              Genus            = tu_pv,
              Prevalence       = colMeans(sub_mat > 0) * 100,
              MeanRelAbundance = colMeans(sub_mat) * 100,
              Group            = g, stringsAsFactors = FALSE
            )
          })
          prev_df <- do.call(rbind, Filter(Negate(is.null), prev_list))
          prev_df$Group <- factor(prev_df$Group, levels=grps)

          # Label top 8 per group by mean abundance
          prev_df$Label <- ""
          for (g in grps) {
            idx2 <- which(prev_df$Group == g & prev_df$MeanRelAbundance > 0)
            if (length(idx2) == 0) next
            top8 <- idx2[order(prev_df$MeanRelAbundance[idx2], decreasing=TRUE)[1:min(8, length(idx2))]]
            prev_df$Label[top8] <- prev_df$Genus[top8]
          }

          safe_col <- gsub("[^a-zA-Z0-9]", "_", col_name)
          out_f    <- file.path(opt$output, sprintf("prevalence_by_%s.pdf", safe_col))
          n_cols_facet <- min(3, length(grps))

          p <- ggplot2::ggplot(prev_df[prev_df$MeanRelAbundance > 0, ],
                               ggplot2::aes(x=MeanRelAbundance, y=Prevalence,
                                            colour=Group, label=Label)) +
            ggplot2::geom_point(alpha=0.7, size=2) +
            ggplot2::geom_text(size=2.4, vjust=-0.6, show.legend=FALSE) +
            ggplot2::scale_x_log10() +
            ggplot2::scale_colour_manual(values=gp) +
            ggplot2::facet_wrap(~Group, ncol=n_cols_facet) +
            ggplot2::labs(
              title = sprintf("Prevalence vs Mean Rel. Abundance by %s (Genus)", col_name),
              x     = "Mean Relative Abundance (%, log scale)",
              y     = "Prevalence (% samples)"
            ) +
            ggplot2::theme_bw(base_size=10) +
            ggplot2::theme(legend.position="none")
          ggplot2::ggsave(out_f, p,
                          width  = max(8, n_cols_facet * 3.5 + 1),
                          height = max(5, ceiling(length(grps)/n_cols_facet) * 3.5),
                          device = "pdf", limitsize=FALSE)
          cat("  ", basename(out_f), "\n", sep="")
        }, error=function(e) cat("  [skip] prevalence by", col_name, ":", e$message, "\n"))
      }
    }
  }
}, error=function(e) cat("  [skip] prevalence by group:", e$message, "\n"))

# ═══════════════════════════════════════════════════════════════
#  PLOT SECTION 15 — ASV RICHNESS BOXPLOT BY GROUP
# ═══════════════════════════════════════════════════════════════
tryCatch({
  if (length(meta_cols) > 0 && has_ggplot2) {
    cat("Generating ASV richness by group...\n")
    obs_df <- data.frame(Sample=sample_names,
                         ObservedASVs=as.integer(rowSums(seqtab_nochim > 0)),
                         stringsAsFactors=FALSE)
    # Attach the grouping columns.
    #
    # This used to read `metadata_df`, a name that is defined NOWHERE in this
    # file — the loader above calls it `meta_df`. Every run that supplied
    # metadata threw "object 'metadata_df' not found", the enclosing tryCatch
    # swallowed it, and the only symptom was one "[skip] ASV richness by group"
    # line in the log. ASV_richness_by_*.pdf has therefore never been written.
    #
    # It also merged on by.y="SampleID", which is one of the FOUR id spellings
    # the loader accepts (sampleid / sample_id / sample / #sampleid), so even
    # with the right variable a file headed `sampleId` would have failed. There
    # is nothing to merge: meta_df was already re-indexed to sample_names, and
    # meta_cols is keyed by sample name, so align by name and skip the join.
    for (col_name in names(meta_cols)) {
      obs_df[[col_name]] <- unname(meta_cols[[col_name]][obs_df$Sample])
    }
    # names(), not the list itself: `for (x in meta_cols)` binds x to each
    # named VECTOR of group values, so col_name was c("Feed","Reactor",...) and
    # paste0() vectorised into one filename per sample. Every other loop over
    # meta_cols in this file already uses names(); this one site did not, and
    # the undefined `metadata_df` above aborted the section before the loop ran,
    # so the mistake was never reached and never reported.
    for (col_name in names(meta_cols)) {
      tryCatch({
        out_f <- file.path(opt$output, paste0("ASV_richness_by_", col_name, ".pdf"))
        obs_df[[col_name]] <- factor(obs_df[[col_name]])
        p <- ggplot2::ggplot(obs_df, ggplot2::aes_string(x=col_name, y="ObservedASVs", fill=col_name)) +
          ggplot2::geom_boxplot(outlier.size=1.5, alpha=0.85) +
          ggplot2::geom_jitter(width=0.15, size=1.2, alpha=0.6) +
          ggplot2::labs(title=paste("ASV Richness by", col_name),
                        x=col_name, y="Observed ASVs") +
          ggplot2::theme_bw(base_size=13) +
          ggplot2::theme(legend.position="none")
        ggplot2::ggsave(out_f, p, width=7, height=5, device="pdf")
        cat("  ", basename(out_f), "\n", sep="")
      }, error=function(e) cat("  [skip] ASV richness by", col_name, ":", e$message, "\n"))
    }
  }
}, error=function(e) cat("  [skip] ASV richness by group:", e$message, "\n"))

# =============================================================
#  SECTION -- TAX4FUN2 FUNCTIONAL PREDICTION (optional)
# =============================================================
if (isTRUE(opt$tax4fun)) {
  cat("\n--- Tax4Fun2 Functional Prediction ---\n")
  tryCatch({
    if (!requireNamespace("Tax4Fun2", quietly=TRUE)) {
      cat("  [skip] Tax4Fun2 package not installed.\n")
      cat("  Install: Rscript -e \"install.packages('Tax4Fun2',\n")
      cat("    repos=c('https://bwemheu.r-universe.dev','https://cloud.r-project.org'))\"\n")
    } else {
      tf2_dir <- file.path(opt$output, "Tax4Fun2")
      dir.create(tf2_dir, recursive=TRUE, showWarnings=FALSE)

      # Export ASV sequences as FASTA
      asv_seqs <- colnames(seqtab_nochim)
      asv_ids  <- paste0("ASV", seq_along(asv_seqs))
      fasta_lines <- c(rbind(paste0(">", asv_ids), asv_seqs))
      asv_fasta <- file.path(tf2_dir, "ASVs.fasta")
      writeLines(fasta_lines, asv_fasta)
      cat("  ASV FASTA exported\n")

      # Export abundance table (CSV for the user, TSV for Tax4Fun2 itself —
      # makeFunctionalPrediction() reads a tab-delimited table with ASV ids in
      # the first column, not a CSV).
      abund_df <- data.frame(SampleID=rownames(seqtab_nochim),
                             as.data.frame(seqtab_nochim),
                             stringsAsFactors=FALSE)
      colnames(abund_df)[-1] <- asv_ids
      abund_csv <- file.path(tf2_dir, "ASV_table.csv")
      write.csv(abund_df, abund_csv, row.names=FALSE)

      t4f_tab <- data.frame(ASV = asv_ids,
                            t(as.data.frame(seqtab_nochim)),
                            check.names = FALSE, stringsAsFactors = FALSE)
      colnames(t4f_tab)[-1] <- rownames(seqtab_nochim)
      abund_tsv <- file.path(tf2_dir, "ASV_table.txt")
      write.table(t4f_tab, abund_tsv, sep="\t", quote=FALSE, row.names=FALSE)
      cat("  ASV table exported\n")

      # Reference data path
      ref_dir <- if (nchar(opt$tax4fun_ref) > 0) opt$tax4fun_ref else
        file.path(path.expand("~"), "r16s-app", "databases",
                  "Tax4Fun2_ReferenceData_v2")

      if (!dir.exists(ref_dir)) {
        cat("  [skip] Tax4Fun2 reference data not found at:", ref_dir, "\n")
        cat("  Download: https://zenodo.org/record/6327578\n")
      } else {
        # Tax4Fun2 v2 has no single Tax4Fun2() entry point — the workflow is
        # runRefBlast() to map ASVs against the reference, then
        # makeFunctionalPrediction() to turn those hits into KEGG profiles.
        # Calling Tax4Fun2::Tax4Fun2() fails with "not an exported object".
        t4f_ns   <- asNamespace("Tax4Fun2")
        has_fn   <- function(n) exists(n, envir=t4f_ns, inherits=FALSE)
        tmp_dir  <- file.path(tf2_dir, "tmp")

        if (has_fn("runRefBlast") && has_fn("makeFunctionalPrediction")) {
          cat("  Running Tax4Fun2 (runRefBlast + makeFunctionalPrediction)...\n")
          Tax4Fun2::runRefBlast(
            path_to_otus           = asv_fasta,
            path_to_reference_data = ref_dir,
            path_to_temp_folder    = tmp_dir,
            database_mode          = "Ref99NR",
            use_force              = TRUE,
            num_threads            = THREADS
          )
          Tax4Fun2::makeFunctionalPrediction(
            path_to_otu_table         = abund_tsv,
            path_to_reference_data    = ref_dir,
            path_to_temp_folder       = tmp_dir,
            database_mode             = "Ref99NR",
            normalize_by_copy_number  = TRUE,
            min_identity_to_reference = 0.97,
            normalize_pathways        = FALSE
          )
          cat("  Tax4Fun2 complete. Results in:", tmp_dir, "\n")
        } else if (has_fn("Tax4Fun2")) {
          cat("  Running Tax4Fun2 (single-call API)...\n")
          Tax4Fun2::Tax4Fun2(
            file_path_otu_table = abund_csv,
            file_path_ref_data  = ref_dir,
            path_to_working_dir = tf2_dir,
            use_parallel        = FALSE
          )
          cat("  Tax4Fun2 complete. Results in:", tf2_dir, "\n")
        } else {
          cat("  [skip] Installed Tax4Fun2 exposes neither runRefBlast() nor Tax4Fun2().\n")
          cat("  Functions found:", paste(head(ls(t4f_ns), 10), collapse=", "), "\n")
        }
      }
    }
  }, error=function(e) cat("  [skip] Tax4Fun2:", e$message, "\n"))
}

# =============================================================
#  EXTRA VIZ — interactive chart CSVs for Edit Charts
#  PCoA, NMDS, Jaccard, Rarefaction, ASV lengths
# =============================================================
tryCatch({
  extra_script <- file.path(dirname(sub("--file=", "",
    grep("--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])),
    "dada2_extra_viz.R")
  if (!is.na(extra_script) && file.exists(extra_script)) {
    source(extra_script)
    dada2_extra_viz(opt$output)
  }
}, error=function(e) cat("  [skip] Extra viz:", e$message, "\n"))

# =============================================================
#  PHYLOGENETIC TREE — export ASV FASTA + build NJ/ML tree
#  Produces phylo_tree.nwk for circular tree visualization
# =============================================================
tryCatch({
  cat("\n── Phylogenetic Tree ────────────────────────────────────────────\n")
  seqtab_nochim <- seqtab_every          # asvs.fasta names the ASVs of asv_table.csv, set aside or not
  asv_seqs <- colnames(seqtab_nochim)
  n_asvs   <- length(asv_seqs)
  cat("  ASVs to align:", n_asvs, "\n")

  # Limit to top 500 ASVs by total reads (performance)
  if (n_asvs > 500) {
    asv_totals <- colSums(seqtab_nochim)
    top_idx    <- order(asv_totals, decreasing=TRUE)[1:500]
    asv_seqs   <- asv_seqs[top_idx]
    cat("  Limiting to top 500 ASVs by abundance\n")
  }

  # Write FASTA file
  fasta_out <- file.path(opt$output, "asvs.fasta")
  asv_ids   <- paste0("ASV", seq_along(asv_seqs))
  fasta_lines <- character(length(asv_seqs) * 2)
  for (i in seq_along(asv_seqs)) {
    fasta_lines[2*i - 1] <- paste0(">", asv_ids[i])
    fasta_lines[2*i]     <- asv_seqs[i]
  }
  writeLines(fasta_lines, fasta_out)
  cat("  ✓ asvs.fasta written (", length(asv_seqs), "sequences)\n")

  # ── Build the tree in a SEPARATE R process ───────────────────────────────
  # The aligners and the ML optimiser allocate in C, and when they run out of
  # memory they abort the whole R process ("An irrecoverable exception
  # occurred") rather than raising a condition tryCatch() can catch. Inline,
  # that killed this script at its very last step — after every result file had
  # already been written — so a perfectly good run was reported as a failure.
  # Isolated in its own process, the worst case is a missing tree file.
  rscript_bin <- file.path(R.home("bin"), "Rscript")
  tree_script <- file.path(SCRIPT_DIR, "build_tree.R")
  tree_nwk    <- file.path(opt$output, "phylo_tree.nwk")

  if (file.exists(tree_script)) {
    ret_tree <- suppressWarnings(system2(rscript_bin,
      args = c(shQuote(tree_script), shQuote(opt$output), as.character(THREADS)),
      stdout = "", stderr = ""))
    if (!file.exists(tree_nwk)) {
      if (!identical(ret_tree, 0L))
        cat("  [warn] Tree builder exited abnormally — continuing without a tree.\n")
      else
        cat("  [skip] No tree was produced — continuing.\n")
    }
  } else {
    cat("  [skip] build_tree.R not found at", tree_script, "\n")
  }
}, error=function(e) cat("  [skip] Tree step failed:", e$message, "\n"))

# =============================================================
#  DONE
# =============================================================
cat("\n========================================\n")
cat("  dada2_pipeline.R completed successfully\n")
cat("========================================\n")
cat("Output directory:", opt$output, "\n")
