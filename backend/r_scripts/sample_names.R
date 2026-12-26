# =============================================================================
#  sample_names.R — the sample names of sample_manifest.json for the pipelines
#  that find their reads by file name (ITS, COX1, PacBio).
#
#  The console writes the job's sample table as sample_manifest.json beside the
#  reads: [{sample, file1, file2}, …]. DADA2 16S, Emu, VSEARCH and shotgun read
#  it; these three named the samples after the files whatever the table said, so
#  a name changed in the app came back as the file's on every run.
# =============================================================================

# files: the R1 (or single) files, in the order of `names` (the names made from
# the file names). Returns list(keep, names): the files the run uses and their
# names. A file with no row was taken out of the run in the console (its x
# button), as DADA2 16S has it. A table that names two files alike cannot be
# used: every file is kept under its own name.
manifest_samples <- function(input_dir, files, names) {
  as_is <- list(keep = rep(TRUE, length(files)), names = names)
  mf <- file.path(input_dir, "sample_manifest.json")
  if (!file.exists(mf)) return(as_is)
  m <- tryCatch(as.data.frame(jsonlite::fromJSON(mf, simplifyDataFrame = TRUE), stringsAsFactors = FALSE),
                error = function(e) NULL)
  if (is.null(m) || !all(c("sample", "file1") %in% colnames(m)) || nrow(m) == 0) return(as_is)
  got  <- as.character(m$sample)[match(basename(files), as.character(m$file1))]
  got  <- gsub("[\\\\/]+", "_", trimws(got))
  keep <- !is.na(got) & got != ""
  if (!any(keep)) return(as_is)
  if (anyDuplicated(got[keep])) {
    cat("  [WARN] sample_manifest.json gives two files one name - sample names taken from the file names\n")
    return(as_is)
  }
  if (any(!keep))
    cat("  Not in the job's sample table, left out of this run:", paste(basename(files)[!keep], collapse = ", "), "\n")
  if (any(got[keep] != names[keep])) cat("  Sample names from the job's sample table (sample_manifest.json)\n")
  list(keep = keep, names = got[keep])
}
