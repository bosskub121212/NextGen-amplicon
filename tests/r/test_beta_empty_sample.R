# One sample that kept no reads used to take the whole beta-diversity section
# with it: rowSums == 0 makes the relative-abundance row NaN, vegdist() stops
# with "missing values are not allowed", and the block's own tryCatch turned
# that into one line — "[skip] beta diversity" — while PCoA, NMDS, UPGMA, the
# heatmap, PERMANOVA and the distance matrix the dendrogram and the NJ tree
# fall back on all disappeared from the report.
fails <- 0L
ck <- function(name, ok, extra = "") {
  if (isTRUE(ok)) cat("  ok    ", name, "\n")
  else { cat("  FAIL  ", name, " ", extra, "\n"); fails <<- fails + 1L }
}

if (!requireNamespace("vegan", quietly = TRUE)) {
  cat("  --     vegan is not installed here — the distance checks are skipped\n")
} else {
  m <- matrix(c(10, 5, 1, 0, 0, 0, 7, 3, 2, 4, 9, 1), nrow = 4, byrow = TRUE,
              dimnames = list(c("N1", "PKM_empty", "N2", "N3"), c("asv1", "asv2", "asv3")))
  old <- tryCatch({ vegan::vegdist(m / rowSums(m), method = "bray"); "no error" },
                  error = function(e) conditionMessage(e))
  ck("the old way really does stop on an empty sample", grepl("missing values", old), old)

  keep <- rowSums(m) > 0
  d <- as.matrix(vegan::vegdist(m[keep, , drop = FALSE] / rowSums(m[keep, , drop = FALSE]),
                                method = "bray"))
  ck("leaving it out gives the distances for everything else",
     nrow(d) == 3 && all(rownames(d) == c("N1", "N2", "N3")) && all(is.finite(d)))
  ck("and the empty sample is simply not in them", !("PKM_empty" %in% rownames(d)))
}

src <- paste(readLines(commandArgs(trailingOnly = TRUE)[1], warn = FALSE), collapse = "\n")
ck("the pipeline drops empty samples before measuring distances",
   grepl("bd_keep  <- rowSums(seqtab_nochim) > 0", src, fixed = TRUE))
ck("it names them in the log rather than going quiet",
   grepl("kept no reads and are left out of the distances", src, fixed = TRUE))
ck("the narrowed per-sample vectors are put back for the later sections",
   grepl(".bd_was <- list(", src, fixed = TRUE) && grepl("sample_names <- .bd_was$sn", src, fixed = TRUE))
ck("three samples with reads are still enough to measure",
   grepl("if (sum(bd_keep) >= 3 && has_vegan)", src, fixed = TRUE))

if (fails > 0L) { cat("\n", fails, " check(s) failed\n", sep = ""); quit(status = 1) }
cat("All beta-diversity checks passed\n")
