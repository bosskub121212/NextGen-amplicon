# =============================================================================
#  plot_helpers.R — one taxonomy-bar spec shared by every renderer
#
#  The same stacked bar is drawn three times in this app: by dada2_pipeline.R
#  (taxonomy_<rank>.pdf), by viz_pipeline.R (04_taxonomy_<rank>.pdf), and by the
#  browser with Plotly (PreviewPage.tsx). They were drawing it three different
#  ways, and the differences all showed up at once on the same sample:
#
#    * viz_pipeline.R loaded the taxonomy with tax_mat[is.na(tax_mat)] <- "",
#      then replaced only NA with "Unclassified" — so the 45.7% unassigned group
#      kept an EMPTY label. It rendered as a blank legend row in the PDF and as
#      "Unknown" in the browser, which is the JS fallback for an empty name.
#    * ggplot2 puts the FIRST factor level at the TOP of a stack; Plotly puts the
#      first trace at the BOTTOM. Same data, same order, mirrored bars.
#    * viz_pipeline used scales::hue_pal(), dada2_pipeline used its own 50-colour
#      list, and the browser used a third one — so a genus was a different colour
#      in each of the three views of the same run.
#
#  Anything that draws a taxonomy bar sources this file and uses these three
#  functions, so the PDF a customer receives and the chart on screen agree.
#
#  THE SPEC (the browser already did this; the PDFs now match it)
#    label   unassigned is always "Unclassified", never "", NA or "Unknown"
#    order   descending total abundance, with "Other" pinned last
#    stack   first item at the BOTTOM, so the largest group is the base
#    legend  reversed, so reading the legend top-to-bottom follows the bar
#            top-to-bottom
#    colour  by position in that order, from one shared list; "Unclassified"
#            and "Other" are always grey and never consume a colour slot
# =============================================================================

TAXA_UNASSIGNED <- "Unclassified"
TAXA_OTHER      <- "Other"

# Kept character-for-character in sync with DEFAULT_COLORS in
# frontend/src/pages/PreviewPage.tsx. Editing one without the other puts the
# colours back out of step, which is the bug this file exists to prevent.
TAXA_PALETTE <- c(
  "#3b82f6","#ef4444","#10b981","#f59e0b","#8b5cf6",
  "#06b6d4","#f97316","#84cc16","#ec4899","#14b8a6",
  "#6366f1","#a855f7","#22d3ee","#fb923c","#a3e635",
  "#f472b6","#2dd4bf","#818cf8","#fb7185","#fbbf24",
  "#0ea5e9","#d946ef","#65a30d","#dc2626","#7c3aed",
  "#0891b2","#be123c","#4d7c0f","#c2410c","#1d4ed8",
  "#9333ea","#047857","#b45309","#0369a1","#a21caf",
  "#15803d","#b91c1c","#4338ca","#0f766e","#c026d3"
)
TAXA_COL_UNASSIGNED <- "#9ca3af"
TAXA_COL_OTHER      <- "#d1d5db"


# Every spelling of "we could not assign this" collapses to one label. Covers
# NA, empty and whitespace-only strings, the literal "NA" that survives a CSV
# round-trip, the JS-side "Unknown", and QIIME-style "g__" / "g__unassigned"
# prefixes that otherwise appear as their own taxon.
tax_clean_labels <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- trimws(sub("^[a-z]__", "", x))
  blank <- x == "" |
    grepl("^(na|nan|null|unknown|unassigned|unclassified|uncultured|undetermined)$",
          x, ignore.case = TRUE)
  x[blank] <- TAXA_UNASSIGNED
  # "Lactobacillus--other": the reference's own label for an unresolved part of the genus. The report counts it
  # under the genus; two bars of one genus here made the chart and the report disagree.
  y <- sub("--+(other|unclassified|uncultured|unknown)$", "", x, ignore.case = TRUE)
  ifelse(nzchar(y), y, x)
}


# The conserved 16S site at position 515 (GTGYCAGCMGCCGCGGTAA) is in the sequence, on either strand, with up to 4 of its
# 19 bases different: report_builder.has_core_16s().
tax_has_core_16s <- function(s) {
  s <- chartr("U", "T", toupper(s))
  if (grepl("GTG[CT]CAGC[AC]GCCGCGGTAA", s)) return(TRUE)
  v <- utf8ToInt(s)
  k <- 19L
  if (length(v) < k) return(FALSE)
  A <- 65L; C <- 67L; G <- 71L; T_ <- 84L
  fwd <- list(G, T_, G, c(C, T_), C, A, G, C, c(A, C), G, C, C, G, C, G, G, T_, A, A)
  comp <- function(b) c(`65` = T_, `67` = G, `71` = C, `84` = A)[as.character(b)]
  at <- 0:(length(v) - k)
  for (site in list(fwd, lapply(rev(fwd), comp))) {
    d <- integer(length(at))
    for (j in seq_len(k)) d <- d + !(v[at + j] %in% site[[j]])
    if (any(d <= 4L)) return(TRUE)
  }
  FALSE
}


# TRUE for the rows of a taxonomy table that are not the community of the marker: host organelles
# (mitochondria, chloroplasts; they sit in the table as an ordinary family) and, for a bacterial marker,
# eukaryotes. The same rule as report_builder.Run._classify, so that every chart is of the reads the
# report counts. All FALSE when nothing else would be left. `tax`: matrix or data frame, ranks as columns.
# Third rule (v2.86.5), bacterial markers with sequences: 16S primers also pick up pieces of the host's nuclear DNA.
# They have no name below "Bacteria" and any length but the amplicon's (job Inflam: 96 % of A18 was "Unclassified",
# 40-340 bp human fragments beside 427 bp amplicons). An ASV without a genus whose length is more than 15 % off the
# median length of the ASVs with one is set aside. So is (v2.86.6) one of
# the right length without a family and without the conserved 16S site at 515, when at least 90 % of the ASVs with a genus hold it. An ASV
# with a genus never is.
# report_builder.nonspecific() and amp_data use the same rule. `seqs`: the sequences, when the row names are not.
tax_set_aside <- function(tax, marker = "16S", seqs = rownames(tax)) {
  n <- nrow(tax)
  if (is.null(n) || n == 0) return(logical(0))
  marker <- toupper(paste0(marker, ""))
  if (grepl("SHOTGUN", marker)) return(rep(FALSE, n))
  off <- rep(FALSE, n)
  for (j in seq_len(ncol(tax))) {
    v <- as.character(tax[, j])
    off <- off | (!is.na(v) & grepl("Mitochondria|Chloroplast(?!ida)", v, perl = TRUE))   # not Chloroplastida (green plants)
  }
  if (!grepl("18S|12S|ITS|COX|COI|CYTB|NEMA|EUK", marker)) {
    top <- intersect(c("Domain", "Kingdom"), colnames(tax))
    if (length(top)) {
      v <- sub("^[a-z]__", "", as.character(tax[, top[1]]))
      off <- off | (!is.na(v) & v == "Eukaryota")
    }
    if ("Genus" %in% colnames(tax) && length(seqs) == n && n > 0 &&
        all(grepl("^[ACGTUNacgtun]{20,}$", seqs))) {
      named <- !off & tax_clean_labels(tax[, "Genus"]) != TAXA_UNASSIGNED
      if (sum(named) >= 5) {
        len <- nchar(seqs); m <- stats::median(len[named])
        odd <- !off & !named & (len < 0.85 * m | len > 1.15 * m)
        q <- which(!off & !named & !odd &
                   (if ("Family" %in% colnames(tax)) tax_clean_labels(tax[, "Family"]) == TAXA_UNASSIGNED else TRUE))
        if (length(q)) {                       # the named ones are looked at only until more than 10 % lack the site
          missing <- 0L; limit <- sum(named) - 0.9 * sum(named) + 1e-9
          for (i in which(named)) {
            missing <- missing + !tax_has_core_16s(seqs[i])
            if (missing > limit) break
          }
          if (missing <= limit) odd[q] <- !vapply(seqs[q], tax_has_core_16s, logical(1))
        }
        off <- off | odd
      }
    }
  }
  if (all(off)) off[] <- FALSE
  off
}


# The mark that the tables and figures of a folder are of the community only: Download results leaves out the
# R figures of a run made before this (amp_combined._r_figures_old).
tax_set_aside_mark <- function(dir, n) {
  tryCatch(writeLines(sprintf('{"rule": 3, "features_set_aside": %d}', as.integer(n)),
                      file.path(dir, "set_aside.json")), error = function(e) invisible(NULL))
}


# Factor levels in draw order: biggest first, "Other" last. `abund` is any
# numeric vector parallel to `labels` (counts or percentages both work).
tax_order_levels <- function(labels, abund) {
  tot <- tapply(as.numeric(abund), labels, sum, na.rm = TRUE)
  tot <- tot[order(tot, decreasing = TRUE)]
  lv  <- names(tot)
  if (TAXA_OTHER %in% lv) lv <- c(setdiff(lv, TAXA_OTHER), TAXA_OTHER)
  lv
}


# Named colour vector for those levels. The two grey buckets are pinned and
# skipped in the rotation, so adding or removing an "Other" bucket does not
# shift every other taxon's colour.
tax_colors <- function(levels) {
  out <- character(length(levels))
  names(out) <- levels
  i <- 0L
  for (k in seq_along(levels)) {
    lv <- levels[k]
    if (identical(lv, TAXA_UNASSIGNED))      out[k] <- TAXA_COL_UNASSIGNED
    else if (identical(lv, TAXA_OTHER))      out[k] <- TAXA_COL_OTHER
    else { i <- i + 1L; out[k] <- TAXA_PALETTE[((i - 1L) %% length(TAXA_PALETTE)) + 1L] }
  }
  out
}


# The permutations for adonis2: every arrangement of the group labels where there are at most 10,000 (14 samples as
# 5 + 9: 2,002), so that the p-value is exact and the same in every file; 999 random ones otherwise. The report's own
# PERMANOVA does the same (report_builder.permanova_groups). One row per arrangement but the observed one.
perms_exact <- function(grp, max_n = 10000) {
  g <- as.integer(factor(grp)); n <- length(g)
  if (anyNA(g) || n < 3 || !requireNamespace("permute", quietly = TRUE)) return(999)
  cnt <- as.integer(table(g))
  if (lfactorial(n) - sum(lfactorial(cnt)) > log(max_n) + 1e-9) return(999)
  arr <- list(integer(n))
  for (k in seq_along(cnt)) {
    arr <- unlist(lapply(arr, function(a) {
      free <- which(a == 0L)
      pick <- utils::combn(length(free), cnt[k], simplify = FALSE)
      lapply(pick, function(p) { a[free[p]] <- k; a })
    }), recursive = FALSE)
  }
  arr <- Filter(function(a) !identical(as.integer(a), g), arr)
  if (!length(arr)) return(999)
  # adonis2 permutes the samples, not the labels: the inverse of the permutation that gives this arrangement
  P <- t(vapply(arr, function(a) { q <- integer(n); for (k in seq_along(cnt)) q[a == k] <- which(g == k); order(q) }, integer(n)))
  # what adonis2 prints about them; without it vegan gives the matrix a control that permute cannot read
  attr(P, "control") <- permute::how(nperm = nrow(P))
  P
}


# The p of a one-term adonis2 with arrangements as good as the observed one counted as such. Swapping the names of two
# groups of one size gives the same F but for rounding, which near-identical replicates (F in the thousands) blow up:
# vegan's own tolerance then loses them (3 + 3 identical samples: 0.05 for 0.10). As report_builder.permanova_groups.
adonis_p <- function(pm) {
  fp <- attr(pm, "F.perm")
  if (is.null(fp) || !is.finite(pm$F[1])) return(pm)
  fp <- as.numeric(fp); lim <- min(pm$F[1] * (1 - 1e-6), 1e9)
  pm$`Pr(>F)`[1] <- (sum(is.na(fp) | fp >= lim) + 1) / (length(fp) + 1)
  pm
}
