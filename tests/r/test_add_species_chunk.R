# Runs tax_add_species_chunked() for real against a stand-in addSpecies(), to
# prove the table that comes back is the table that went in: same rows, same
# order, every species on the ASV it belongs to. dada2 is not needed — what is
# being tested is the chunking, not the matching.
args <- commandArgs(trailingOnly = TRUE)
source(args[1])                        # tax_helpers.R

calls <- new.env(); calls$n <- 0L; calls$sizes <- integer(0); calls$seqs <- list()

# Stand-in: appends a Species column derived from the sequence, so a row that
# ends up beside the wrong sequence is visible.
addSpecies <- function(tax, ref, ...) {
  calls$n     <- calls$n + 1L
  calls$sizes <- c(calls$sizes, nrow(tax))
  calls$seqs[[calls$n]] <- rownames(tax)
  cbind(tax, Species = paste0("sp_", nchar(rownames(tax)), "_", substr(rownames(tax), 1, 6)))
}

mk <- function(n) {
  set.seed(7)
  seqs <- vapply(seq_len(n), function(i)
    paste0(paste(sample(c("A","C","G","T"), 380 + (i %% 60), TRUE), collapse = ""), "_", i),
    character(1))
  m <- matrix(paste0("g", seq_len(n)), nrow = n, dimnames = list(seqs, "Genus"))
  m
}

fails <- 0L
ck <- function(name, ok, extra = "") {
  if (isTRUE(ok)) cat("  ok    ", name, "\n")
  else { cat("  FAIL  ", name, " ", extra, "\n"); fails <<- fails + 1L }
}

# ---- a big table is chunked, and comes back whole and in order --------------
tax <- mk(2500)
calls$n <- 0L; calls$sizes <- integer(0)
out <- tax_add_species_chunked(tax, "ref.fa.gz", chunk = 1000L, verbose = FALSE)
ck("every ASV comes back, in the order it went in", identical(rownames(out), rownames(tax)))
ck("the genus column is untouched", identical(unname(out[, "Genus"]), unname(tax[, "Genus"])))
ck("each species sits on its own sequence",
   all(out[, "Species"] == paste0("sp_", nchar(rownames(tax)), "_", substr(rownames(tax), 1, 6))))
ck("the work is split into chunks", calls$n == 3L, paste("calls:", calls$n))
ck("no chunk is bigger than asked for", max(calls$sizes) <= 1000L, paste(calls$sizes, collapse = ","))
ck("every ASV is handed over exactly once", sum(calls$sizes) == 2500L)

# ---- chunks are sorted by length, so a chunk holds few lengths --------------
#  Measured on the sequences the code actually handed to addSpecies(), not on a
#  copy of what the code was supposed to do. Peak memory is one hit vector per
#  query, and the per-length passes are what pile up, so this is the property
#  the whole fix rests on: 62 distinct lengths in, no chunk carrying them all.
seen_lens <- vapply(calls$seqs, function(s) length(unique(nchar(s))), integer(1))
all_lens  <- length(unique(nchar(rownames(tax))))
ck("the chunks handed over are grouped by length, not a slice of all of them",
   max(seen_lens) <= ceiling(all_lens / 2), paste0(paste(seen_lens, collapse = ","), " of ", all_lens))
ck("no sequence is handed over twice, none is left out",
   identical(sort(unlist(calls$seqs)), sort(rownames(tax))))

# ---- the '--other' genus hedge survives chunking ----------------------------
#  tax_add_species() strips SILVA 144's "--other" suffix before matching and
#  puts it back afterwards, positionally. That restore assumes the chunked table
#  comes back in the input order: if it ever did not, a hedged genus would be
#  silently reattached to the wrong ASV.
hedged <- mk(2500)
hedged[seq(1, 2500, 3), "Genus"] <- paste0(hedged[seq(1, 2500, 3), "Genus"], "--other")
before <- hedged[, "Genus"]
calls$n <- 0L
out5 <- tax_add_species(hedged, "ref.fa.gz", verbose = FALSE)
ck("chunked: every '--other' genus is back on its own ASV",
   identical(unname(out5[, "Genus"]), unname(before)) && identical(rownames(out5), rownames(hedged)))
ck("chunked: the species still matches the sequence beside it",
   all(out5[, "Species"] == paste0("sp_", nchar(rownames(hedged)), "_", substr(rownames(hedged), 1, 6))))
ck("the hedge test really exercised the restore", calls$n == 3L, paste("calls:", calls$n))

# ---- one row, no rows, a chunk bigger than the table ------------------------
calls$n <- 0L
one <- tax_add_species_chunked(mk(1), "ref.fa.gz", chunk = 1000L, verbose = FALSE)
ck("a one-row table comes back whole", nrow(one) == 1L && calls$n == 1L)
calls$n <- 0L
big <- tax_add_species_chunked(mk(50), "ref.fa.gz", chunk = 1000L, verbose = FALSE)
ck("a chunk bigger than the table is one call", nrow(big) == 50L && calls$n == 1L)

# ---- a small table is left alone -------------------------------------------
small <- mk(200)
calls$n <- 0L
out2 <- tax_add_species(small, "ref.fa.gz", verbose = FALSE)
ck("a small table is not chunked", calls$n == 1L, paste("calls:", calls$n))
ck("tax_species_chunk: 200 -> 0, 9009 -> 1000",
   tax_species_chunk(200) == 0 && tax_species_chunk(9009) == 1000)

# ---- a big table goes through tax_add_species() chunked by default ----------
calls$n <- 0L
out3 <- tax_add_species(tax, "ref.fa.gz", verbose = FALSE)
ck("a 2500-ASV table is chunked without being asked", calls$n == 3L, paste("calls:", calls$n))
ck("the result still lines up with the input", identical(rownames(out3), rownames(tax)))

# ---- duplicate sequences: fall back rather than reorder wrongly ------------
dup <- mk(2500); rownames(dup)[2] <- rownames(dup)[1]
calls$n <- 0L
out4 <- tax_add_species_chunked(dup, "ref.fa.gz", chunk = 1000L, verbose = FALSE)
ck("duplicate sequences fall back to one call", calls$n == 1L, paste("calls:", calls$n))
ck("duplicate-sequence table keeps all its rows", nrow(out4) == 2500L)

if (fails > 0L) { cat("\n", fails, " check(s) failed\n", sep = ""); quit(status = 1) }
cat("All add-species chunk checks passed\n")
