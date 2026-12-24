# Exercises tax_species_child() for real: a stub runner stands in for the child
# process, so the decisions this makes — retry with chunks, give up, hand back
# to the inline path — are run, not grepped. No dada2, no Rscript child.
args <- commandArgs(trailingOnly = TRUE)
source(args[1])

fails <- 0L
ck <- function(name, ok, extra = "") {
  if (isTRUE(ok)) cat("  ok    ", name, "\n")
  else { cat("  FAIL  ", name, " ", extra, "\n"); fails <<- fails + 1L }
}

tmp <- tempfile("spchild"); dir.create(tmp)
sp_in  <- file.path(tmp, "in.rds")
sp_out <- file.path(tmp, "out.rds")
tax <- matrix(c("Bacillus", "Escherichia"), nrow = 2,
              dimnames = list(c("ACGT", "TGCA"), "Genus"))

# A runner that returns the codes it is given, and writes sp_out when it "wins"
mk_run <- function(codes, writes_on = which(codes == 0L)) {
  i <- 0L
  seen <<- list()
  function(a) {
    i <<- i + 1L
    seen[[i]] <<- a
    if (i %in% writes_on) saveRDS(cbind(readRDS(sp_in), Species = c("subtilis", "coli")), sp_out)
    codes[min(i, length(codes))]
  }
}
clean <- function() invisible(suppressWarnings(file.remove(sp_out)))

# ---- it works first time ---------------------------------------------------
clean(); seen <- list()
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = mk_run(c(0L)), verbose = FALSE)
ck("a child that works is not run twice", length(seen) == 1L)
ck("the species table comes back", isTRUE(r$done) && "Species" %in% colnames(r$tax))
ck("no chunk size is forced on a first attempt", !any(grepl("400", seen[[1]])))

# ---- killed, then works in chunks -----------------------------------------
clean(); seen <- list()
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = mk_run(c(137L, 0L), writes_on = 2L), verbose = FALSE)
ck("a killed child is tried once more", length(seen) == 2L)
ck("the second attempt asks for 400 ASVs at a time", any(grepl("400", seen[[2]])))
ck("the retry's result is used", isTRUE(r$done) && !isTRUE(r$gave_up))

# ---- killed twice: give up, never inline -----------------------------------
clean(); seen <- list()
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = mk_run(c(137L, 137L)), verbose = FALSE)
ck("two kills stop the retries", length(seen) == 2L)
ck("two kills give up rather than retry inline", isTRUE(r$gave_up) && !isTRUE(r$done))
ck("the genus-level table is handed back untouched", identical(r$tax, tax))

# ---- a plain error is NOT a memory problem: inline is still allowed --------
for (code in c(1L, 126L, 127L)) {
  clean(); seen <- list()
  r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                         run = mk_run(c(code)), verbose = FALSE)
  ck(sprintf("exit %d is not retried in chunks", code), length(seen) == 1L)
  ck(sprintf("exit %d leaves the inline fallback open", code),
     !isTRUE(r$gave_up) && !isTRUE(r$done))
}

# ---- other signals are treated as kills (segfault, SIGTERM) ----------------
clean(); seen <- list()
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = mk_run(c(139L, 139L)), verbose = FALSE)
ck("a signal death is never retried inline", isTRUE(r$gave_up) && length(seen) == 2L)

# ---- a child that exits 0 but writes nothing is not a success --------------
clean(); seen <- list()
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = mk_run(c(0L), writes_on = integer(0)), verbose = FALSE)
ck("exit 0 with no result file is not counted as done", !isTRUE(r$done))
ck("exit 0 with no result file leaves inline open", !isTRUE(r$gave_up))

# ---- NA status does not error ---------------------------------------------
clean(); seen <- list()
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = function(a) NA_integer_, verbose = FALSE)
ck("a status of NA is handled, not an error", !isTRUE(r$done) && !isTRUE(r$gave_up))

# ---- a stale result from a killed child is never read back -----------------
clean(); seen <- list()
saveRDS(cbind(tax, Species = c("STALE", "STALE")), sp_out)   # left by an earlier run
r <- tax_species_child(tax, "ref.fa.gz", "add_species.R", "helpers.R", sp_in, sp_out,
                       run = mk_run(c(137L, 137L)), verbose = FALSE)
ck("a leftover result file is not mistaken for this run's answer",
   isTRUE(r$gave_up) && !any(r$tax == "STALE"))

unlink(tmp, recursive = TRUE)
if (fails > 0L) { cat("\n", fails, " check(s) failed\n", sep = ""); quit(status = 1) }
cat("All species-child checks passed\n")
