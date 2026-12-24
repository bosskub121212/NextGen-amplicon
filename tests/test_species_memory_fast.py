#!/usr/bin/env python3
"""The species step must not take the whole job down with it.

A 352-sample V3-V4 run reached taxonomic assignment with 9009 ASVs on NGS2, and
addSpecies() asked for more memory than the machine had: the child process was
killed, the pipeline retried the same allocation inline, and that killed the
pipeline itself — eight finished steps of an hour-long job, lost at the ninth.

So two things are pinned here: the table is handed to addSpecies() in chunks
once it is big enough for the memory to matter, and a killed child is retried
in another child, never inline. No customer data — simulated tables only."""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"   {str(detail)[:400]}"))
    if not cond:
        FAILS.append(name)


def r_behaviour():
    """Run the chunking for real, with a stand-in addSpecies(). Needs Rscript,
    which every machine that runs a pipeline has; a machine without it still
    gets the source checks below."""
    rs = shutil.which("Rscript")
    if not rs:
        print("  --    Rscript not installed here — running the source checks only")
        return
    helpers = str(ROOT / "backend" / "r_scripts" / "tax_helpers.R")
    for script, claim in (
        ("test_add_species_chunk.R",
         "tax_add_species_chunked keeps the table whole, in order, one species per ASV"),
        ("test_species_child.R",
         "a killed species child is retried in chunks, and never inline"),
    ):
        p = subprocess.run([rs, str(ROOT / "tests" / "r" / script), helpers],
                           capture_output=True, text=True, timeout=600)
        out = p.stdout + p.stderr
        for line in out.splitlines():
            if line.strip().startswith(("ok", "FAIL")):
                print("  " + line.strip())
        check(claim, p.returncode == 0, out[-800:])


def pipelines():
    h = (ROOT / "backend" / "r_scripts" / "tax_helpers.R").read_text(encoding="utf-8")
    check("tax_helpers.R: a big table is chunked, a small one is not",
          "tax_species_chunk <- function(n)" in h and "n > 2000L" in h and "1000L" in h)
    check("tax_helpers.R: chunks are ordered by sequence length",
          "order(nchar(seqs))" in h)
    check("tax_helpers.R: memory is handed back between chunks",
          "rm(piece); gc(verbose = FALSE)" in h)
    check("tax_helpers.R: the rows come back in the table's own order",
          "out[seqs, , drop = FALSE]" in h)
    check("tax_add_species takes the chunk size from its caller",
          "tax_add_species <- function(tax, sp_file, verbose = TRUE, chunk = NA)" in h)

    a = (ROOT / "backend" / "r_scripts" / "add_species.R").read_text(encoding="utf-8")
    check("add_species.R: the caller can ask for a chunk size",
          "args[5]" in a and "chunk = chunk" in a)

    for name in ("dada2_pipeline.R", "pacbio_pipeline.R"):
        s = (ROOT / "backend" / "r_scripts" / name).read_text(encoding="utf-8")
        check(f"{name}: the species child is run by tax_species_child, not by hand",
              "tax_species_child(tax, sp_file, sp_script" in s)
        check(f"{name}: the inline fallback is skipped once the runner gave up",
              "sp_gave_up <- isTRUE(res$gave_up)" in s and "!sp_done && !sp_gave_up" in s)
        check(f"{name}: a run that gave up does not tell the report species were added",
              "if (sp_gave_up)" in s and "Species not assigned" in s)
        check(f"{name}: no child is started when the runner itself is missing",
              'exists("tax_species_child"' in s)

    # custom_report.py reads 'Species added from:' out of the log and puts the
    # file in the methods paragraph — that line is the whole reason the give-up
    # branch must not print it.
    c = (ROOT / "backend" / "custom_report.py").read_text(encoding="utf-8")
    check("the report still reads the species file out of the log",
          "Species added from" in c)
    check("the report says so when the species step did not run",
          "_species_skipped" in c and "the table stops at genus" in c)

    x = (ROOT / "backend" / "r_scripts" / "cox1_pipeline.R").read_text(encoding="utf-8")
    check("cox1_pipeline.R: COI species assignment is chunked too",
          'exists("tax_add_species", mode="function")' in x and "tax_add_species(tax, dbs$species)" in x)

    d = (ROOT / "deploy_dev.sh").read_text(encoding="utf-8")
    check("deploy_dev.sh says what a missing tax_helpers.R now costs",
          "memory guard" in d)


def report_text():
    """The methods paragraph a customer reads, built from each kind of log."""
    sys.path.insert(0, str(ROOT / "backend"))
    import tempfile
    try:
        import custom_report as cr
    except Exception as e:                       # missing optional dependency
        print(f"  --    custom_report not importable here ({type(e).__name__}) — source checks only")
        return
    p = {"dbPath": "/db/silva_nr99_v144_toGenus_trainset.fa.gz", "minBoot": 60}
    with tempfile.TemporaryDirectory() as d:
        run = Path(d)
        (run / "pipeline.log").write_text("  Species added from: silva_v144_assignSpecies.fa.gz\n")
        t1, s1 = cr._dada2_text(p, run)
        (run / "pipeline.log").write_text("  Species not assigned — genus-level table kept\n")
        t2, s2 = cr._dada2_text(p, run)
    check("a run that assigned species says which file it used",
          "addSpecies" in t1 and "silva_v144_assignSpecies.fa.gz" in t1, t1[-160:])
    check("a run that gave up never claims species were added",
          "addSpecies" not in t2 and "assignSpecies" not in t2, t2[-160:])
    check("a run that gave up says the table stops at genus",
          "stops at genus" in t2 and "no species step" in s2, t2[-160:] + " | " + s2)


def main():
    print("\n=== Species assignment: memory and fallbacks ===")
    r_behaviour()
    pipelines()
    report_text()
    print(f"\n{'All species-memory checks passed' if not FAILS else str(len(FAILS)) + ' FAILED'}")


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
