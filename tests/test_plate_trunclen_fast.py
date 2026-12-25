#!/usr/bin/env python3
"""The truncLen check before filterAndTrim measures every sample, not the first.

16S_N_PKM: phased primers left each sample's trimmed R2 at its own exact length
(N 226 bp, PKM 218-225). The check read only the first sample (N, 226), passed
truncLen_R 226, and 94 of 176 samples kept nothing. qc_plate_trunclen() is the
per-sample measurement; these checks run it in R on simulated reads.
"""
import gzip, json, os, random, shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HELPERS = ROOT / "backend" / "r_scripts" / "qc_helpers.R"
PIPE = ROOT / "backend" / "r_scripts" / "dada2_pipeline.R"
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def fq(path, lengths):
    rnd = random.Random(str(path))
    with gzip.open(path, "wt") as f:
        for i, L in enumerate(lengths):
            s = "".join(rnd.choice("ACGT") for _ in range(L))
            f.write(f"@r{i}\n{s}\n+\n{'I' * L}\n")


def plate(d, cur_f, cur_r, samples):
    """samples: {name: (R1 lengths, R2 lengths)} -> qc_plate_trunclen result as JSON."""
    fs, rs = [], []
    for name, (l1, l2) in samples.items():
        f, r = d / f"{name}_F_cut.fastq.gz", d / f"{name}_R_cut.fastq.gz"
        fq(f, l1); fq(r, l2)
        fs.append(str(f)); rs.append(str(r))
    code = f"""
suppressMessages(library(jsonlite))
source({json.dumps(str(HELPERS))})
p <- qc_plate_trunclen({_rvec(fs)}, {_rvec(rs)}, {_rvec(list(samples))}, {cur_f}L, {cur_r}L)
cat(toJSON(list(n = p$n_checked, F = p$suggest_F, R = p$suggest_R,
                lost = I(p$lost$sample), short = I(p$short$sample),
                worstR = p$worst_R$sample, worstRkeep = p$worst_R$keepR), auto_unbox = TRUE))
"""
    out = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=300)
    if out.returncode != 0:
        raise RuntimeError(out.stderr[-800:])
    return json.loads(out.stdout.strip().splitlines()[-1])


def block(d, names, cur_f, cur_r):
    """Run dada2_pipeline.R's truncLen block as written; -> (checkpoint json or {}, log)."""
    src = PIPE.read_text()
    a = src.index("# ── truncLen sanity check, BEFORE filterAndTrim")
    b = src.index("# ── Step 2: Filter & Trim")
    blk = d / "block.R"
    blk.write_text(src[a:b])
    out_dir = d / f"out_{len(list(d.glob('out_*')))}"
    out_dir.mkdir()
    (out_dir / "checkpoint_signal").write_text("continue\n")
    code = f"""
suppressMessages(library(jsonlite))
source({json.dumps(str(HELPERS))})
has_qc_helpers <- TRUE; is_single <- FALSE
opt <- list(truncLen_F = {cur_f}L, truncLen_R = {cur_r}L, output = {json.dumps(str(out_dir))})
sample_names <- {_rvec(names)}
fnFs <- file.path({json.dumps(str(d))}, paste0(sample_names, "_F_cut.fastq.gz"))
fnRs <- file.path({json.dumps(str(d))}, paste0(sample_names, "_R_cut.fastq.gz"))
source({json.dumps(str(blk))})
"""
    run = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=300)
    cj = out_dir / "checkpoint.json"
    return (json.loads(cj.read_text()) if cj.exists() else {}), run.stdout + run.stderr


def _rvec(xs):
    return "c(" + ", ".join(json.dumps(str(x)) for x in xs) + ")"


def main():
    if not shutil.which("Rscript"):
        print("  --    Rscript not installed here — the per-sample truncLen checks are skipped")
        return 0
    if subprocess.run(["Rscript", "-e", "library(jsonlite)"], capture_output=True).returncode != 0:
        print("  --    jsonlite not installed for R — the per-sample truncLen checks are skipped")
        return 0
    d = Path(tempfile.mkdtemp(prefix="plate_trunc_"))
    try:
        n = 1200
        S = {
            # the first sample is the no-spacer one, as on 16S_N_PKM
            "N1_10_AF": ([237] * n, [226] * n),
            "N2_11_BE": ([237] * n, [226] * n),
            "N2_18_BE": ([237] * n, [226] * n),
            "PKM1_35_BE": ([238] * n, [225] * n),
            "PKM2_9_AF": ([239] * n, [221] * n),
            "PKM1_19_AF": ([223] * n, [218] * n),
            # a library of primer dimers: no truncLen keeps it, and it must not set the plate's
            "DIMER_1": ([45] * n, [44] * n),
            # too few reads to judge
            "EMPTY_1": ([200] * 40, [190] * 40),
        }
        p = plate(d, 231, 226, S)
        check("every sample with enough reads is measured (the 40-read one is not)", p["n"] == 7, p)
        check("the suggestion is the shortest healthy sample's: 223 / 218", (p["F"], p["R"]) == (223, 218), p)
        check("the primer-dimer library is reported as short and does not pull the suggestion down",
              p["short"] == ["DIMER_1"], p)
        check("at 231/226 every spacer sample is named as losing its reads, the no-spacer ones are not",
              sorted(p["lost"]) == ["PKM1_19_AF", "PKM1_35_BE", "PKM2_9_AF"], p)
        check("the shortest sample comes first in the list", p["lost"][0] == "PKM1_19_AF", p)
        check("the worst reverse read keeps 0 %, not the first sample's 100 %",
              p["worstRkeep"] == 0 and p["worstR"] != "N1_10_AF", p)

        d2 = Path(tempfile.mkdtemp(prefix="plate_trunc_ok_"))
        try:
            p2 = plate(d2, 223, 218, S)
            check("at the suggested 223/218 no sample loses its reads", p2["lost"] == [], p2)
        finally:
            shutil.rmtree(d2, ignore_errors=True)

        # The pipeline's own block, run as written: the first sample passes, the
        # plate does not, and the checkpoint says so with names.
        names = [k for k in S if k != "EMPTY_1"]
        chk, log = block(d, names, 231, 226)
        check("the pipeline stops at the checkpoint although the first sample alone would pass",
              chk.get("suggest_F") == 223 and chk.get("suggest_R") == 218, log[-1500:])
        check("the checkpoint lists the three samples that would be lost, shortest first",
              chk.get("samples_lost_n") == 3 and chk.get("samples_lost", [{}])[0].get("sample") == "PKM1_19_AF"
              and chk["samples_lost"][0].get("R") == 218, chk)
        check("the checkpoint's reverse keep is the worst sample's 0 %, with its name",
              chk.get("reverse", {}).get("keep_pct") == 0
              and chk["reverse"].get("worst_sample") in ("PKM1_19_AF", "PKM1_35_BE", "PKM2_9_AF"), chk.get("reverse"))
        check("short libraries are a list even when there is one", chk.get("short_libraries") == ["DIMER_1"], chk)
        check("the log names them before filtering",
              "would lose most of their reads" in log and "PKM1_19_AF (223/218)" in log
              and "far shorter than the rest of the plate" in log, log[-1500:])
        check("Continue anyway still continues", "User chose to continue" in log, log[-800:])
        check("following the suggestion lowers the merge ceiling 445 -> 429 and the checkpoint says who sets it",
              chk.get("ceiling_current") == 445 and chk.get("ceiling_recommended") == 429
              and chk.get("set_by_R") == ["PKM1_19_AF"] and "lowers the longest amplicon" in log, chk)

        # An empty blank sorted first used to switch the whole check off.
        fq(d / "AA_BLANK_F_cut.fastq.gz", []); fq(d / "AA_BLANK_R_cut.fastq.gz", [])
        chk, log = block(d, ["AA_BLANK"] + names, 231, 226)
        check("an empty first sample does not switch the check off",
              chk.get("samples_lost_n") == 3 and chk.get("sample") == "N1_10_AF", log[-1200:])

        # A side that was fine is not raised: F 220 is below every sample's R1.
        chk, log = block(d, names, 220, 226)
        check("the suggestion never raises a side that was fine (F stays 220)",
              chk.get("suggest_F") == 220 and chk.get("suggest_R") == 218, chk)

        # One ragged sample 1 bp short of the 90 % line: logged, no two-hour pause.
        n = 1200
        fq(d / "RAG_F_cut.fastq.gz", [237] * n); fq(d / "RAG_R_cut.fastq.gz", [225] * 150 + [226] * (n - 150))
        chk, log = block(d, ["N1_10_AF", "N2_11_BE", "RAG"], 231, 226)
        check("a sample keeping 88 % does not stop the run; it is noted in the log",
              chk == {} and "a little above what every sample carries" in log, (chk, log[-800:]))

        # A single sample with truncLen_F 0: the NA keep is null, not the string "NA".
        chk, log = block(d, ["PKM1_19_AF"], 0, 226)
        check("truncLen_F 0 on a single-sample run writes null, not \"NA\"",
              chk.get("forward", {}).get("keep_pct") is None and chk.get("suggest_F") == 0
              and chk.get("ceiling_current") is None, chk)

        # 12S-like plate: amplicon ~100 bp, a few stray full-length reads in some samples.
        d12 = Path(tempfile.mkdtemp(prefix="plate_trunc_12s_"))
        try:
            P12 = {f"S{i}": ([100] * 1000 + ([250] * 30 if i < 3 else []),
                             [98] * 1000 + ([250] * 30 if i < 3 else [])) for i in range(6)}
            p12 = plate(d12, 0, 0, P12)
            check("clean short-amplicon samples are not called short libraries because others have stray long reads",
                  p12["short"] == [], p12)
        finally:
            shutil.rmtree(d12, ignore_errors=True)

        d3 = Path(tempfile.mkdtemp(prefix="plate_trunc_zero_"))
        try:
            p3 = plate(d3, 0, 0, {k: S[k] for k in ("N1_10_AF", "PKM1_19_AF")})
            check("truncLen 0 (no truncation) loses no sample", p3["lost"] == [], p3)
        finally:
            shutil.rmtree(d3, ignore_errors=True)
    finally:
        shutil.rmtree(d, ignore_errors=True)

    src = PIPE.read_text()
    out = subprocess.run(["Rscript", "-e", f"invisible(parse(file={json.dumps(str(PIPE))}))"],
                         capture_output=True, text=True)
    check("dada2_pipeline.R still parses", out.returncode == 0, out.stderr[-300:])
    check("the checkpoint names the samples that would be lost", "samples_lost" in src)

    if FAILS:
        print(f"{len(FAILS)} per-sample truncLen check(s) failed: " + ", ".join(FAILS))
        return 1
    print("All per-sample truncLen checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
