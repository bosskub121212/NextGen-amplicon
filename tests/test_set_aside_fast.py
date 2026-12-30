#!/usr/bin/env python3
"""v2.86.4 — one community behind every number: host organelle / off-target reads are set aside in the report's
composition AND its diversity, in the result tables and in R's charts (job Inflam: 74.6 % Alphaproteobacteria on a
chart, 0 % in the report, Shannon counted with the host's mitochondria). MaAsLin 3: a variable that repeats another
one is said to be untestable, the figure is in the report whether or not anything was significant."""
from __future__ import annotations

import csv
import json
import math
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS: list = []
RANKS = ["Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
MITO = ["Bacteria", "Pseudomonadati", "Pseudomonadota", "Alphaproteobacteria", "Rickettsiales", "Mitochondria", "", ""]
BACT = [["Bacteria", "Bacillati", "Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", "Lactobacillus", ""],
        ["Bacteria", "Bacillati", "Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", "Lactobacillus--other", ""],
        ["Bacteria", "Pseudomonadati", "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales",
         "Enterobacteriaceae", "Escherichia", ""]]


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def _run(d: Path, tax: list, counts: list, S: list, marker="16S"):
    d.mkdir(parents=True, exist_ok=True)
    r = random.Random(1)
    seq = ["".join(r.choice("ACGT") for _ in range(60)) for _ in tax]
    with open(d / "asv_table.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(S + ["sequence"])
        w.writerows([c + [q] for c, q in zip(counts, seq)])
    with open(d / "taxonomy_table.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([""] + RANKS)
        w.writerows([[q] + t for q, t in zip(seq, tax)])
    (d / "summary.json").write_text(json.dumps({"marker": marker, "status": "completed"}))
    (d / "run_params.json").write_text(json.dumps({"job_name": "T", "marker": marker}))
    return seq


def community():
    import amp_combined as AC
    import amp_data as AD
    import report_builder as RB
    t = Path(tempfile.mkdtemp())
    S = ["A2", "A11", "A18"]
    seq = _run(t / "r", BACT + [MITO, MITO, ["Eukaryota"] + [""] * 7],
               [[60, 10, 5], [20, 0, 0], [20, 30, 0], [100, 300, 80], [50, 60, 20], [3, 0, 0]], S)
    run = RB.Run(t / "r", RB.KITOME, "T")
    an = RB.Analysis(run)
    a = an.alpha()["A2"]
    h = -sum(p * math.log(p) for p in (.6, .2, .2))
    check("report: alpha diversity is of the community, without the host's mitochondria",
          a["Observed"] == 3 and abs(a["Shannon"] - h) < 1e-9, a)
    bc = 0.5 * (abs(.6 - .25) + .2 + abs(.2 - .75))
    check("report: Bray-Curtis too", abs(an.bray()[0][1] - bc) < 1e-9, an.bray()[0][1])
    check("report: composition and diversity are over the same reads",
          sum(an.mat[q]["A2"] for q in an.feats) == an.comm_tot["A2"] == 100)
    html = RB.build_profile_html(run)
    check("report: a sample with almost no community reads is named",
          "Few community reads are left in" in html and "A18 (5)" in html and "Community reads" in html)
    d = AD.load_run(t / "r")
    check("result tables: set aside in the profiles, kept in the ASV table",
          d.set_aside_reads("A2") == 153 and len(d.asvs) == 6 and d.rank_table("Class", "A2") ==
          {"Bacilli": 80, "Gammaproteobacteria": 20} and d.alpha["A2"]["Observed"] == 3, d.rank_table("Class", "A2"))
    check("'Lactobacillus--other' is counted under Lactobacillus, as in the report",
          d.rank_table("Genus", "A2").get("Lactobacillus") == 80, d.rank_table("Genus", "A2"))
    AC._taxa_tables(d, t / "csv", {})
    rows = {r["Class"]: r for r in csv.DictReader(open(t / "csv" / "Class_relative_abundance_per_sample_wide.csv"))}
    pct = an.rank_pct("Class")
    check("result tables: the percentages are the report's", set(rows) == set(pct) and
          all(abs(float(rows[k][s]) - pct[k][s]) < 1e-3 for k in rows for s in S), rows)
    off = {r["Sample"]: r for r in csv.DictReader(open(t / "csv" / "Host_and_offtarget_reads_per_sample.csv"))}
    check("result tables: what was set aside is given per sample",
          off["A2"]["Host_or_offtarget_reads"] == "153" and off["A2"]["Community_reads"] == "100", off)
    (t / "r" / "r_tables").mkdir()
    old = AC._r_figures_old(d, t / "r" / "r_tables")
    (t / "r" / "r_tables" / "set_aside.json").write_text('{"community_only": true}')          # v2.86.4's mark
    old = old and AC._r_figures_old(d, t / "r" / "r_tables")
    (t / "r" / "r_tables" / "set_aside.json").write_text('{"rule": 2, "features_set_aside": 3}')
    check("R figures made with the host reads in them are not shipped beside the new tables; r_plots/ and the run "
          "folder's own are told apart", old and not AC._r_figures_old(d, t / "r" / "r_tables")
          and AC._r_figures_old(d, t / "r"))
    check("a sample's own report says what was set aside", "153 of the 253 reads (60.5%)" in d.set_aside_note("A2"),
          d.set_aside_note("A2"))
    try:
        import openpyxl                                                    # noqa: F401
        import amplicon_excel as AX
        wb = AX._book(d, S)
        col = [r[4] for r in wb["Class"].iter_rows(min_row=2, values_only=True)]
        check("Excel: the rank sheets sum to 100 % of the community, the ASV sheet says 'of all reads'",
              abs(sum(col) - 100) < 0.01 and "A2 % of all reads" in [c.value for c in wb["ASV_taxonomy"][1]]
              and wb["Host_offtarget"]["C2"].value == 153, col)
    except ImportError:
        check("Excel (skipped — openpyxl not installed here)", True)
    _run(t / "z", BACT + [MITO], [[60, 0, 5], [20, 0, 9], [20, 0, 7], [100, 300, 80]], ["Smp1", "Host1", "Smp3"])
    z = RB.Analysis(RB.Run(t / "z", RB.KITOME, "Z"))
    zh = RB.build_profile_html(RB.Run(t / "z", RB.KITOME, "Z"))
    check("a sample of nothing but host reads is left out of the comparisons and named",
          z.samples == ["Smp1", "Smp3"] and "Not in the figures: Host1" in zh, z.samples)
    AC._taxa_tables(AD.load_run(t / "z"), t / "csvz", {})
    top = list(csv.reader(open(t / "csvz" / "Class_Top30_relative_abundance_per_sample_wide.csv")))
    check("…and its 'Other' is 0, not 100 %", top[-1][0] == "Other" and float(top[-1][2]) == 0, top[-1])
    (t / "s").mkdir()
    (t / "s" / "asv_table.csv").write_text("tax_id,S1x\n562,50\n5476,50\n")
    (t / "s" / "taxonomy.csv").write_text("tax_id," + ",".join(RANKS[1:]) + "\n562," + ",".join(
        ["Bacteria"] + BACT[2][2:7] + ["Escherichia coli"]) + "\n5476,Eukaryota,Ascomycota,Saccharomycetes,,,Candida,"
        "Candida albicans\n")
    (t / "s" / "summary.json").write_text(json.dumps({"marker": "SHOTGUN", "pipeline": "shotgun"}))
    sg = RB.Analysis(RB.Run(t / "s", RB.KITOME, "S"))
    check("shotgun: fungi and protozoa are the community", sg.alpha()["S1x"]["Observed"] == 2 and sg.comm_tot["S1x"] == 100)
    _run(t / "p", [["Eukaryota", "Archaeplastida", "Chloroplastida", "Charophyta", "", "", "", ""], BACT[0]],
         [[5], [5]], ["S1x"], "18S")
    check("SILVA's Chloroplastida are plants, not chloroplasts",
          not any(a.get("set_aside") for a in AD.load_run(t / "p").asvs)
          and len(RB.Analysis(RB.Run(t / "p", RB.KITOME, "P")).comm) == 2)
    # a marker whose community IS eukaryotic, and a run that holds nothing else
    _run(t / "e", [["Eukaryota", "", "Chlorophyta", "", "", "", "", ""], BACT[0]], [[5], [5]], ["S1x"], "18S")
    e = AD.load_run(t / "e")
    _run(t / "m", [MITO, MITO], [[5], [5]], ["S1x"])
    m = AD.load_run(t / "m")
    check("18S: eukaryotes are the community; a run of mitochondria alone keeps its reads",
          not any(a.get("set_aside") for a in e.asvs) and not any(a.get("set_aside") for a in m.asvs))
    rs = RB.Analysis(RB.Run(t / "m", RB.KITOME, "M"))
    check("…and the report still computes its diversity", rs.alpha()["S1x"]["Observed"] == 2)
    return t


def lengths(t: Path):
    """v2.86.5 — products of non-specific priming: no genus, and not the amplicon's length."""
    import amp_combined as AC
    import amp_data as AD
    import report_builder as RB
    r = random.Random(5)
    dna = lambda n: "".join(r.choice("ACGT") for _ in range(n))
    named = [["Bacteria", "Bacillati", "Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", g, ""] for g in
             ("Lactobacillus", "Limosilactobacillus--other", "Lacticaseibacillus", "Pediococcus", "Weissella", "Leuconostoc")]
    none = ["Bacteria"] + [""] * 7
    rows = [(dna(n), t_, c) for n, t_, c in zip((427, 427, 402, 428, 426, 210), named, (50, 10, 10, 10, 10, 10))]
    rows += [(dna(168), none, 70), (dna(82), [""] * 8, 30), (dna(520), none, 20),            # host fragments
             (dna(420), none, 5), (dna(365), none, 5)]                                          # unknown, right length
    d = t / "len"
    d.mkdir()
    def write(marker):
        with open(d / "asv_table.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Smp1", "Smp2", "sequence"])
            w.writerows([[c, c, q] for q, _t, c in rows])
        with open(d / "taxonomy_table.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([""] + RANKS)
            w.writerows([[q] + x for q, x, _c in rows])
        (d / "summary.json").write_text(json.dumps({"marker": marker, "status": "completed"}))
        (d / "run_params.json").write_text(json.dumps({"marker": marker, "truncLen_F": 0, "truncLen_R": 0}))
    write("16S")
    run = RB.Run(d, RB.KITOME, "L")
    a = AD.load_run(d)
    check("16S: unnamed ASVs of the wrong length are set aside; a named one, and an unknown of the right length, stay",
          sorted(len(q) for q in run.odd_seqs) == [82, 168, 520] and a.set_aside_reads("Smp1") == 120
          and RB.Analysis(run).comm_tot["Smp1"] == 110, (run.odd_seqs, a.set_aside_reads("Smp1")))
    h = RB.build_profile_html(run)
    check("…the report says so, with the length it judged by", "non-specific priming" in h and
          "426.5 bp median" in h and "without truncation" in h and "truncation at" not in h)
    if shutil.which("Rscript"):
        rd = (ROOT / "backend" / "r_scripts" / "plot_helpers.R").as_posix()
        code = (f'source("{rd}"); x <- read.csv("{(d / "taxonomy_table.csv").as_posix()}", row.names=1); '
                'cat(sort(nchar(rownames(x))[tax_set_aside(x, "16S")]), "|", sum(tax_set_aside(x, "ITS2")), "|"); s <- rownames(x); '
                'rownames(x) <- paste0("ASV", 1:nrow(x)); cat(sum(tax_set_aside(x, "16S")), sum(tax_set_aside(x, "16S", seqs=s)))')
        o = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=120)
        check("…and R sets aside the same ones", o.stdout.split("|")[0].split() == ["82", "168", "520"]
              and o.stdout.split("|")[1].strip() == "0" and o.stdout.split("|")[2].split() == ["0", "3"], o.stdout + o.stderr[-200:])
    # v2.86.6 — human DNA of the right length: no 515F site, though the named ASVs hold it
    core = lambda q, site="GTGCCAGCAGCCGCGGTAA": q[:150] + site + q[169:]
    rc = lambda q: q[::-1].translate(str.maketrans("ACGT", "TGCA"))
    plain = rows
    div, far = "GTGCCAGCAGACGAGGAAC", "GTGCCAGAAGACGAGGAAC"                                     # 4 and 5 bases off
    rows = [(core(q) if t_[6] else q, t_, c) for q, t_, c in plain]
    rows += [(core(dna(425)), none, 7), (rc(core(dna(424))), none, 7), (core(dna(423), div), none, 7),
             (core(dna(422), far), none, 9), (dna(421), none[:6] + ["uncultured", ""], 4),
             (core(dna(419), "GTGCCAGCAGCCCGCGGTA"), named[0][:6] + ["", ""], 6)]                       # an extra C, family known
    write("16S")
    run, a = RB.Run(d, RB.KITOME, "L"), AD.load_run(d)
    check("16S: right length but no 16S site is set aside; a site on the other strand or 4 bases off, or a known family, is kept",
          sorted(len(q) for q in run.no_core_seqs) == [365, 420, 421, 422] and len(run.odd_seqs) == 7
          and a.set_aside_reads("Smp1") == 143 and sum(x.get("set_aside") == "core" for x in a.asvs) == 4,
          ([len(q) for q in run.no_core_seqs], a.set_aside_reads("Smp1")))
    check("…and the methods name the site", "GTGYCAGCMGCCGCGGTAA" in RB.build_profile_html(run))
    (d / "set_aside.json").write_text('{"rule": 2, "features_set_aside": 3}')
    old2 = AC._r_figures_old(a, d)
    (d / "set_aside.json").write_text('{"rule": 3, "features_set_aside": 6}')
    check("figures of rule 2 are old only where the site found something", old2 and not AC._r_figures_old(a, d))
    if shutil.which("Rscript"):
        o = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=120)
        check("…and R sets aside the same seven", o.stdout.split("|")[0].split() == ["82", "168", "365", "420", "421", "422", "520"],
              o.stdout + o.stderr[-200:])
        fz = [dna(60) for _ in range(150)]
        for i in range(450):                                       # near-sites: random bases changed, cut, reversed
            x = list("GTG" + r.choice("CT") + "CAGC" + r.choice("AC") + "GCCGCGGTAA")
            for _ in range(r.randint(0, 7)):
                x[r.randrange(len(x))] = r.choice("ACGTN")
            x = dna(r.randint(0, 9)) + "".join(x)[r.choice((0, 0, 1)):] + dna(r.randint(0, 9))
            fz.append(r.choice((x, rc(x.replace("N", "A")), x.lower(), x.replace("T", "U"))))
        (d / "fz.txt").write_text("\n".join(fz) + "\n")
        o = subprocess.run(["Rscript", "-e", f'source("{rd}"); cat(as.integer(vapply(readLines("{(d / "fz.txt").as_posix()}"), '
                            'tax_has_core_16s, logical(1))))'], capture_output=True, text=True, timeout=120)
        py = [str(int(RB.has_core_16s(q))) for q in fz]
        check("the site is found in the same sequences by Python and R", o.stdout.split() == py and 100 < py.count("1") < 500,
              (py.count("1"), sum(x != y for x, y in zip(o.stdout.split(), py)), o.stderr[-200:]))
    rows = plain
    (d / "set_aside.json").unlink()
    write("ITS2")
    check("ITS: length says nothing there", not RB.Run(d, RB.KITOME, "L").odd_seqs and not AD.load_run(d).set_aside_reads("Smp1"))
    write("16S")
    (d / "metadata.csv").write_text("sampleId,group,description,Inflamation\nSmp1,,,Yes\nSmp2,,,No\n")
    check("an empty 'group' column does not hide the one that was filled in",
          RB.Analysis(RB.Run(d, RB.KITOME, "L")).groups == {"Smp1": "Yes", "Smp2": "No"})


def r_side(t: Path):
    rd = ROOT / "backend" / "r_scripts"
    src = {n: (rd / n).read_text(encoding="utf-8") for n in
           ("plot_helpers.R", "viz_pipeline.R", "dada2_pipeline.R", "dada2_extra_viz.R", "replot.R", "maaslin3_run.R")}
    check("every R script that draws the community asks the same function",
          "tax_set_aside <- function" in src["plot_helpers.R"]
          and all("tax_set_aside(" in src[n] for n in ("viz_pipeline.R", "dada2_pipeline.R", "dada2_extra_viz.R", "replot.R")))
    p = src["dada2_pipeline.R"]
    check("dada2: the tables hold every ASV, the figures the community, asvs.fasta every ASV again",
          p.index('"asv_table.csv")') < p.index("seqtab_every <- seqtab_nochim") < p.index("prog(92,")
          < p.index("seqtab_nochim <- seqtab_every") < p.index('"asvs.fasta")'))
    check("MaAsLin: variables that repeat another one are left out and named; the skipped ones are a list",
          "confounded = confounded" in src["maaslin3_run.R"] and "I(as.character(dropped))" in src["maaslin3_run.R"]
          and "fixed = I(fixed)" in src["maaslin3_run.R"] and "tax_set_aside(tax" in src["maaslin3_run.R"])
    if not shutil.which("Rscript"):
        check("R: the same features are set aside as in the report (skipped — no R here)", True)
        return
    code = (f'source("{(rd / "plot_helpers.R").as_posix()}"); t <- read.csv("{(t / "r" / "taxonomy_table.csv").as_posix()}", row.names=1);'
            'cat(which(tax_set_aside(t, "16S")), "|", which(tax_set_aside(t, "18S")), "|", '
            'sum(tax_set_aside(t[4:5,], "16S")) + sum(tax_set_aside(data.frame(Phylum=c("Chloroplastida","x")), "18S")), "|", tax_clean_labels(c("Lactobacillus--other", NA, "g__")))')
    o = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=120)
    check("R: the same features are set aside as in the report",
          o.stdout.split("|")[0].split() == ["4", "5", "6"] and o.stdout.split("|")[1].split() == ["4", "5"]
          and o.stdout.split("|")[2].strip() == "0", o.stdout + o.stderr[-300:])
    check("R: names are cleaned as in the report", o.stdout.split("|")[-1].split() ==
          ["Lactobacillus", "Unclassified", "Unclassified"], o.stdout)


def maaslin(t: Path):
    import report_builder as RB
    d = t / "r"
    (d / "maaslin3" / "figures").mkdir(parents=True)
    (d / "metadata.csv").write_text("sampleId,group,Inflamation,Ongoing Pregnancy\nA2,,Non inflam,Yes\n"
                                    "A11,,Inflam,No\nA18,,Inflam,No\n")
    head = "feature,metadata,value,name,coef,null_hypothesis,stderr,pval_individual,qval_individual,pval_joint,qval_joint,error,model,N,N_not_zero,rank\n"
    row = lambda f, v, c, p, q, m: f'"{f}","{v[0]}","{v[1]}","x",{c},0,1.5,{p},{q},{p},{q},NA,"{m}",14,7,"Genus"\n'
    I, P = ("Inflamation", "Non inflam"), ("Ongoing Pregnancy", "Yes")
    (d / "r_tables" / "maaslin3_results.csv").write_text(
        head + row("Lactobacillus", I, 2.3, .1, .8, "abundance") + row("Lactobacillus", I, 1.1, .2, .8, "prevalence")
        + row("Escherichia", I, -2.9, .3, .8, "abundance") + row("Lactobacillus", P, "NA", "NA", "NA", "abundance")
        + row("Escherichia", P, "NA", "NA", "NA", "prevalence"))
    des = {"fixed": ["Inflamation", "Ongoing Pregnancy"], "random": [], "rank": "Genus", "n_samples": 14,
           "n_features": 44, "not_tested": "group", "max_significance": 0.1}
    (d / "maaslin3" / "design.json").write_text(json.dumps(des))
    h = RB.build_profile_html(RB.Run(d, RB.KITOME, "T"))
    s = h[h.index("Differential abundance (MaAsLin 3)"):]
    check("older run: 'g, r, o, u, p' is gone, and an empty column is not a variable",
          "g, r, o, u, p" not in s and "Not tested (no level" not in s)
    check("older run: tests that could not be fitted are not counted as tests", "3 tests on 2 features" in s, s[:900])
    check("a variable that repeats another one is said to be untestable",
          "Ongoing Pregnancy could not be tested on its own" in s and "divides these samples exactly as Inflamation does" in s
          and "<b>Ongoing Pregnancy</b>," not in s)
    check("the figure is there although nothing was significant",
          "MaAsLin 3 coefficients for Inflamation: Non inflam" in s and "<svg" in s and "none reached q" in s)
    des.update(fixed="Inflamation", random="Subject", not_tested=["site"],       # a list of one, as R wrote it
               confounded={"Ongoing Pregnancy": {"with": "Inflamation", "same": True}, "Clinic": {"with": "Inflamation",
                                                                                                  "same": False}})
    (d / "maaslin3" / "design.json").write_text(json.dumps(des))
    h = RB.build_profile_html(RB.Run(d, RB.KITOME, "T"))
    check("new run: the same from design.json", "Ongoing Pregnancy could not be tested on its own" in h
          and "Not tested (no level with two or more samples): site." in h)
    check("a list of one that R wrote as a string is one variable", "association with <b>Inflamation</b> (random effect: "
          "Subject)" in h and "<b>I could" not in h, h[h.index("Differential abundance"):][:400])
    check("a variable nested in another one is not said to 'apply equally'",
          "Its effect cannot be separated from that of Inflamation" in h and h.count("applies equally") == 1)
    odd = [{"f": "a&b<c", "m": "abundance", "c": 1e6, "se": float("nan"), "p": .1, "q": .5}]
    check("the figure holds a huge coefficient", 0 < len(RB.svg_maaslin(odd, "x")) < 4000)


def main():
    print("One community behind every number; MaAsLin 3 section")
    t = community()
    lengths(t)
    r_side(t)
    maaslin(t)
    shutil.rmtree(t, ignore_errors=True)
    print("\nall set-aside checks passed" if not FAILS else f"\n{len(FAILS)} check(s) failed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
