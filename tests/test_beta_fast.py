"""One meaning for every beta-diversity number (v2.86.7): the console's trees and heatmaps read R's similarity files as
distances; its PCoA chart was R's PCA; R's boxplots by group had one box, "NA"; PERMANOVA gave another p in each file.
Run: python tests/test_beta_fast.py"""
import csv
import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, ok, info=""):
    print(("  ok    " if ok else "  FAIL  ") + name + ("" if ok else f"  {info}"))
    if not ok:
        FAILS.append(name)


S = ["A2", "A3", "A4", "A6", "A8", "A11", "A13", "A15", "A17"]
G = dict(zip(S, ["No", "Yes", "No", "No", "Yes", "No", "Yes", "Yes", "Yes"]))
GEN = ["Lactobacillus", "Escherichia", "Gardnerella", "Prevotella", "Staphylococcus", "Pseudomonas", "Klebsiella", "Rothia"]


def run_dir(d: Path):
    r = random.Random(3)
    d.mkdir()
    dna = lambda n: "".join(r.choice("ACGT") for _ in range(n))
    rows = [(dna(150) + "GTGCCAGCAGCCGCGGTAA" + dna(258), ["Bacteria", f"P{i % 4}", f"C{i % 5}", f"O{i % 6}", f"F{i % 8}", GEN[i % 8], ""],
             [int(r.expovariate(1 / 300)) + 5 if r.random() < .5 else 0 for _ in S]) for i in range(24)]
    with open(d / "asv_table.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(S + ["sequence"])
        w.writerows([c + [q] for q, _t, c in rows])
    with open(d / "taxonomy_table.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"])
        w.writerows([[q] + t for q, t, _c in rows])
    (d / "metadata.csv").write_text("sampleId,group,description,Inflamation\n" + "".join(f"{s},,,{G[s]}\n" for s in S))
    (d / "summary.json").write_text(json.dumps({"marker": "16S", "status": "completed"}))
    (d / "run_params.json").write_text(json.dumps({"marker": "16S", "truncLen_F": 0, "truncLen_R": 0}))


def report(t: Path):
    import report_builder as RB
    an = RB.Analysis(RB.Run(t / "run", RB.KITOME, "b"))
    pg = an.permanova_groups()
    check("PERMANOVA: 9 samples as 4 + 5 are all 126 arrangements, not a random draw",
          pg["exact"] and pg["perms"] == 126 and abs(pg["p"] * 126 - round(pg["p"] * 126)) < 1e-9 and pg["p"] >= 1 / 126, pg)
    h = re.sub(r"\s+", " ", RB.build_profile_html(an.run))
    check("the report says so", "all 126 arrangements of the groups" in h)
    check("no '0.0–0.0%' of reads without a genus when every read has one", "Reads without a genus assignment made up 0.0" not in h)
    check("Shannon of one ASV is 0, not -0", str(RB._alpha_of([4])["Shannon"]) == "0.0")
    import amp_combined as AC
    p = t / "x.csv"
    p.write_text("Sample,PC1,Group\nA,1,Unknown\nB,2,Unknown\n")
    AC._drop_unknown_group(p)
    import os
    src = t / "src.csv"
    src.write_text("Sample,PC1,Group\nA,1,Unknown\nB,2,Unknown\n")
    os.link(src, t / "ln.csv")
    AC._drop_unknown_group(t / "ln.csv")
    check("…and the run's own file, which the package links to, keeps its column",
          "Unknown" in src.read_text() and "Unknown" not in (t / "ln.csv").read_text())
    q = t / "y.csv"
    q.write_text("Sample,PC1,Group\nA,1,Unknown\nB,2,Yes\n")
    AC._drop_unknown_group(q)
    check("a Group column of nothing but 'Unknown' is not shipped", p.read_text().split() == ["Sample,PC1", "A,1", "B,2"]
          and "Yes" in q.read_text())
    return an, pg


def r_side(t: Path, an, pg):
    have = shutil.which("Rscript") and subprocess.run(
        ["Rscript", "-e", "library(vegan); library(phyloseq); library(ggplot2)"], capture_output=True).returncode == 0
    if not have:
        check("R (skipped — vegan / phyloseq not installed here)", True)
        return
    d = t / "run"
    rs = ROOT / "backend" / "r_scripts"
    o = subprocess.run(["Rscript", "--vanilla", str(rs / "viz_pipeline.R"), "--output_dir", str(d), "--metadata",
                        str(d / "metadata.csv"), "--marker", "16S", "--threads", "2"], capture_output=True, text=True, timeout=600)
    rt = d / "r_tables"
    rows = lambda n: list(csv.DictReader(open(rt / n))) if (rt / n).exists() else []
    pc = rows("pca_scores.csv")
    B = an.bray()
    check("pca_scores.csv is the PCoA of Bray-Curtis; the PCA of CLR values has its own file",
          pc and (rt / "pca_clr_scores.csv").exists() and pc[0]["PC1_var"] != rows("pca_clr_scores.csv")[0]["PC1_var"]
          and abs(float(pc[0]["PC1"])) < 1, o.stderr[-300:])
    pairs = rows("beta_distance_pairs.csv")
    check("distances by group: 36 pairs, within and between, no NA, one order of names",
          len(pairs) == 36 and {(x["Group1"], x["Group2"]) for x in pairs} == {("No", "No"), ("No", "Yes"), ("Yes", "Yes")}
          and {x["Type"] for x in pairs} == {"Within", "Between"}, pairs[:2])
    pm = rows("permanova_BrayCurtis.csv")
    check("R's PERMANOVA gives the report's F and the report's p",
          pm and abs(float(pm[0]["F"]) - pg["F"]) < 1e-6 and abs(float(pm[0]["Pr(>F)"]) - pg["p"]) < 1e-9, (pm, pg))
    check("the pairwise table is there", len(rows("beta_pairwise_permanova.csv")) == 1)
    sim = list(csv.reader(open(rt / "beta_heatmap.csv")))
    check("beta_heatmap.csv holds similarity (what the console turns round)",
          abs(float(sim[1][2]) - (1 - B[an.samples.index(sim[1][0])][an.samples.index(sim[0][2])])) < 1e-6)
    code = (f'source("{(rs / "plot_helpers.R").as_posix()}"); suppressMessages(library(vegan)); set.seed(4); '
            'x <- matrix(rexp(54), 9); g <- c("a","a","b","b","b","c","c","c","c"); d <- vegdist(x); P <- perms_exact(g); '
            'a <- apply(P, 1, function(p) paste(g[order(p)], collapse="")); e <- adonis2(d ~ g, permutations=P)$`Pr(>F)`[1]; '
            'r <- adonis2(d ~ g, permutations=9999)$`Pr(>F)`[1]; cat(nrow(P), length(unique(a)), paste(g, collapse="") %in% a, '
            'abs(e - r) < 0.02, perms_exact(rep(1:2, 20)))')
    o = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=120)
    check("three unequal groups: every arrangement once, the p of 9,999 random ones; too many: 999",
          o.stdout.split() == ["1259", "1259", "FALSE", "TRUE", "999"], o.stdout + o.stderr[-200:])


    code = (f'source("{(rs / "plot_helpers.R").as_posix()}"); suppressMessages(library(vegan)); '
            'p <- function(x, g) adonis_p(adonis2(vegdist(x) ~ g, permutations=perms_exact(g)))$`Pr(>F)`[1]; '
            'a <- c(5,3,0,1); b <- c(0,2,7,4); z <- c(9,0,1,8); e <- 1e-5; g2 <- rep(c("a","b"), each=3); g3 <- rep(c("a","b","c"), each=2); '
            'cat(p(rbind(a,a,a,b,b,b), g2), round(p(rbind(a,a+e*c(1,0,2,0),b,b+e*c(0,1,0,3),z,z+e*c(2,0,0,1)), g3), 6))')
    o = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, timeout=120)
    check("near-identical replicates: groups of one size that swap names count as as good (0.1; 6 of 90)",
          o.stdout.split() == ["0.1", "0.066667"], o.stdout + o.stderr[-200:])
    # the columns no figure may be grouped by, and samples without a group
    src = (rs / "dada2_pipeline.R").read_text(encoding="utf-8")
    a = src.index("    perm_feasible <- function(gv)")
    blk = src[a:src.index("    tryCatch({", a)] + src[
        src.index("      run_block <- function(gv, label)"):src.index("      if (length(meta_cols) > 0) {", src.index("      run_block <- function"))]
    (t / "b.R").write_text(f'source("{(rs / "plot_helpers.R").as_posix()}"); suppressMessages(library(vegan)); set.seed(2)\n'
                           'x <- matrix(rexp(54), 9, dimnames=list(paste0("s",1:9), NULL)); bc_dist <- vegdist(x); dist_mat <- as.matrix(bc_dist)\n'
                           + blk + '\ng <- setNames(c("","","a","a","a","b","b","b","b"), paste0("s",1:9)); run_block(rev(g), "G")\n'
                           'cat("WANT", adonis2(vegdist(x[3:9,]) ~ g[3:9])$F[1], "\\n")\n')
    o = subprocess.run(["Rscript", str(t / "b.R")], capture_output=True, text=True, timeout=120)
    m = re.search(r"Model\s+1\s+[\d.]+\s+[\d.]+\s+([\d.]+)", o.stdout)
    w = re.search(r"WANT ([\d.]+)", o.stdout)
    check("beta_stats.txt: samples without a group are left out, not a group of their own",
          m and w and abs(float(m.group(1)) - float(w.group(1))) < 1e-3 and "2 sample(s) without a value" in o.stdout, o.stdout + o.stderr[-300:])
    d2 = t / "desc"
    shutil.copytree(t / "run", d2, ignore=shutil.ignore_patterns("r_*"))
    lines = (d2 / "metadata.csv").read_text().splitlines()
    (d2 / "metadata.csv").write_text("\n".join([lines[0]] + [x.replace(",,,", ",,gut," if i % 2 else ",,swab,") for i, x in enumerate(lines[1:])]) + "\n")
    with open(d2 / "bray_curtis_distance_matrix.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([""] + an.samples)
        w.writerows([[s] + list(B[i]) for i, s in enumerate(an.samples)])
    subprocess.run(["Rscript", "--vanilla", str(rs / "run_extra_viz.R"), str(d2)], capture_output=True, text=True, timeout=300)
    g = {x["Sample"]: x.get("Group") for x in csv.DictReader(open(d2 / "pca_scores.csv"))} if (d2 / "pca_scores.csv").exists() else {}
    check("an empty 'group' beside a description: grouped by the real column, never by the description", g == G, g)
    check("viz_pipeline leaves the description out too", '"#sampleid", "description")) return(FALSE)' in
          (rs / "viz_pipeline.R").read_text(encoding="utf-8"))


def console(t: Path):
    js = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    a = js.index('} else if(kind === "matrix" || kind === "dendro"){')
    body = js[js.index("{", a) + 1:js.index('} else if(kind === "lines"', a)]
    up = js[js.index("  function upgma(D){"):js.index("  function leafOrderOf(root){")]
    node = shutil.which("node")
    if not node:
        check("console (skipped — node not installed here)", True)
        return
    sim = [["Sample", "A", "B", "C"], ["A", "1", "0.9", "0.1"], ["B", "0.9", "1", "0.2"], ["C", "0.1", "0.2", "1"]]
    dis = [["", "A", "B", "C"], ["A", "0", "0.1", "0.9"], ["B", "0.1", "0", "0.8"], ["C", "0.9", "0.8", "0"]]
    f = t / "c.js"
    f.write_text("var num = parseFloat, learnNames = function(){}, canonList = function(x){ return x; };\n" + up
                 + "\nfunction read(rows){ var CHART = {order:[]}, head = rows[0];\n" + body + "\nreturn CHART.shape.m; }\n"
                 + f"[{json.dumps(sim)}, {json.dumps(dis)}].forEach(function(x){{ var m = read(x), r = upgma(m);"
                   "console.log(JSON.stringify([m[0][1].toFixed(2), m[0][0], r.h.toFixed(2), r.kids[1].leaves])); });")
    o = subprocess.run([node, str(f)], capture_output=True, text=True, timeout=60)
    check("console: similarity and distance files give the same tree, the most alike joined first",
          o.stdout.split() == ['["0.10",0,"0.85",[0,1]]'] * 2, o.stdout + o.stderr[-300:])


    a = js.index("var clr = CHART.tab")
    check("console: an older job's PCA is not called a PCoA", "oldPca:clr" in js[a:a + 400] and "Press Re-render in R to have the PCoA" in js)


def main():
    print("Beta diversity: one meaning everywhere")
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        run_dir(t / "run")
        an, pg = report(t)
        r_side(t, an, pg)
        console(t)
    print("\nall beta checks passed" if not FAILS else f"\n{len(FAILS)} check(s) failed: " + ", ".join(FAILS))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
