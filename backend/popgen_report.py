#!/usr/bin/env python3
"""Population genomics (SNP) report: Report_<job>_PopGen_report.html (+ .pdf when WeasyPrint is there),
built from the run folder that popgen_pipeline.py wrote (summary.json, the CSV tables and SVG figures)."""
from __future__ import annotations

import csv
import html
import json
from pathlib import Path

REFS = [
    "Chen S, Zhou Y, Chen Y, Gu J (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34:i884–i890.",
    "Vasimuddin M, Misra S, Li H, Aluru S (2019). Efficient architecture-aware acceleration of BWA-MEM for multicore systems. IPDPS 2019.",
    "Li H (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997.",
    "Danecek P, Bonfield JK, Liddle J, et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience 10:giab008.",
    "McKenna A, Hanna M, Banks E, et al. (2010). The Genome Analysis Toolkit. Genome Research 20:1297–1303.",
    "Chang CC, Chow CC, Tellier LC, et al. (2015). Second-generation PLINK. GigaScience 4:7.",
    "Minh BQ, Schmidt HA, Chernomor O, et al. (2020). IQ-TREE 2. Molecular Biology and Evolution 37:1530–1534.",
    "Alexander DH, Novembre J, Lange K (2009). Fast model-based estimation of ancestry in unrelated individuals. Genome Research 19:1655–1664.",
    "Pritchard JK, Stephens M, Donnelly P (2000). Inference of population structure using multilocus genotype data. Genetics 155:945–959.",
    "Evanno G, Regnaut S, Goudet J (2005). Detecting the number of clusters of individuals using the software STRUCTURE. Molecular Ecology 14:2611–2620.",
    "Weir BS, Cockerham CC (1984). Estimating F-statistics for the analysis of population structure. Evolution 38:1358–1370.",
    "Nei M (1987). Molecular Evolutionary Genetics. Columbia University Press.",
    "Weir BS (1996). Genetic Data Analysis II. Sinauer Associates.",
    "Agapow P-M, Burt A (2001). Indices of multilocus linkage disequilibrium. Molecular Ecology Notes 1:101–102.",
]

CSS = """
body{font-family:'Segoe UI',Arial,sans-serif;color:#1d262b;margin:28px 34px;font-size:10.5pt;line-height:1.45}
h1{font-family:Georgia,serif;font-size:22pt;margin:0 0 4px} h2{font-family:Georgia,serif;font-size:14pt;border-bottom:1px solid #d9e2e5;padding-bottom:4px;margin-top:26px}
.sub{color:#5c6b73;margin-bottom:14px} .kpis{display:flex;gap:10px;margin:12px 0 6px} .kpi{flex:1;border-top:3px solid #0f6b74;border:1px solid #d9e2e5;border-top-width:3px;padding:8px 10px}
.kpi b{display:block;font-size:15pt;font-family:Consolas,monospace} .kpi span{color:#5c6b73;font-size:9pt}
table{border-collapse:collapse;width:100%;margin:8px 0 4px;font-size:9pt} th{text-align:left;color:#5c6b73;font-weight:600;border-bottom:1px solid #1d262b;padding:4px 6px}
td{border-bottom:1px solid #e6eced;padding:4px 6px} td.n{text-align:right;font-family:Consolas,monospace}
.cap{color:#5c6b73;font-size:8.5pt;margin:2px 0 14px} .fig{margin:8px 0;page-break-inside:avoid} .fig svg{max-width:100%;height:auto}
.note{background:#dfeef0;padding:8px 12px;border-radius:4px;font-size:9pt} ol.refs{font-size:8.5pt;color:#333}
"""


def _csv(path: Path) -> list:
    if not path.exists():
        return []
    with open(path, newline="") as fh:
        return list(csv.reader(fh))


def _table(rows: list, num_from: int = 1, caption: str = "") -> str:
    if not rows:
        return ""
    h = "".join(f'<th style="text-align:{"right" if i >= num_from else "left"}">{html.escape(c)}</th>'
                for i, c in enumerate(rows[0]))
    b = "".join("<tr>" + "".join(f'<td class="{"n" if i >= num_from else ""}">{html.escape(str(c))}</td>'
                                 for i, c in enumerate(r)) + "</tr>" for r in rows[1:])
    return f"<table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>" + (f'<p class="cap">{caption}</p>' if caption else "")


def _fig(path: Path, caption: str, folder: str) -> str:
    if not path.exists():
        return ""
    return (f'<div class="fig">{path.read_text()}<p class="cap">{caption} Folder: {html.escape(folder)}</p></div>')


def _fmt(n) -> str:
    try:
        return f"{int(n):,}"
    except Exception:
        return "—"


def build(out: Path, job: str) -> Path:
    """Writes Report_<job>_PopGen_report.html (+ .pdf) into the result folder."""
    out = Path(out)
    import u2bio as _U2                   # U2Bio orders (job U2BI…): U2Bio's letterhead
    page = _U2.brand(build_html(out, job), "popgen", job)
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in job)
    hp = out / f"Report_{safe}_PopGen_report.html"
    hp.write_text(page, encoding="utf-8")
    try:
        from weasyprint import HTML
        HTML(string=page, base_url=str(out)).write_pdf(str(hp.with_suffix(".pdf")))
    except Exception:
        pass
    return hp


def build_html(out: Path, job: str, title: str | None = None, subtitle: str | None = None) -> str:
    """The report as one HTML page (figures inline). title replaces the heading — the console's
    Report (PDF / Word) passes the one typed there."""
    out = Path(out)
    sm = json.loads((out / "summary.json").read_text())
    pops = sm.get("populations", {})
    f = sm.get("filters", {})
    ref = sm.get("reference", {})
    adm = sm.get("admixture", {})
    stc = sm.get("structure", {})
    hap = int(sm.get("ploidy_used", sm.get("ploidy", 2))) == 1
    caller = ("bcftools mpileup / call (multiallelic caller)" if sm.get("caller") == "bcftools"
              else "GATK HaplotypeCaller per sample (gVCF), CombineGVCFs and GenotypeGVCFs")
    h = [f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(job)} — Population genomics report</title>"
         f"<style>{CSS}</style></head><body>",
         f"<h1>{html.escape(title or 'Population Genomics (SNP) Report')}</h1><div class='sub'>"
         + (f"{html.escape(subtitle)} · " if subtitle else "")
         + f"{html.escape(job)} · {len(sm.get('samples', []))} samples · "
         f"{len(pops)} population(s) · reference {html.escape(str(ref.get('label', '')))}</div>",
         "<div class='kpis'>" + "".join(f"<div class='kpi'><b>{v}</b><span>{k}</span></div>" for k, v in [
             ("samples", len(sm.get("samples", []))), ("raw variants", _fmt(sm.get("variants_raw"))),
             ("SNPs after filtering", _fmt(sm.get("snps_filtered"))), ("SNPs after LD pruning", _fmt(sm.get("snps_pruned")))]) + "</div>"]

    h.append("<h2>Method</h2>")
    h.append(
        f"<p>Reads were cleaned with fastp and aligned to the reference genome {html.escape(str(ref.get('label', '')))} "
        f"({ref.get('size', 0) / 1e6:.1f} Mb, {_fmt(ref.get('contigs'))} sequences) with {html.escape(str(ref.get('aligner', '')))} "
        "(one read group per sample); "
        + ("this is a ddRAD / RAD-seq library, so duplicates were not marked (the reads of a locus share their start "
           "position by design). " if sm.get("library") == "ddrad" else "duplicates were marked with samtools markdup. ")
        + "Variants were called jointly over all "
        f"samples with {caller}, ploidy {sm.get('ploidy', 2)}. Biallelic SNPs were kept when QUAL ≥ {f.get('qual')}, "
        f"mean genotype depth ≥ {f.get('min_dp')}" + (f" and ≤ {f.get('max_dp')}" if f.get('max_dp') else "")
        + f", missing genotypes ≤ {100 * float(f.get('max_missing', 0)):.0f} % and minor allele frequency ≥ {f.get('maf')}. "
        f"SNPs in linkage disequilibrium were pruned with PLINK2 (window {sm.get('ld', {}).get('window')} SNPs, step "
        f"{sm.get('ld', {}).get('step')}, r² > {sm.get('ld', {}).get('r2')}); the pruned set was used for PCA (PLINK2), the "
        "maximum-likelihood tree (IQ-TREE, best model by BIC with ascertainment-bias correction +ASC, 1,000 ultrafast "
        "bootstraps; heterozygous genotypes coded as IUPAC ambiguity codes), ADMIXTURE (K chosen by the lowest "
        "cross-validation error), STRUCTURE (admixture model, correlated allele frequencies; K chosen by Evanno ΔK) and the "
        + ("population statistics: Nei's unbiased gene diversity (He) per population and pairwise FST by the haploid "
           "form of the Weir &amp; Cockerham estimator (Weir 1996); Ho and FIS are not defined for haploid genotypes. "
           if hap else
           "population statistics: observed and expected heterozygosity (Ho, He; He unbiased after Nei 1987), "
           "FIS = 1 − Ho/He per population, and pairwise FST of Weir &amp; Cockerham (1984). ")
        + "Clonality was described by the number of multilocus genotypes (MLG), Simpson's genotypic diversity and the "
          "index of association I<sub>A</sub> and r̄<sub>d</sub> (Agapow &amp; Burt 2001).</p>")

    h.append("<h2>1. Read quality and mapping</h2>")
    h.append(_table(_csv(out / "2.Mapping" / "mapping_summary.csv"),
                    caption="Reads before / after fastp, Q30 share, mapping, duplicates, mean depth and breadth of coverage. "
                            "Folder: 2.Mapping/mapping_summary.csv · 1.QC/&lt;sample&gt;/fastp.html"))

    h.append("<h2>2. Variants</h2>")
    h.append(f"<p>{_fmt(sm.get('variants_raw'))} raw variants; {_fmt(sm.get('snps_filtered'))} biallelic SNPs passed the "
             f"filters; {_fmt(sm.get('snps_pruned'))} remained after LD pruning.</p>"
             "<p class='cap'>Folder: 3.Variants/raw_variants.vcf.gz · filtered_snps.vcf.gz · pruned_snps.vcf.gz</p>")
    miss = _csv(out / "7.Population_stats" / "sample_missing.csv")
    if miss:
        h.append(_table(miss, num_from=2, caption="Share of pruned SNPs with no genotype per sample. "
                                                   "Folder: 7.Population_stats/sample_missing.csv"))

    h.append("<h2>3. Phylogenetic tree</h2>")
    h.append(_fig(out / "4.Phylogeny" / "tree.svg",
                  f"Maximum-likelihood tree of the samples (IQ-TREE, model {html.escape(str(sm.get('tree_model', '')))}); "
                  "tip labels coloured by population. The tree is unrooted (drawn from its first split); bootstrap supports are in the tree file.",
                  "4.Phylogeny/tree.treefile"))

    h.append("<h2>4. Principal component analysis</h2>")
    h.append(_fig(out / "5.PCA" / "PCA_PC1_PC2.svg", "PCA of the pruned SNPs, PC1 against PC2.", "5.PCA/pca.eigenvec"))
    h.append(_fig(out / "5.PCA" / "PCA_PC1_PC3.svg", "PC1 against PC3.", "5.PCA/"))

    h.append("<h2>5. Population structure</h2>")
    cv = adm.get("cv", {})
    if cv:
        rows = [["K", "CV error"]] + [[k, f"{v:.5f}" if isinstance(v, (int, float)) else "—"] for k, v in sorted(cv.items(), key=lambda x: int(x[0]))]
        h.append(_table(rows, caption=f"ADMIXTURE cross-validation error; the lowest is K = {adm.get('best_k')}. "
                                      "Folder: 6.Structure/ADMIXTURE/cv_error.csv"))
        bk = adm.get("best_k")
        h.append(_fig(out / "6.Structure" / "ADMIXTURE" / f"admixture_K{bk}.svg",
                      f"ADMIXTURE ancestry proportions at K = {bk}; one bar per sample, grouped by population. "
                      "Other K are in the folder.", f"6.Structure/ADMIXTURE/admixture_K{bk}.Q"))
    if stc:
        ev = _csv(out / "6.Structure" / "STRUCTURE" / "lnP_evanno.csv")
        ev = ev[:1] + [[r[0]] + [f"{float(x):.2f}" if x not in ("", None) else "—" for x in r[1:]] for r in ev[1:]]
        h.append(_table(ev, caption=f"STRUCTURE on {_fmt(stc.get('loci'))} randomly chosen pruned SNPs: mean Ln P(D) per K "
                                    f"and Evanno ΔK; the largest ΔK is K = {stc.get('best_k')}. Folder: 6.Structure/STRUCTURE/"))
        h.append(_fig(out / "6.Structure" / "STRUCTURE" / f"structure_K{stc.get('best_k')}.svg",
                      "STRUCTURE ancestry proportions (replicate with the highest Ln P(D)).", "6.Structure/STRUCTURE/"))

    h.append("<h2>6. Genetic diversity, FIS and FST</h2>" if not hap else "<h2>6. Genetic diversity and FST</h2>")
    div = _csv(out / "7.Population_stats" / "population_diversity.csv")
    if hap and div:
        div = [[r[i] for i in (0, 1, 2, 4)] for r in div]
        div[0][3] = "He (gene diversity)"
    h.append(_table(div, caption=(
        "Nei's unbiased gene diversity (He) per population; the organism was analysed as haploid, so Ho and FIS are "
        "not defined" if hap else
        "Observed (Ho) and expected (He) heterozygosity and the inbreeding coefficient FIS per population")
        + " (means over pruned SNPs typed in at least two individuals). Folder: 7.Population_stats/population_diversity.csv"))
    fst = _csv(out / "7.Population_stats" / "fst_pairwise.csv")
    if len(fst) > 1:
        h.append(_fig(out / "7.Population_stats" / "fst_heatmap.svg",
                      "Pairwise FST (Weir & Cockerham " + ("θ, haploid form; Weir 1996)." if hap else "1984)."),
                      "7.Population_stats/fst_pairwise.csv"))
        h.append(_table(fst, num_from=2))
    elif len(pops) < 2:
        h.append("<p class='note'>Only one population is defined (metadata group column), so FST between populations was "
                 "not computed. Give each sample its population in the metadata and run the analyses again.</p>")

    cl = _csv(out / "7.Population_stats" / "clonality.csv")
    if len(cl) > 1:
        h.append("<h2>7. Clonality</h2>")
        hd = ["population", "individuals", "loci", "MLG", "Simpson's diversity", "I_A", "r̄d"]
        h.append(_table([hd] + cl[1:], caption=(
            "Multilocus genotypes (MLG: distinct genotypes over the pruned SNPs typed in every individual of the group), "
            "Simpson's genotypic diversity, and the index of association I_A with its standardised form r̄d. r̄d near 0 "
            "fits random mating; clearly positive r̄d with few MLGs points to clonal reproduction. LD pruning lowers r̄d, so "
            "compare groups rather than reading the value alone. Folder: 7.Population_stats/clonality.csv")))

    if sm.get("notes"):
        h.append("<h2>Notes</h2><ul>" + "".join(f"<li>{html.escape(str(n))}</li>" for n in sm["notes"]) + "</ul>")
    h.append("<h2>References</h2><ol class='refs'>" + "".join(f"<li>{html.escape(r)}</li>" for r in REFS) + "</ol>")
    h.append("</body></html>")
    return "\n".join(h)
