"""wgs_customer_report.py — the lab-style ONT-WGS report of one sample, with its package.

    build_sample(result_dir, sample, out_dir, formats=("html", "pdf", "docx")) -> manifest

Builds the eight-folder package (wgs_package.build_package) and writes into its root
Report_<sample>.html / .pdf / .docx, laid out like the lab's "Whole genome sequencing
report": no cover, "Sample: X", sections 1–8 in folder order, each ending with
"Results <folder>". Figures are also saved as PNG in their folders. Every sentence names the
tool that really ran here (Flye + Medaka, CheckM2, sourmash/GTDB, ANIb/ANIm/TETRA, Bakta,
AMRFinderPlus, ...) with this run's numbers; a step that did not run says so.
"""
from __future__ import annotations

import csv
import html
import json
import math
from pathlib import Path

import wgs_package as WP

esc = html.escape
ACC, INK, MUT = "#3c9fae", "#1f2937", "#6b7280"

REFS = {
    "seqkit": "Shen W, Le S, Li Y, Hu F. (2016). SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. PLoS ONE 11:e0163962.",
    "flye": "Kolmogorov M, Yuan J, Lin Y, Pevzner PA. (2019). Assembly of long, error-prone reads using repeat graphs. Nature Biotechnology 37:540–546.",
    "medaka": "Oxford Nanopore Technologies. medaka: sequence correction provided by ONT Research (software).",
    "fastp": "Chen S, Zhou Y, Chen Y, Gu J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34:i884–i890.",
    "unicycler": "Wick RR, Judd LM, Gorrie CL, Holt KE. (2017). Unicycler: resolving bacterial genome assemblies from short and long sequencing reads. PLoS Computational Biology 13:e1005595.",
    "quast": "Gurevich A, Saveliev V, Vyahhi N, Tesler G. (2013). QUAST: quality assessment tool for genome assemblies. Bioinformatics 29:1072-1075.",
    "spades": "Prjibelski A, Antipov D, Meleshko D, Lapidus A, Korobeynikov A. (2020). Using SPAdes de novo assembler. Current Protocols in Bioinformatics 70:e102.",
    "bwa": "Li H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997.",
    "polypolish": "Wick RR, Holt KE. (2022). Polypolish: short-read polishing of long-read bacterial genome assemblies. PLoS Computational Biology 18:e1009802.",
    "pypolca": "Bouras G, Judd LM, Edwards RA, Vreugde S, Stinear TP, Wick RR. (2024). How low can you go? Short-read polishing of Oxford Nanopore bacterial genome assemblies. Microbial Genomics 10:001254.",
    "checkm2": "Chklovski A, Parks DH, Woodcroft BJ, Tyson GW. (2023). CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning. Nature Methods 20:1203–1212.",
    "sourmash": "Brown CT, Irber L. (2016). sourmash: a library for MinHash sketching of DNA. Journal of Open Source Software 1:27.",
    "gtdb": "Parks DH, Chuvochina M, Rinke C, et al. (2022). GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. Nucleic Acids Research 50:D785–D794.",
    "skani": "Shaw J, Yu YW. (2023). Fast and robust metagenomic sequence comparison through sparse chaining with skani. Nature Methods 20:1661–1665.",
    "jspecies": "Richter M, Rosselló-Móra R. (2009). Shifting the genomic gold standard for the prokaryotic species definition. PNAS 106:19126–19131.",
    "fastme": "Lefort V, Desper R, Gascuel O. (2015). FastME 2.0: a comprehensive, accurate, and fast distance-based phylogeny inference program. Molecular Biology and Evolution 32:2798–2800.",
    "mafft": "Katoh K, Standley DM. (2013). MAFFT multiple sequence alignment software version 7. Molecular Biology and Evolution 30:772–780.",
    "iqtree": "Minh BQ, Schmidt HA, Chernomor O, et al. (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Molecular Biology and Evolution 37:1530–1534.",
    "mlst": "Jolley KA, Bray JE, Maiden MCJ. (2018). Open-access bacterial population genomics: BIGSdb software, the PubMLST.org website and their applications. Wellcome Open Research 3:124.",
    "prokka": "Seemann T. (2014). Prokka: rapid prokaryotic genome annotation. Bioinformatics 30:2068-2069.",
    "bakta": "Schwengers O, Jelonek L, Dieckmann MA, et al. (2021). Bakta: rapid and standardized annotation of bacterial genomes via alignment-free sequence identification. Microbial Genomics 7:000685.",
    "amrfinder": "Feldgarden M, Brover V, Gonzalez-Escalona N, et al. (2021). AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. Scientific Reports 11:12728.",
    "vfdb": "Chen L, Yang J, Yu J, et al. (2005). VFDB: a reference database for bacterial virulence factors. Nucleic Acids Research 33:D325–D328.",
    "plasmidfinder": "Carattoli A, Zankari E, García-Fernández A, et al. (2014). In silico detection and typing of plasmids using PlasmidFinder and plasmid multilocus sequence typing. Antimicrobial Agents and Chemotherapy 58:3895–3903.",
    "mobsuite": "Robertson J, Nash JHE. (2018). MOB-suite: software tools for clustering, reconstruction and typing of plasmids from draft assemblies. Microbial Genomics 4:e000206.",
    "minimap2": "Li H. (2018). Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34:3094–3100.",
    "samtools": "Danecek P, Bonfield JK, Liddle J, et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience 10:giab008.",
    "kraken2": "Wood DE, Lu J, Langmead B. (2019). Improved metagenomic analysis with Kraken 2. Genome Biology 20:257.",
    "bracken": "Lu J, Breitwieser FP, Thielen P, Salzberg SL. (2017). Bracken: estimating species abundance in metagenomics data. PeerJ Computer Science 3:e104.",
    "centrifuge": "Kim D, Song L, Breitwieser FP, Salzberg SL. (2016). Centrifuge: rapid and sensitive classification of metagenomic sequences. Genome Research 26:1721–1729.",
    "centrifuger": "Song L, Langmead B. (2024). Centrifuger: lossless compression of microbial genomes for efficient and accurate metagenomic sequence classification. Genome Biology 25:106.",
    "gottcha": "Freitas TAK, Li PE, Scholz MB, Chain PSG. (2015). Accurate read-based metagenome characterization using a hierarchical suite of unique signatures. Nucleic Acids Research 43:e69.",
    "tygs": "Meier-Kolthoff JP, Göker M. (2019). TYGS is an automated high-throughput platform for state-of-the-art genome-based taxonomy. Nature Communications 10:2182.",
    "automlst": "Alanjary M, Steinke K, Ziemert N. (2019). AutoMLST: an automated web server for generating multi-locus species trees highlighting natural product potential. Nucleic Acids Research 47:W276–W282.",
    "busco": "Manni M, Berkeley MR, Seppey M, Simão FA, Zdobnov EM. (2021). BUSCO update: novel and streamlined workflows along with broader and deeper phylogenetic coverage for scoring of eukaryotic, prokaryotic, and viral genomes. Molecular Biology and Evolution 38:4647–4654.",
    "prodigal": "Hyatt D, Chen GL, LoCascio PF, et al. (2010). Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics 11:119.",
    "hmmer": "Eddy SR. (2011). Accelerated profile HMM searches. PLoS Computational Biology 7:e1002195.",
    "card": "Alcock BP, Huynh W, Chalil R, et al. (2023). CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. Nucleic Acids Research 51:D690–D699.",
    "abricate": "Seemann T. ABRicate: mass screening of contigs for antimicrobial and virulence genes (software).",
    "cgview": "Stothard P, Wishart DS. (2005). Circular genome visualization and exploration using CGView. Bioinformatics 21:537–539.",
    "cogclassifier": "Shimoyama Y. (2022). COGclassifier: a tool for classifying prokaryote protein sequences into COG functional category (software, https://github.com/moshi4/COGclassifier).",
    "cog": "Galperin MY, Wolf YI, Makarova KS, et al. (2021). COG database update: focus on microbial diversity, model organisms, and widespread pathogens. Nucleic Acids Research 49:D274–D281.",
    "cdd": "Wang J, Chitsaz F, Derbyshire MK, et al. (2023). The conserved domain database in 2023. Nucleic Acids Research 51:D384–D388.",
    "compleasm": "Huang N, Li H. (2023). compleasm: a faster and more accurate reimplementation of BUSCO. Bioinformatics 39:btad595.",
    "miniprot": "Li H. (2023). Protein-to-genome alignment with miniprot. Bioinformatics 39:btad014.",
    "augustus": "Stanke M, Keller O, Gunduz I, Hayes A, Waack S, Morgenstern B. (2006). AUGUSTUS: ab initio prediction of alternative transcripts. Nucleic Acids Research 34:W435–W439.",
    "barrnap": "Seemann T. barrnap: BAsic Rapid Ribosomal RNA Predictor (software).",
    "blast": "Camacho C, Coulouris G, Avagyan V, et al. (2009). BLAST+: architecture and applications. BMC Bioinformatics 10:421.",
    "its_refseq": "Schoch CL, Robbertse B, Robert V, et al. (2014). Finding needles in haystacks: linking scientific names, reference specimens and molecular data for Fungi. Database 2014:bau061.",
    "schoch2012": "Schoch CL, Seifert KA, Huhndorf S, et al. (2012). Nuclear ribosomal internal transcribed spacer (ITS) region as a universal DNA barcode marker for Fungi. PNAS 109:6241–6246.",
    "kurtzman1998": "Kurtzman CP, Robnett CJ. (1998). Identification and phylogeny of ascomycetous yeasts from analysis of nuclear large subunit (26S) ribosomal DNA partial sequences. Antonie van Leeuwenhoek 73:331–371.",
    "vu2019": "Vu D, Groenewald M, de Vries M, et al. (2019). Large-scale generation and analysis of filamentous fungal DNA barcodes boosts coverage for kingdom fungi and reveals thresholds for fungal species and higher taxon delimitation. Studies in Mycology 92:135–154.",
    "gbdp": "Meier-Kolthoff JP, Auch AF, Klenk HP, Göker M. (2013). Genome sequence-based species delimitation with confidence intervals and improved distance functions. BMC Bioinformatics 14:60.",
}


# ── small helpers ─────────────────────────────────────────────────────────────
def _f(x, d=2):
    try:
        return f"{float(x):,.{d}f}"
    except (TypeError, ValueError):
        return "—"


def _i(x):
    try:
        return f"{int(float(x)):,}"
    except (TypeError, ValueError):
        return "—"


def ital(sp: str) -> str:
    return f"<i>{esc(sp)}</i>" if sp else "—"


def _sp_syn(sp: str, sample: str = "") -> str:
    """The species with its other names from NCBI Taxonomy: <i>Hansenula anomala</i> (syn. <i>Wickerhamomyces
    anomalus</i>, …) — the customer may know it by another name. Offline: the name alone."""
    if not sp:
        return "—"
    try:
        import taxsyn
        cur, oth = taxsyn.label(sp, prefer=[sample])
    except Exception:
        cur, oth = sp, []
    return ital(cur) + (" (syn. " + ", ".join(ital(x) for x in oth) + ")" if oth else "")


def _tbl(head, rows, cls="t") -> str:
    th = "".join(f"<th>{esc(str(h))}</th>" for h in head)
    tr = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table>'


def _read_tsv(p: Path) -> list[dict]:
    try:
        with open(p, newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return []


_ROOT: list = [None]          # the package being written (build_html): results() names only folders it has


def results(folder: str) -> str:
    """'Results <folder>' under a section — only when that folder of the package holds a file: a step that
    was not run (read-based taxonomy, trees) leaves no folder, and the report must not send the reader to one."""
    root = _ROOT[0]
    if root is not None:
        d = Path(root) / folder
        if not (d.is_dir() and any(p.is_file() for p in d.rglob("*"))):
            return ""
    return f'<p class="res">Results {esc(folder)}</p>'


# ── figures (SVG; also saved as PNG in the package) ───────────────────────────
def svg_hist(bins, vals, log=False, title="", w=640, h=200) -> str:
    if not bins or not any(vals):
        return ""
    edges = list(bins) + [bins[-1] * 2 if bins[-1] else 1]
    pl, pr, pt, pb = 54, 14, 26, 40
    W, H = w - pl - pr, h - pt - pb
    lo = math.log10(max(edges[1], 1) / 2) if log else 0
    hi = math.log10(edges[-1]) if log else len(vals)

    def X(i, e):
        if not log:
            return pl + W * i / len(vals)
        return pl + W * (math.log10(max(e, 1) if e else 10 ** lo) - lo) / (hi - lo)
    mx = max(vals) or 1
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="9"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="15" text-anchor="middle" font-size="11" fill="{INK}">{esc(title)}</text>']
    for i, v in enumerate(vals):
        x0, x1 = X(i, edges[i]), X(i + 1, edges[i + 1])
        bh = H * v / mx
        o.append(f'<rect x="{x0 + 0.5:.1f}" y="{pt + H - bh:.1f}" width="{max(0.8, x1 - x0 - 1):.1f}" '
                 f'height="{bh:.1f}" fill="{ACC}"/>')
        lab = "0" if edges[i] == 0 else (f"{edges[i] // 1000}k" if edges[i] >= 1000 else str(edges[i]))
        o.append(f'<text x="{x0:.1f}" y="{pt + H + 12}" text-anchor="middle" fill="{MUT}" font-size="8">{lab}</text>')
    for k in range(5):
        y = pt + H - H * k / 4
        o.append(f'<line x1="{pl}" y1="{y:.1f}" x2="{pl + W}" y2="{y:.1f}" stroke="#e5e7eb"/>'
                 f'<text x="{pl - 4}" y="{y + 3:.1f}" text-anchor="end" fill="{MUT}" font-size="8">'
                 f'{_human(mx * k / 4)}</text>')
    o.append(f'<text x="{pl + W / 2}" y="{h - 6}" text-anchor="middle" fill="{INK}">Read length (bp)'
             f'{" — log scale" if log else ""}</text>'
             f'<text x="12" y="{pt + H / 2}" transform="rotate(-90 12 {pt + H / 2})" text-anchor="middle" '
             f'fill="{INK}">Number of bases</text></svg>')
    return "".join(o)


def _human(v):
    for u, d in (("G", 1e9), ("M", 1e6), ("k", 1e3)):
        if v >= d:
            return f"{v / d:.0f}{u}"
    return f"{v:.0f}"


def svg_bars(labels, vals, title, ylab, logy=False, w=330, h=240) -> str:
    if not vals:
        return ""
    pl, pr, pt, pb = 50, 10, 26, 60
    W, H = w - pl - pr, h - pt - pb
    f = (lambda v: math.log10(v + 1)) if logy else (lambda v: v)
    mx = max(f(v) for v in vals) or 1
    bw = W / len(vals)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="9"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="15" text-anchor="middle" font-size="11" font-weight="bold" fill="{INK}">{esc(title)}</text>']
    for i, (lab, v) in enumerate(zip(labels, vals)):
        bh = H * f(v) / mx
        x = pl + i * bw
        o.append(f'<rect x="{x + bw * 0.15:.1f}" y="{pt + H - bh:.1f}" width="{bw * 0.7:.1f}" height="{bh:.1f}" '
                 f'fill="#bdbdbd" stroke="#555" stroke-width=".6"/>'
                 f'<text x="{x + bw / 2:.1f}" y="{pt + H - bh - 3:.1f}" text-anchor="middle" font-size="8">{v:,}</text>'
                 f'<text x="{x + bw / 2:.1f}" y="{pt + H + 10}" text-anchor="end" font-size="8.5" '
                 f'transform="rotate(-45 {x + bw / 2:.1f} {pt + H + 10})">{esc(lab)}</text>')
    o.append(f'<line x1="{pl}" y1="{pt + H}" x2="{pl + W}" y2="{pt + H}" stroke="{INK}"/>'
             f'<text x="12" y="{pt + H / 2}" transform="rotate(-90 12 {pt + H / 2})" text-anchor="middle">'
             f'{esc(ylab)}</text></svg>')
    return "".join(o)


def svg_hbars(labels, vals, title, xlab, w=560, italic=True) -> str:
    """Horizontal bars with the full taxon names on the left (v2.72: the rotated labels of svg_bars cut
    long species names)."""
    if not vals:
        return ""
    lw = min(300, max(80, int(max(len(str(x)) for x in labels) * 5.6) + 12))
    pt, rh, pr = 26, 18, 46
    h = pt + rh * len(vals) + 30
    W = w - lw - pr
    mx = max(vals) or 1
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="9"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="15" text-anchor="middle" font-size="11" font-weight="bold" fill="{INK}">{esc(title)}</text>']
    fst = ' font-style="italic"' if italic else ""
    for i, (lab, v) in enumerate(zip(labels, vals)):
        y = pt + i * rh
        bw = W * v / mx
        o.append(f'<text x="{lw - 6}" y="{y + rh * 0.65:.1f}" text-anchor="end" fill="{INK}"'
                 f'{fst}>{esc(lab)}</text>'
                 f'<rect x="{lw}" y="{y + 3:.1f}" width="{max(.8, bw):.1f}" height="{rh - 6}" fill="#bdbdbd" '
                 f'stroke="#555" stroke-width=".6"/>'
                 f'<text x="{lw + bw + 4:.1f}" y="{y + rh * 0.65:.1f}" font-size="8" fill="{INK}">{v:,}</text>')
    yb = pt + rh * len(vals)
    o.append(f'<line x1="{lw}" y1="{pt}" x2="{lw}" y2="{yb}" stroke="{INK}"/>'
             f'<text x="{lw + W / 2}" y="{yb + 18}" text-anchor="middle" fill="{INK}">{esc(xlab)}</text></svg>')
    return "".join(o)


def _axes(o, pl, pt, W, H, xt, yt, xlab, ylab, w, h):
    """Grid, tick labels and axis titles. xt / yt: [(position 0..1, label)]."""
    for f, lab in yt:
        y = pt + H - H * f
        o.append(f'<line x1="{pl}" y1="{y:.1f}" x2="{pl + W}" y2="{y:.1f}" stroke="#e5e7eb"/>'
                 f'<text x="{pl - 4}" y="{y + 3:.1f}" text-anchor="end" fill="{MUT}" font-size="8">{esc(lab)}</text>')
    for f, lab in xt:
        x = pl + W * f
        o.append(f'<line x1="{x:.1f}" y1="{pt}" x2="{x:.1f}" y2="{pt + H}" stroke="#f0f1f3"/>'
                 f'<text x="{x:.1f}" y="{pt + H + 12}" text-anchor="middle" fill="{MUT}" font-size="8">{esc(lab)}</text>')
    o.append(f'<rect x="{pl}" y="{pt}" width="{W}" height="{H}" fill="none" stroke="{INK}" stroke-width=".7"/>'
             f'<text x="{pl + W / 2}" y="{h - 6}" text-anchor="middle" fill="{INK}">{esc(xlab)}</text>'
             f'<text x="12" y="{pt + H / 2}" transform="rotate(-90 12 {pt + H / 2})" text-anchor="middle" '
             f'fill="{INK}">{esc(ylab)}</text>')


def _nice(mx: float) -> float:
    if mx <= 0:
        return 1
    e = 10 ** math.floor(math.log10(mx))
    return next(m * e for m in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if m * e >= mx - 1e-9)


def _svg_open(w, h, title):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
            f'font-family="DejaVu Sans" font-size="9"><rect width="{w}" height="{h}" fill="#fff"/>',
            f'<text x="{w / 2}" y="15" text-anchor="middle" font-size="11" font-weight="bold" fill="{INK}">{esc(title)}</text>']


def svg_nx(lengths, w=320, h=230) -> str:
    """QUAST's Nx plot: the contig length at which x % of the assembly is reached."""
    L = sorted((int(x) for x in lengths if x), reverse=True)
    if not L:
        return ""
    pl, pr, pt, pb = 52, 10, 24, 34
    W, H = w - pl - pr, h - pt - pb
    tot, ymax = sum(L), _nice(L[0] / 1000)
    o = _svg_open(w, h, "Nx")
    _axes(o, pl, pt, W, H, [(k / 5, str(k * 20)) for k in range(6)],
          [(k / 4, f"{ymax * k / 4:g}") for k in range(5)], "x (%)", "Contig length (kbp)", w, h)
    pts, acc = [], 0
    for n in L:
        x0 = pl + W * acc / tot
        acc += n
        y = pt + H - H * min(1, (n / 1000) / ymax)
        pts += [f"{x0:.1f},{y:.1f}", f"{pl + W * acc / tot:.1f},{y:.1f}"]
    o.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="#d62728" stroke-width="1.6"/></svg>')
    return "".join(o)


def svg_cumulative(lengths, w=320, h=230) -> str:
    """QUAST's cumulative length plot: contigs from the longest, total length so far."""
    L = sorted((int(x) for x in lengths if x), reverse=True)
    if not L:
        return ""
    pl, pr, pt, pb = 52, 10, 24, 34
    W, H = w - pl - pr, h - pt - pb
    tot = sum(L)
    ymax, n = _nice(tot / 1e6), len(L)
    o = _svg_open(w, h, "Cumulative length")
    xmax = _nice(n)
    _axes(o, pl, pt, W, H, [(k / 4, f"{xmax * k / 4:g}") for k in range(5)],
          [(k / 4, f"{ymax * k / 4:g}") for k in range(5)], "Contig index (longest first)", "Cumulative length (Mbp)", w, h)
    acc, pts, step = 0, [f"{pl},{pt + H}"], max(1, n // 400)
    for i, x in enumerate(L, 1):
        acc += x
        if i % step == 0 or i == n:
            pts.append(f"{pl + W * i / xmax:.1f},{pt + H - H * (acc / 1e6) / ymax:.1f}")
    o.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="#d62728" stroke-width="1.6"/></svg>')
    return "".join(o)


def svg_gc_depth(contigs, w=640, h=260, classes: dict | None = None) -> str:
    """Contigs by G+C and read depth (circle area ~ length): one genome is one cloud; a second cloud is a second
    organism (other G+C) or duplicated haplotypes / plasmids (same G+C, other depth)."""
    cs = [c for c in contigs if c.get("length") and c.get("gc") not in (None, "") and c.get("depth") not in (None, "")]
    if len(cs) < 2:
        return ""
    gcs = [float(c["gc"]) for c in cs]
    ds = sorted(float(c["depth"]) for c in cs)
    g0, g1 = math.floor(min(gcs) / 5) * 5, math.ceil(max(gcs) / 5) * 5
    g1 = g1 if g1 > g0 else g0 + 5
    dmax = _nice(ds[int(0.99 * (len(ds) - 1))] * 1.15)
    pl, pr, pt, pb = 52, 14, 24, 34
    W, H = w - pl - pr, h - pt - pb
    o = _svg_open(w, h, "Contigs by G+C content and read depth")
    _axes(o, pl, pt, W, H, [(k / ((g1 - g0) / 5), f"{g0 + 5 * k}") for k in range(int((g1 - g0) / 5) + 1)],
          [(k / 4, f"{dmax * k / 4:g}") for k in range(5)], "G+C (%)", "Read depth (x)", w, h)
    big = max(int(c["length"]) for c in cs)
    import wgs_qc_extra as WQ
    classes = classes or {}
    for c in sorted(cs, key=lambda c: -int(c["length"])):
        x = pl + W * (float(c["gc"]) - g0) / (g1 - g0)
        y = pt + H - H * min(1.0, float(c["depth"]) / dmax)
        r = 1.2 + 9 * math.sqrt(int(c["length"]) / big)
        col = WQ.CLASS_COLOURS.get(classes.get(c.get("contig", "")), ACC)
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{col}" fill-opacity=".4" stroke="{col}" '
                 f'stroke-width=".4"/>')
    if classes:                                   # legend: the classes present, with their share of the assembly
        bylen = {}
        for c in cs:
            k = classes.get(c.get("contig", ""))
            if k:
                bylen[k] = bylen.get(k, 0) + int(c["length"])
        tot = sum(bylen.values()) or 1
        lx, ly = pl + 8, pt + 10
        for i, k in enumerate(k for k in WQ.CLASS_COLOURS if k in bylen):
            o.append(f'<rect x="{lx}" y="{ly + i * 13 - 7}" width="9" height="9" fill="{WQ.CLASS_COLOURS[k]}" '
                     f'fill-opacity=".7"/><text x="{lx + 13}" y="{ly + i * 13 + 1}" fill="{INK}" font-size="8.5">'
                     f'{esc(k)} — {bylen[k] / 1e6:.2f} Mb ({100 * bylen[k] / tot:.1f} %)</text>')
    o.append("</svg>")
    return "".join(o)


def svg_protein_hist(lengths, w=330, h=240) -> str:
    if not lengths:
        return ""
    step = 100
    nb = min(40, max(lengths) // step + 1)
    counts = [0] * nb
    for L in lengths:
        counts[min(nb - 1, L // step)] += 1
    return svg_bars([f"{i * step}" if i % 5 == 0 else "" for i in range(nb)], counts,
                    "Distribution of protein size", "Count", w=w, h=h).replace(
        'text-anchor="middle" font-size="8">', 'text-anchor="middle" font-size="0">')


def _faa_lengths(p: Path) -> list[int]:
    out, cur = [], 0
    try:
        with open(p) as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur:
                        out.append(cur)
                    cur = 0
                else:
                    cur += len(line.strip())
    except OSError:
        return []
    if cur:
        out.append(cur)
    return out


def save_png(svg: str, dest: Path) -> bool:
    if not svg:
        return False
    try:
        import cairosvg
    except ImportError:
        return False
    try:
        dest.parent.mkdir(parents=True, exist_ok=True)
        cairosvg.svg2png(bytestring=svg.encode(), write_to=str(dest), scale=2)
        return True
    except Exception:
        return False


def _png_svg(png: Path, w: int = 640) -> str:
    """A PNG as an inline SVG <image>: the PDF and the Word export both take inline SVG."""
    import base64
    try:
        from PIL import Image
        W, H = Image.open(png).size
    except Exception:
        W = H = 1400
    b64 = base64.b64encode(Path(png).read_bytes()).decode()
    return (f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
            f'width="{w}" height="{round(w * H / W)}" viewBox="0 0 {W} {H}"><image x="0" y="0" '
            f'width="{W}" height="{H}" xlink:href="data:image/png;base64,{b64}" '
            f'href="data:image/png;base64,{b64}"/></svg>')


def _fig(svg: str, cap: str = "") -> str:
    if not svg:
        return ""
    return f'<div class="fig">{svg}' + (f'<p class="cap">{cap}</p>' if cap else "") + "</div>"


# ── sections ──────────────────────────────────────────────────────────────────
def _short_qc_html(res, rp, used) -> str:
    q = res.get("short_qc") or {}
    if not q:
        return ""
    used.add("fastp")
    b, a = q.get("before") or {}, q.get("after") or {}
    pc = lambda x, y: f" ({100 * x / y:.2f} %)" if x and y else ""
    return ("<h3>Illumina reads — before trimming</h3>"
            f"<p>Reads #: {b.get('reads', '—'):,}<br>Total bases: {b.get('bases', '—'):,}<br>"
            f"Mean read length: {b.get('mean_len', '—')}<br>Bases ≥ Q30: {b.get('q30', '—')} %</p>"
            "<h3>Illumina reads — after trimming</h3>"
            f"<p>Reads #: {a.get('reads', '—'):,}{pc(a.get('reads'), b.get('reads'))}<br>"
            f"Total bases: {a.get('bases', '—'):,}{pc(a.get('bases'), b.get('bases'))}<br>"
            f"Mean read length: {a.get('mean_len', '—')}<br>Bases ≥ Q30: {a.get('q30', '—')} %"
            + (f"<br>Insert size (peak): {q['insert_peak']} bp" if q.get("insert_peak") else "")
            + (f"<br>Duplication: {q['duplication']} %" if q.get("duplication") is not None else "") + "</p>"
            f"<p class='m'>Adapters, 3′ ends below a sliding-window mean quality of Q{rp.get('wgs_short_min_q', 20)} "
            f"and reads shorter than {rp.get('wgs_short_min_len', 50)} bp were removed with fastp "
            "(full report: 1.QcReads/fastp.html).</p>")


def s_qc(S, res, rp, root, used) -> str:
    raw, flt = res.get("reads_raw") or {}, res.get("reads_filtered") or {}
    o = ['<h2 class="first">1.QC</h2>']
    if not raw and res.get("short_qc"):
        return "".join(o) + _short_qc_html(res, rp, used) + results("1.QcReads")
    if not raw:
        if res.get("input_type") == "assembly":
            return "".join(o) + (f"<p>This genome was supplied as an assembly "
                                 f"({esc(res.get('input_file', ''))}); no sequencing reads were analysed.</p>")
        return "".join(o) + "<p>Read statistics were not recorded for this sample.</p>" + results("1.QcReads")
    used.add("seqkit")
    pc = lambda a, b: f" ({100 * a / b:.2f} %)" if a and b else ""
    lk = {"pacbio-hifi": "PacBio HiFi", "pacbio-clr": "PacBio CLR"}.get(res.get("long_kind", ""), "")
    if res.get("seq_mode") == "hybrid" or lk:
        o.append(f"<p><b>{lk or 'Oxford Nanopore'} reads</b></p>")
    o += ["<h3>Before Trimming</h3>",
          f"<p>Reads #: {raw.get('reads', '—')}<br>Total bases: {raw.get('bases', '—')}<br>"
          f"Reads Length: {raw.get('mean_len', '—')}</p>"]
    if flt:
        o += ["<h3>After Trimming</h3>",
              f"<p>Reads #: {flt.get('reads', '—')}{pc(flt.get('reads'), raw.get('reads'))}<br>"
              f"Total bases: {flt.get('bases', '—')}{pc(flt.get('bases'), raw.get('bases'))}<br>"
              f"Mean Reads Length: {flt.get('mean_len', '—')}</p>",
              f"<p class='m'>Reads shorter than {rp.get('min_read_len', 1000)} bp or with a mean quality below "
              f"Q{rp.get('min_read_q', 10)} were removed with seqkit.</p>"]
    for log, name, title in ((False, "read_length_histogram", "Weighted histogram of read lengths"),
                             (True, "read_length_histogram_log", "Weighted histogram of read lengths after log transformation")):
        sv = svg_hist(raw.get("len_bins") or [], raw.get("len_hist_bp") or [], log=log, title=title)
        save_png(sv, root / "1.QcReads" / f"{name}.png")
        o.append(f'<div class="band">{esc(title)}</div>' + _fig(sv))
    o.append(_short_qc_html(res, rp, used))
    return "".join(o) + results("1.QcReads")


def s_assembly(S, res, root, used) -> str:
    o = ['<h2>2.Genome Assembly</h2>']
    fa = root / "2.Assembly" / f"{S}_assembly.fasta"
    if not fa.exists():
        return "".join(o) + "<p>The assembly was not produced for this sample.</p>" + results("2.Assembly")
    st = dict(WP.assembly_stats(fa))
    a = res.get("assembly") or {}
    pol = a.get("polish") or ""
    used.update({"flye"} | ({"medaka"} if pol.lower().startswith("medaka") else set()))
    if res.get("short_polish"):
        used.update({"bwa", "polypolish"} | ({"pypolca"} if "Pypolca" in res["short_polish"] else set()))
    pol_t = (f" and polished with {esc(pol[0].upper() + pol[1:])}" if pol and not pol.lower().startswith("no")
             else "")
    if res.get("input_type") == "assembly":
        how = f"was supplied as an assembly ({esc(res.get('input_file', ''))}) and analysed as given"
    elif res.get("seq_mode") == "short":
        used.discard("flye")
        used.add("spades")
        how = "was assembled from the Illumina reads using SPAdes (--isolate)"
    elif res.get("seq_mode") == "hybrid":
        how = (f"was assembled from the long reads using Flye{pol_t}; the long reads resolve the genome's "
               "structure and the Illumina reads correct its remaining small errors")
    else:
        how = f"was assembled using Flye{pol_t}"
    if res.get("assembler") == "Unicycler":
        used.difference_update({"flye", "medaka", "spades"})
        used.add("unicycler")
        how = ("was assembled using Unicycler from the Illumina reads"
               + (" with the long reads bridging the repeats" if res.get("seq_mode") == "hybrid" else "")
               + (f", polished with {esc(res['short_polish'])}" if res.get("short_polish") else ""))
    if res.get("input_type") == "assembly":
        used.discard("flye")
        used.discard("medaka")
    o.append(f"<p>{esc(S)} {how}. There were {st['# contigs']} contigs, an estimated "
             f"genome length of {st['Total length']:,} bp, and an average G+C content of {st['GC (%)']:.2f}%. "
             f"The N50 length, which is defined as the shortest sequence length at 50% of the genome is "
             f"{st['N50']:,} bp. The L50 count which is defined as the smallest number of contigs whose length sum "
             f"produces N50 is {st['L50']} (Table 1).</p>")
    npct = a.get("n_pct")
    if npct is None and res.get("input_type") == "assembly":
        import wgs_report as WR
        npct, _g = WR._n_content(fa)
    if npct is not None and npct >= 1:
        o.append(f"<p><b>Note:</b> {npct:.1f}% of this sequence is N (unresolved bases), as in a reference-"
                 "mapping consensus; genes inside those stretches are missing, so 16S, completeness and "
                 "AMR / virulence results may be incomplete.</p>")
    q = res.get("quast") or {}
    ch = res.get("assembler_choice") or {}
    if ch.get("selection"):
        used.add("unicycler")
        o.append(f"<p>Two assemblers were compared (Flye / SPAdes and Unicycler): {esc(ch['selection'].get('reason_en') or ch['selection']['reason'])}. "
                 "The other assembly is delivered in 2.Assembly/Other_assembler.</p>")
    if q.get("labels"):
        used.add("quast")
        fmt_ = lambda v: f"{v:,}" if isinstance(v, int) else f"{v:,.2f}" if isinstance(v, float) else esc(str(v))  # noqa
        o.append(_tbl(["Metric"] + [esc(x) for x in q["labels"]],
                      [[esc(row[0])] + [fmt_(v) for v in row[1:]] for row in q.get("rows", [])], "t narrow"))
        ref = q.get("reference")
        o.append(f'<p class="cap">Table 1. Assembly statistics (QUAST{(" " + esc(q["version"])) if q.get("version") else ""}; '
                 + (f'reference: {esc(ref.get("organism", ""))} {esc(ref.get("accession", ""))}' if ref else
                    "no reference genome — statistics without reference") + ').</p>')
    else:
        o.append(_tbl(["Statistics without reference", f"{esc(S)}_assembly"],
                      [[esc(k), f"{v:,}" if isinstance(v, int) else f"{v:.2f}"] for k, v in WP.assembly_stats(fa)],
                      "t narrow"))
        o.append('<p class="cap">Table 1. Assembly statistics (computed by the app in the way QUAST reports them).</p>')
    o.append(_assembly_figures(S, res, fa, root))
    if (res.get("self_mapping") or {}).get("mapped_pct") is not None:
        used.update({"minimap2", "samtools"})
    return "".join(o) + results("2.Assembly")


def _assembly_figures(S, res, fa, root) -> str:
    """Nx and cumulative length (as QUAST draws them) and the contigs by G+C and depth; PNGs in 2.Assembly/."""
    cs = res.get("contigs") or []
    lengths = [c.get("length") for c in cs if c.get("length")]
    if not lengths:
        try:
            lengths, cur = [], 0
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        if cur:
                            lengths.append(cur)
                        cur = 0
                    else:
                        cur += len(line.strip())
            if cur:
                lengths.append(cur)
        except OSError:
            return ""
    classes = {}
    ct = root / "2.Assembly" / "contigs.tsv"
    for r in _read_tsv(ct):
        if r.get("class"):
            classes[r["contig"]] = r["class"]
    nx, cu, gd = svg_nx(lengths), svg_cumulative(lengths), svg_gc_depth(cs, classes=classes)
    for sv, n in ((nx, "Nx_plot.png"), (cu, "cumulative_length_plot.png"), (gd, "gc_depth_plot.png")):
        save_png(sv, root / "2.Assembly" / "Figures" / n)
    o = []
    if nx or cu:
        o.append(f'<div class="fig fig2">{nx}{cu}</div><p class="cap">Figure 2.1 Nx and cumulative length of the '
                 f'{len(lengths):,} contigs (as QUAST draws them): a few long contigs give a high, flat Nx curve.</p>')
    if gd:
        o.append(_fig(gd, "Figure 2.2 Each contig by G+C content and read depth (circle area ~ length)" + (
            ", coloured by what it is: nuclear contigs carrying BUSCO genes, other nuclear contigs, the mitochondrial "
            "genome, high-copy repeats (≥ 5× the median depth), low coverage (< 0.3×) and contigs ≥ 8 points off the "
            "nuclear G+C without BUSCO genes — what a contaminant looks like" if classes else "")
            + ". One genome is one cloud; a second cloud at another G+C is a second organism, at the same G+C but "
              "another depth duplicated haplotypes, repeats or plasmids."))
    o.append(_self_mapping_html(res))
    o.append(_organelle_html(S, res))
    return "".join(o)


def _self_mapping_html(res) -> str:
    sm = res.get("self_mapping") or {}
    if not sm or sm.get("mapped_pct") is None:
        return ""
    rows = [[k, v] for k, v in (
        ("Reads mapped back to the assembly", f"{_i(sm.get('reads_mapped'))} of {_i(sm.get('reads_total'))} "
                                              f"({_f(sm.get('mapped_pct'))} %)"),
        ("Properly paired", f"{_f(sm.get('properly_paired_pct'))} %" if sm.get("properly_paired_pct") is not None else ""),
        ("Insert size (mean ± SD)", f"{_f(sm.get('insert_mean'), 0)} ± {_f(sm.get('insert_sd'), 0)} bp"
                                    if sm.get("insert_mean") else ""),
        ("Insert size (peak)", f"{_i(sm.get('insert_peak'))} bp" if sm.get("insert_peak") else ""),
        ("Mean mapped read length", f"{_f(sm.get('read_length_mean'), 0)} bp" if sm.get("read_length_mean") else ""),
        ("Mismatch rate", f"{100 * float(sm['error_rate']):.2f} %" if sm.get("error_rate") is not None else "")) if v]
    return ("<h3>Reads mapped back to the assembly</h3>"
            "<p>The trimmed reads were mapped to the assembly with minimap2 (-x " + esc(sm.get("preset", "")) + ") and "
            "counted with samtools flagstat / stats: how much of the sequencing data the assembly explains, and the "
            "insert size of the library as the read pairs lie on the genome.</p>"
            + _tbl(["Metric", "Value"], [[esc(a), esc(b)] for a, b in rows], "t narrow")
            + "<p class='cap'>Table 2. Reads mapped back to the assembly (2.Assembly/read_mapping_to_assembly.tsv).</p>")


def _organelle_html(S, res) -> str:
    org = res.get("organelle") or {}
    if not org or res.get("kingdom") != "fungi":
        return ""
    o = ["<h3>Mitochondrial genome and the G+C of the reads</h3>"]
    if org.get("contigs"):
        o.append(f"<p>{len(org['contigs'])} contig(s) ({', '.join(esc(c) for c in org['contigs'][:6])}; "
                 f"{_i(org.get('length'))} bp) have a G+C of {_f(org.get('gc'))} % — far below the nuclear "
                 f"{_f(org.get('assembly_gc'))} % — and a read depth of {_f(org.get('mean_depth'), 0)}x, "
                 f"{_f((org.get('mean_depth') or 0) / max(1, org.get('nuclear_median_depth') or 1), 0)} times the nuclear "
                 f"{_f(org.get('nuclear_median_depth'), 0)}x: the mitochondrial genome (fungal mtDNA is A+T-rich and "
                 f"present in many copies per cell). They are delivered apart in 2.Assembly/Mitochondrion/ and make up "
                 f"{_f(org.get('read_share_pct'))} % of the read bases.</p>")
    rg, ea, en = org.get("reads_gc"), org.get("expected_read_gc"), org.get("expected_read_gc_nuclear")
    if rg is not None and ea is not None:
        o.append(f"<p>The reads have {_f(rg)} % G+C, the assembly {_f(org.get('assembly_gc'))} %. Weighting every contig "
                 f"by its length and read depth gives the G+C the reads should have: {_f(ea)} % with the mitochondrial "
                 f"contigs" + (f", {_f(en)} % without them" if en is not None and org.get("contigs") else "") + ". "
                 + ("The difference between reads and assembly is explained by the high-copy, A+T-rich mitochondrial "
                    "DNA, not by contamination." if org.get("contigs") and abs(ea - rg) < abs(org.get("assembly_gc", ea) - rg)
                    else "Reads and assembly agree within what sequencing bias explains."
                    if abs(ea - rg) <= 2 else
                    "The reads remain richer in A+T than the assembly explains: unassembled sequence (repeats, organelle "
                    "or contaminating DNA) — see Figure 2.2 and the read mapping rate.") + "</p>")
    return "".join(o) if len(o) > 1 else ""


def s_completeness(S, res, root, used) -> str:
    o = ['<h2>3. Estimates of genome completeness and contamination</h2>']
    rows = _read_tsv(root / "3.Completeness" / "checkm2_quality_report.tsv")
    if not rows:
        return "".join(o) + "<p>CheckM2 was not run for this sample.</p>" + results("3.Completeness")
    used.add("checkm2")
    head = list(rows[0].keys())
    body = [[esc(f"{S}_assembly" if k == "Name" else r.get(k, "")) for k in head] for r in rows]
    o.append("<p>Genome completeness and contamination were estimated with CheckM2.</p>")
    o.append(_tbl([h.replace("_", " ") for h in head], body, "t tiny"))
    return "".join(o) + results("3.Completeness")


# ── fungi (kingdom 'fungi'): BUSCO completeness, ITS + type-material identification, AUGUSTUS ──────
def s_completeness_fungi(S, res, root, used) -> str:
    o = ['<h2>3. Estimates of genome completeness</h2>']
    bu = res.get("busco") or {}
    if not bu:
        return "".join(o) + "<p>BUSCO completeness (compleasm) was not run for this sample.</p>" + results("3.Completeness")
    used.update({"compleasm", "busco", "miniprot"})
    o.append(f"<p>Genome completeness was estimated with compleasm against the {esc(bu.get('lineage', ''))} BUSCO set "
             f"({_i(bu.get('n'))} single-copy orthologous genes). Bacterial completeness tools (CheckM2) do not apply to "
             "fungal genomes.</p>")
    o.append(_tbl(["BUSCO genes", "%", "Genes"],
                  [[esc(k), _f(bu.get(v)), _i(bu.get(v + "_n"))] for k, v in (
                      ("Complete, single copy (S)", "single"), ("Complete, duplicated (D)", "duplicated"),
                      ("Fragmented (F)", "fragmented"), ("Incomplete (I)", "incomplete"), ("Missing (M)", "missing"))
                   if bu.get(v) is not None], "t narrow"))
    o.append("<p class='m'>Complete (S + D) ≥ 95 % is a near-complete genome. More than ~10 % duplicated points to a "
             "mixed culture, a diploid or hybrid genome assembled as two haplotypes, or a genome duplication.</p>")
    sets = res.get("busco_sets") or []
    if len(sets) > 1:
        o.append("<p>Completeness on every BUSCO set run — the whole kingdom and the isolate's own phylum, on the "
                 "assembly (compleasm: miniprot + hmmsearch) and on the predicted proteins (compleasm protein):</p>")
        o.append(_tbl(["Lineage", "Input", "Complete %", "Single %", "Duplicated %", "Fragmented %", "Missing %", "Genes"],
                      [[esc(b.get("lineage", "")), "proteins (AUGUSTUS)" if b.get("mode") == "proteins" else "assembly",
                        _f(b.get("complete")), _f(b.get("single")), _f(b.get("duplicated")), _f(b.get("fragmented")),
                        _f(b.get("missing")), _i(b.get("n"))] for b in sets], "t"))
        o.append("<p class='cap'>Table 3.2 BUSCO completeness by set (3.Completeness/busco_all_sets.tsv). odb12 is the "
                 "current BUSCO release of these sets (odb10 is the previous one).</p>")
    w = genome_warning(res)
    if w:
        o.append(f'<div class="warn"><b>Note.</b> {w}</div>')
    return "".join(o) + results("3.Completeness")


def genome_warning(res) -> str:
    """Duplicated BUSCO genes and / or much of the assembly absent from the type genome: say what it means."""
    bu = res.get("busco") or {}
    ts = ((res.get("typestrain") or {}).get("type_strains") or [{}])[0]
    dup = bu.get("duplicated")
    afq, afr = ts.get("skani_af_query") or ts.get("anib_cov_q"), ts.get("skani_af_ref")
    asm = sum(int(c.get("length") or 0) for c in res.get("contigs") or []) or None
    bits = []
    try:
        if dup is not None and float(dup) > 10:
            bits.append(f"{float(dup):.1f} % of the BUSCO genes are present twice")
        if afq is not None and float(afq) < 80 and (afr is None or float(afr) >= 85):
            extra = f" (about {asm * (1 - float(afq) / 100) / 1e6:.1f} Mb)" if asm else ""
            bits.append(f"only {float(afq):.0f} % of the assembly aligns to the type genome "
                        f"{esc(ts.get('organism', ''))} {esc(str(ts.get('strain') or ''))}"
                        + (f" while {float(afr):.0f} % of that genome is covered" if afr is not None else "")
                        + f" — the assembly holds extra sequence{extra}")
    except (TypeError, ValueError):
        return ""
    if not bits:
        return ""
    t = "; ".join(bits)
    return (t[:1].upper() + t[1:] + ". This is typical of a heterozygous diploid or hybrid strain whose two "
            "copies of the genome were assembled separately (common in yeasts), or of two closely related strains in "
            "the culture; bacterial contamination would show as contigs of another G+C content (Figure 2.2). The "
            "species identification is not affected, but the genome size, gene count and completeness should be read "
            "with this in mind; long reads (Nanopore / PacBio) resolve it.")


def s_taxonomy_fungi(S, res, sd, root, used) -> str:
    o = ['<h2>4. Genome-based taxonomy</h2>', "<h3>Table 4.1 Genome-based identification of strain</h3>"]
    ts = res.get("typestrain") or {}
    idn = res.get("identification") or {}
    v = ts.get("verdict") or {}
    if v.get("species") and v.get("level") in ("known", "borderline"):
        concl, sp = CONCLUSION.get(v.get("level"), ""), v.get("species")
        rem = v.get("text", "")
        used.add("skani")
    else:
        concl = {"species": "belongs to known species (ITS)", "species (ambiguous)": "genus identified (ITS)",
                 "genus": "genus identified (ITS)"}.get(idn.get("its_level", ""), idn.get("call", "") or "undetermined")
        sp = idn.get("species", "")
        rem = (f"ITS {_f(idn.get('its_identity'))} % identity over {_f(idn.get('its_coverage'), 0)} % to "
               f"{idn.get('accession', '')}" if idn.get("its_identity") is not None else "")
        if v.get("text"):
            rem += ("; " if rem else "") + v["text"]
    o.append(_tbl(["Strain", "Conclusion", "Identification result", "Remark"],
                  [[esc(f"{S}_assembly"), esc(concl), _sp_syn(sp, S), esc(rem)]]))
    # ITS
    rr, its = res.get("rrna") or {}, res.get("its") or {}
    o.append("<h3>ITS (internal transcribed spacer)</h3>")
    used.update({"barrnap", "schoch2012", "vu2019"})
    o.append(f"<p>rDNA genes were located in the assembly with barrnap (fungal models): {_i(rr.get('n18S', 0))} × 18S, "
             f"{_i(rr.get('n28S', 0))} × 28S and {_i(rr.get('n5S', 0))} × 5S; {_i(rr.get('its_copies', 0))} distinct ITS "
             "sequence(s) (ITS1–5.8S–ITS2) were cut between 18S and 28S and searched with BLAST against "
             f"{esc(its.get('db', 'NCBI ITS RefSeq'))}. ITS is the fungal DNA barcode; ≥ 98.41 % identity is compatible with "
             "the same species (Vu et al. 2019), but close species of many genera share their ITS — the genome comparison "
             "with type material decides.</p>")
    if its.get("copies"):
        used.update({"blast", "its_refseq"})
        c = its["copies"][0]
        rows = [[esc(h.get("accession", "")), ital(h.get("species", "")) + (f" {esc(h['strain'])}" if h.get("strain") else "")
                 + (" [T]" if h.get("type_material") else ""), _f(h.get("pident")), _f(h.get("query_coverage"), 0)]
                for h in (c.get("hits") or [])[:10]]
        o.append(_tbl(["Accession", "Organism", "Identity %", "Coverage %"], rows, "t tiny"))
        o.append(f"<p class='cap'>Table 4.2 Closest ITS sequences ({esc(c.get('id', ''))}, {_i(c.get('length'))} bp); "
                 "[T] = type material.</p>")
    elif not rr.get("its_copies"):
        o.append("<p>No complete ITS region was found in the assembly (the rDNA array is often collapsed or broken in "
                 "an assembly); the identification rests on the genome comparison.</p>")
    o.append(results("4.Taxonomy/ITS"))
    lsu = res.get("lsu") or {}
    if lsu.get("copies"):
        used.update({"blast", "kurtzman1998"})
        o.append("<h3>D1/D2 domains of the 28S (LSU) rDNA</h3>")
        o.append(f"<p>The 5' end of the 28S gene (D1/D2 domains, ~600 bp, the region of primers NL1 / NL4) was cut "
                 f"from the assembly and searched with BLAST against {esc(lsu.get('db', ''))}. D1/D2 is the second "
                 "barcode of yeasts: strains of one species differ by ≤ 1 % (≥ 99 % identity; Kurtzman & Robnett 1998).</p>")
        c = lsu["copies"][0]
        rows = [[esc(h.get("accession", "")), ital(h.get("species", "")) + (f" {esc(h['strain'])}" if h.get("strain") else "")
                 + (" [T]" if h.get("type_material") else ""), _f(h.get("pident")), _f(h.get("query_coverage"), 0)]
                for h in (c.get("hits") or [])[:10]]
        o.append(_tbl(["Accession", "Organism", "Identity %", "Coverage %"], rows, "t tiny"))
        o.append(f"<p class='cap'>Table 4.3 Closest D1/D2 sequences ({esc(c.get('id', ''))}, {_i(c.get('length'))} bp); "
                 "[T] = type material.</p>")
        o.append(_lsu_verdict(lsu))
        o.append(results("4.Taxonomy/D1D2"))
    elif rr.get("n28S"):
        o.append("<p>A 28S gene was found but its D1/D2 end was not assembled in full (< 300 bp).</p>")
    # genome tree with type material
    o.append("<h3>Phylogenetic tree</h3>")
    from wgs_report import svg_tree
    if ts.get("genome_tree"):
        used.update({"skani", "fastme"})
        sv = svg_tree(ts["genome_tree"], S, w=640)
        save_png(sv, root / "4.Taxonomy" / "Phylogeny" / "genome_tree.png")
        o.append(_fig(sv, f"Genome tree of the isolate and its closest type-material genomes — "
                          f"{esc(ts.get('genome_tree_method', ''))}."))
    else:
        o.append("<p>A genome tree was not built for this sample (no type-material genome of the genus could be "
                 "compared).</p>")
    o.append(results("4.Taxonomy/Phylogeny"))
    bk = res.get("bacterial_kmers_pct")
    if bk is not None:
        used.update({"sourmash", "gtdb"})
        o.append("<h3>Bacterial contamination check</h3>")
        o.append(f"<p>{_f(bk)} % of the assembly's k-mers matched bacterial genomes (sourmash against GTDB) — "
                 + ("<b>bacterial contamination is likely</b>." if bk >= 1 else "no bacterial contamination detected.")
                 + "</p>")
    return "".join(o)


def _lsu_verdict(lsu: dict) -> str:
    """One sentence on the D1/D2 result (v2.67.1): same species at ≥ 99 % identity over ≥ 80 % of the query."""
    t = lsu.get("top") or {}
    if not t.get("species"):
        return ""
    pid, cov = float(t.get("pident") or 0), float(t.get("query_coverage") or 0)
    tm = " (type material)" if t.get("type_material") else ""
    who = f"{ital(t['species'])}{(' ' + esc(t['strain'])) if t.get('strain') else ''}{tm}"
    if pid >= 99 and cov >= 80:
        return (f"<p>The D1/D2 is {pid:.2f} % identical to {who} ({esc(t.get('accession', ''))}): the same species "
                "by the ≤ 1 % rule.</p>")
    return (f"<p>No D1/D2 sequence in the database is within 1 % of this isolate (closest: {who}, {pid:.2f} %); the "
            "D1/D2 does not name the species, and the identification rests on the ITS and the genome comparison.</p>")


def s_annotation_fungi(S, res, sd, root, used) -> str:
    o = ['<h2>6. Gene prediction</h2>']
    gn = res.get("genes") or {}
    if not gn:
        return "".join(o) + "<p>Gene prediction (AUGUSTUS) was not run for this sample.</p>" + results("6.Annotation")
    used.add("augustus")
    o.append(f"<p>Protein-coding genes of {esc(S)} were predicted ab initio with AUGUSTUS using the "
             f"<i>{esc(gn.get('model', ''))}</i> gene model ({esc(gn.get('model_reason', ''))}); no RNA-seq evidence was "
             "used, so gene structures (exon–intron boundaries) are predictions.</p>")
    o.append(_tbl(["Feature", "Value"], [
        ["Genes", _i(gn.get("genes"))], ["Proteins", _i(gn.get("proteins"))],
        ["Mean protein length (aa)", _f(gn.get("mean_protein_length"), 0)],
        ["Exons per gene", _f(gn.get("exons_per_gene"))], ["Coding bases", _i(gn.get("coding_bp"))]], "t narrow"))
    if gn.get("warning"):                         # v2.67.1: wrong model / failed parts
        o.append(f'<div class="warn"><b>Note.</b> {esc(gn["warning"])}</div>')
    faa = Path((gn.get("files") or {}).get("faa", "")) if (gn.get("files") or {}).get("faa") else sd / "genes" / f"{S}.faa"
    if not faa.exists():
        faa = next(iter(sorted((sd / "genes").glob("*.faa"))), Path("/nonexistent")) if (sd / "genes").is_dir() else faa
    if faa.exists():
        sv = svg_protein_hist(_faa_lengths(faa))
        if sv:
            save_png(sv, root / "6.Annotation" / "protein_size_distribution.png")
            o.append(_fig(sv, "Predicted protein lengths."))
    return "".join(o) + results("6.Annotation")


def s_amr_fungi(S, res, root, used) -> str:
    return ('<h2>7. Antimicrobial Resistance Genes</h2><p>AMRFinderPlus, CARD, VFDB and the plasmid tools describe '
            "bacterial genes and are not run for fungal isolates. Antifungal resistance is usually conferred by point "
            "mutations in target genes (e.g. <i>ERG11</i>, <i>FKS1</i>, <i>cyp51A</i>) and is assessed against a "
            "species-specific reference, not by gene presence.</p>")


CONCLUSION = {"known": "belongs to known species", "borderline": "borderline (95–96 % ANI)",
              "novel": "potential new species"}


def s_taxonomy(S, res, sd, root, used, tygs) -> str:
    o = ['<h2>4. Genome-based taxonomy</h2>', "<h3>Table 4.1 Genome-based identification of strain</h3>"]
    ts = res.get("typestrain") or {}
    idn = res.get("identification") or {}
    if tygs and tygs.get("identification"):
        used.update({"tygs", "gbdp"})
        o.append(_tbl(["Strain", "Conclusion", "Identification result", "Remark"],
                      [[esc(r.get("strain", "")), esc(r.get("conclusion", "")), ital(r.get("species", "")),
                        esc(r.get("remark", ""))] for r in tygs["identification"]]))
        if tygs.get("dddh"):
            o.append("<p>The following table contains the pairwise dDDH values between the genome and the selected "
                     "type-strain genomes, with their confidence intervals (C.I.) for the three GBDP formulas:</p>")
            o.append(_tbl(["Query", "Subject", "d0", "C.I. d0", "d4", "C.I. d4", "d6", "C.I. d6", "Diff. G+C %"],
                          [[esc(r.get(k, "")) for k in ("query", "subject", "d0", "ci_d0", "d4", "ci_d4", "d6",
                                                        "ci_d6", "gc_diff")] for r in tygs["dddh"]], "t tiny"))
            o.append("<p class='cap'>Table 4.2 Pairwise comparisons of the genome with type-strain genomes "
                     "(dDDH, TYGS Table 3). Files: 4.Taxonomy/TYGS/dddh.tsv.</p>")
            o.append("<ul class='m'><li>formula d0 (GGDC formula 1): length of all HSPs divided by total genome length</li>"
                     "<li>formula d4 (GGDC formula 2): sum of all identities found in HSPs divided by overall HSP length</li>"
                     "<li>formula d6 (GGDC formula 3): sum of all identities found in HSPs divided by total genome length</li>"
                     "</ul><p class='m'>Note: formula d4 is independent of genome length and is thus robust against the "
                     "use of incomplete draft genomes. Values from the Type (Strain) Genome Server (TYGS, DSMZ).</p>")
        o.append(results("4.Taxonomy/TYGS"))
    else:
        v = ts.get("verdict") or {}
        concl = CONCLUSION.get(v.get("level"), idn.get("call", "") or "undetermined")
        sp = v.get("species") or idn.get("species", "")
        meth = str(idn.get("method", "") or "")
        rem = (f"ANI {_f(idn.get('ani'))} % ({meth or 'ANI'}) to {idn.get('reference', '')} "
               f"({idn.get('accession', '')})" if idn.get("ani") else meth)
        jsp = any(t.get(k) is not None for t in (ts.get("type_strains") or []) for k in ("anib", "anim", "tetra"))
        if "skani" in meth.lower() or (ts.get("type_strains") and not jsp):
            used.add("skani")
        if "sourmash" in meth.lower():
            used.update({"sourmash", "gtdb"})
        if jsp:
            used.add("jspecies")
        if not sp and res.get("sourmash_note"):
            rem = (rem + " — " if rem else "") + "GTDB (sourmash) gave no result: " + res["sourmash_note"]
        o.append(_tbl(["Strain", "Conclusion", "Identification result", "Remark"],
                      [[esc(f"{S}_assembly"), esc(concl), ital(sp), esc(rem)]]))
        gh = res.get("genus_hint") or {}
        if gh:
            o.append(f"<p class='m'>The GTDB comparison and a full-length 16S gene gave no genus for this assembly; "
                     f"the type strains of <i>{esc(gh.get('genus', ''))}</i> were chosen from the "
                     f"{esc(gh.get('source', ''))}.</p>")
        basis = ("average nucleotide identity (ANIb, ANIm, TETRA as in JSpecies) against type-strain genomes "
                 "(NCBI assembly from type material)" if jsp else
                 f"{meth}" if meth else "average nucleotide identity")
        o.append(f"<p class='m'>Identification by {esc(basis)}; ANI ≥ 95–96 % = same species. "
                 "dDDH (TYGS) not imported for this sample — upload the assembly to TYGS and import the result to "
                 "add the dDDH comparison and the TYGS trees.</p>")
    # trees
    o.append("<h3>Phylogenetic tree</h3>")
    trees = (tygs or {}).get("trees") or {}
    from wgs_report import svg_tree
    shown = False
    for key, lab in (("16S", "16S rRNA gene tree"), ("genome", "Genome tree")):
        nwk = trees.get(key)
        if nwk:
            sv = svg_tree(nwk, S, w=640)
            save_png(sv, root / "4.Taxonomy" / "TYGS" / f"{key}_tree.png")
            o.append(_fig(sv, f"{lab} from TYGS (FastME from GBDP distances)."))
            shown = True
    if not shown:
        for key, mkey, lab in (("rrna_tree", "rrna_tree_method", "16S rRNA gene tree"),
                               ("genome_tree", "genome_tree_method", "Genome tree")):
            if ts.get(key):
                used.update({"fastme"} if key == "genome_tree" else {"mafft", "iqtree"})
                sv = svg_tree(ts[key], S, w=640)
                save_png(sv, root / "4.Taxonomy" / "Phylogeny" / f"{key.replace('rrna', '16S')}.png")
                o.append(_fig(sv, f"{lab} of the isolate and its closest type strains — {esc(ts.get(mkey, ''))}."))
                shown = True
    if not shown:
        o.append("<p>Phylogenetic trees were not built for this sample.</p>")
    o.append(results("4.Taxonomy/TYGS" if trees else "4.Taxonomy/Phylogeny"))
    # read-based
    o.append("<h3>Read-based Taxonomy Classification</h3>")
    rt = sd / "readtax"
    if (rt / "read_taxonomy.tsv").exists():
        import readtax
        info = readtax.load_info(rt)
        used.update(info.get("tools_ref", []))
        sv = readtax.svg_heatmap(rt / "read_taxonomy.tsv")
        save_png(sv, root / "4.Taxonomy" / "Read-based Taxonomy" / "heatmap_read_taxonomy.png")
        o.append(f"<p>{esc(readtax.method_sentence(info))}</p>" + _fig(sv))
    else:
        o.append("<p>Read-based taxonomy was not run for this sample.</p>")
    o.append(results("4.Taxonomy/Read-based Taxonomy"))
    # contig-based
    o.append("<h3>Contig-based Community Profiling</h3>")
    hits = res.get("sourmash") or []
    if hits:
        used.update({"sourmash", "gtdb"})
        ranks = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
        agg = {r: {} for r in ranks}
        for h in hits:
            parts = (h.get("gtdb_lineage") or "").split(";")
            for r, p in zip(ranks, parts):
                name = p.split("__", 1)[-1] or "unclassified"
                agg[r][name] = agg[r].get(name, 0) + float(h.get("f_query") or 0)
        rows = []
        for r in ranks:
            top = sorted(agg[r].items(), key=lambda kv: -kv[1])[:5]
            rows.append([r] + [f"{ital(n) if r in ('genus', 'species') else esc(n)} ({v:.1f} %)" for n, v in top]
                        + ["NA"] * (5 - len(top)))
        o.append("<p>Composition of the assembly by sourmash gather against GTDB representative genomes: share of "
                 "the assembly's k-mers explained by each genome, summed per rank.</p>")
        o.append(_tbl(["Level", "Top1", "Top2", "Top3", "Top4", "Top5"], rows, "t tiny"))
        sp = sorted(agg["species"].items(), key=lambda kv: -kv[1])[:10]
        sv = svg_hbars([n for n, _ in sp], [round(v, 1) for _, v in sp], f"Rank: Species ({len(agg['species'])})",
                       "% of assembly k-mers")
        save_png(sv, root / "4.Taxonomy" / "Contig-based Taxonomy" / "species_composition.png")
        o.append(_fig(sv))
    elif (res.get("contig_tax") or {}).get("status") == "ok":       # v2.72: Centrifuger on assembly fragments
        ct = res["contig_tax"]
        used.add("centrifuger")
        n, cl = ct.get("fragments") or 0, ct.get("classified") or 0
        o.append(f"<p>Composition of the assembly by Centrifuger ({esc(ct.get('db', ''))}): the contigs were cut into "
                 f"{_i(ct.get('frag_len'))}-bp pieces ({_i(n)} pieces, {_i(cl)} classified"
                 f"{f' = {100 * cl / n:.1f} %' if n else ''}) and each piece was classified like a read; the share "
                 "of pieces under each taxon is its share of the assembly length.</p>")
        rows = []
        for r in ("superkingdom", "phylum", "class", "order", "family", "genus", "species"):
            top = (ct.get("ranks") or {}).get(r, [])[:5]
            rows.append([r] + [f"{ital(nm) if r in ('genus', 'species') else esc(nm)} ({v:.1f} %)" for nm, v in top]
                        + ["NA"] * (5 - len(top)))
        o.append(_tbl(["Level", "Top1", "Top2", "Top3", "Top4", "Top5"], rows, "t tiny"))
        sp = (ct.get("ranks") or {}).get("species", [])[:10]
        sv = svg_hbars([nm for nm, _ in sp], [v for _, v in sp],
                       f"Rank: Species ({len((ct.get('ranks') or {}).get('species', []))})", "% of assembly pieces")
        save_png(sv, root / "4.Taxonomy" / "Contig-based Taxonomy" / "species_composition.png")
        o.append(_fig(sv))
    else:
        why = res.get("sourmash_note") or ""
        o.append("<p>Assembly composition was not computed for this sample"
                 + (f": {esc(why)}" if why else " (sourmash / GTDB)") + ".</p>")
    o.append(results("4.Taxonomy/Contig-based Taxonomy"))
    # MLST
    o.append("<h3>MLST</h3>")
    ml = res.get("mlst") or {}
    if ml.get("scheme") and ml.get("scheme") != "-":
        used.add("mlst")
        o.append(_tbl(["Scheme", "Sequence type (ST)", "Alleles"],
                      [[esc(ml.get("scheme", "")), esc(str(ml.get("st", ""))), esc(ml.get("alleles", ""))]]))
        o.append("<p class='m'>mlst against PubMLST schemes; ST '-' = new or incomplete allele combination.</p>")
        mt = res.get("mlst_tree") or {}
        if mt.get("status") == "ok":
            used.update({"mafft", "iqtree"})
            sv = svg_tree(mt["newick"], S + " ", w=640, highlight=set(mt.get("isolates") or []), plain=True)
            save_png(sv, root / "4.Taxonomy" / "MLST" / "mlst_tree.png")
            o.append(_fig(sv, f"MLST tree of the seven housekeeping genes with the closest sequence types of the "
                              f"PubMLST profile table — {esc(mt.get('method', ''))}.{_with_others(S, mt)}"))
    else:
        o.append("<p>No MLST scheme matched this genome.</p>")
    # core-gene phylogeny (autoMLST-style, 15-20 genomes): the genome-wide multi-locus tree, shown with
    # MLST (and in place of it when no PubMLST scheme covers the species)
    ct = res.get("core_tree") or {}
    if ct.get("status") == "ok":
        used.update({"automlst", "busco", "prodigal", "hmmer", "mafft", "iqtree"})
        sv = svg_tree(ct["newick"], S + " ", w=640, highlight=set(ct.get("isolates") or []))
        save_png(sv, root / "4.Taxonomy" / "Phylogeny" / "Core-gene tree" / "core_gene_tree.png")
        o.append("<h3>Core-gene phylogeny (autoMLST-style)</h3>")
        o.append(_fig(sv, f"Core-gene (multi-locus species) tree after autoMLST from {esc(str(ct.get('n_genomes', '')))} "
                          f"genomes — the isolate, its closest type strains, the GTDB species representatives and other "
                          f"strains of the species — {esc(ct.get('method', ''))}.{_with_others(S, ct)}"))
        o.append(results("4.Taxonomy/Phylogeny/Core-gene tree"))
    return "".join(o) + results("4.Taxonomy/MLST")


def _with_others(S: str, tr: dict) -> str:
    """v2.68: a tree built with other samples of the run (tree scope 'together') names them."""
    oth = [x for x in (tr.get("isolates") or []) if not str(x).startswith(S + " ")]
    return (" Other isolates of this run in the same tree: " + esc(", ".join(oth)) + ".") if oth else ""


def s_ani(S, res, root, used) -> str:
    o = ['<h2>5. ANI analysis</h2>']
    ts = (res.get("typestrain") or {}).get("type_strains") or []
    if not ts:
        return "".join(o) + "<p>The type-strain ANI comparison was not run for this sample.</p>" + results("5.ANI")
    cols = [("anib", "ANIb [%]", 2), ("anib_cov_q", "Aligned [%]", 1), ("anim", "ANIm [%]", 2),
            ("tetra", "TETRA", 4), ("skani_ani", "skani ANI [%]", 2)]
    cols = [c for c in cols if any(t.get(c[0]) is not None for t in ts)]      # only what was computed
    have = {c[0] for c in cols}
    if have & {"anib", "anim", "tetra"}:
        used.add("jspecies")
    if "skani_ani" in have:
        used.add("skani")
    rows = [[f"{ital(t.get('organism', ''))} {esc(str(t.get('strain') or ''))} [T]", esc(t.get("accession", ""))]
            + [_f(t.get(k), nd) for k, _, nd in cols] for t in ts]
    o.append(_tbl(["Genome", "Accession"] + [lab for _, lab, _ in cols], rows))
    notes = []
    if "anib" in have:
        notes.append("ANIb: mean identity of 1020-nt fragments (BLAST+), both directions; aligned = share of the "
                     "isolate genome in accepted fragments")
    if "anim" in have:
        notes.append("ANIm: nucmer")
    if "tetra" in have:
        notes.append("TETRA: tetranucleotide signature correlation (species ≥ 0.999)")
    if "skani_ani" in have:
        notes.append("skani: sparse-chaining ANI")
    o.append("<p class='m'>" + esc(". ".join(notes)) + ". Species threshold: ANI ≥ 95–96 %.</p>")
    key = next((k for k in ("anib", "skani_ani", "anim") if k in have), None)
    if key:
        lab = {"anib": "ANIb", "skani_ani": "skani ANI", "anim": "ANIm"}[key]
        sv = svg_ani_bars([(f"{t.get('organism', '')} {t.get('strain') or ''}".strip(), t.get(key)) for t in ts], lab)
        save_png(sv, root / "5.ANI" / "ani_type_strains.png")
        o.append(_fig(sv, f"Figure 5.1 {esc(lab)} of {esc(S)} to each type-material genome compared; dashed lines: the "
                          "species boundary (95–96 %)."))
    if len(ts) < 3:
        o.append(f"<p class='m'>Only {len(ts)} type-material genome{'s' if len(ts) != 1 else ''} of the genus could be "
                 "compared: NCBI holds few type-material assemblies for it. The identification rests on this "
                 "comparison and the marker gene (16S / ITS).</p>")
    return "".join(o) + results("5.ANI")


def svg_ani_bars(rows, lab="ANI", w=640) -> str:
    """Horizontal bars, one per genome, with the species boundary at 95 and 96 %."""
    rows = [(n, float(v)) for n, v in rows if v not in (None, "")]
    if not rows:
        return ""
    lo = min(90.0, math.floor(min(v for _, v in rows) / 5) * 5)
    pl, pr, pt, pb, bh = 230, 40, 24, 34, 18
    W, H = w - pl - pr, bh * len(rows) + 8
    h = pt + H + pb
    o = _svg_open(w, h, f"{lab} to type-material genomes")
    span = 100 - lo
    X = lambda v: pl + W * (min(100.0, max(lo, v)) - lo) / span
    _axes(o, pl, pt, W, H, [((v - lo) / span, f"{v:g}") for v in range(int(lo), 101, 5 if span > 20 else 2)], [],
          f"{lab} (%)", "", w, h)
    for i, (n, v) in enumerate(rows):
        y = pt + 4 + i * bh
        col = ACC if v >= 95 else "#c0c4cc"
        o.append(f'<rect x="{pl}" y="{y}" width="{X(v) - pl:.1f}" height="{bh - 5}" fill="{col}"/>'
                 f'<text x="{pl - 6}" y="{y + bh - 8}" text-anchor="end" font-style="italic" fill="{INK}">'
                 f'{esc(n[:42])}</text><text x="{X(v) + 4:.1f}" y="{y + bh - 8}" fill="{INK}">{v:.2f}</text>')
    for t in (95, 96):
        if t > lo:
            o.append(f'<line x1="{X(t):.1f}" y1="{pt}" x2="{X(t):.1f}" y2="{pt + H}" stroke="#d62728" '
                     f'stroke-dasharray="4 3"/>')
    o.append("</svg>")
    return "".join(o)


def s_annotation(S, res, sd, root, used) -> str:
    o = ['<h2>6. Genome annotation</h2>']
    ann = res.get("bakta") or {}
    atool = ann.get("tool") or res.get("annotation_tool") or "Bakta"
    adir = ann.get("dir") or ("prokka" if atool == "Prokka" else "bakta")
    bj = sd / adir / f"{S}.json"
    summ = ann.get("summary") or {}
    if not summ and not bj.exists():
        return ("".join(o) + "<p>Genome annotation was not run for this sample.</p>" + _cog(S, res, root, used)
                + _cgview(S, res, sd, used) + results("6.Annotation"))
    used.add("prokka" if atool == "Prokka" else "bakta")
    ver, dbv, tt = "", "", ""
    try:
        d = json.loads(bj.read_text())
        ver = (d.get("version") or {}).get("bakta", "")
        db = (d.get("version") or {}).get("db") or {}
        dbv = f"database v{db.get('version', '')} ({db.get('type', '')})" if db else ""
        tt = str((d.get("genome") or {}).get("translation_table", "") or "")
    except Exception:
        pass
    if not tt:
        rows = _read_tsv(root / "3.Completeness" / "checkm2_quality_report.tsv")
        tt = rows[0].get("Translation_Table_Used", "") if rows else ""
    if atool == "Prokka" and not ver:
        ver = str((res.get("tool_versions") or {}).get("prokka", "") or "")
    o.append(f"<p>{esc(S)} genome was annotated using {esc(atool)}{(' v' + esc(ver)) if ver else ''}"
             f"{(', ' + esc(dbv)) if dbv else ''}. This genome is in the superkingdom Bacteria"
             f"{(' and was annotated using genetic code ' + esc(tt)) if tt else ''}.</p>")
    feats = [(k, summ.get(key)) for k, key in (("CDS", "CDSs"), ("rRNA", "rRNAs"), ("tRNA", "tRNAs"),
                                               ("tmRNA", "tmRNAs"), ("ncRNA", "ncRNAs"))]
    feats = [(k, int(float(v))) for k, v in feats if v not in (None, "")]
    sv1 = svg_bars([k for k, _ in feats], [v for _, v in feats], "Feature count", "Count (log10)", logy=True)
    sv2 = svg_protein_hist(_faa_lengths(sd / adir / f"{S}.faa"))
    for sv, n in ((sv1, "feature_count.png"), (sv2, "protein_size_distribution.png")):
        save_png(sv, root / "6.Annotation" / n)
    o.append(f'<div class="fig2">{sv1}{sv2}</div>')
    keep = ["CDSs", "hypotheticals", "pseudogenes", "rRNAs", "tRNAs", "tmRNAs", "ncRNAs", "CRISPR arrays", "oriCs"]
    o.append(_tbl(["Feature", "Count"], [[esc(k), esc(str(summ[k]))] for k in keep if k in summ], "t narrow"))
    o.append(_cog(S, res, root, used))
    o.append(_cgview(S, res, sd, used))
    return "".join(o) + results("6.Annotation")


COG_GROUPS = ("INFORMATION STORAGE AND PROCESSING", "CELLULAR PROCESSES AND SIGNALING", "METABOLISM",
              "POORLY CHARACTERIZED")


def _cog_col(x: dict) -> str:
    """The genome map's colour for a COG letter (same legend in the map and the bar chart)."""
    try:
        from wgs_extras import COG_COLORS
        return COG_COLORS.get(x.get("letter", ""), "") or x.get("color") or "#888"
    except Exception:
        return x.get("color") or "#888"


def svg_cog(rows: list[dict], w: int = 640) -> str:
    """Horizontal bars, one per COG category, in the COG colours."""
    if not rows:
        return ""
    rh, lw, pr = 15, 300, 46
    mx = max(r["count"] for r in rows) or 1
    H = len(rows) * rh + 10
    p = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {H}" width="{w}" height="{H}" '
         f'font-family="Helvetica, Arial, sans-serif">', f'<rect width="{w}" height="{H}" fill="#fff"/>']
    for i, r in enumerate(rows):
        y = 5 + i * rh
        bw = max(1.0, (w - lw - pr) * r["count"] / mx)
        lab = f'{r["letter"]}  {r["description"]}'
        lab = lab if len(lab) <= 52 else lab[:50] + "…"
        p.append(f'<text x="{lw - 6}" y="{y + 10}" font-size="9" text-anchor="end" fill="#333">{esc(lab)}</text>'
                 f'<rect x="{lw}" y="{y + 2}" width="{bw:.1f}" height="{rh - 4}" rx="2" fill="{esc(_cog_col(r))}"/>'
                 f'<text x="{lw + bw + 4:.1f}" y="{y + 10}" font-size="9" fill="#333">{r["count"]:,}</text>')
    p.append("</svg>")
    return "".join(p)


def _cog(S, res, root, used) -> str:
    c = res.get("cog") or {}
    if c.get("status") != "ok":
        return ""
    rows = [x for x in c.get("counts") or [] if x.get("count")]
    if not rows:
        return ""
    used.update({"cogclassifier", "cog", "cdd"})
    g = {k: i for i, k in enumerate(COG_GROUPS)}
    rows.sort(key=lambda x: (g.get((x.get("group") or "").upper(), 9), x.get("letter", "")))
    tot = c.get("n_classified") or sum(x["count"] for x in rows)
    nprot = c.get("n_proteins") or 0
    sv = svg_cog(rows)
    save_png(sv, root / "6.Annotation" / "COG" / "cog_categories.png")
    src = "the Bakta proteins" if c.get("source") == "Bakta proteins" else "proteins predicted with Prodigal"
    used.add("prodigal") if c.get("source") != "Bakta proteins" else None
    tb, last = [], None
    for x in rows:
        gr = (x.get("group") or "").capitalize()
        tb.append([esc(gr) if gr != last else "", esc(x.get("letter", "")), esc(x.get("description", "")),
                   f"{x['count']:,}", ("< 0.1" if 100 * x['count'] / tot < 0.05 else f"{100 * x['count'] / tot:.1f}") if tot else ""])
        last = gr
    return ("<h3>Functional categories (COG)</h3>"
            f"<p>{esc(S)} proteins were classified into COG functional categories with COGclassifier: "
            f"{src} were searched with RPS-BLAST against the COG profiles of the NCBI Conserved Domain "
            f"Database (e-value ≤ 0.01) and each best-hit COG was assigned to its functional category. "
            f"{tot:,} of {nprot:,} proteins ({(100 * tot / nprot if nprot else 0):.1f} %) were classified.</p>"
            + _fig(sv, "Number of genes in each COG functional category.")
            + _tbl(["Group", "COG", "Category", "Genes", "% of classified"], tb, "t tiny"))


def _cgview(S, res, sd, used) -> str:
    """Genome map(s): genes coloured by COG category, and the annotated genes (known function /
    hypothetical, named genes labelled) when that map was drawn."""
    cg = res.get("cgview") or {}
    if cg.get("status") != "ok":
        return ""
    # v2.81: the map marks one gene source (CARD by default). Name what was really drawn —
    # a run from before v2.81 carries no gene_rings and keeps the old wording.
    _lab = {"card": "CARD resistance genes", "amr": "AMRFinderPlus AMR genes",
            "vf": "virulence factors (VFDB)"}
    _rings = cg.get("gene_rings") or ["card", "amr", "vf"]
    marked = ", ".join(_lab.get(x, x) for x in _rings if x in _lab) or "marked genes"
    o = []
    for sfx, cap in (("", "Circular genome map (CGView), genes coloured by COG category. From the outside in: "
                         + marked + ", coding sequences on the "
                         "forward and reverse strand" + (" (coloured by COG category)" if cg.get("cog_categories")
                                                         else "") + ", tRNA / rRNA genes, GC content and GC skew."),
                     ("_genes", "Circular genome map (CGView), annotated genes: coding sequences of known function "
                                "(dark / light blue by strand) and hypothetical proteins (grey), named genes labelled, "
                                "rRNA genes named, with " + marked + ", GC content and GC skew.")):
        if sfx and (cg.get("genes") or {}).get("status") != "ok":
            continue
        png = sd / "cgview" / f"{S}_cgview{sfx}_small.png"
        if not png.exists():
            png = sd / "cgview" / f"{S}_cgview{sfx}.png"
        if png.exists():
            o.append(_fig(_png_svg(png, 600), cap + " Full size: 6.Annotation/Genome map/."))
    if not o:
        return ""
    used.add("cgview")
    return "<h3>Genome map</h3>" + "".join(o)


def s_amr(S, res, root, used) -> str:
    o = ['<h2>7.Antimicrobial Resistance Genes</h2>']
    am = res.get("amrfinder")
    if am is None and not (root / "7.AMR" / "amrfinderplus.tsv").exists():
        o.append("<p>AMRFinderPlus was not run for this sample.</p>")
    else:
        used.add("amrfinder")
        am = am or []
        o.append("<p>A summary of the AMR, stress-response and virulence genes found in this genome by AMRFinderPlus "
                 "(--plus) and the corresponding resistance class is provided in the table.</p>")
        if am:
            o.append(_tbl(["Gene", "Product", "Type", "Class", "Subclass", "Method", "Contig", "Position"],
                          [[esc(g.get("gene", "")), esc(g.get("name", "")), esc(g.get("type", "")),
                            esc(g.get("class", "")), esc(g.get("subclass", "")), esc(g.get("method", "")),
                            esc(g.get("contig", "")), f"{esc(str(g.get('start', '')))}–{esc(str(g.get('stop', '')))}"]
                           for g in am], "t tiny"))
        else:
            o.append("<p>No AMR genes were found.</p>")
    card = res.get("card")
    if card is not None:
        used.update({"card", "abricate"})
        o.append("<h3>CARD resistance genes</h3>")
        o.append(_tbl(["Gene", "Drug class", "Identity %", "Coverage %", "Contig", "Position"],
                      [[esc(g.get("gene", "")), esc(g.get("drug_class", "")), esc(str(g.get("identity", ""))),
                        esc(str(g.get("coverage", ""))), esc(g.get("contig", "")),
                        f"{esc(str(g.get('start', '')))}–{esc(str(g.get('end', '')))}"] for g in card], "t tiny")
                 if card else "<p>No CARD resistance gene was found (≥ 80 % identity and coverage).</p>")
        if card:
            o.append("<p class='m'>abricate against CARD. The list includes intrinsic efflux pumps and regulators "
                     "found in every strain of a species; genotype predicts but does not prove resistance.</p>")
    vf = res.get("vfdb")
    if vf is not None:
        used.add("vfdb")
        o.append("<h3>Virulence factors (VFDB)</h3>")
        o.append(_tbl(["Gene", "Product", "Coverage %", "Identity %", "Contig"],
                      [[esc(g.get("gene", "")), esc(g.get("product", "")), esc(g.get("coverage", "")),
                        esc(g.get("identity", "")), esc(g.get("contig", ""))] for g in vf], "t tiny")
                 if vf else "<p>No virulence factor genes were found.</p>")
    pf, mob = res.get("plasmidfinder"), res.get("mobsuite") or {}
    if pf is not None or mob:
        used.update(({"plasmidfinder"} if pf is not None else set()) | ({"mobsuite"} if mob else set()))
        o.append("<h3>Plasmids</h3>")
        pls = mob.get("plasmids") or []
        o.append(_tbl(["Plasmid", "Contigs", "Size (bp)", "Replicons", "Mobility"],
                      [[esc(str(p.get("id", p.get("cluster", "")))), esc(", ".join(p.get("contigs", []))
                                                                         if isinstance(p.get("contigs"), list)
                                                                         else str(p.get("contigs", ""))),
                        _i(p.get("size")), esc(str(p.get("replicons", ""))), esc(str(p.get("mobility", "")))]
                       for p in pls], "t tiny") if pls else "<p>No plasmid was reconstructed (MOB-suite).</p>")
    return "".join(o) + results("7.AMR")


def s_mapping(S, res, root, used) -> str:
    m = res.get("mapping") or {}
    asm_mode = m.get("mode") == "assembly"          # v2.70: an assembly supplied without reads
    o = ['<h2>8. ' + ("Assembly Mapped to Reference" if asm_mode else "Reads Mapped to Reference") + '</h2>']
    if not m:
        return "".join(o) + ("<p>Mapping to a reference genome was not performed for this sample (no closest "
                             "reference genome, or the step was skipped).</p>") + results("8.readsMappingToRef")
    used.update({"minimap2"} if asm_mode else {"minimap2", "samtools"})
    if m.get("chosen_by") == "user":
        o.append("<p>Reference genome chosen by the analyst.</p>")
    if asm_mode:
        o.append("<p>" + ("The assembled contigs" if m.get("reads_unavailable") else
                          "No sequencing reads were supplied for this sample: the assembled contigs")
                 + " were aligned to the reference (minimap2 asm20); coverage is the share of the reference "
                 "covered by the assembly.</p>")
    cols = [("Reference", f"{ital(m.get('reference', ''))}"), ("Accession", esc(m.get("accession", ""))),
            ("Ref Len", _i(m.get("ref_length"))), ("Mapped Reads %", _f(m.get("reads_mapped_pct"))),
            ("Avg Fold", f"{_f(m.get('mean_depth'))}X" if m.get("mean_depth") is not None else None),
            ("Reference Covered %" if asm_mode else "Base Coverage ≥1x %", _f(m.get("breadth_1x"))),
            ("≥10x %", _f(m.get("breadth_10x"))),
            ("Assembly Aligned %", _f(m.get("asm_query_aligned_pct")) if asm_mode else None),
            ("Absent regions", _i(m.get("absent_regions")) if m.get("absent_regions") is not None else None),
            ("SNVs", _i(m.get("snps")) if m.get("snps") is not None else None),
            ("INDELs", _i(m.get("indels")) if m.get("indels") is not None else None)]
    cols = [(h, v) for h, v in cols if v not in (None, "—")]
    o.append(_tbl([h for h, _ in cols], [[v for _, v in cols]], "t tiny"))
    vs = m.get("variants") or {}
    if vs:                                       # v2.72: consensus + variant table
        reads = vs.get("mode") == "reads"
        o.append("<h3>8.1 Variants and consensus sequence</h3>")
        o.append("<p>" + ("Variants were called from the reads mapped to the reference (samtools mpileup; a base or "
                          f"indel where at least {int(100 * (vs.get('min_af') or 0.8))} % of at least "
                          f"{vs.get('min_dp') or 10} reads agree). " if reads else
                          "Variants were read from the alignment of the assembled contigs to the reference. ")
                 + "The consensus sequence is the reference carrying the isolate's bases (N where the isolate gives "
                   "no information).</p>")
        eff = vs.get("effects") or {}
        fs = sum(x for k, x in eff.items() if k.startswith("frameshift"))
        cols = [("SNPs", _i(vs.get("snp"))), ("Insertions", _i(vs.get("ins"))), ("Deletions", _i(vs.get("del")))]
        if reads:
            cols.append(("Mixed sites", _i(vs.get("mixed"))))
        if vs.get("annotated"):
            cols += [("Missense", _i(eff.get("missense", 0))), ("Synonymous", _i(eff.get("synonymous", 0))),
                     ("Nonsense", _i(eff.get("nonsense (stop gained)", 0))), ("Frameshift", _i(fs)),
                     ("Intergenic", _i(eff.get("intergenic", 0)))]
        o.append(_tbl([h for h, _ in cols], [[v for _, v in cols]], "t tiny"))
        rows = []
        for v in (vs.get("top") or [])[:20]:
            rows.append([f"{esc(v.get('contig', ''))}:{v.get('position', '')}",
                         f"{esc(str(v.get('ref', ''))[:10])}&gt;{esc(str(v.get('alt', ''))[:10])}", esc(v.get("type", "")),
                         f"{ital(v.get('gene', '')) if v.get('gene') else ''} {esc(v.get('locus_tag', ''))}".strip(),
                         esc((v.get("product") or "")[:50]), esc(v.get("aa_change", "") or ""), esc(v.get("effect", ""))])
        if rows and vs.get("annotated"):
            o.append(_tbl(["Position", "Change", "Type", "Gene", "Product", "AA change", "Effect"], rows, "t tiny"))
            o.append("<p class='cap'>Table 8.1 Variants with the largest predicted effect first (all variants: "
                     "variants.xlsx / variants.tsv; VCF: variants.vcf; consensus: reference_consensus.fasta).</p>")
        elif not vs.get("annotated"):
            o.append("<p>The reference genome has no annotation file, so the variants are not placed in genes "
                     "(positions only, in variants.xlsx).</p>")
    from wgs_report import svg_coverage
    sv = svg_coverage(m)
    if sv:
        save_png(sv, root / "8.readsMappingToRef" / "coverage_plot.png")
        o.append(_fig(sv, (f"Share of each {_i(m.get('bin_size'))}-bp reference window covered by the assembly "
                           "(minimap2 asm20).") if asm_mode else
                      f"Read depth along the reference (minimap2 {esc(m.get('preset') or 'map-ont')}, "
                      f"{_i(m.get('bin_size'))}-bp windows)."))
    return "".join(o) + results("8.readsMappingToRef")


CSS = """
@page { size: A4; margin: 22mm 20mm 18mm 20mm;
  @top-right { content: "Page | " counter(page); font-size: 9pt; color: #555; font-family: Carlito, Calibri, "DejaVu Sans", sans-serif; } }
body { font-family: Carlito, Calibri, "DejaVu Sans", sans-serif; font-size: 11pt; line-height: 1.45; color: #111; }
h1 { font-size: 20pt; text-align: center; font-weight: normal; margin: 0 0 8mm; }
.sample { font-size: 12pt; font-weight: bold; margin-bottom: 5mm; }
h2 { font-size: 12.5pt; margin: 0 0 3mm; page-break-before: always; } h2.first { page-break-before: avoid; }
h3 { font-size: 11.5pt; margin: 4mm 0 2mm; }
p { margin: 0 0 3mm; text-align: justify; } p.m { font-size: 9.5pt; color: #333; }
p.res { font-weight: bold; font-size: 12pt; margin-top: 4mm; page-break-before: avoid; }
.band { background: #3cc8c8; color: #fff; font-size: 8pt; padding: 2.5mm 3mm; margin-top: 3mm; }
.fig { text-align: center; margin: 2mm 0; } .fig2 { display: flex; gap: 3mm; justify-content: center; }
p.cap { text-align: center; font-size: 9pt; color: #444; }
table.t { border-collapse: collapse; width: 100%; font-size: 9.5pt; margin: 2mm 0; }
table.t th, table.t td { border: 1px solid #c8c8c8; padding: 1.5mm 2mm; text-align: left; vertical-align: top; }
table.t th { background: #f2f2f2; } table.tiny { font-size: 7.6pt; } table.narrow { width: auto; min-width: 90mm; }
.warn { border: 1px solid #e0b252; background: #fff8e6; padding: 2.5mm 3mm; margin: 3mm 0; font-size: 10pt; }
.fig2 svg { margin: 0 1mm; }
"""


def s_methods(S, res, result_dir, root) -> str:
    """Software, versions, settings and databases of every step (also Methods_software_versions_settings.tsv)."""
    try:
        rows = WP.write_methods(result_dir, res, Path(root) / "Methods_software_versions_settings.tsv")
    except Exception:
        return ""
    if not rows:
        return ""
    sw = [r for r in rows if r[0] == "Software"]
    db = [r for r in rows if r[0] == "Database"]
    st = [r for r in rows if r[0] in ("Setting", "Run")]
    o = ['<h2>Methods: software, versions, settings and databases</h2>',
         "<p>Every program and database the analysis used, with its version and the settings of the run "
         "(Methods_software_versions_settings.tsv).</p>"]
    if sw:
        o.append(_tbl(["Software", "Version"], [[esc(a), esc(b)] for _, a, b in sw], "t tiny"))
    if db:
        o.append(_tbl(["Database", "Version / file"], [[esc(a), esc(b)] for _, a, b in db], "t tiny"))
    if st:
        o.append(_tbl(["Setting", "Value"], [[esc(a), esc(b)] for _, a, b in st], "t tiny"))
    return "".join(o)


def build_html(result_dir: Path, sample: str, root: Path, tygs: dict | None = None) -> str:
    _ROOT[0] = root
    sd = Path(result_dir) / "samples" / sample
    try:
        res = json.loads((sd / "result.json").read_text())
    except Exception:
        res = {}
    try:
        rp = json.loads((Path(result_dir) / "run_params.json").read_text())
    except Exception:
        rp = {}
    used: set = set()
    if res.get("kingdom") == "fungi":
        body = ['<h1>Whole genome sequencing report</h1>', f'<div class="sample">Sample: {esc(sample)} (fungal isolate)</div>',
                s_qc(sample, res, rp, root, used), s_assembly(sample, res, root, used),
                s_completeness_fungi(sample, res, root, used), s_taxonomy_fungi(sample, res, sd, root, used),
                s_ani(sample, res, root, used), s_annotation_fungi(sample, res, sd, root, used),
                s_amr_fungi(sample, res, root, used), s_mapping(sample, res, root, used)]
    else:
        body = ['<h1>Whole genome sequencing report</h1>', f'<div class="sample">Sample: {esc(sample)}</div>',
                s_qc(sample, res, rp, root, used), s_assembly(sample, res, root, used),
                s_completeness(sample, res, root, used), s_taxonomy(sample, res, sd, root, used, tygs),
                s_ani(sample, res, root, used), s_annotation(sample, res, sd, root, used), s_amr(sample, res, root, used),
                s_mapping(sample, res, root, used)]
    body.append(s_methods(sample, res, result_dir, root))
    order = list(REFS)
    refs = [REFS[k] for k in order if k in used]
    body.append('<h2>Reference</h2><ol class="m">' + "".join(f"<li>{esc(r)}</li>" for r in refs) + "</ol>")
    return ("<!doctype html><html><head><meta charset='utf-8'><title>Whole genome sequencing report</title>"
            f"<style>{CSS}</style></head><body>" + "\n".join(body) + "</body></html>")


def build_sample(result_dir: Path, sample: str, out_dir: Path, formats=("html", "pdf", "docx"),
                 name: str | None = None) -> dict:
    """Package + report of one sample. Returns the package manifest with report paths / errors."""
    man = WP.build_package(result_dir, sample, out_dir, name=name)
    root = Path(man["dir"])
    sd = Path(result_dir) / "samples" / sample
    tygs = None
    try:
        import tygs as TY
        tygs = TY.load(sd / "tygs")
    except Exception:
        tygs = None
    raw = build_html(result_dir, sample, root, tygs)
    import u2bio as _U2                   # U2Bio orders: U2Bio's letterhead (the order set by the caller)
    doc = _U2.brand(raw, "wgs")
    stem = f"Report_{name or WP.safe(sample)}"
    (root / f"{stem}.html").write_text(doc, encoding="utf-8")
    man["html"] = str(root / f"{stem}.html")
    if "pdf" in formats:
        try:
            from weasyprint import HTML as _WH
            _WH(string=doc, base_url=str(root)).write_pdf(str(root / f"{stem}.pdf"))
            man["pdf"] = str(root / f"{stem}.pdf")
        except Exception as ex:
            man["pdf_error"] = str(ex)
    if "docx" in formats:
        try:
            import docx_export
            docx_export.html_to_docx(_U2.brand(raw, "wgs", word=True), root / f"{stem}.docx",
                                     title="Whole genome sequencing report")
            man["docx"] = str(root / f"{stem}.docx")
        except Exception as ex:
            man["docx_error"] = str(ex)
    if "html" not in formats:
        (root / f"{stem}.html").unlink()
        man.pop("html", None)
    man["files"] = sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file())
    return man
