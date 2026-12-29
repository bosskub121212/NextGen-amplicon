#!/usr/bin/env python3
"""custom_report.py — the per-sample customer report for 12S / CytB eDNA runs.

Same headings, order and figure placement as the lab's "Custom Metagenomic Sequencing
Report" (one block per sample), with every sentence written from what this run really
did: its parameters, tool versions, reference and checks. The cover's customer fields are
left blank for the BI team; there is no company name or page art.

    build(run_dir, upload_dir, out_dir) -> {"html", "pdf", "docx", "zip", "samples"}

out_dir gets SampleN_<name>/Images_and_Outfiles/... (every file a caption names),
<job>_all_samples.xlsx, the report (HTML, PDF, Word) and a zip of it all.
Figures: r_scripts/custom_report_plots.R (phyloseq, ggplot2, microbiomeutilities or
pheatmap, vegan, dada2). Krona: KronaTools ktImportText. FastQC / fastp: qc_tools.py.
"""
from __future__ import annotations

import base64
import csv
import html
import json
import os
import re
import shutil
import struct
import subprocess
import time
import zipfile
from pathlib import Path

import amp_data as AD
import qc_tools as Q

HERE = Path(__file__).resolve().parent
RSCRIPT = HERE / "r_scripts" / "custom_report_plots.R"
RANK_FILES = [("Phylum", "phy", "phylum"), ("Class", "cls", "class"), ("Order", "ord", "order"),
              ("Family", "fam", "family"), ("Genus", "gen", "genus"), ("Species", None, "species")]
PRIMER_NAMES = {("TTCCTAGCCATACAYTAYAC", "GGTGGCKCCTCAGAAGGACATTTGKCCYCA"): ("Fish-CytB-L14912", "Fish-CytB-H15149"),
                ("GTCGGTAAAACTCGTGCCAGC", "CATAGTGGGGTATCTAATCCCAGTTTG"): ("MiFish-U-F", "MiFish-U-R"),
                ("TTAGATACCCCACTATGC", "TAGAACAGGCTCCTCTAG"): ("Vert-12SV5-F", "Vert-12SV5-R"),
                ("AGRGTTYGATYMTGGCTCAG", "RGYTACCTTGTTACGACTT"): ("27F", "1492R"),
                ("TCCGTAGGTGAACCTGCGG", "GCTGCGTTCTTCATCGATGC"): ("ITS1", "ITS2"),
                ("CTTGGTCATTTAGAGGAAGTAA", "GCTGCGTTCTTCATCGATGC"): ("ITS1F", "ITS2"),
                ("CCTACGGGNGGCWGCAG", "GACTACHVGGGTATCTAATCC"): ("341F", "805R"),
                ("CCTACGGGNGGCWGCAG", "GGACTACHVGGGTWTCTAAT"): ("341F", "785R"),
                ("GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT"): ("515F", "806R"),
                ("GTGCCAGCMGCCGCGGTAA", "GGACTACHVGGGTWTCTAAT"): ("515F", "806R")}
REFS = [
    "Andrews S. (2010). FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics.",
    "Chen S, Zhou Y, Chen Y, Gu J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34:i884–i890.",
    "Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal 17:10–12.",
    "Callahan BJ, McMurdie PJ, Rosen MJ, et al. (2016). DADA2: high-resolution sample inference from Illumina amplicon data. Nature Methods 13:581–583.",
    "McMurdie PJ, Holmes S. (2013). phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. PLoS ONE 8:e61217.",
    "Camacho C, Coulouris G, Avagyan V, et al. (2009). BLAST+: architecture and applications. BMC Bioinformatics 10:421.",
    "Leray M, Knowlton N, Machida RJ. (2022). MIDORI2: a collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. Environmental DNA 4:894–907.",
    "Zhu T, Sato Y, Sado T, Miya M, Iwasaki W. (2023). MitoFish, MitoAnnotator, and MiFish Pipeline: updates in 10 years. Molecular Biology and Evolution 40:msad035.",
    "Ondov BD, Bergman NH, Phillippy AM. (2011). Interactive metagenomic visualization in a Web browser. BMC Bioinformatics 12:385.",
    "Oksanen J, et al. vegan: Community Ecology Package. R package.",
    "Shetty SA, Lahti L. microbiomeutilities: utilities for microbiome analytics. R package.",
    "Wickham H. (2016). ggplot2: Elegant Graphics for Data Analysis. Springer.",
    "Curry KD, Wang Q, Nute MG, et al. (2022). Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. Nature Methods 19:845–853.",
    "De Coster W, Rademakers R. (2023). NanoPack2: population-scale evaluation of long-read sequencing data. Bioinformatics 39:btad311.",
    "Li H. (2018). Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34:3094–3100.",
    "Rognes T, Flouri T, Nichols B, Quince C, Mahé F. (2016). VSEARCH: a versatile open source tool for metagenomics. PeerJ 4:e2584.",
    "Edgar RC. (2016). UNOISE2: improved error-correction for Illumina 16S and ITS amplicon sequencing. bioRxiv 081257.",
    "Abarenkov K, Nilsson RH, Larsson KH, et al. (2024). The UNITE database for molecular identification and taxonomic communication of fungi and other eukaryotes. Nucleic Acids Research 52:D791–D797.",
    "Guillou L, Bachar D, Audic S, et al. (2013). The Protist Ribosomal Reference database (PR2): a catalog of unicellular eukaryote small sub-unit rRNA sequences with curated taxonomy. Nucleic Acids Research 41:D597–D604.",
    "Gattoni K, Gendron EMS, Sandoval-Ruiz R, et al. (2023). 18S-NemaBase: curated 18S rRNA database of nematode sequences. Journal of Nematology 55:e2023-1.",
    "Vu D, Groenewald M, de Vries M, et al. (2019). Large-scale generation and analysis of filamentous fungal DNA barcodes boosts coverage for kingdom fungi and reveals thresholds for fungal species and higher taxon delimitation. Studies in Mycology 92:135–154.",
]
# Which references apply to which pipeline (matched on a word of the reference).
REF_ONLY = {"FastQC": "dada2", "fastp": "dada2", "DADA2": "dada2", "Emu:": "emu", "NanoPack2": "emu",
            "Minimap2": "emu", "VSEARCH": "emu_chimera", "UNOISE2": "vsearch", "UNITE": "vsearch",
            "Vu D": "vsearch", "(PR2)": "pr2", "18S-NemaBase": "nemabase"}


def _refs(run, ref_text: str) -> list[str]:
    out = []
    vs = getattr(run, "engine", "") == "vsearch"
    for r in REFS:
        tag = next((v for k, v in REF_ONLY.items() if k in r), None)
        if tag == "pr2" and "PR2" not in ref_text or tag == "nemabase" and "NemaBase" not in ref_text:
            continue
        if vs:                         # VSEARCH OTU run: chopper (NanoPack2), VSEARCH, UNOISE, UNITE
            if tag in ("dada2", "vsearch", "emu_chimera") or (tag == "emu" and "NanoPack2" in r):
                if (tag == "dada2") or ("UNITE" in r and "UNITE" not in ref_text) or \
                        ("Vu D" in r and not vsearch_settings(run)["its"]):
                    continue
                out.append(r)
            elif tag is None and not any(k in r for k in ("MIDORI2", "MitoFish", "BLAST+")):
                out.append(r)
            continue
        if tag == "vsearch" and not ("UNITE" in r and "UNITE" in ref_text):
            continue                   # UNOISE2 / Vu: VSEARCH runs only; UNITE when it was the reference
        if "MitoFish" in r and "MitoFish" not in ref_text:
            continue
        if "BLAST+" in r and "BLASTn" not in ref_text:
            continue
        tag = next((v for k, v in REF_ONLY.items() if k in r), None)
        if tag == "dada2" and run.kind != "dada2":
            continue
        if tag == "emu_chimera" and getattr(run, "engine", "") == "cox1" and "VSEARCH" in ref_text:
            out.append(r)             # COX1 named by VSEARCH best hit
            continue
        if tag in ("emu", "emu_chimera") and run.kind != "emu":
            continue
        if tag == "emu_chimera" and not any(emu_settings(run, x)["chimera_ran"] for x in run.samples):
            continue
        if "MIDORI2" in r and "MIDORI" not in ref_text:
            continue
        out.append(r)
    return out
e = html.escape


def safe(name: str) -> str:
    return re.sub(r"[^\w.\-]+", "_", name).strip("_") or "sample"


def _png_size(p: Path) -> tuple[int, int]:
    b = p.read_bytes()[:32]
    if b[:8] == b"\x89PNG\r\n\x1a\n":
        return struct.unpack(">II", b[16:24])
    return (800, 600)


def _fig(p: Path, width_cm: float = 15.0) -> str:
    """A PNG inside an SVG: weasyprint (PDF) and docx_export (Word) both carry it."""
    if not p.exists():
        return f'<p class="nofig">Figure not available: {e(p.name)}</p>'
    w, h = _png_size(p)
    w_cm = min(width_cm, 15.0)
    h_cm = w_cm * h / max(w, 1)
    if h_cm > 19:
        w_cm, h_cm = w_cm * 19 / h_cm, 19
    data = base64.b64encode(p.read_bytes()).decode()
    return (f'<div class="fig"><svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
            f'width="{w_cm:.2f}cm" height="{h_cm:.2f}cm" viewBox="0 0 {w} {h}"><image width="{w}" height="{h}" '
            f'xlink:href="data:image/png;base64,{data}" href="data:image/png;base64,{data}"/></svg></div>')


def _cap(rel: str) -> str:
    return f'<p class="cap">&ldquo;{e(rel)}&rdquo;</p>'


def _table(head: list[str], rows: list[list], cls: str = "") -> str:
    th = "".join(f"<th>{e(str(h))}</th>" for h in head)
    tr = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table>'


def _alias_ok(sample: str, peers) -> bool:
    """The sanitized name may stand for `sample` only when no other sample of the run
    sanitizes to the same name ("A 1" and "A_1" must never pick up each other's files)."""
    return sum(1 for x in (peers or [sample]) if safe(x) == safe(sample)) <= 1


def was_called(run_dir, sample: str) -> str:
    """What this sample was called when its reads were uploaded, when it has been renamed since
    (sample_rename.py writes rename_history.json). The upload's own file names never change, so
    this is the only way back to the raw reads of a renamed sample."""
    try:
        import sample_rename
        v = sample_rename.history(Path(run_dir)).get(sample)
        return v if isinstance(v, str) and v != sample else ""
    except Exception:
        return ""


def _upload_names(run_dir, sample: str) -> list:
    """The names to look for among the upload's own. A renamed sample is there under its old name only: its
    new one may be another sample's old one (two names swapped), whose reads would be taken for it."""
    was = was_called(run_dir, sample) if run_dir else ""
    if not was:
        return [sample]
    try:
        import sample_rename
        taken = set(sample_rename.history(Path(run_dir)).values())
    except Exception:
        taken = set()
    return [was] + ([sample] if sample not in taken else [])


def _find_reads(upload_dir: Path, sample: str, peers=None, run_dir=None) -> tuple[Path | None, Path | None]:
    if not upload_dir or not Path(upload_dir).is_dir():
        return None, None
    try:
        import read_qc
        found = read_qc.find_samples(Path(upload_dir))
    except Exception:
        found = {}
    names = _upload_names(run_dir, sample)
    hits = [n for n in names if n in found]
    if not hits and _alias_ok(sample, peers):
        hits = [n for n in found if safe(n) == safe(names[0])]
        hits = hits if len(hits) == 1 else []
    for name in hits:
        fs = sorted(found[name])
        r1 = next((f for f in fs if re.search(r"(_R?1[._]|_1\.f)", Path(f).name)), fs[0] if fs else None)
        r2 = next((f for f in fs if f != r1 and re.search(r"(_R?2[._]|_2\.f)", Path(f).name)), None)
        return (Path(r1) if r1 else None), (Path(r2) if r2 else None)
    return None, None


def _tool(tools: dict, name: str):
    if name in tools:
        return tools[name]
    return shutil.which(name) if name == "Rscript" else Q.find_tool(name)


def _write_outfiles(run: AD.RunData, s: str, d: Path):
    d.mkdir(parents=True, exist_ok=True)
    asvs = run.sample_asvs(s)
    tot = sum(a["counts"][s] for a in asvs) or 1
    if run.kind != "emu":                              # Emu assigns reads to species: no ASV sequences
        with open(d / "expr.asv.fasta", "w") as fh:
            for a in asvs:
                fh.write(f">{a['sv']} {AD.label(a, 'Species')}\n{a['sequence']}\n")
    for rank, short, _ in RANK_FILES[:5]:
        t = run.rank_table(rank, s)
        for kind, f in (("abundance", 1), ("relative_abundance", 1 / tot)):
            with open(d / f"expr.{kind}.ab{short}.txt", "w") as fh:
                fh.write(f"{rank}\t{s}\n" + "".join(f"{k}\t{v * f:.6g}\n" for k, v in t.items()))
    for kind, f in (("abundance", 1), ("relative_abundance", 1 / tot)):
        with open(d / f"expr.{kind}.all.txt", "w") as fh:
            fh.write("\t".join(["ASV"] + AD.RANKS + [s]) + "\n")
            for a in asvs:
                fh.write("\t".join([a["sv"]] + [a["tax"].get(r, "") for r in AD.RANKS]
                                   + [f"{a['counts'][s] * f:.6g}"]) + "\n")
    biom = {"id": s, "format": "Biological Observation Matrix 1.0.0", "format_url": "http://biom-format.org",
            "type": "OTU table", "generated_by": "custom_report.py", "date": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "matrix_type": "sparse", "matrix_element_type": "int", "shape": [len(asvs), 1],
            "rows": [{"id": a["sv"], "metadata": {"taxonomy": [a["tax"].get(r, "") for r in AD.RANKS]}} for a in asvs],
            "columns": [{"id": s, "metadata": None}],
            "data": [[i, 0, a["counts"][s]] for i, a in enumerate(asvs)]}
    (d / "expr.biom").write_text(json.dumps(biom))


def _prepare(run: AD.RunData, s: str, wd: Path, raw: tuple, filt: tuple):
    wd.mkdir(parents=True, exist_ok=True)
    t = run.tracking[s]
    with open(wd / "track.tsv", "w") as fh:
        fh.write("step\tcount\n")
        steps = ((("raw_data", "raw"), ("qc_filtered", "qc_filtered"), ("primer_trimmed", "primer_trimmed"),
                  ("final", "final"), ("assigned", "assigned")) if run.kind == "emu" else
                 (("trimmed", "trimmed"), ("filtered", "filtered"), ("denoisedR", "denoisedR"),
                  ("denoisedF", "denoisedF"), ("merged", "merged"), ("Nonchim", "nonchim")))
        for k, lab in steps:
            if t.get(k) is not None:
                fh.write(f"{lab}\t{t[k]}\n")
    with open(wd / "asv.tsv", "w") as fh:
        fh.write("\t".join(["SV", "label"] + AD.RANKS + ["count", "in_alpha"]) + "\n")
        for a in run.sample_asvs(s):
            fh.write("\t".join([a["sv"], f"{a['sv']}:{AD.label(a, 'Species')}"]
                               + [AD.label(a, r) for r in AD.RANKS]
                               + [str(a["counts"][s]), "0" if a.get("not_taxon") else "1"]) + "\n")
    with open(wd / "krona.tsv", "w") as fh:
        for a in run.sample_asvs(s):
            fh.write("\t".join([str(a["counts"][s])] + [AD.label(a, r) for r in AD.RANKS]) + "\n")
    (wd / "reads.json").write_text(json.dumps({"raw": [str(x) for x in raw if x], "filtered": [str(x) for x in filt if x]}))


CSS = """
@page { size: A4; margin: 2cm 2cm 2.2cm 2cm;
  @bottom-center { content: "Page " counter(page) " of " counter(pages); font-size: 9pt; color: #555; } }
body { font-family: "DejaVu Sans", Arial, sans-serif; font-size: 10.5pt; line-height: 1.45; color: #111; }
h1 { font-size: 15pt; text-align: center; margin: 0 0 12pt; }
h2 { font-size: 13pt; margin: 18pt 0 6pt; page-break-before: always; }
h3 { font-size: 11pt; margin: 12pt 0 4pt; }
h4 { font-size: 10.5pt; margin: 10pt 0 3pt; text-decoration: underline; font-weight: normal; }
p { margin: 3pt 0 6pt; text-align: justify; }
p.res { margin-left: 0; } .ul { text-decoration: underline; font-weight: bold; }
p.cap { text-align: center; font-style: italic; font-size: 9.5pt; }
p.note { color: #b00000; text-align: center; font-style: italic; }
p.nofig { text-align: center; color: #777; border: 1px dashed #bbb; padding: 18pt; }
div.fig { text-align: center; margin: 6pt 0; }
table { border-collapse: collapse; width: 100%; margin: 6pt 0; font-size: 9pt; table-layout: fixed; }
table.num { font-size: 7.6pt; } td, th { overflow-wrap: anywhere; }
th, td { border: 1px solid #999; padding: 3pt 5pt; text-align: left; vertical-align: top; }
th { background: #eee; }
table.cover td { height: 18pt; } table.cover td:first-child { width: 45%; font-weight: bold; }
table.num td + td + td { text-align: right; }
ul.files { font-size: 9.5pt; list-style: none; padding-left: 0; }
.wf td { border: 1px solid #555; } .wf td:first-child { width: 28%; font-weight: bold; text-align: center; }
.indent { margin-left: 18pt; }
"""


def _cover(run: AD.RunData, n: int, ref_text: str) -> list[str]:
    blank = lambda k: f"<tr><td>{e(k)}</td><td></td></tr>"
    o = ["<h1>Custom Metagenomic Sequencing Report Summary</h1>",
         '<table class="cover"><tbody>' + "".join(blank(k) for k in
            ("Client Name", "Order Number", "Customer Email", "Number of Samples to Process",
             "Sequencing Service Provided")) + "</tbody></table>",
         '<table class="cover"><tbody>' + "".join(blank(k) for k in
            ("Download Link:", "Zip file name:", "Password zip file:", "Expiration of link download:")) + "</tbody></table>",
         "<h3>Downloading Your Files</h3>",
         "<p>All files of this service have been uploaded to our repository and can be downloaded for up to 1 month "
         "after the service is completed. Please download every file before the link expires: open the download "
         "link above, enter the user name and password provided, and click Download. If you cannot reach the files, "
         "please contact us. All fields are case sensitive.</p>",
         '<table class="cover"><tbody>' + blank("Date and Time of Release of Report:") + blank("Report by:")
         + blank("Date:") + "</tbody></table>",
         '<table class="cover"><tbody>'
         f"<tr><td>Metagenomic Data Analysis Workflow Used</td><td>See Workflow Analysis</td></tr>"
         f"<tr><td>Sources of Metagenomic Reference Sequencing</td><td>Custom primers</td></tr>"
         f"<tr><td>Reference or Database Sequencing Used</td><td>{e(ref_text)}</td></tr>"
         f"<tr><td>Number of samples in this report</td><td>{n}</td></tr></tbody></table>"]
    o.append('<h2>Data basis analysis:</h2><ul>' + "".join(f"<li>{e(x)}</li>" for x in (
        "Clean data", "Data quality control", "Venn diagram", "Taxonomic profiles (Bar chart & Box plot)",
        "Krona plot", f"TOP 50 {'taxa' if run.kind == 'emu' else 'ASVs'} Heatmap of relative abundance",
        "Rarefaction curves", "Alpha diversity")) + "</ul>")
    emu = run.kind == "emu"
    wf = [("Raw Data", []),
          ("Clean Data", ["Read statistics of the raw reads", "Quality and length filtering (Chopper)",
                          "Primer removal (cutadapt)"] if emu else
                         ["Quality control checks on raw sequence data", "Adapter trimming", "Primer removal"]),
          ("Emu Pipeline", (["Chimera removal (vsearch)"] if any(emu_settings(run, x)["chimera_ran"]
                                                                  for x in run.samples) else [])
                           + ["Species abundance estimation (Emu)"]) if emu else
          ("DADA2 Pipeline", ["Filter the forward and reverse reads", "Learn the Error Rates", "Merge paired reads",
                              "Remove chimeras", "Assign taxonomy"]),
          ("R / Phyloseq", ["Plot bar chart & box plot of taxonomic profiles", "Krona plot",
                            f"Plot Top 50 {'taxa' if run.kind == 'emu' else 'ASVs'} Heatmap",
                            "Plot Rarefaction curves", "Alpha diversity"])]
    rows = []
    for i, (k, v) in enumerate(wf):
        rows.append(f"<tr><td>{e(k)}</td><td>{'<br>'.join('- ' + e(x) for x in v)}</td></tr>")
        if i < len(wf) - 1:
            rows.append('<tr><td style="border:none">&#8595;</td><td style="border:none"></td></tr>')
    o.append('<h3>Workflow Analysis</h3><table class="wf"><tbody>' + "".join(rows) + "</tbody></table>")
    return o


LOCAL_LIMIT = {"fish": "fishes (ray-finned, cartilaginous, jawless, lungfish and coelacanth classes)",
               "vertebrates": "vertebrates (Chordata except tunicates and lancelets)", "all": "no taxonomic group"}
NCBI_LIMIT = {"fish": "ray-finned and cartilaginous fishes (NCBI txid 7898 and txid 7777)",
              "vertebrates": "vertebrates (NCBI txid 7742)", "all": "no taxonomic limit"}


def _n(k: int, one: str, many: str) -> str:
    return f"{k} {one if k == 1 else many}"


def _ncbi_sentence(bi: dict, lim: str) -> str:
    ag = bi.get("agreement", {})
    lab = bi.get("ncbi_limit_label") or NCBI_LIMIT.get(lim, "no taxonomic limit")
    parts = [f"{ag.get('agree', 0)} agreed at species",
             f"{ag.get('ncbi_tie', 0)} tied in NCBI between two or more species (cut to the shared rank and flagged)",
             f"{ag.get('differ', 0)} differed (cut to the shared rank and flagged for checking)",
             f"{ag.get('local_better', 0)} matched better in the local reference (local name kept)",
             f"{ag.get('ncbi_only', 0)} were named from NCBI only",
             f"{ag.get('ncbi_no_hit', 0)} had no NCBI hit",
             f"{ag.get('not_checked', 0)} were not checked"]
    t = (f" Every ASV was also checked against the NCBI nucleotide collection (nt) by remote BLASTn limited to "
         f"{lab}: " + "; ".join(parts) + ".")
    if bi.get("ncbi") == "partial" and ag.get("not_checked", 0) > 0:
        nb = bi.get("ncbi_batches")
        t += ((f" {nb.get('failed_batches', 0)} of {nb.get('batches', 0)} NCBI batches got no answer;" if nb else
               " Some NCBI batches got no answer;") + " their ASVs are counted as not checked and rest on the local "
              "reference.")
    return t


def _species_file(run_dir: Path) -> str:
    """The species file addSpecies really used, as dada2_pipeline.R logged it ('' if none)."""
    try:
        m = re.search(r"Species added from:\s*(\S+)", (Path(run_dir) / "pipeline.log").read_text(errors="replace"))
        return Path(m.group(1)).name if m else ""
    except OSError:
        return ""


def _species_skipped(run_dir: Path) -> bool:
    """True when the pipeline gave up on the species step (it logs this instead of
    'Species added from:'). The table then stops at genus, and the methods must
    say so rather than leaving the reader to infer it from an absent column."""
    try:
        return "Species not assigned" in (Path(run_dir) / "pipeline.log").read_text(errors="replace")
    except OSError:
        return False


def _dada2_text(p: dict, run_dir: Path | None = None) -> tuple[str, str]:
    db = p.get("dbPath", "") or ""
    sp = _species_file(run_dir) if run_dir else ""
    skipped = (not sp) and bool(run_dir) and _species_skipped(run_dir)
    n = Path(db).name
    m = re.search(r"pr2_version_([\d.]+?)_", n, re.I)
    if m or "pr2" in n.lower():
        v = f"PR2 {m.group(1)}" if m else "PR2"
        return (f"Classify sequences with the DADA2 naive Bayesian classifier (assignTaxonomy, minBoot="
                f"{p.get('minBoot', 50)}) against {v} ({e(n)}; Guillou et al. 2013), the reference for eukaryotic "
                "18S rRNA. Its ranks are Domain, Supergroup, Division (shown as Phylum), Subdivision, Class, Order, "
                "Family, Genus and Species; a name PR2 uses for a rank it leaves undefined (ending in '_X') is shown "
                "as '&lt;higher rank&gt; unidentified', and species come from the same classifier.", f"{v} (18S eukaryotes)")
    if "nemabase" in n.lower():
        return (f"Classify sequences with the DADA2 naive Bayesian classifier (assignTaxonomy, minBoot="
                f"{p.get('minBoot', 50)}) against 18S-NemaBase ({e(n)}; Gattoni et al. 2023), a curated reference of "
                "nematode 18S sequences.", "18S-NemaBase (nematodes)")
    t = (f"Classify sequences with the DADA2 naive Bayesian classifier (assignTaxonomy, minBoot="
         f"{p.get('minBoot', 50)}) against {e(Path(db).name or 'the reference database')}"
         + (f"; species were added by exact matching (addSpecies) against {e(sp)}" if sp else "")
         + ("; the species step could not finish on this computer, so the table stops at genus"
            if skipped else "") + ".")
    return t, (Path(db).name or "—") + (f" + {sp}" if sp else (" (no species step)" if skipped else ""))


def emu_db_name(run) -> str:
    db = str(run.summary.get("db_path") or run.params.get("ont_db_path") or "")
    if not db:
        return "the Emu database"
    q = Path(db)
    return q.parent.name if q.suffix in (".fasta", ".fa", ".tsv", ".gz") else q.name


# emu_pipeline.py's REGION_LENGTH_BOUNDS / DEFAULT_TRIM_BOUNDS, for runs whose summary.json
# predates recording them (v2.24).
TRIM_BOUNDS = {"V7-V8": (250, 450), "V1-V9": (1000, 1700)}


def _has_reads(run, sub: str, s: str) -> bool:
    names = [s] + ([safe(s)] if _alias_ok(s, run.peer_names) and safe(s) != s else [])
    return any((run.dir / sub / f"{n}.fastq.gz").exists() for n in names)


def emu_settings(run, s: str | None = None) -> dict:
    """Chopper / cutadapt / chimera settings of an ONT run, and whether each step ran.
    summary.json records them from v2.24; for older runs the settings are emu_pipeline.py's
    fixed defaults (the app never passed others) and whether a step ran is read from the
    evidence: its output file, or reads lost at that step."""
    sm = run.summary
    region = sm.get("region") or run.params.get("ont_region") or ""
    tb = TRIM_BOUNDS.get(region, (50, 2000))
    sm = {"trim_min_len": tb[0], "trim_max_len": tb[1], **sm}
    t = run.tracking.get(s, {}) if s else {}
    lost = lambda a, b: t.get(a) is not None and t.get(b) is not None and t[b] < t[a]
    if "qc_skipped" in sm:
        qc_skipped = bool(sm["qc_skipped"])
    else:
        qc_skipped = not (s and (_has_reads(run, "qc_filtered", s) or lost("raw_data", "qc_filtered")))
    primers = bool(run.params.get("primer_f") or run.params.get("primer_r"))
    if "trim_skipped" in sm:
        trim_skipped = bool(sm["trim_skipped"])
    else:
        trim_skipped = not primers or not (s and (_has_reads(run, "trimmed", s) or lost("qc_filtered", "primer_trimmed")))
    asked = bool(sm.get("emu_chimera_filter"))
    chimera_ran = asked and bool(s) and (_has_reads(run, "chimera_filtered", s) or lost("primer_trimmed", "final"))
    return {"q": sm.get("qc_min_qual", 10), "min": sm.get("qc_min_len", 100), "max": sm.get("qc_max_len", 2000),
            "e": sm.get("cutadapt_error_rate", 0.2), "O": sm.get("cutadapt_overlap", 10),
            "qc_skipped": qc_skipped, "trim_skipped": trim_skipped, "chimera_asked": asked,
            "chimera_ran": chimera_ran, "tmin": sm.get("trim_min_len"), "tmax": sm.get("trim_max_len"),
            "region": region,
            "min_ab": sm.get("emu_min_abundance", run.params.get("ont_min_abundance", 0.0001))}


def vsearch_settings(run) -> dict:
    """Read-prep settings of a VSEARCH OTU run: summary.json (v2.26+), else what main.py passed
    (the ONT window and the Nanopore cutadapt values it substitutes for Illumina's defaults)."""
    sm, p = run.summary, run.params
    ont = str(p.get("sequencerType") or "") == "ont"
    e_ = p.get("cutadaptErrorRate", 0.2)
    o_ = p.get("cutadaptOverlap", 10)
    lo, hi = p.get("ontMinLen", 100), p.get("ontMaxLen", 900)
    out = {"q": sm.get("qc_min_qual", 10),
            "e": sm.get("cutadapt_error_rate", 0.2 if (ont and e_ == 0.1) else e_),
            "O": sm.get("cutadapt_overlap", 10 if (ont and o_ == 3) else o_),
            "tmin": sm.get("trim_min_len", lo), "tmax": sm.get("trim_max_len", hi),
            "alpha": sm.get("unoise_alpha", 2.0), "minsize": sm.get("unoise_minsize", 8),
            "map_id": sm.get("otu_similarity", 0.97),
            "times": sm.get("cutadapt_times", 1), "fo": sm.get("cutadapt_fwd_overlap"),
            "merge": sm.get("otu_merge_id"), "n_unoise": sm.get("otus_unoise"),
            "its": str(p.get("marker") or sm.get("marker") or "").upper().startswith("ITS")}
    out["tax_id"] = sm.get("tax_identity", 0.75 if out["its"] else 0.80)
    return out


def _db_label(run) -> str:
    db = str(run.summary.get("db_path") or run.params.get("dbPath") or "")
    n = Path(db).name
    m = re.search(r"sh_general_release_(?:dynamic_)?(\d{2})\.(\d{2})\.(\d{4})", n)
    if m:
        return f"UNITE general release {m.group(3)}-{m.group(2)}-{m.group(1)} ({n})"
    return n or "the reference"


def _tax_text(run: AD.RunData) -> tuple[str, str]:
    p, bi = run.params, run.blast_info
    if getattr(run, "engine", "") == "vsearch":
        st = vsearch_settings(run)
        db = _db_label(run)
        th = ("species 98.41%, genus 94.3%, family 88.5%, order 81.2%, class 80.9% and phylum 75% identity, the "
              "fungal thresholds of Vu et al. (2019)" if st["its"] else
              "species 98.7%, genus 94.5%, family 86.5%, order 82%, class 78.5% and phylum 75% identity")
        return (f"Each OTU was named by its best hit in {e(db)} (VSEARCH --usearch_global, both strands"
                + f", searched from {100 * float(st['tax_id']):.0f}% identity"
                + f"). Ranks are kept only down to the level the hit's identity supports: {th}; a rank the identity "
                "does not reach is left empty and shown as '&lt;higher rank&gt; unidentified'.",
                f"{db} (VSEARCH)")
    if run.kind == "emu":
        st = emu_settings(run)
        counts = ("Counts are Emu's estimated read counts (--keep-counts)." if run.counts_are_reads else
                  "This Emu build gave relative abundances only; counts are parts per million (ppm), not reads.")
        db = emu_db_name(run)
        mf = run.summary.get("emu_minimap2_f") if run.summary.get("emu_align_speed") == "fast" else None
        fast = (f" The minimap2 alignment ignored minimizers found in more than {mf} reference sequences (-f {mf}), "
                "which shortens it about ten-fold; Emu's algorithm was unchanged." if mf else "")
        return (f"Species were assigned by Emu (Curry et al. 2022): reads were aligned with minimap2 to {e(db)} and "
                "species abundances estimated with Emu's expectation-maximization algorithm, which uses the error "
                f"profile of the nanopore reads; species below a relative abundance of {st['min_ab']:g} were removed "
                f"(--min-abundance).{fast} {counts} Taxa with no name at a rank are shown as '&lt;higher rank&gt; "
                "unidentified'.", f"{db} (ONT 16S, Emu)")
    if getattr(run, "engine", "") == "cox1":
        sm = run.summary
        db = Path(str(p.get("dbPath") or sm.get("db_path") or "")).name
        m = re.search(r"GB(\d+)", db)
        lab = f"MIDORI2 GenBank {m.group(1)} (COI)" if m else "MIDORI2 (COI)"
        tail = (" MIDORI2 ranks run from phylum to species (Leray et al. 2022); NCBI taxon identifiers were removed "
                "from the names, and a rank with no name is shown as '&lt;higher rank&gt; unidentified'.")
        if str(sm.get("tax_method") or "") == "vsearch":
            c = sm.get("tax_cutoffs") or {}
            th = ", ".join(f"{k.lower()} {c.get(k)}%" for k in ("Species", "Genus", "Family", "Order", "Class", "Phylum")
                           if c.get(k) is not None) or "species 97%, genus 95%, family 90%, order 85%, class 80%, phylum 75%"
            return (f"Each ASV was named by its best hits in {lab} ({(e(db) + '; ') if db else ''}VSEARCH --usearch_global, both strands; "
                    "hits within 0.5% identity of the best one must agree on a name), and a rank was kept only where the "
                    f"identity reached its threshold: {th}. This reference holds too many lineages for the DADA2 "
                    "classifier to keep in this machine's memory, so best-hit naming was used." + tail,
                    f"{lab} (VSEARCH)")
        return (f"Classify sequences with the DADA2 naive Bayesian classifier (assignTaxonomy, minBoot="
                f"{p.get('minBoot', 50)}) against {lab}" + (f" ({e(db)})" if db else "") + "." + tail, lab)
    gene = "CytB" if str(p.get("mito_gene", "")).upper() == "CYTB" else "12S rRNA"
    if bi and (run.dir / "blast" / "taxonomy_blast.csv").exists():
        rf = bi.get("reference", {})
        v = rf.get("versions", {})
        has_mf = bool(v.get("MitoFish")) and int(rf.get("n_mitofish", 1) or 0) > 0
        lim = bi.get("limit", "fish")
        th = bi.get("thresholds", {})
        src_ref = f"MIDORI2 {v.get('MIDORI2', '')}" + (f" + MitoFish {v.get('MitoFish', '')}" if has_mf else "")
        ref = f"{src_ref} ({gene}, BLASTn)"
        t = (f"Classify sequences by Nucleotide BLAST ({e(bi.get('blastn', 'BLASTn'))}) against a fish mitochondrial "
             f"{gene} reference built from MIDORI2 {e(v.get('MIDORI2', ''))} (GenBank, quality-controlled; Leray et al. "
             "2022)" + (f" and MitoFish {e(v.get('MitoFish', ''))} (Zhu et al. 2023); records MitoFish judges "
                        "heterospecific (mislabelled) were removed from both sources" if has_mf else "")
             + "; records with more than 1% ambiguous bases were removed, and a sequence filed under several species "
             "is kept once and named only to the rank those species share. "
             f"Names were limited to {LOCAL_LIMIT.get(lim, 'no taxonomic group')}. "
             "Each ASV is named by the lowest rank shared by all hits within 0.5% identity of the best hit, and only "
             f"down to the deepest rank whose identity threshold is met (species ≥ {th.get('Species', 98.5)}%, genus ≥ "
             f"{th.get('Genus', 95)}%, family ≥ {th.get('Family', 90)}%, order ≥ {th.get('Order', 85)}%, class ≥ "
             f"{th.get('Class', 80)}%). ASVs whose best hit lies outside the limit keep their real name and are reported "
             "as non-target.")
        if bi.get("ncbi") in ("done", "partial"):
            t += _ncbi_sentence(bi, lim)
            ref += f"; NCBI nt check ({bi.get('ncbi_limit_label') or NCBI_LIMIT.get(lim, '')})"
        elif bi.get("ncbi") == "failed":
            t += " The NCBI nt check could not be completed (no answer from NCBI); the names rest on the local reference."
        return t, ref
    t, ref = _dada2_text(p, run.dir)
    if str(p.get("tax_method", "dada2")) in ("blast", "both"):
        why = ""
        sk = run.dir / "blast" / "BLAST_SKIPPED.txt"
        if sk.exists():
            why = sk.read_text(errors="replace").strip().splitlines()[0][:300] if sk.read_text().strip() else ""
        t += (" BLAST naming was requested but not used" + (f" ({e(why)})" if why else "")
              + "; the names in this report come from the DADA2 classifier above.")
    return t, ref


MISSING_RAW = "The raw reads of this sample were not found in the job's upload folder; {tool} was not run on them."


def _num(x, fmt="{:,}") -> str:
    return "unknown" if x is None else fmt.format(x)


def _xlsx_cap(img: Path, rel, job_label: str, i: int, xlsx: tuple | None = None) -> str:
    """Caption for the sample's Excel file, only when it was really written.
    xlsx=(folder, caption path) for the numbered package layout (amp_package.py)."""
    if xlsx:
        if Path(xlsx[0]).exists():
            return _cap(xlsx[1])
        return ('<p class="note">The Excel file was not made on this machine (Python package openpyxl is missing; '
                "install it with: bash setup_amplicon_report.sh).</p>")
    name = f"{job_label}_sample{i}.xlsx"
    if (Path(img) / name).exists():
        return _cap(rel(name))
    return ('<p class="note">The Excel file was not made on this machine (Python package openpyxl is missing; '
            "install it with: bash setup_amplicon_report.sh).</p>")


def _dada2_steps(run, i, s, folder, img, qc, plots, job_label, rel=None, reads_rel="",
                 xlsx=None) -> list[str]:
    """Clean data + DADA2 pipeline + data quality control of a DADA2 run (16S, 12S / CytB).
    rel / reads_rel / xlsx: file paths of the numbered package layout (amp_package.py);
    reads_rel=None = the filtered reads are not in the package."""
    p = run.params
    t = run.tracking[s]
    rel = rel or (lambda x: f"{folder}/Images_and_Outfiles/{x}")
    if reads_rel == "":
        reads_rel = f"{folder}/filtered_reads"
    f_, r_ = p.get("primer_f", ""), p.get("primer_r", "")
    fn, rn = PRIMER_NAMES.get((f_, r_), ("Forward primer", "Reverse primer"))
    o = ["<h4>1. Quality control checks on raw sequence data by FastQC</h4>",
         "<p>FastQC" + (f" {e(qc['fastqc']['version'])}" if qc.get("fastqc") else "") + " reports per-base quality, "
         "sequence content, duplication and adapter content for each raw FASTQ file.</p>",
         f'<p><span class="ul">Result:</span> {e(MISSING_RAW.format(tool="FastQC") if qc.get("missing") else Q.sentence_fastqc(qc.get("fastqc")))}</p>',
         "<h4>2. Adapter trimming by fastp</h4>",
         "<p>fastp" + (f" {e(qc['fastp'].get('version', ''))}" if qc.get("fastp") else "") + " detects adapters (for read "
         "pairs, from the overlap of the two reads). It was run on the raw reads as a check only: its trimmed reads are "
         "not used further, because primer removal and read-through trimming for the analysis are done by cutadapt "
         "(next step).</p>",
         f'<p><span class="ul">Result:</span> {e(MISSING_RAW.format(tool="fastp") if qc.get("missing") else Q.sentence_fastp(qc.get("fastp")))}</p>',
         "<h4>3. Remove primer sequences by cutadapt" + (f" v.{e(t['cutadapt_version'])}" if t.get("cutadapt_version") else "")
         + "</h4>",
         "<p>cutadapt searched each read pair for the forward primer at the start of read 1 and the reverse primer at "
         f"the start of read 2 (error rate {p.get('cutadaptErrorRate', 0.1)}, minimum overlap {p.get('cutadaptOverlap', 3)} "
         "bases), removed them and their reverse complements at the read ends, and dropped reads shorter than 50 bases."
         "</p>"]
    if f_ and r_:
        hits = t.get("primer_hits", 0)
        res = (f'The primers {e(fn)}="{e(f_)}" and {e(rn)}="{e(r_)}" were removed'
               + (f" ({hits:,} of {t['raw_data']:,} read pairs, {100 * hits / max(t['raw_data'], 1):.1f}%, carried the "
                  "forward primer)" if hits and t.get("raw_data") else "") + ".")
    else:
        res = "No primer sequences were given; primer removal was skipped."
    o.append(f'<p><span class="ul">Result:</span> {res}</p>')
    cox = getattr(run, "engine", "") == "cox1"
    trF, trR = ((int(p.get("truncLen_cox1_f") or 0), int(p.get("truncLen_cox1_r") or 0)) if cox else
                (int(p.get("truncLen_F") or 0), int(p.get("truncLen_R") or 0)))
    ovl = int(run.summary.get("merge_overlap") or p.get("merge_overlap") or 20) if cox else 12
    trunc = (f"trimming the forward reads at {trF} and the reverse reads at {trR} based on the forward / reverse "
             "read quality profiles" if trF > 0 else
             "no truncation (truncLen = 0): reads were kept at their full length after primer removal")
    dver = plots.get("dada2", "")
    paired = any((x.get("denoisedR") or 0) > 0 for x in run.tracking.values()) or bool(p.get("truncLen_R"))
    pool = str(p.get("pool", "FALSE")).upper()
    pool_t = {"TRUE": "all samples were pooled for denoising (pool=TRUE)",
              "PSEUDO": "samples were denoised with pseudo-pooling (pool=\"pseudo\")"}.get(
        pool, "each sample was then denoised on its own (pool=FALSE)")
    o += ["<h3>DADA2 pipeline</h3>", f"<p>DADA2{(' ' + e(dver)) if dver else ''} in R.</p>",
          "<h4>1. Pre-processing of reads for amplicon analysis</h4>",
          f'<p class="indent">1) Filter the forward and reverse reads -- using filterAndTrim with maxN=0 (DADA2 requires no '
          f"Ns), truncQ=2, rm.phix={'TRUE' if paired else 'FALSE'}, maxEE={float(p.get('maxEE_F', 2)):g},{float(p.get('maxEE_R', 2)):g} and "
          f"{trunc}.</p>",
          '<p class="indent">Output:</p><ul class="files">' + "".join(
              f"<li>- &ldquo;{e(x)}&rdquo;</li>" for x in (rel("plotQualityProfile.pdf"),
                                                            rel("plotQualityProfile_filtered.pdf"),
                                                            reads_rel) if x) + "</ul>",
          '<p class="indent">2) Learn the Error Rates -- learnErrors estimates the error model of this sequencing run '
          "from the data, alternating between estimating error rates and inferring the sample composition until they "
          f"converge. The error model was learned from the reads of this run's samples together; {pool_t}.</p>",
          '<p class="indent">3) Merge paired reads -- each denoised forward read is aligned with the reverse complement of '
          f"its denoised reverse read; pairs are merged when they overlap by at least {ovl} bases with no mismatch in the "
          "overlap.</p>",
          f'<p class="indent">4) Chimera Removal -- removeBimeraDenovo (method "{e(str(p.get("chimeraMethod", "consensus")))}") '
          "removes sequence variants that are bimeras of two more abundant parents.</p>"]
    if cox:
        sm = run.summary
        lulu_ok = bool(sm.get("lulu", p.get("run_lulu", True)))
        try:
            if "LULU package not installed" in (run.dir / "pipeline.log").read_text(errors="replace"):
                lulu_ok = False
        except OSError:
            pass
        o += ['<p class="indent">5) Length filter -- ASVs outside '
              f"{e(str(sm.get('length_range') or 'the expected COI length'))} were removed (before chimera removal).</p>",
              '<p class="indent">6) Stop-codon filter -- every ASV was translated with genetic code '
              f"{e(str(sm.get('codon_table') or p.get('codon_table') or 5))}; ASVs with a stop codon in every reading frame "
              "were removed as likely nuclear pseudogenes (NUMTs)"
              + (f"; {sm['numt_removed']} were removed" if sm.get("numt_removed") is not None else "") + ".</p>",
              '<p class="indent">7) LULU -- ' + ("erroneous daughter ASVs were merged into their parent by co-occurrence"
                                                  + (f" ({sm['lulu_removed']} merged)" if sm.get("lulu_removed") is not None else "")
                                                  + "." if lulu_ok else
                                                  "not run (the LULU package is not installed on this machine); every ASV "
                                                  "is kept as DADA2 resolved it.") + "</p>"]
    o += ['<p><span class="ul">Result:</span> <b>Data quality control</b></p>',
          _fig(img / "Box_plot.png", 14), _cap(rel("Box_plot.png")),
          _table(["SampleID", "Sample_name", "raw_data", "trimmed", "filtered", "denoisedF", "denoisedR", "merged",
                  "Nonchim", "perc"],
                 [[e(s), e(s)] + [_num(t[k]) for k in ("raw_data", "trimmed", "filtered", "denoisedF", "denoisedR",
                                                       "merged", "Nonchim")] + [_num(t["perc"], "{:.2f}")]], "num"),
          _xlsx_cap(img, rel, job_label, i, xlsx)]
    return o


def _emu_steps(run, i, s, folder, img, qc, plots, job_label, rel=None, reads_rel="",
               xlsx=None) -> list[str]:
    """Clean data + Emu pipeline + data quality control of an ONT 16S run (rel / reads_rel /
    xlsx: as in _dada2_steps)."""
    p, st = run.params, emu_settings(run, s)
    t = run.tracking[s]
    rel = rel or (lambda x: f"{folder}/Images_and_Outfiles/{x}")
    if reads_rel == "":
        reads_rel = f"{folder}/filtered_reads"
    f_, r_ = p.get("primer_f", ""), p.get("primer_r", "")
    fn, rn = PRIMER_NAMES.get((f_, r_), ("Forward primer", "Reverse primer"))
    np_ = qc.get("nanoplot")
    o = ["<h4>1. Quality control checks on raw sequence data" + (" by NanoPlot" if np_ else "") + "</h4>",
         "<p>Read number, read length and read quality of the raw nanopore reads of this sample"
         + (f" (NanoPlot {e(np_.get('version', ''))}; its plots are in the NanoPlot folder)" if np_ else
            ", computed by the app from the FASTQ files") + ".</p>",
         f'<p><span class="ul">Result:</span> {e(Q.sentence_read_stats(qc.get("stats")) if not qc.get("missing") else MISSING_RAW.format(tool="the read statistics"))}</p>',
         "<h4>2. Quality and length filtering by Chopper</h4>",
         (f"<p>Chopper removed reads with a mean quality below Q{st['q']} and reads shorter than {st['min']} or longer "
          f"than {st['max']} bases" + (" (full-length 16S reads are about 1,500 bases)" if st["region"] == "V1-V9" else "")
          + ".</p>" if not st["qc_skipped"] else
          "<p>Chopper was not available on the analysis machine; reads were not quality filtered.</p>"),
         f'<p><span class="ul">Result:</span> ' + (f'{_num(t.get("qc_filtered"))} of {_num(t.get("raw_data"))} reads kept.'
                                                   if not st["qc_skipped"] else "No quality filtering.") + "</p>",
         "<h4>3. Remove primer sequences by cutadapt</h4>",
         f"<p>cutadapt searched each read for the primers (error rate {st['e']:g}, minimum overlap {st['O']} bases) "
         "and removed them; nanopore reads can come from either strand, so the reverse complements were searched as "
         "well. Reads in which no primer was found were discarded"
         + (f", and reads shorter than {st['tmin']} or longer than {st['tmax']} bases after trimming were dropped"
            if st.get("tmin") is not None and st.get("tmax") else
            (f", and reads shorter than {st['tmin']} bases after trimming were dropped" if st.get("tmin") is not None
             else "")) + ".</p>"]
    if not (f_ or r_):
        o[-1] = "<p>No primer sequences were given for this run; cutadapt was not run.</p>"
        res = "Primer removal was skipped."
    elif st["trim_skipped"]:
        o[-1] = "<p>cutadapt was not available on the analysis machine; primers were not removed from the reads.</p>"
        res = "Primer removal was skipped."
    else:
        given = [f'{e(fn)}="{e(f_)}"'] * bool(f_) + [f'{e(rn)}="{e(r_)}"'] * bool(r_)
        res = (f'The primer{"s" if len(given) > 1 else ""} {" and ".join(given)} {"were" if len(given) > 1 else "was"} '
               f'removed; {_num(t.get("primer_trimmed"))} reads remained.')
    o.append(f'<p><span class="ul">Result:</span> {res}</p>')
    chim = st["chimera_ran"]
    o += ["<h3>Emu pipeline</h3>",
          "<p>Emu estimates which species the reads come from and in what proportion, for full-length 16S nanopore "
          "reads.</p>",
          '<p class="indent">1) Chimera removal -- ' + (
              "vsearch --uchime_ref removed chimeric reads against the sequences of the Emu database.</p>" if chim else
              ("requested but not applied: vsearch or the database's sequences.fasta was not available.</p>"
               if st["chimera_asked"] else "not applied in this run (off by default for ONT 16S).</p>")),
          '<p class="indent">2) Taxonomic abundance estimation by Emu -- reads were aligned with minimap2 to '
          f"{e(emu_db_name(run))} and species abundances estimated by expectation-maximization; species below "
          f"{st['min_ab']:g} relative abundance were removed.</p>",
          ('<p class="indent">Output:</p><ul class="files">'
           f"<li>- &ldquo;{e(reads_rel)}&rdquo;</li></ul>" if reads_rel else ""),
          '<p><span class="ul">Result:</span> <b>Data quality control</b></p>',
          _fig(img / "Box_plot.png", 14), _cap(rel("Box_plot.png")),
          _table(["SampleID", "Sample_name"] + run.track_cols,
                 [[e(s), e(s)] + [_num(t.get(k)) for k in run.track_cols[:-1]]
                  + [_num(t.get("perc"), "{:.2f}")]], "num"),
          '<p class="indent">final = reads given to Emu; assigned = reads Emu placed on a species of the database.</p>',
          _xlsx_cap(img, rel, job_label, i, xlsx)]
    return o


def _vsearch_steps(run, i, s, folder, img, qc, plots, job_label, rel=None, reads_rel="",
                   xlsx=None) -> list[str]:
    """Clean data + VSEARCH OTU pipeline + data quality control of a nanopore run named by
    VSEARCH (Nanopore ITS with UNITE) — same layout as _emu_steps."""
    p, st = run.params, vsearch_settings(run)
    t = run.tracking[s]
    rel = rel or (lambda x: f"{folder}/Images_and_Outfiles/{x}")
    if reads_rel == "":
        reads_rel = f"{folder}/filtered_reads"
    f_, r_ = p.get("primer_f", ""), p.get("primer_r", "")
    fn, rn = PRIMER_NAMES.get((f_, r_), ("Forward primer", "Reverse primer"))
    np_ = qc.get("nanoplot")
    qc_ran = (run.dir / "qc_filtered").is_dir()
    o = ["<h4>1. Quality control checks on raw sequence data" + (" by NanoPlot" if np_ else "") + "</h4>",
         "<p>Read number, read length and read quality of the raw nanopore reads of this sample"
         + (f" (NanoPlot {e(np_.get('version', ''))}; its plots are in the NanoPlot folder)" if np_ else
            ", computed by the app from the FASTQ files") + ".</p>",
         f'<p><span class="ul">Result:</span> {e(Q.sentence_read_stats(qc.get("stats")) if not qc.get("missing") else MISSING_RAW.format(tool="the read statistics"))}</p>',
         "<h4>2. Quality filtering by Chopper</h4>",
         (f"<p>Chopper removed reads with a mean quality below Q{st['q']}.</p>" if qc_ran else
          "<p>Chopper was not available on the analysis machine; reads were not quality filtered.</p>"),
         f'<p><span class="ul">Result:</span> ' + (f'{_num(t.get("qc_filtered"))} of {_num(t.get("raw_data"))} reads kept.'
                                                   if qc_ran else "No quality filtering.") + "</p>",
         "<h4>3. Remove primer sequences by cutadapt</h4>",
         f"<p>cutadapt searched each read for the primers (error rate {st['e']:g}, minimum overlap {st['O']} bases) "
         "and removed them; nanopore reads can come from either strand, so the reverse complements were searched as "
         "well" + ("; both primers were removed from each read (two rounds, cutadapt -n 2)" if st["times"] == 2 else "")
         + (f", and the forward primer was also recognised when only its last {st['fo']} bases were left at the "
            "start of a read" if st["fo"] and st["fo"] < st["O"] else "")
         + ". Reads in which no primer was found were discarded, and reads shorter than "
         f"{st['tmin']} or longer than {st['tmax']} bases after trimming were dropped.</p>"]
    if not (f_ or r_):
        o[-1] = "<p>No primer sequences were given for this run; cutadapt was not run.</p>"
        res = "Primer removal was skipped."
    else:
        given = [f'{e(fn)}="{e(f_)}"'] * bool(f_) + [f'{e(rn)}="{e(r_)}"'] * bool(r_)
        res = (f'The primer{"s" if len(given) > 1 else ""} {" and ".join(given)} {"were" if len(given) > 1 else "was"} '
               f'removed; {_num(t.get("primer_trimmed"))} reads remained.')
    o.append(f'<p><span class="ul">Result:</span> {res}</p>')
    o += ["<h3>VSEARCH OTU pipeline</h3>",
          "<p>The trimmed reads of all samples of the run were pooled and processed with VSEARCH (Rognes et al. 2016).</p>",
          '<p class="indent">1) Dereplication and chimera removal -- identical reads were collapsed (--derep_fulllength) '
          "and chimeras removed against the reference (--uchime_ref).</p>",
          '<p class="indent">2) Denoising -- the unique sequences were denoised with UNOISE3 (--cluster_unoise, alpha '
          f"{st['alpha']:g}, minimum size {st['minsize']}); each OTU is the centroid sequence of a denoised cluster"
          + (f". OTUs within {100 * float(st['merge']):g}% identity of a more abundant one were then merged into it "
             "(--cluster_size, abundance-sorted, so the most abundant sequence stays the centroid)"
             + (f", {st['n_unoise']} OTUs before merging" if st.get("n_unoise") else "")
             + "; nanopore sequencing errors otherwise leave near-copies of an abundant OTU as OTUs of their own"
             if st.get("merge") else "") + ".</p>",
          '<p class="indent">3) Counting -- every read of the sample was mapped back to the OTUs (--usearch_global, '
          f"{100 * float(st['map_id']):.0f}% identity, both strands); a read below that identity to every OTU is not "
          "counted.</p>",
          '<p class="indent">4) Taxonomic assignment -- each OTU was named by its best hit in the reference (see '
          "2. Taxonomic profiles).</p>",
          ('<p class="indent">Output:</p><ul class="files">'
           f"<li>- &ldquo;{e(reads_rel)}&rdquo;</li></ul>" if reads_rel else ""),
          '<p><span class="ul">Result:</span> <b>Data quality control</b></p>',
          _fig(img / "Box_plot.png", 14), _cap(rel("Box_plot.png")),
          _table(["SampleID", "Sample_name"] + run.track_cols,
                 [[e(s), e(s)] + [_num(t.get(k)) for k in run.track_cols[:-1]]
                  + [_num(t.get("perc"), "{:.2f}")]], "num"),
          '<p class="indent">final = reads mapped to an OTU; assigned = reads on OTUs (the same here).</p>',
          _xlsx_cap(img, rel, job_label, i, xlsx)]
    return o


def ont_steps(run):
    return _vsearch_steps if getattr(run, "engine", "") == "vsearch" else _emu_steps


def _sample_block(run, i, s, folder, img, qc, plots, alpha_r, job_label) -> list[str]:
    p = run.params
    t = run.tracking[s]
    rel = lambda x: f"{folder}/Images_and_Outfiles/{x}"
    f_, r_ = p.get("primer_f", ""), p.get("primer_r", "")
    fn, rn = PRIMER_NAMES.get((f_, r_), ("Forward primer", "Reverse primer"))
    o = ['<h2>Report Summary:</h2>', f"<h3>{i}. Sample{i}_{e(s)}</h3>", "<h3>Clean data</h3>"]
    o += (ont_steps(run) if run.kind == "emu" else _dada2_steps)(run, i, s, folder, img, qc, plots, job_label)
    emu = run.kind == "emu"
    if t.get("raw_data") is None:
        o.append('<p class="note">raw_data is unknown for this sample: ' + (
            "the pipeline's read tracking has no row for it.</p>" if emu else
            "cutadapt's own read counts were not found, so the count before primer removal cannot be given (trimmed "
            "is the count after it).</p>"))
    if s in getattr(run, "dropped", []):
        o.append('<p class="note">No reads of this sample were left after filtering: the pipeline dropped it from the '
                 "ASV table.</p>")
    if t["Nonchim"] == 0:
        o.append('<p class="note">' + ("No read of this sample was assigned by Emu" if emu else
                                       "No reads of this sample passed filtering, merging and chimera removal")
                 + "; the profiles below are empty (No reads). Check the library or sequencing depth.</p>")
    if run.set_aside_note(s):
        o.append(f'<p class="note">{run.set_aside_note(s)}</p>')
    tax_t, _ = _tax_text(run)
    nt = run.non_target_share(s)
    nts = sorted({AD.label(a, "Species") for a in run.sample_asvs(s) if a.get("target") == "no"})
    o += ["<h3>2. Taxonomic assignment</h3>", f"<p>{tax_t}</p>"]
    if run.kind == "dada2" and (run.dir / "blast" / "taxonomy_blast.csv").exists():
        o.append("<p><b>Non-target reads:</b> " + (f"{nt:.1f}% of this sample's reads came from outside the limit "
                                                    f"({e(', '.join(nts))}) — for example human DNA that the blocking "
                                                    "primer did not stop. They are kept in the tables and marked."
                                                    if nt > 0 else
                                                    "none; no read was assigned outside the target group.") + "</p>")
    chk = [a for a in run.sample_asvs(s) if a.get("check") == "yes"]
    if chk:
        o.append("<p><b>ASVs to check</b> (local reference and NCBI disagree; named only to the shared rank):</p>"
                 + _table(["ASV", "Name given", "Local best hit (% id)", "NCBI best hit (% id)", "Reads"],
                          [[a["sv"], e(AD.label(a, "Species")), f"{e(a.get('best_hit', ''))} ({a.get('pident', '')})",
                            f"{e(a.get('ncbi_best', ''))} ({a.get('ncbi_pident', '')})", f"{a['counts'][s]:,}"]
                           for a in chk]))
    hm = plots.get("heatmap_tool", "pheatmap")
    o += ["<h3>Explore microbiome profiles using phyloseq package in R</h3>",
          f"<p>{e(plots.get('phyloseq') or 'phyloseq')} holds the {'taxon' if emu else 'ASV'} counts, their taxonomy and the sample data as one object and hands them to the R "
          "packages that draw and test them (ggplot2 for the figures, vegan for rarefaction and diversity).</p>",
          "<h4>1. Venn diagram</h4>", "<p>Result:</p>",
          '<p class="note">It is not possible to draw a Venn diagram in a single sample.</p>',
          "<h4>2. Bar chart of taxonomic profiles by ggplot2 package</h4>",
          "<p>Relative abundance of the taxa detected in this sample at each taxonomic rank. " + ("Taxa" if emu else "ASVs") + " without a name at a "
          "rank are shown as '&lt;higher rank&gt; unidentified'. At a rank with more than 30 taxa the chart colours the "
          "30 most abundant and sums the rest into one grey 'Others' segment; the outfiles and the Excel file list "
          "every taxon.</p>"]
    for rank, _, low in RANK_FILES:
        o += [f"<p><u>At {rank} level</u></p>", _fig(img / "Taxonomic profiles" / f"plot_bar_{low}.png", 9),
              _cap(rel(f"Taxonomic profiles/plot_bar_{low}.png"))]
    files = ([] if emu else ["expr.asv.fasta"]) + [f"expr.abundance.ab{x}.txt" for _, x, _ in RANK_FILES[:5]] + ["expr.abundance.all.txt"] \
        + [f"expr.relative_abundance.ab{x}.txt" for _, x, _ in RANK_FILES[:5]] + ["expr.relative_abundance.all.txt",
                                                                                 "expr.biom"]
    o.append(f"<p><b><u>All File</u></b> {e(folder)}</p><ul class=\"files\">"
             + "".join(f"<li>- Images_and_Outfiles/Taxonomic profiles/outfiles/{f}</li>" for f in files) + "</ul>")
    if emu:
        o.append("<p>Emu assigns each read to a reference species, so there are no ASV sequences and no sequence "
                 "(FASTA) file; the taxon IDs are those of the Emu database.</p>")
    reads_ok = run.counts_are_reads
    unit = "taxa" if emu else "ASVs"
    o += [f"<h4>3. Top 50 {unit} Heatmap by {e(hm.split(' ')[0])} package</h4>", "<p>Result:</p>",
          _fig(img / "Heatmap" / "Heat_map_label_ASV_number_top50ASVs.png", 13),
          _cap(rel("Heatmap/Heat_map_label_ASV_number_top50ASVs.png")),
          "<h4>4. Krona plot</h4>",
          "<p>Krona shows the taxonomy as nested rings that can be zoomed in a web browser; the interactive chart is the "
          "HTML file below, the figure is a still of it.</p>", "<p>Result:</p>",
          _fig(img / "Krona plot" / "krona_static.png", 12), _cap(rel("Krona plot/SampleID-krona.html")),
          "<h4>5. Statistical analysis</h4>",
          f'<p class="indent">1) Rarefaction analysis shows how the number of {unit} found grows with the number of reads '
          "sampled; a curve that levels off means the sequencing depth captured the sample's diversity."
          + (" Emu's counts are estimated reads and taxa below the minimum abundance were removed, so the curve and "
             "Chao1 are approximate." if emu and reads_ok else "") + "</p>",
          "<p>Result:</p>"]
    if reads_ok:
        o += [_fig(img / "Rarefaction curves" / "Rarefaction_curves.png", 13),
              _cap(rel("Rarefaction curves/Rarefaction_curves.png"))]
    else:
        o.append('<p class="note">Not made: the counts of this run are parts per million, not reads.</p>')
    o += [
          '<p class="indent">2) Alpha diversity measures the diversity within one sample: richness (Observed, Chao1), '
          "and diversity weighing evenness (Shannon, Simpson).</p>",
          "<p>Result: A comparison between groups (Wilcoxon test) needs two or more samples per group and is not "
          "made within a single-sample section.</p>", "<p><b>Estimate richness</b></p>"]
    a = alpha_r.get(s) or run.alpha[s]
    if not reads_ok:
        o.append('<p class="note">Counts are ppm, not reads: Chao1 is not given.</p>')
    o.append(_table(["Sample_ID", "Sample_name", "Observed", "Chao1", "se.chao1", "Shannon", "Simpson"],
                    [[e(s), e(s)] + [("—" if (k in ("Chao1", "se.chao1") and not reads_ok) else f"{float(a[k]):.2f}")
                                     for k in ("Observed", "Chao1", "se.chao1", "Shannon", "Simpson")]], "num"))
    o += ["<p>Please see more results in the Excel file, which includes the taxonomic profiles"
          + ("" if emu else " and the sequence of each ASV") + ".</p>", _xlsx_cap(img, rel, job_label, i)]
    return o


def _ont_raw(run: AD.RunData, upload_dir: Path | None, s: str) -> list[Path]:
    """Raw reads of an ONT sample: the pipeline's merged file (all chunk files of the barcode),
    else every upload file the manifest maps to the sample, else a file named after it."""
    m = run.dir / "merged_reads"
    names = [s] + ([safe(s)] if _alias_ok(s, run.peer_names) and safe(s) != s else [])
    for n in names:
        for ext in (".fastq.gz", ".fq.gz", ".fastq"):
            if (m / f"{n}{ext}").exists():
                return [m / f"{n}{ext}"]
    if upload_dir and Path(upload_dir).is_dir():
        man = Path(upload_dir) / "sample_manifest.json"
        if man.exists():
            try:
                rows = json.loads(man.read_text())
                for n in _upload_names(run.dir, s) + names[1:]:
                    fs = [Path(upload_dir) / r[k] for r in rows if r.get("sample") == n
                          for k in ("file1", "file2") if r.get(k) and (Path(upload_dir) / r[k]).exists()]
                    if fs:
                        return fs
            except Exception:
                pass
        r1, _ = _find_reads(upload_dir, s, run.peer_names, run.dir)
        if r1:
            return [r1]
    return []


def _filtered(run: AD.RunData, s: str) -> tuple:
    if getattr(run, "engine", "") == "shotgun":        # what Kraken 2 was given: after QC and host removal
        import shotgun_package
        return tuple(shotgun_package.clean_reads(run.dir, s))
    if run.kind == "emu":
        names = [s] + ([safe(s)] if _alias_ok(s, run.peer_names) and safe(s) != s else [])
        for sub in ("chimera_filtered", "trimmed", "qc_filtered"):
            for n in names:
                q = run.dir / sub / f"{n}.fastq.gz"
                if q.exists():
                    return (q,)
        return ()
    if getattr(run, "engine", "") == "pacbio":         # pacbio_pipeline.R: one read file, Filtered/<s>_filt
        return tuple(q for q in (run.dir / "Filtered" / f"{s}_filt.fastq.gz",) if q.exists())
    return tuple(q for q in (run.dir / "filtered" / f"{s}_F_filt.fastq.gz", run.dir / "filtered" / f"{s}_R_filt.fastq.gz")
                 if q.exists())


def _build_one(run: AD.RunData, upload_dir: Path | None, out: Path, tools: dict, formats, job_label: str,
               all_book: bool) -> dict:
    """One report (Word / PDF / HTML) and its SampleN_ folders for every sample of `run`."""
    out.mkdir(parents=True, exist_ok=True)
    work = out / "_work"
    work.mkdir(exist_ok=True)
    folders, jobs = {}, []
    unit = "taxon" if run.kind == "emu" else "ASV"
    if not run.counts_are_reads:
        unit = "ppm"
    for i, s in enumerate(run.samples, 1):
        folder = f"Sample{i}_{safe(s)}"
        folders[s] = folder
        img = out / folder / "Images_and_Outfiles"
        for sub in ("Taxonomic profiles/outfiles", "Heatmap", "Krona plot", "Rarefaction curves"):
            (img / sub).mkdir(parents=True, exist_ok=True)
        raw = _find_reads(upload_dir, s, run.peer_names, run.dir) if run.kind != "emu" else ()
        filt = _filtered(run, s)
        fr = out / folder / "filtered_reads"
        fr.mkdir(exist_ok=True)
        for q in filt:
            try:
                os.link(q, fr / q.name)
            except OSError:
                shutil.copy(q, fr / q.name)
        _write_outfiles(run, s, img / "Taxonomic profiles" / "outfiles")
        _prepare(run, s, work / str(i), raw, filt)
        jobs.append([str(work / str(i)), str(img), s, unit])
        try:
            import amplicon_excel as AX
            AX.write_sample(img / f"{job_label}_sample{i}.xlsx", run, s)
        except ImportError:
            pass
    if all_book and len(run.samples) > 1:
        try:
            import amplicon_excel as AX
            AX.write_all(out / f"{job_label}_all_samples.xlsx", run)
        except ImportError:
            pass
    # figures (R) and Krona
    with open(work / "jobs.tsv", "w", newline="") as fh:
        csv.writer(fh, delimiter="\t").writerows(jobs)
    rs = _tool(tools, "Rscript")
    if rs:
        log = out.parent / f"{out.name}.plots.log"     # beside the package, never inside it
        try:
            pr = subprocess.run([rs, str(RSCRIPT), "--jobs", str(work / "jobs.tsv")], capture_output=True, text=True,
                                timeout=3 * 3600)
            log.write_text((pr.stdout or "") + (pr.stderr or ""))
        except subprocess.TimeoutExpired:
            log.write_text("custom_report_plots.R stopped after 3 hours\n")  # missing figures: "Figure not available"
        except OSError as ex:
            log.write_text(f"custom_report_plots.R could not run: {ex}\n")
    kt = _tool(tools, "ktImportText")
    for wd, img, s, _u in jobs:
        html_out = Path(img) / "Krona plot" / "SampleID-krona.html"
        if kt:
            try:
                subprocess.run([kt, "-o", str(html_out), f"{Path(wd) / 'krona.tsv'},{s}"], capture_output=True,
                               timeout=600)
            except subprocess.TimeoutExpired:
                pass
        if not html_out.exists():
            html_out.write_text("<!doctype html><meta charset=utf-8><title>" + e(s) + "</title><body style='text-align:center;"
                                "font-family:sans-serif'><h3>" + e(s) + " — taxonomy (KronaTools not installed: still "
                                "image)</h3>" + _fig(Path(img) / "Krona plot" / "krona_static.png", 20) + "</body>")
    # read QC: FastQC / fastp on paired Illumina reads; read statistics (+ NanoPlot) on ONT reads
    qc = {}
    for i, s in enumerate(run.samples, 1):
        q = {}
        if run.kind == "emu":
            fs = _ont_raw(run, upload_dir, s)
            if fs:
                q["stats"] = Q.read_stats(fs)
                q["nanoplot"] = Q.nanoplot(fs, out / folders[s] / "Images_and_Outfiles" / "NanoPlot",
                                           _tool(tools, "NanoPlot"))
            else:
                q["missing"] = True
        else:
            r1, r2 = _find_reads(upload_dir, s, run.peer_names, run.dir)
            if r1:
                q["fastqc"] = Q.fastqc([x for x in (r1, r2) if x], work / str(i) / "fastqc", _tool(tools, "fastqc"))
                q["fastp"] = Q.fastp_check(r1, r2, work / str(i) / "fastp", _tool(tools, "fastp"))
            else:
                q["missing"] = True
        qc[s] = q
    plots, alpha_r = {}, {}
    for wd, img, s, _u in jobs:
        try:
            plots = {**plots, **json.loads((Path(wd) / "plots_info.json").read_text())}
        except Exception:
            pass
        ap = Path(wd) / "alpha.tsv"
        if ap.exists():
            with open(ap) as fh:
                r = next(csv.DictReader(fh, delimiter="\t"), None)
                if r:
                    alpha_r[s] = r
    _, ref_text = _tax_text(run)
    body = _cover(run, len(run.samples), ref_text)
    for i, s in enumerate(run.samples, 1):
        body += _sample_block(run, i, s, folders[s], out / folders[s] / "Images_and_Outfiles", qc[s], plots, alpha_r,
                              job_label)
    body += ['<h2>References</h2><ol class="files">' + "".join(f"<li>[{k}] {e(r)}</li>"
                                                              for k, r in enumerate(_refs(run, ref_text), 1))
             + "</ol>"]
    doc = ("<!doctype html><html><head><meta charset=\"utf-8\"><title>Custom Metagenomic Sequencing Report</title>"
           f"<style>{CSS}</style></head><body>" + "\n".join(body) + "</body></html>")
    res = {"samples": run.samples, "folders": folders}
    import u2bio as _U2                   # U2Bio orders: U2Bio's letterhead (the order set by the caller)
    raw, doc = doc, _U2.brand(doc, "amplicon")
    hp = out / f"{job_label}_report.html"
    hp.write_text(doc, encoding="utf-8")
    res["html"] = str(hp)
    if "pdf" in formats:
        try:
            from weasyprint import HTML as _WH
            _WH(string=doc, base_url=str(out)).write_pdf(str(out / f"{job_label}_report.pdf"))
            res["pdf"] = str(out / f"{job_label}_report.pdf")
        except Exception as ex:
            res["pdf_error"] = str(ex)
    if "docx" in formats:
        try:
            import docx_export
            docx_export.html_to_docx(_U2.brand(raw, "amplicon", word=True), out / f"{job_label}_report.docx",
                                     title="Custom Metagenomic Sequencing Report")
            res["docx"] = str(out / f"{job_label}_report.docx")
        except Exception as ex:
            res["docx_error"] = str(ex)
    shutil.rmtree(work, ignore_errors=True)
    return res


def build(run_dir: Path, upload_dir: Path | None, out_dir: Path, tools: dict | None = None,
          formats=("html", "pdf", "docx"), job_label: str = "report", samples=None, split: bool = False) -> dict:
    """Customer report of a finished run.

    samples: the samples to report (default: all). split=False: one report holding them.
    split=True: one package per sample, each built from a view of the run that holds only
    that sample (amp_data.RunData.only) and named after it — for samples of different
    customers. A ValueError names a sample that is not in the run."""
    tools = dict(tools or {})
    run = AD.load_run(Path(run_dir))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    sel = list(dict.fromkeys(samples)) if samples else list(run.samples)
    if not split:
        sub = run.subset(sel) if samples else run
        res = _build_one(sub, upload_dir, out, tools, formats, safe(job_label), all_book=True)
        res["zip"] = shutil.make_archive(str(out.parent / f"{out.name}"), "zip", root_dir=str(out))
        (out / "report_info.json").write_text(json.dumps({k: v for k, v in res.items() if k != "folders"}, indent=1))
        return res
    views = [run.only(s) for s in sel]                 # refuses an unknown sample before any work
    packages = []
    for s, one in zip(sel, views):
        name = safe(s)
        if sum(1 for x in run.samples if safe(x) == name) > 1:   # "A 1" / "A_1": keep packages apart
            name = f"{name}_{run.samples.index(s) + 1}"
        d = out / f"{name}_customer_report"
        shutil.rmtree(d, ignore_errors=True)
        r = _build_one(one, upload_dir, d, tools, formats, name, all_book=False)
        z = shutil.make_archive(str(d), "zip", root_dir=str(d))
        packages.append({"sample": s, "dir": str(d), "zip": z, "html": r.get("html"),
                         **{k: v for k, v in r.items() if k.endswith("_error")}})
    outer = out.parent / f"{out.name}.zip"
    with zipfile.ZipFile(outer, "w", zipfile.ZIP_STORED) as zf:
        for pk in packages:
            zf.write(pk["zip"], Path(pk["zip"]).name)
    res = {"samples": sel, "split": True, "packages": packages, "zip": str(outer)}
    for pk in packages:
        for k, v in pk.items():
            if k.endswith("_error"):
                res.setdefault(k, f"{pk['sample']}: {v}")
    (out / "report_info.json").write_text(json.dumps(res, indent=1))
    return res
