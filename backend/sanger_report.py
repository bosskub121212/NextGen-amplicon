#!/usr/bin/env python3
"""Sanger identification / phylogeny reports (sanger_pipeline.py results).

build_html(out_dir, …)            the whole run: QC, merging, BLAST, trees, methods
build_sample_html(out_dir, sid, …) one sample: the customer 'MOLECULAR IDENTIFICATION REPORT'
"""
from __future__ import annotations

import json
import re
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from report_builder import ACC, INK, MUT, STOP, WARN, _css, _tbl, esc, fmt  # noqa: E402

GOOD = "#2E6B46"
REFS = {
    "mafft": "Katoh K, Standley DM. (2013). MAFFT multiple sequence alignment software version 7. Molecular Biology and Evolution 30:772–780.",
    "iqtree": "Minh BQ, Schmidt HA, Chernomor O, et al. (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Molecular Biology and Evolution 37:1530–1534.",
    "modelfinder": "Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. Nature Methods 14:587–589.",
    "ufboot": "Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. (2018). UFBoot2: improving the ultrafast bootstrap approximation. Molecular Biology and Evolution 35:518–522.",
    "blast": "Camacho C, Coulouris G, Avagyan V, et al. (2009). BLAST+: architecture and applications. BMC Bioinformatics 10:421.",
    "genbank": "Sayers EW, Cavanaugh M, Clark K, et al. (2024). GenBank 2024 update. Nucleic Acids Research 52:D134–D137.",
    "kim2014": "Kim M, Oh HS, Park SC, Chun J. (2014). Towards a taxonomic coherence between average nucleotide identity and 16S rRNA gene sequence similarity for species demarcation of prokaryotes. IJSEM 64:346–351.",
    "vu2019": "Vu D, Groenewald M, de Vries M, et al. (2019). Large-scale generation and analysis of filamentous fungal DNA barcodes boosts coverage for kingdom fungi and reveals thresholds for fungal species and higher taxon delimitation. Studies in Mycology 92:135–154.",
}


def pct(v, d=1) -> str:
    try:
        return f"{float(v):.{d}f}%"
    except (TypeError, ValueError):
        return "—"


def ital(sp: str) -> str:
    if not sp:
        return "—"
    w = sp.split()
    if w[0].lower() == "uncultured":
        return esc(w[0]) + " " + f"<i>{esc(' '.join(w[1:]))}</i>"
    if len(w) > 1 and w[1] in ("sp.", "cf.", "aff."):
        return f"<i>{esc(w[0])}</i> {esc(' '.join(w[1:]))}"
    n = 4 if len(w) >= 4 and w[2] in ("subsp.", "var.", "pv.") else 2
    return f"<i>{esc(' '.join(w[:n]))}</i>" + (" " + esc(" ".join(w[n:])) if len(w) > n else "")


def short_call(idn: dict) -> str:
    """Species in italics; ties between species shown as 'Genus sp.'; anything else as text."""
    lvl = idn.get("level", "")
    if lvl == "species":
        return ital(idn.get("call"))
    if lvl == "species (ambiguous)" and idn.get("genus"):
        return ital(idn["genus"] + " sp.")
    if lvl == "genus":
        return ital(idn.get("call"))
    return esc(idn.get("call") or "—")


def badge(st: str) -> str:
    col = {"PASS": GOOD, "WARNING": WARN, "FAIL": STOP}.get((st or "").split()[0] if st else "", MUT)
    return f'<b style="color:{col}">{esc(st or "—")}</b>'


def load(out_dir) -> dict:
    return json.loads((Path(out_dir) / "sanger_results.json").read_text())


def _svg(path: Path, width_mm: int = 170) -> str:
    try:
        s = path.read_text()
    except OSError:
        return ""
    # an explicit height: WeasyPrint gives an SVG with height:auto the height of the whole page,
    # which put every chromatogram on a page of its own
    m = re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"', s)
    hm = width_mm * float(m.group(2)) / float(m.group(1)) if m and float(m.group(1)) else None
    style = f"width:{width_mm}mm;height:{hm:.1f}mm" if hm else f"width:{width_mm}mm;height:auto"
    s = re.sub(r'width="[\d.]+" height="[\d.]+"', f'style="{style};display:block"', s, count=1)
    return s


def _kpis(items) -> str:
    return '<div class="kpis">' + "".join(
        f'<div class="kpi"><div class="v">{v}</div><div class="l">{esc(l)}</div></div>' for v, l in items) + "</div>"


def id_sentence(r: dict) -> str:
    idn = r.get("identification") or {}
    top = idn.get("top") or {}
    lvl = idn.get("level", "")
    if not top:
        return "No identification: " + esc(idn.get("call") or "BLAST not run") + "."
    base = (f"Best match {ital(top['species'])}{(' ' + esc(top['strain'])) if top.get('strain') else ''} "
            f"(<span class='mono'>{esc(top['accession'])}</span>), {top['pident']:.2f} % identity over "
            f"{top['query_coverage']:.0f} % of the sequence. ")
    sp_t, ge_t = idn.get("species_threshold"), idn.get("genus_threshold")
    if idn.get("minority_matches"):
        base += ("Also matched at the same identity: " + ", ".join(ital(x) for x in idn["minority_matches"][:3])
                 + " — a minority of records outside the genus, most likely mislabelled or reclassified. ")
    if lvl == "species":
        return base + f"Identified as <b>{ital(idn['call'])}</b> (≥ {sp_t} % identity)."
    if lvl == "species (ambiguous)":
        return base + (f"Several species match equally well (within 0.5 %): {', '.join(ital(s) for s in idn.get('tied_species', [])[:5])} "
                       f"— this locus does not separate them; reported at genus level as <b>{ital(idn['genus'] + ' sp.')}</b>.")
    if lvl == "genus":
        return base + (f"Below the species threshold ({sp_t} %) but above the genus threshold ({ge_t} %): "
                       f"<b>{ital(idn['call'])}</b>.")
    if lvl.startswith("genus (ambiguous)"):
        return base + f"Matches in several genera: {esc(idn['call'])}."
    return base + f"Below the genus threshold ({ge_t} %): not identified to genus; possibly a taxon missing from the database."


def _reads_table(r: dict) -> str:
    rows = []
    for d in ("F", "R"):
        q = r.get(f"{d}_qc") or {}
        if not q:
            continue
        rows.append([d, f"<span class='mono'>{esc(q.get('file', ''))}</span>", badge(q.get("status")),
                     fmt(q.get("raw_length")), fmt(q.get("trimmed_length")), f"{q.get('mean_q', 0):.1f}",
                     pct(q.get("q20_percent")), pct(q.get("n_percent"), 2), pct(q.get("secondary_peak_percent"), 2),
                     esc("" if q.get("reason") == "PASS" else q.get("reason", ""))])
    return _tbl(["", "File", "QC", "Called", "Trimmed", "Mean Q", "≥Q20", "N", "2nd peaks", "Note"], rows,
                "Ends trimmed until a 20-base window reaches mean Q20. '2nd peaks': called bases where another "
                "dye peaks at ≥ 33 % of the called one — a mixed template or heterozygous site when frequent.")


def section_sample(r: dict, out: Path, idx: int) -> str:
    o = [f'<h2 class="pbreak">{idx}. {esc(r["sample"])} — {esc(r["locus"])}</h2>']
    idn = r.get("identification") or {}
    m = r.get("merge") or {}
    o.append(_kpis([(badge(r.get("qc_status")), "QC"), (fmt(r.get("consensus_length")) + " bp", "consensus"),
                    (esc(r.get("assembly_status", "").split(" ")[0].replace("_", " ").lower()), "assembly"),
                    (short_call(idn), idn.get("level") or "identification")]))
    if r.get("warnings"):
        o.append('<div class="note"><b>Check:</b><ul>' + "".join(f"<li>{esc(w)}</li>" for w in r["warnings"]) + "</ul></div>")
    o.append("<h3>Chromatograms</h3>")
    o.append(_reads_table(r))
    sd = out / "samples" / r["id"]
    for d in ("F", "R"):
        for nm in (f"chromatogram_{d}.svg", f"chromatogram_{d}_detail.svg"):
            s = _svg(sd / nm)
            if s:
                o.append(f'<figure style="margin:2mm 0">{s}</figure>')
    if m:
        o.append("<h3>Forward + reverse</h3>")
        o.append(f"<p>Overlap {fmt(m.get('overlap_length'))} bp at {m.get('overlap_identity', 0):.2f} % identity "
                 f"({m.get('overlap_mismatches', 0)} mismatches, {m.get('overlap_gaps', 0)} gap positions); "
                 f"{m.get('consensus_conflicts', 0)} disagreement(s) resolved by base quality (equal quality → N). "
                 f"Reverse read {esc(m.get('reverse_orientation_used', '').replace('_', ' ').lower())}. "
                 f"Consensus: {fmt(r.get('consensus_length'))} bp, {r.get('consensus_n_percent', 0)} % N.</p>")
    if r.get("consensus"):
        c = r["consensus"]
        o.append('<pre class="mono" style="font-size:7pt;white-space:pre-wrap;word-break:break-all">&gt;'
                 + esc(r["id"]) + "\n" + "\n".join(c[i:i + 90] for i in range(0, len(c), 90)) + "</pre>")
    o.append("<h3>Identification (BLAST)</h3>")
    o.append(f"<p>{id_sentence(r)}</p>")
    hits = r.get("hits") or []
    if hits:
        rows = [[f"<span class='mono'>{esc(h['accession'])}</span>", ital(h["species"]) + (f" {esc(h['strain'])}" if h.get("strain") else "")
                 + (' <sup>T</sup>' if h.get("type_material") else ""),
                 pct(h["pident"], 2), f"{h['query_coverage']:.0f}%", f"{h['alignment_length']}", f"{h['evalue']:.0e}",
                 f"{h['bitscore']:.0f}"] for h in hits[:12]]
        o.append(_tbl(["Accession", "Organism", "Identity", "Cover", "Aln", "E", "Bits"], rows,
                      f"Top {min(12, len(hits))} of {len(hits)} hits; all in samples/{esc(r['id'])}/Alignment-Descriptions.csv. "
                      "ᵀ = type material."))
    return "".join(o)


def section_tree(name: str, t: dict, out: Path, brief: bool = False) -> str:
    """A tree with its caption and reference table; brief: a heading and the figure only (several
    to a page — one tree per sample makes 27 trees for a 27-sample order; the references are in
    the workbook's Tree_References sheet and Tree/post_alignment_qc.csv)."""
    o = [f'<h3 style="break-inside:avoid">Phylogeny — {esc(name)}</h3>' if brief
         else f'<h2 class="pbreak">Phylogeny — {esc(name)}</h2>']
    if t.get("status") != "ok":
        return "".join(o) + f'<p class="dim">No tree: {esc(t.get("status"))}.</p>'
    from sanger_pipeline import slug
    s = _svg(out / "Tree" / slug(name) / "tree.svg")
    og = t.get("n_outgroup", 0)
    o.append(f'<figure>{s}<figcaption>Maximum-likelihood tree of {t.get("n_queries")} sample(s) and '
             f'{t.get("n_references")} reference sequence(s){f" with {og} outgroup" if og else ""}: MAFFT alignment '
             f'trimmed to the region the samples cover ({fmt(t.get("alignment_length"))} positions), IQ-TREE with '
             f'the model chosen by ModelFinder ({esc(t.get("model") or "—")}), 1,000 ultrafast bootstrap and SH-aLRT '
             f'replicates. Purple circles: UFBoot support (value shown when ≥ 50). Samples in orange; ᵀ type material. '
             + ("Rooted on the outgroup." if og else "Unrooted analysis, drawn midpoint-rooted.")
             + "</figcaption></figure>")
    if brief:
        return '<div style="break-inside:avoid">' + "".join(o) + "</div>"
    refs = t.get("references") or []
    if refs:
        inn = set((t.get("labels") or {}).keys())
        rows = [[f"<span class='mono'>{esc(h['accession'])}</span>",
                 ital(h.get("species")) + (f" {esc(h.get('strain'))}" if h.get("strain") else "")
                 + (" <sup>T</sup>" if h.get("type_material") else ""),
                 esc({"BLAST": "BLAST hit", "requested": "requested", "outgroup": "outgroup"}.get(h.get("source"), h.get("source", ""))),
                 pct(h.get("pident"), 2) if h.get("pident") is not None else "—",
                 "yes" if h.get("id") in inn else "<span style='color:%s'>removed</span>" % STOP]
                for h in refs]
        o.append(_tbl(["Accession", "Reference", "Source", "BLAST identity", "In tree"], rows,
                      "Removed: below the identity / coverage floor against the samples after alignment "
                      "(post_alignment_qc.csv)."))
    if t.get("missing"):
        o.append("<p class='dim' style='font-size:8pt'>Not retrieved: " + "; ".join(
            f"{esc(m['accession'])} ({esc(m['why'])})" for m in t["missing"]) + ".</p>")
    return "".join(o)


def build_html(out_dir, title=None, company: str = "", app: str = "NextGen-Amplicon", subtitle=None,
               samples=None, order_id: str = "", detail: bool = True) -> str:
    """The run report. detail=False: summary, trees, methods and references only — no per-sample
    chromatogram pages (the order summary of the customer delivery; the full one runs to ~5 pages
    per sample × locus)."""
    out = Path(out_dir)
    D = load(out)
    S, rs, trees = D["summary"], D["samples"], D.get("trees") or {}
    if samples:
        want = set(samples)
        rs = [r for r in rs if r["id"] in want or r["sample"] in want]
        if not rs:
            raise ValueError("none of the chosen samples is in this run")
        trees = {k: v for k, v in trees.items() if set(v.get("samples", [])) & {r["id"] for r in rs}}
    title = title or "Sanger sequencing — identification and phylogeny"
    job = order_id or S.get("job_name") or out.name
    if S.get("app_version") and " v" not in app:
        app = f"{app} v{S['app_version']}"
    ok = [r for r in rs if r.get("consensus")]
    sp = sum(1 for r in ok if (r.get("identification") or {}).get("level") == "species")
    body = [f'<div class="eyebrow">{esc(job)} &middot; Sanger &middot; {esc(S.get("timestamp", "")[:10])}</div>',
            f"<h1>{esc(title)}</h1>",
            f'<p class="sub">{esc(subtitle) + " · " if subtitle else ""}{len(rs)} sample × locus · '
            f'{S.get("n_files", 0)} chromatograms · {esc((S.get("blast") or {}).get("label") or "BLAST not run")}</p>',
            _kpis([(f"{len(ok)}/{len(rs)}", "consensus built"), (str(sp), "species-level IDs"),
                   (str(sum(1 for r in rs if r.get("qc_status") == "PASS")), "QC pass"),
                   (str(sum(1 for t in trees.values() if t.get("status") == "ok")), "trees")])]
    rows = []
    for r in rs:
        idn = r.get("identification") or {}
        top = idn.get("top") or {}
        rows.append([f"<b>{esc(r['sample'])}</b>", esc(r["locus"]), badge(r.get("qc_status")),
                     esc(r.get("assembly_status", "").replace("_", " ").lower()), fmt(r.get("consensus_length")),
                     short_call(idn)
                     + (f"<br><span class='dim' style='font-size:7pt'>{esc(idn.get('level', ''))}"
                        + (": " + esc(", ".join(idn.get("tied_species", [])[:4])) if idn.get("level") == "species (ambiguous)" else "")
                        + "</span>" if idn.get("level") else ""),
                     pct(top.get("pident"), 2) if top else "—",
                     f"<span class='mono'>{esc(top.get('accession', '—'))}</span>"])
    body.append("<h2>Summary</h2>")
    body.append(_tbl(["Sample", "Locus", "QC", "Assembly", "Length", "Identification", "Identity", "Top hit"], rows,
                     "Identification from the BLAST top hit with locus thresholds (see Methods); ties between "
                     "species within 0.5 % identity are reported at genus level."))
    gen = [w for w in S.get("warnings", []) if not w.startswith("[")]
    if gen:
        body.append('<div class="note"><b>Run notes:</b><ul>' + "".join(f"<li>{esc(w)}</li>" for w in gen) + "</ul></div>")
    # a tree of one sample goes with that sample (full report) or into one compact Phylogeny section
    # (summary); trees of several samples (one per locus) keep a section of their own
    own = {n for n, t in trees.items() if len(t.get("samples") or []) == 1}
    for i, r in enumerate(rs if detail else [], 1):
        body.append(section_sample(r, out, i))
        if r.get("tree") in own:
            body.append(section_tree(r["tree"], trees[r["tree"]], out, brief=True))
    if not detail and own:
        body.append('<h2 class="pbreak">Phylogeny — one tree per sample</h2>'
                    "<p class='dim' style='font-size:8pt'>References of each tree: workbook sheet Tree_References and "
                    "Tree/post_alignment_qc.csv in the sample's folder.</p>")
        for name in [r.get("tree") for r in rs if r.get("tree") in own]:
            body.append(section_tree(name, trees[name], out, brief=True))
    for name, t in trees.items():
        if name not in own:
            body.append(section_tree(name, t, out))
    P = S.get("parameters", {})
    tv = S.get("tools", {})
    iq = tv.get("iqtree3") or tv.get("iqtree2") or tv.get("iqtree") or ""
    body.append('<h2 class="pbreak">Methods</h2>')
    body.append(
        "<p><b>Read QC.</b> Base calls, quality values and the four dye traces were read from each .ab1 file. "
        f"Both ends were trimmed until a {P.get('END_WINDOW', 20)}-base window reached a mean quality of "
        f"Q{P.get('END_WINDOW_MEAN_Q', 20)}. A read passed with ≥ {P.get('MIN_TRIMMED_LENGTH')} bp after trimming, "
        f"mean Q ≥ {P.get('MIN_MEAN_Q')}, ≥ {P.get('MIN_Q20_PERCENT')} % of bases ≥ Q20 and ≤ {P.get('MAX_N_PERCENT')} % N; "
        f"more than {P.get('MAX_SECONDARY_PEAK_PERCENT')} % of bases with a secondary peak (≥ "
        f"{int(100 * P.get('SECONDARY_PEAK_RATIO', 0.33))} % of the called peak) flags a mixed template.</p>"
        "<p><b>Consensus.</b> The reverse read was reverse-complemented and aligned to the forward read with an "
        "overlap (end-gap-free) alignment. In the overlap, agreeing bases were kept; disagreements went to the base "
        f"with ≥ {P.get('QUALITY_ADVANTAGE')} quality points more, otherwise N. A pair was merged when the overlap was ≥ "
        f"{P.get('MIN_OVERLAP')} bp with ≥ {P.get('MIN_OVERLAP_IDENTITY')} % identity and ≤ "
        f"{P.get('MAX_OVERLAP_GAP_PERCENT')} % gaps; otherwise the better read was used alone.</p>"
        f"<p><b>Identification.</b> {esc((S.get('blast') or {}).get('label') or 'BLAST')}, E ≤ {P.get('EVALUE')}, "
        f"up to {P.get('MAX_BLAST_HITS')} hits; uncultured / environmental records were not used for the call. The "
        "top hit (highest bit score) was taken at species level when its identity reached the species threshold "
        f"over ≥ {P.get('MIN_ID_COVERAGE')} % of the sequence — 98.65 % for 16S rRNA (Kim et al. 2014), 98.41 % for "
        f"ITS (Vu et al. 2019), else {P.get('SPECIES_IDENTITY')} % — and at genus level above 94.5 % (16S), 94.3 % (ITS) "
        f"or {P.get('GENUS_IDENTITY')} %. When other species matched within 0.5 % identity the result is reported at "
        "genus level with the competing species named. A single gene identifies a species only as far as the locus "
        "resolves it.</p>"
        "<p><b>Phylogeny.</b> References: the closest BLAST hits of the samples (identity ≥ "
        f"{P.get('TREE_MIN_IDENTITY')} %, coverage ≥ {P.get('TREE_MIN_QUERY_COVERAGE')} %, at most "
        f"{P.get('TREE_MAX_PER_SPECIES')} per species, type material first, up to {P.get('TREE_REFERENCE_COUNT')}) and "
        "the accession numbers requested, retrieved from NCBI Nucleotide over the region the samples cover. Alignment: "
        f"MAFFT{(' ' + esc(tv.get('mafft'))) if tv.get('mafft') else ''} (--auto --adjustdirection), trimmed to the "
        f"samples' span; references below {P.get('REF_MIN_IDENTITY')} % identity or {P.get('REF_MIN_COVERAGE')} % "
        f"coverage of that span removed and the alignment repeated. Tree: IQ-TREE{(' ' + esc(iq)) if iq else ''}, "
        f"ModelFinder Plus (BIC), {P.get('UFBOOT')} ultrafast bootstrap and {P.get('ALRT')} SH-aLRT replicates; "
        "rooted on the outgroup when one was given, otherwise drawn midpoint-rooted.</p>")
    body.append("<h3>Files delivered</h3><ul>"
                "<li><span class='mono'>Sanger_QC_Merge_Results.xlsx</span> — sample summary, read QC, BLAST hits, "
                "tree references, parameters</li>"
                "<li><span class='mono'>consensus_sequences.fasta</span> — all consensus sequences</li>"
                "<li><span class='mono'>samples/&lt;sample&gt;/</span> — consensus FASTA, chromatograms (SVG / PNG), "
                "Alignment-Descriptions.csv (BLAST)</li>"
                "<li><span class='mono'>Tree/&lt;locus&gt;/</span> — alignment, IQ-TREE output, Newick with support, "
                "tree figure, post-alignment QC, README</li></ul>")
    body.append("<h3>References</h3><ol style='font-size:7.5pt'>" + "".join(f"<li>{esc(v)}</li>" for v in REFS.values()) + "</ol>")
    css = _css(app, company, f"{job} · Sanger")
    return (f'<!DOCTYPE html><html><head><meta charset="utf-8"><title>{esc(title)}</title>'
            f'<style>{css}\n@media screen {{ body {{ max-width: 190mm; margin: 10mm auto; padding: 0 6mm; }} }}'
            f'</style></head><body>' + "\n".join(body) + "</body></html>")


LOCUS_LONG = {   # 'Target: … | Date' line and the figure caption
    "ITS": ("ITS Gene", "the internal transcribed spacer (ITS) region"),
    "16S": ("16S rRNA Gene", "the 16S rRNA gene"),
    "18S": ("18S rRNA Gene", "the 18S rRNA gene"),
    "28S": ("28S rRNA (LSU) Gene", "the large-subunit (28S) rRNA gene"),
    "LSU": ("LSU rRNA Gene", "the large-subunit (LSU) rRNA gene"),
    "COI": ("COI Gene", "the cytochrome c oxidase subunit I (COI) gene"),
    "COX1": ("COI Gene", "the cytochrome c oxidase subunit I (COI) gene"),
    "rbcL": ("rbcL Gene", "the rbcL gene (ribulose-1,5-bisphosphate carboxylase large subunit)"),
    "matK": ("matK Gene", "the matK gene (maturase K)"),
    "trnH-psbA": ("trnH-psbA Region", "the trnH-psbA intergenic spacer"),
    "tef1": ("TEF1-α Gene", "the translation elongation factor 1-α (TEF1-α) gene"),
    "TEF1": ("TEF1-α Gene", "the translation elongation factor 1-α (TEF1-α) gene"),
    "rpb2": ("RPB2 Gene", "the RNA polymerase II second largest subunit (RPB2) gene"),
    "tub2": ("β-tubulin Gene", "the β-tubulin gene"),
}


def locus_long(locus: str) -> tuple[str, str]:
    l = (locus or "").strip()
    for k in (l, l.split()[0] if l else ""):
        if k in LOCUS_LONG:
            return LOCUS_LONG[k]
    return (f"{l} Gene" if l else "—"), (f"the {l} region" if l else "the target region")


CUSTOMER_CSS = """
@page { size: A4; margin: 18mm 20mm 18mm 20mm;
  @top-right { content: "Page " counter(page); font-family: "Liberation Sans", Arial, Helvetica, sans-serif;
               font-size: 10.5pt; color: #000; padding-top: 6mm; } }
* { box-sizing: border-box; }
body { font-family: "Liberation Sans", Arial, Helvetica, "DejaVu Sans", sans-serif; font-size: 10.5pt;
       color: #000; margin: 0; line-height: 1.35; }
.head { text-align: right; margin: 6mm 0 12mm; }
.head .t { color: #0B7A0B; font-size: 20pt; font-weight: 700; line-height: 1.15; }
.head .s { font-size: 10pt; margin-top: 1mm; }
h2 { font-size: 11.5pt; font-weight: 700; text-transform: uppercase; margin: 9mm 0 3mm; break-after: avoid; }
h3 { font-size: 11pt; font-weight: 400; font-style: italic; margin: 8mm 0 3mm; break-after: avoid; }
table { width: 100%; border-collapse: collapse; table-layout: fixed; }
th, td { border: 1px solid #000; padding: 1.4mm 2mm; text-align: center; vertical-align: top; }
table.info th { background: #fff; font-weight: 700; }
table.top th { background: #0B7A0B; color: #fff; font-weight: 700; }
table.top td { font-weight: 700; }
table.blast th { font-weight: 700; font-size: 9pt; }
table.blast td { font-size: 9pt; }
table.blast td.d { font-weight: 700; font-style: italic; }
td.pass { background: #E6F4E6; color: #2E7D32; font-weight: 700; }
td.warn { background: #FFF4E0; color: #B26A00; font-weight: 700; }
td.fail { background: #FDE8E8; color: #B3261E; font-weight: 700; }
a { color: #1F5FBF; font-weight: 700; }
.concl { border: 1px solid #000; background: #F8F8F8; padding: 2.5mm 3mm; margin-top: 9mm; font-size: 10.5pt; }
.note { font-size: 8pt; color: #555; margin-top: 2mm; }
.pb { break-before: page; }
figure { margin: 2mm 0 0; }
figcaption { font-size: 10pt; text-align: justify; margin-top: 4mm; line-height: 1.45; }
pre.fa { border: 1px solid #000; padding: 1.5mm 2.5mm; font-family: "Liberation Mono", "DejaVu Sans Mono", monospace;
         font-size: 9.5pt; line-height: 1.25; margin: 0; white-space: pre-wrap; word-break: break-all; }
i, em { font-style: italic; }
"""


import u2bio as U2                                   # noqa: E402  (U2Bio orders: logo, wording)


def is_u2bio(order_id: str) -> bool:
    """Orders of U2Bio (job name U2BI…) get the U2Bio customer report: logo, the lab's wording."""
    return U2.is_u2bio(order_id)


def u2bio_logo() -> str:
    return U2.logo_uri()


BRAND_CSS = """
table.brand { margin: 2mm 0 12mm; }
table.brand td { border: 0; padding: 0; vertical-align: middle; }
table.brand td.lg { text-align: left; width: 45%; }
table.brand td.lg img { width: 55mm; height: auto; display: block; }
table.brand td.tt { text-align: right; }
table.brand .t { color: #0B7A0B; font-size: 20pt; font-weight: 700; line-height: 1.15; }
table.brand .s { font-size: 10pt; margin-top: 1mm; }
.concl b i, .concl i b { font-size: 10pt; }
"""


def _fasta_name(r: dict, brand: bool) -> str:
    if not brand:
        return r["id"]
    tidy = lambda x: re.sub(r"[^A-Za-z0-9]+", "_", str(x or "")).strip("_")
    return "_".join(x for x in (tidy(r.get("sample")), tidy((r.get("locus") or "").split()[0] if r.get("locus") else ""),
                                "Region") if x)


def _sample_body(D: dict, out: Path, r: dict, order_id: str, brand: bool, word: bool = False) -> str:
    S = D["summary"]
    idn = r.get("identification") or {}
    top = idn.get("top") or {}
    date = datetime.now().strftime("%d %B %Y")
    tgt, longname = locus_long(r.get("locus", ""))
    prim = ", ".join(r.get("primers") or []) or primers_from_files(r).replace(" / ", ", ")
    sp = (top.get("species") or "").split()
    genus = idn.get("genus") or (sp[0] if sp else "")
    lvl = idn.get("level", "")
    species = (idn.get("call") if lvl == "species" else
               f"{genus} sp." if genus and lvl in ("species (ambiguous)", "genus") else "—")
    qc = (r.get("qc_status") or "—").split()[0]
    qcc = {"PASS": "pass", "WARNING": "warn", "FAIL": "fail"}.get(qc, "")
    title = (f'<div class="t">MOLECULAR<br>IDENTIFICATION REPORT</div>'
             f'<div class="s">Target: {esc(tgt)} | Date: {esc(date)}</div>')
    logo = u2bio_logo() if brand else ""
    # Word (docx_export) takes pictures from inline SVG only: the logo goes in one, sized for ~5.5 cm
    img = (f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 179 82" '
           f'width="179" height="82"><image x="0" y="0" width="179" height="82" xlink:href="{logo}" href="{logo}"/></svg>'
           if word else f'<img src="{logo}" alt="U2Bio">')
    head = (f'<table class="brand"><tr><td class="lg">{img}</td>'
            f'<td class="tt">{title}</td></tr></table>' if logo else f'<div class="head">{title}</div>')
    if word:          # Word: no layout table (it squeezes the logo); logo, then the title lines
        head = ((img if logo else "") + "<p><b>MOLECULAR IDENTIFICATION REPORT</b></p>"
                f"<p>Target: {esc(tgt)} | Date: {esc(date)}</p>")
    body = [head,
            "<h2>Sample information</h2>",
            '<table class="info"><tr><th>Order ID</th><th>Sample Name</th><th>Primer Set</th><th>QC STATUS</th></tr>'
            f'<tr><td>{esc(order_id or S.get("job_name") or out.name)}</td><td>{esc(r["sample"])}</td>'
            f'<td>{esc(prim or "—")}</td><td class="{qcc}">{esc(qc)}</td></tr></table>',
            "<h2>Top hit identification</h2>",
            '<table class="top"><tr><th>Genus</th><th>Species</th><th>Strain</th></tr>'
            f'<tr><td>{ital(genus) if genus else "—"}</td><td>{ital(species) if species != "—" else "—"}</td>'
            f'<td>{esc(top.get("strain") or "-")}</td></tr></table>']
    if top:
        acc = top.get("accession", "")
        aln = int(top.get("alignment_length") or 0)
        ident = round(aln * float(top.get("pident") or 0) / 100)
        body += ["<h3>NCBI BLAST Analysis Details</h3>",
                 '<table class="blast"><tr><th style="width:20%">Accession</th><th style="width:30%">Description</th>'
                 '<th>Cov</th><th>Match</th><th>% Id</th></tr>'
                 f'<tr><td><a href="https://www.ncbi.nlm.nih.gov/nucleotide/{esc(acc)}">{esc(acc)}</a></td>'
                 f'<td class="d">{esc(top.get("title", ""))}</td><td>{float(top.get("query_coverage") or 0):.0f}%</td>'
                 f'<td>{ident}/{aln}({(100.0 * ident / aln if aln else 0):.0f}%)</td>'
                 f'<td>{float(top.get("pident") or 0):.2f}%</td></tr></table>']
    body.append(f'<div class="concl"><b>CONCLUSION:</b> {conclusion_u2bio(r) if brand else conclusion(r)}</div>')
    ren = {h["species_submitted"]: h["species"] for h in (r.get("hits") or [])[:20] if h.get("species_submitted")}
    if ren:
        body.append("<div class='note'>Species names follow the current NCBI Taxonomy; GenBank titles keep the name a "
                    "record was submitted under: " + "; ".join(f"{ital(a)} = {ital(b)}" for a, b in list(ren.items())[:4])
                    + ".</div>")
    tname = r.get("tree")
    t = (D.get("trees") or {}).get(tname or "", {})
    body.append('<h2 class="pb">Phylogenetic analysis</h2>')
    if t.get("status") == "ok":
        from sanger_pipeline import slug
        svg = _svg(out / "Tree" / slug(tname) / "tree.svg", 170)
        alone = len(t.get("samples") or []) <= 1
        body.append(f"<figure>{svg}<figcaption><b>Figure 1. Maximum-likelihood phylogenetic tree based on "
                    f"{esc(longname)}.</b> Multiple sequence alignment was performed using MAFFT, followed by "
                    "query-anchored trimming. The phylogenetic tree was inferred using IQ-TREE with the best-fit "
                    f"nucleotide substitution model selected by ModelFinder ({esc(t.get('model') or '—')}). Branch support "
                    "was assessed using 1,000 ultrafast bootstrap (UFBoot) replicates and 1,000 SH-aLRT replicates. Purple "
                    f"circles at internal nodes represent UFBoot support values. The study sample ({esc(r['sample'])}) "
                    + ("is" if alone else "and the other samples of this order are") + " highlighted in orange. "
                    "Branch lengths indicate the estimated number of substitutions per site."
                    + (" The tree is rooted on the outgroup." if t.get("n_outgroup") else
                       " No outgroup was supplied: the tree is unrooted (drawn from its midpoint).")
                    + "</figcaption></figure>")
    else:
        body.append(f"<p>No tree for this sample: {esc(t.get('status') or 'trees were not built')}.</p>")
    if r.get("consensus"):
        c = r["consensus"]
        body.append("<h2>Consensus sequence (FASTA)</h2>")
        body.append('<pre class="fa">&gt;' + esc(_fasta_name(r, brand)) + "\n"
                    + "\n".join(c[i:i + 60] for i in range(0, len(c), 60)) + "</pre>")
    return "\n".join(body)


def _customer_page(title: str, body: str) -> str:
    return (f'<!DOCTYPE html><html><head><meta charset="utf-8"><title>{esc(title)}</title><style>{CUSTOMER_CSS}'
            f'{BRAND_CSS}\n@media screen {{ body {{ max-width: 175mm; margin: 10mm auto; padding: 0 6mm; }} }}'
            f'</style></head><body>' + body + "</body></html>")


def _pick(D: dict, sid: str) -> dict:
    r = next((x for x in D["samples"] if x["id"] == sid or x["sample"] == sid), None)
    if r is None:
        raise ValueError(f"sample {sid} not in this run")
    return r


def build_sample_html(out_dir, sid: str, company: str = "", app: str = "NextGen-Amplicon",
                      order_id: str = "", brand=None) -> str:
    """The customer report of one sample × locus in the lab's layout (Example_result U2BI-180,
    'MOLECULAR IDENTIFICATION REPORT'): page 1 sample information, top hit identification,
    NCBI BLAST details of the top hit and the conclusion; page 2 the sample's own tree and its
    consensus. U2Bio orders (order ID U2BI…, or brand=True) carry the U2Bio logo, the lab's conclusion
    sentence and FASTA name (>PY_02_ITS_Region); other orders are white label. company and app are unused."""
    out = Path(out_dir)
    D = load(out)
    r = _pick(D, sid)
    brand = is_u2bio(order_id) if brand is None else bool(brand)
    return _customer_page(f"Molecular identification — {r['sample']}", _sample_body(D, out, r, order_id, brand))


def customer_samples(out_dir, samples=None) -> list:
    """The sample × locus ids of a customer report, in the run's order (the request form's)."""
    D = load(Path(out_dir))
    rs = D["samples"]
    if samples:
        want = set(samples)
        rs = [r for r in rs if r["id"] in want or r["sample"] in want]
        if not rs:
            raise ValueError("none of the chosen samples is in this run")
    return [r["id"] for r in rs]


def build_customer_html(out_dir, samples=None, order_id: str = "", brand=None, word: bool = False) -> str:
    """Every chosen sample's MOLECULAR IDENTIFICATION REPORT one after the other (for the screen and Word; the
    PDF is made of the samples' own PDFs, so each starts again at Page 1)."""
    out = Path(out_dir)
    D = load(out)
    brand = is_u2bio(order_id) if brand is None else bool(brand)
    parts = [_sample_body(D, out, _pick(D, sid), order_id, brand, word) for sid in customer_samples(out, samples)]
    return _customer_page(f"Molecular identification — {order_id or out.name}",
                          '\n<div class="pb"></div>\n'.join(parts))


def primers_from_files(r: dict) -> str:
    """No request form: the primer part of the file names (54-19-trnH-psbA_F → trnH-psbA_F)."""
    out = []
    for k in ("F_file", "R_file"):
        st = Path(r.get(k) or "").stem
        if not st:
            continue
        smp = str(r.get("sample") or "")
        if smp and st.lower().startswith(smp.lower()):
            st = st[len(smp):].lstrip(" _-.") or st
        out.append(st)
    return " / ".join(out)


def conclusion_u2bio(r: dict) -> str:
    """The lab's sentence ("The sample 'PY-02' matches Geotrichum candidum isolate BUAP-SAM with 99% identity based on
    NCBI database."), plus what the identification is when it does not reach the species."""
    idn = r.get("identification") or {}
    top = idn.get("top") or {}
    if not top:
        return conclusion(r)
    who = esc(top["species"]) + ((" " + esc(top["strain"])) if top.get("strain") else "")
    s = (f"The sample '{esc(r['sample'])}' matches <b><i>{who}</i></b> with {float(top['pident']):.2f}% identity "
         "based on NCBI database.")
    return s if idn.get("level") == "species" else s + " " + _tail(r)


def conclusion(r: dict) -> str:
    idn = r.get("identification") or {}
    top = idn.get("top") or {}
    if not top:
        return f"No reliable identification could be made for sample '{esc(r['sample'])}' ({esc(idn.get('call') or 'no BLAST hit')})."
    who = f"{ital(top['species'])}{(' ' + esc(top['strain'])) if top.get('strain') else ''}"
    s = (f"The sample '{esc(r['sample'])}' matches {who} with {top['pident']:.2f} % identity over "
         f"{top['query_coverage']:.0f} % of the {esc(r['locus'])} sequence (NCBI). ")
    return s + _tail(r)


def _tail(r: dict) -> str:
    """What the sample is identified as, after the top-hit sentence."""
    idn = r.get("identification") or {}
    lvl = idn.get("level", "")
    s = ""
    if lvl == "species":
        return s + f"It is identified as <b>{ital(idn['call'])}</b>."
    if lvl == "species (ambiguous)":
        return s + (f"{', '.join(ital(x) for x in idn.get('tied_species', [])[:4])} match equally well, so the "
                    f"sample is identified as <b>{ital(idn['genus'] + ' sp.')}</b>; another locus is needed to name the species.")
    if lvl == "genus":
        return s + f"The identity is below the species threshold: identified as <b>{ital(idn['call'])}</b>."
    if lvl == "genus (ambiguous)":
        gs = [x.strip() for x in str(idn.get("call", "")).replace("(genus unresolved)", "").split("/") if x.strip()]
        return s + (f"Records of more than one genus ({', '.join(ital(g) for g in gs[:4])}) match equally well, so the "
                    f"genus cannot be decided from {esc(r['locus'])} alone; another locus or a curated reference set "
                    "is needed.")
    return s + (f"The identity is below the genus threshold for {esc(r['locus'])} "
                f"({idn.get('genus_threshold', '')} %); the sample could not be identified reliably.")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--sample", default="")
    a = ap.parse_args()
    html = build_sample_html(a.results, a.sample) if a.sample else build_html(a.results)
    dest = Path(a.results) / (f"report_{a.sample}.html" if a.sample else "sanger_report.html")
    dest.write_text(html, encoding="utf-8")
    print(dest)
