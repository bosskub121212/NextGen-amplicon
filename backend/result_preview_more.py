"""Result previews on the job page for Sanger and WGS runs — the same panel the amplicon runs have
(result_preview.py): per part of Download results, the report's own figures and the tables behind them.

build(run_dir, kind) -> {"sections": [{"key", "title", "summary", "items": [item, ...]}, ...]}
kind: "sanger" (sanger_results.json) or "wgs" (wgs_results.json). Items as in result_preview.py
(svg / table / files / note). Cached in packages/preview_cache_<kind>.json until the results, or
the app version, change. Every section is built on its own: one that fails says so, the others show.
"""
from __future__ import annotations

import base64
import hashlib
import json
import re
from pathlib import Path

from result_preview import _fmt, _svg, _table

MAX_TREES = 40          # Sanger: one tree per sample × locus — every one of a usual order
MAX_CHROM = 2           # Sanger: chromatograms of the first samples only (each SVG carries four traces)


def _key(run_dir: Path, kind: str) -> str:
    try:
        ver = json.loads((Path(__file__).resolve().parent.parent / "version.json").read_text()).get("version", "")
    except Exception:
        ver = ""
    h = hashlib.sha1(f"more1|{kind}|{ver}".encode())
    for f in ("sanger_results.json", "wgs_results.json", "summary.json"):
        p = run_dir / f
        if p.exists():
            st = p.stat()
            h.update(f"{f}|{st.st_size}|{int(st.st_mtime)}".encode())
    return h.hexdigest()


def build(run_dir: Path, kind: str, use_cache: bool = True) -> dict:
    run_dir = Path(run_dir)
    key = _key(run_dir, kind)
    cp = run_dir / "packages" / f"preview_cache_{kind}.json"
    if use_cache and cp.exists():
        try:
            c = json.loads(cp.read_text(encoding="utf-8"))
            if c.get("key") == key:
                return c["preview"]
        except Exception:
            pass
    out = build_sanger(run_dir) if kind == "sanger" else build_wgs(run_dir)
    try:
        cp.parent.mkdir(exist_ok=True)
        cp.write_text(json.dumps({"key": key, "preview": out}), encoding="utf-8")
    except OSError:
        pass
    return out


class _Secs:
    def __init__(self):
        self.out = []

    def add(self, key, title, fn):
        try:
            items, summary = fn()
        except Exception as ex:
            items, summary = [{"kind": "note", "text": f"Not available for this run ({type(ex).__name__}: {ex})"}], ""
        items = [i for i in items if i]
        if items:
            self.out.append({"key": key, "title": title, "summary": summary, "items": items})


def _read_svg(p: Path) -> str:
    try:
        s = p.read_text(encoding="utf-8")
    except OSError:
        return ""
    s = re.sub(r"^<\?xml[^>]*>\s*", "", s)
    return s


def _png_svg(p: Path, width: int = 900) -> str:
    """A PNG as an inline SVG (the panel shows SVG items): the picture, scaled to the panel."""
    try:
        data = p.read_bytes()
    except OSError:
        return ""
    w = h = width
    try:                                   # scaled down for the page (the full map is in the result)
        import io
        from PIL import Image
        with Image.open(p) as im:
            im.thumbnail((width, width))
            w, h = im.size
            buf = io.BytesIO()
            im.save(buf, "PNG", optimize=True)
            data = buf.getvalue()
    except Exception:
        pass
    b64 = base64.b64encode(data).decode()
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">'
            f'<image href="data:image/png;base64,{b64}" width="{w}" height="{h}"/></svg>')


# ══════════════════════════════════════════════════════════════════════════════
#  Sanger
# ══════════════════════════════════════════════════════════════════════════════
def build_sanger(run_dir: Path) -> dict:
    D = json.loads((run_dir / "sanger_results.json").read_text())
    R = D.get("samples") or []
    trees = D.get("trees") or {}
    S = _Secs()

    def summary():
        rows = []
        for r in R:
            idn = r.get("identification") or {}
            top = idn.get("top") or {}
            rows.append([r.get("sample", ""), r.get("locus", ""), r.get("qc_status", ""),
                         _fmt(r.get("consensus_length")), idn.get("call", "") or "—", idn.get("level", ""),
                         f"{float(top['pident']):.2f}%" if top.get("pident") is not None else "—",
                         top.get("accession", "")])
        n_pass = sum(1 for r in R if r.get("qc_status") == "PASS")
        return ([_table("Samples (sample × locus) — U2Bio_Sanger_QC_Merge_Results.xlsx, Sample_Summary",
                        ["Sample", "Locus", "QC", "Consensus bp", "Identification", "Level", "Identity", "Top hit"],
                        rows)], f"{len(R)} sample × locus · {n_pass} QC pass")
    S.add("summary", "Identification", summary)

    def reads():
        rows = []
        for r in R:
            for d in ("F", "R"):
                q = r.get(f"{d}_qc") or {}
                if q:
                    rows.append([q.get("file", ""), r.get("sample", ""), d, q.get("status", ""),
                                 _fmt(q.get("trimmed_length")), f"{q.get('mean_q', 0):.1f}",
                                 f"{q.get('q20_percent', 0):.1f}%", q.get("reason", "")])
        items = [_table("Read QC (each chromatogram) — sheet Read_QC", ["File", "Sample", "Dir.", "QC", "Trimmed bp",
                                                                       "Mean Q", "≥ Q20", "Note"], rows)]
        shown = 0
        for r in R:
            if shown >= MAX_CHROM:
                break
            sd = run_dir / "samples" / r["id"]
            for d in ("F", "R"):
                sv = _read_svg(sd / f"chromatogram_{d}.svg")
                if sv:
                    items.append(_svg(f"{r['sample']} {r['locus']} — {d} chromatogram", sv))
            shown += 1
        if len(R) > MAX_CHROM:
            items.append({"kind": "note", "text": "Chromatograms of every sample are in the full report "
                                                  "(Report/Sanger_Full_Report.pdf of Download results)."})
        return items, f"{len(rows)} chromatograms"
    S.add("reads", "Chromatograms and read QC", reads)

    def trees_():
        from sanger_pipeline import slug
        items, n = [], 0
        for name, t in trees.items():
            if n >= MAX_TREES:
                break
            if t.get("status") != "ok":
                items.append({"kind": "note", "text": f"{name}: {t.get('status', 'no tree')}"})
                continue
            sv = _read_svg(run_dir / "Tree" / slug(name) / "tree.svg")
            if sv:
                items.append(_svg(f"{name} — {t.get('model', '')}, {t.get('n_references', 0)} references", sv))
                n += 1
        ok = sum(1 for t in trees.values() if t.get("status") == "ok")
        return items, f"{ok} tree(s)"
    S.add("trees", "Trees (Tree/ of each sample)", trees_)

    def delivery():
        files = [{"name": f"<order>/{r['id']}/", "size": "Alignment-Descriptions.csv · MOLECULAR IDENTIFICATION "
                                                          "REPORT.pdf · workbook · consensus FASTA · Tree/"} for r in R]
        return ([{"kind": "files", "title": "Download results — one folder per sample × locus, and Report/ "
                                            "(summary, full and every customer report)", "files": files}], "")
    S.add("delivery", "Download results", delivery)
    return {"sections": S.out}


# ══════════════════════════════════════════════════════════════════════════════
#  WGS (bacteria and fungi)
# ══════════════════════════════════════════════════════════════════════════════
def build_wgs(run_dir: Path) -> dict:
    import wgs_report as WR
    R = [r for r in json.loads((run_dir / "wgs_results.json").read_text()) if r.get("status") == "ok"]
    S = _Secs()

    def summary():
        rows = []
        for r in R:
            idn, a = r.get("identification") or {}, r.get("assembly") or {}
            ck, bu = r.get("checkm2") or {}, r.get("busco") or {}
            comp = (f"{bu.get('complete', '—')} % (BUSCO)" if r.get("kingdom") == "fungi" else
                    f"{ck.get('completeness', '—')} / {ck.get('contamination', '—')}" if ck else "—")
            nam = sum(1 for x in r.get("amrfinder") or [] if x.get("type") == "AMR")
            rows.append([r["sample"], idn.get("species", ""), idn.get("call", ""),
                         f"{idn['ani']:.2f}%" if idn.get("ani") is not None else "—",
                         _fmt(a.get("total_length")), str(a.get("contigs", "—")), comp,
                         (r.get("mlst") or {}).get("st") or "—", str(nam)])
        return ([_table("Samples — identification, assembly, completeness, typing",
                        ["Sample", "Species", "Call", "ANI", "Genome bp", "Contigs", "Complete / contam. %", "ST",
                         "AMR genes"], rows)], f"{len(R)} sample(s)")
    S.add("summary", "Summary", summary)

    def assembly():
        rows = []
        for r in R:
            for c in (r.get("contigs") or [])[:30]:
                rows.append([r["sample"], c.get("contig", ""), c.get("type", ""), _fmt(c.get("length")),
                             f"{c.get('gc', '')}", "yes" if c.get("circular") else "no"])
        items = []
        for r in R:                                           # v2.58: QUAST, both assemblies in a comparison
            q = r.get("quast") or {}
            if q.get("labels"):
                sel = (r.get("assembler_choice") or {}).get("selection") or {}
                items.append(_table(f"QUAST — {r['sample']}" + (f" · {sel['reason']}" if sel.get("reason") else ""),
                                    ["Metric"] + list(q["labels"]),
                                    [[row[0]] + [f"{v:,}" if isinstance(v, int) else f"{v:,.2f}" if isinstance(v, float) else str(v)
                                                    for v in row[1:]]
                                     for row in q.get("rows", [])]))
        return items + [_table("Contigs (2.Assembly/contigs.tsv)", ["Sample", "Contig", "Type", "Length", "GC %",
                                                                    "Circular"], rows)], ""
    S.add("assembly", "2.Assembly", assembly)

    def taxonomy():
        items = []
        for r in R:
            S_ = r["sample"]
            ts = (r.get("typestrain") or {}).get("type_strains") or []

            def a(p):
                return p.get("anib") if p.get("anib") is not None else p.get("skani_ani")
            ts = sorted([p for p in ts if a(p) is not None], key=lambda p: -a(p))[:10]
            if ts:
                lab = "ANIb" if any(p.get("anib") is not None for p in ts) else "ANI (skani)"
                items.append(_table(f"{S_} — species identification by {lab}, closest {len(ts)} type strains",
                                    ["#", "Type strain", "Genome", f"{lab} %", "skani %"],
                                    [[i, f"{p.get('organism', '')} {p.get('strain') or ''}".strip() + " ᵀ",
                                      p.get("accession", ""), f"{a(p):.2f}",
                                      f"{p['skani_ani']:.2f}" if p.get("skani_ani") is not None else "—"]
                                     for i, p in enumerate(ts, 1)]))
            its = r.get("its") or {}
            if its.get("copies"):
                hits = (its["copies"][0].get("hits") or [])[:10]
                items.append(_table(f"{S_} — ITS BLAST ({its.get('db', '')})", ["Accession", "Organism", "Identity",
                                                                                 "Coverage"],
                                    [[h.get("accession", ""), h.get("species", ""), f"{h.get('pident', 0):.2f}%",
                                      f"{h.get('query_coverage', 0):.0f}%"] for h in hits]))
            gt = (r.get("typestrain") or {}).get("genome_tree")
            if gt:
                items.append(_svg(f"{S_} — genome tree with the closest type strains", WR.svg_tree(gt, S_)))
            mt = r.get("mlst_tree") or {}
            if mt.get("status") == "ok":
                items.append(_svg(f"{S_} — MLST tree ({mt.get('n_sts', '')} closest STs)",
                                  WR.svg_tree(mt["newick"], S_ + " ", highlight=set(mt.get("isolates") or []),
                                              plain=True)))
            ct = r.get("core_tree") or {}
            if ct.get("status") == "ok":
                items.append(_svg(f"{S_} — core-gene phylogeny (autoMLST-style), {ct.get('n_genomes', '')} genomes",
                                  WR.svg_tree(ct["newick"], S_ + " ", highlight=set(ct.get("isolates") or []))))
        return items, ""
    S.add("taxonomy", "4.Taxonomy and 5.ANI", taxonomy)

    def annotation():
        items = []
        for r in R:
            S_ = r["sample"]
            cd = run_dir / "samples" / S_ / "cgview"
            for sfx, lab in (("", "genes coloured by COG category"), ("_genes", "annotated genes")):
                p = cd / f"{S_}_cgview{sfx}_small.png"
                if p.exists():
                    items.append(_svg(f"{S_} — CGView genome map, {lab}", _png_svg(p)))
            c = r.get("cog") or {}
            if c.get("status") == "ok":
                cnt = sorted([x for x in c.get("counts") or [] if x.get("count")], key=lambda x: -x["count"])
                tot = c.get("n_classified") or sum(x["count"] for x in cnt) or 1
                items.append(_table(f"{S_} — COG functional categories", ["COG", "Category", "Genes", "%"],
                                    [[x.get("letter", ""), x.get("description", ""), _fmt(x["count"]),
                                      f"{100 * x['count'] / tot:.1f}%"] for x in cnt]))
            bk = (r.get("bakta") or {}).get("summary") or {}
            if bk:
                items.append(_table(f"{S_} — Bakta annotation", ["Feature", "Count"],
                                    [[k, _fmt(bk[k])] for k in ("CDSs", "hypotheticals", "tRNAs", "rRNAs", "ncRNAs",
                                                                "CRISPR arrays") if k in bk]))
            gn = r.get("genes") or {}
            if gn:
                items.append(_table(f"{S_} — AUGUSTUS gene prediction", ["Feature", "Value"],
                                    [["Genes", _fmt(gn.get("genes"))], ["Mean protein length (aa)",
                                                                        _fmt(gn.get("mean_protein_length"))],
                                     ["Model", gn.get("model", "")]]))
        return items, ""
    S.add("annotation", "6.Annotation", annotation)

    def amr():
        rows = []
        for r in R:
            for x in r.get("amrfinder") or []:
                if x.get("type") == "AMR":
                    rows.append([r["sample"], "AMRFinderPlus", x.get("gene", ""), x.get("class", ""),
                                 f"{x.get('identity', '')}"])
            for h in r.get("card") or []:
                rows.append([r["sample"], "CARD", h.get("gene", ""), (h.get("drug_class") or "")[:60],
                             f"{h.get('identity', '')}"])
        if not rows:
            if all(r.get("kingdom") == "fungi" for r in R):
                return [{"kind": "note", "text": "Bacterial resistance databases are not run for fungal isolates."}], ""
            return [{"kind": "note", "text": "No AMR gene found (AMRFinderPlus, CARD)."}], ""
        return [_table("Resistance genes (7.AMR)", ["Sample", "Source", "Gene", "Class", "Identity %"], rows)], \
            f"{len(rows)} hit(s)"
    S.add("amr", "7.AMR", amr)
    return {"sections": S.out}
