#!/usr/bin/env python3
"""What a shotgun metagenome result holds that an amplicon one does not (v2.85.6).

Download results and the result page went through the amplicon layout (amp_combined.py, result_preview.py):
a shotgun run came out as 2.Filter / 3.<empty> / 4.Taxa_table, with no Kraken 2 or Bracken output, no
resistance genes, no function profile and no genomes, and its reads fell from 22 million to 1.3 million
with nothing in between. This module gives those two the shotgun parts:

  1.QC/<sample>/                 FastQC or NanoPlot of the raw reads; fastp/ = the pipeline's own QC report
  2.Read_processing/             reads at each step: QC, host removal, classified, species; clean_reads/ (option)
  3.Kraken2_Bracken/<sample>/    kraken2.report, bracken_species.tsv, bracken_species.report
  4.Species_table/               species x sample, with lineage and NCBI taxid
  5.Taxonomy_Identification/, 6.Diversity/   as every result; domains.csv
  7.Resistome/                   AMR genes per sample, gene x sample (RPKM)
  8.Functional_profile/          HUMAnN pathways, KO, EC, gene panels
  9.MAGs/                        genome bins, their quality and AMR genes
A part the run did not make is left out. A result of some samples holds those samples only.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

SUFFIX = re.compile(r"(_Abundance(-RPKs|-CPM)?|_Coverage|-RPKs|-CPM)$")        # as shotgun_func reads them

STEPS = [("input", "Input"), ("after_qc", "After_QC"), ("host_removed", "Host_removed"),
         ("classified", "Classified_Kraken2"), ("unclassified", "Unclassified_Kraken2"),
         ("host_classified", "Host_by_Kraken2"), ("below_min_abundance", "Below_min_abundance"),
         ("final", "Species_reads")]


def dirs(root: Path) -> dict:
    """The folders, under amp_combined's own keys."""
    return {"qc": root / "1.QC", "filt": root / "2.Read_processing", "s3": root / "3.Kraken2_Bracken",
            "feat": root / "4.Species_table", "taxa": root / "5.Taxonomy_Identification",
            "alpha": root / "6.Diversity" / "Alpha", "beta": root / "6.Diversity" / "Beta",
            "amr": root / "7.Resistome", "func": root / "8.Functional_profile", "mags": root / "9.MAGs"}


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def read(path: Path) -> list[dict]:
    try:
        with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
            return list(csv.DictReader(fh))
    except (OSError, csv.Error):
        return []


def of(rows: list[dict], samples) -> list[dict]:
    """The rows of these samples (a table without a sample column is nobody's: kept)."""
    want = set(samples)
    return [r for r in rows if "sample" not in r or r["sample"] in want]


# ── reads at each step ───────────────────────────────────────────────────────
def steps(run_dir: Path, samples) -> tuple[list, list]:
    """(head, rows): every step's reads, and the two shares that explain the last number."""
    tr = {r.get("sample"): r for r in read(Path(run_dir) / "read_tracking.csv")}
    head = ["Sample"] + [h for _k, h in STEPS] + ["QC_passed_%", "Classified_%_of_QC_passed_host_free"]
    rows = []
    for s in samples:
        t = tr.get(s, {})
        v = {k: _num(t.get(k)) for k, _h in STEPS}
        qc = v["after_qc"]
        free = None if qc is None else qc - (v["host_removed"] or 0)
        rows.append([s] + ["" if v[k] is None else int(round(v[k])) for k, _h in STEPS]
                    + [round(100 * qc / v["input"], 2) if qc is not None and v["input"] else "",
                       round(100 * v["classified"] / free, 2) if v["classified"] is not None and free else ""])
    return head, rows


def clean_reads(run_dir: Path, s: str) -> list[Path]:
    """The reads Kraken 2 was given: host-free when a host was removed, else after QC."""
    d = Path(run_dir) / "shotgun" / s
    host = sorted((d / "host_removed").glob("*.clean*.fastq.gz"))
    if host:
        return host
    return [p for p in (d / "qc_R1.fastq.gz", d / "qc_R2.fastq.gz", d / "qc.fastq.gz") if p.exists()]


# ── the files ────────────────────────────────────────────────────────────────
def _write(path: Path, rows: list[dict], head: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, head, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _head(path: Path) -> list[str]:
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            return next(csv.reader(fh), [])
    except OSError:
        return []


def _cut_columns(src: Path, dst: Path, samples, sep: str) -> bool:
    """A table with a column per sample, cut to these samples; rows that are 0 in all of them go. A
    column is a sample's when its name is the sample, or the sample with HUMAnN's suffix (s1_Abundance)."""
    want = set(samples)
    try:
        fh = open(src, newline="", encoding="utf-8")
    except OSError:
        return False
    with fh:
        rd = csv.reader(fh, delimiter=sep, quoting=csv.QUOTE_NONE if sep == "\t" else csv.QUOTE_MINIMAL)
        head = next(rd, [])
        name = lambda h: h if h in want else SUFFIX.sub("", h)
        cols = [i for i, h in enumerate(head) if i and name(h) in want]
        fixed = [i for i, h in enumerate(head) if i == 0 or h in ("family_id", "type", "class")]
        if not cols:
            return False
        dst.parent.mkdir(parents=True, exist_ok=True)
        with open(dst, "w", newline="", encoding="utf-8") as out:
            put = (lambda r: out.write("\t".join(r) + "\n")) if sep == "\t" else csv.writer(out).writerow
            put([head[i] for i in fixed + cols])
            for r in rd:
                if len(r) == len(head) and any(_num(r[i]) for i in cols):
                    put([r[i] for i in fixed + cols])
    return True


def _fastp(src: Path, dst: Path, run_dir: Path):
    """The run's own fastp report without the command line it carries: server paths are not the customer's."""
    try:
        d = json.loads((src / "fastp.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        d = {}
    cmd = str(d.pop("command", "") or "")
    for f in ("fastp.html", "fastp.json"):
        if not (src / f).exists():
            continue
        dst.mkdir(parents=True, exist_ok=True)
        t = json.dumps(d, indent=1) if f.endswith(".json") and d else (src / f).read_text(encoding="utf-8", errors="replace")
        t = t.replace(cmd, "fastp") if cmd else t
        (dst / f).write_text(re.sub(r"(?:/[^\s\"'<>/]+)+/(?=shotgun/)", "", t.replace(str(run_dir) + "/", "")), encoding="utf-8")


def add_files(run_dir: Path, D: dict, samples, whole: bool, put, safe, notes: list) -> dict:
    """Write folders 1, 3, 5 (domains), 7, 8 and 9. -> {file of the run folder: [its place in the result]}."""
    run_dir, root = Path(run_dir), D["qc"].parent
    rel = lambda p: str(Path(p).relative_to(root)).replace("\\", "/")
    m: dict = {}
    none = []
    for s in samples:
        w = run_dir / "shotgun" / s
        _fastp(w, D["qc"] / safe(s) / "fastp", run_dir)
        got = [put(w / f, D["s3"] / safe(s) / f)
               for f in ("kraken2.report", "bracken_species.tsv", "bracken_species.report")]
        if not any(got):
            none.append(s)
    if none:
        notes.append(f"Kraken 2 / Bracken reports not found in the run folder for {', '.join(none[:8])}"
                     + (" ..." if len(none) > 8 else ""))
    if len(none) < len(samples):
        m["shotgun"] = [rel(D["s3"])]

    # resistome
    g = run_dir / "amr_genes.csv"
    if g.exists():
        _write(D["amr"] / "amr_genes.csv", of(read(g), samples), _head(g))
        m["amr_genes.csv"] = [rel(D["amr"] / "amr_genes.csv")]
        if _cut_columns(run_dir / "amr_rpkm.csv", D["amr"] / "amr_rpkm.csv", samples, ","):
            m["amr_rpkm.csv"] = [rel(D["amr"] / "amr_rpkm.csv")]

    # function (HUMAnN)
    fd = run_dir / "func"
    if (fd / "pathways_unstratified.tsv").exists():
        for p in sorted(fd.iterdir()):
            if p.is_file() and p.suffix == ".tsv":
                if whole:
                    put(p, D["func"] / p.name)
                elif not _cut_columns(p, D["func"] / p.name, samples, "\t"):
                    notes.append(f"8.Functional_profile/{p.name}: no column of the chosen samples in it: left out")
            elif p.is_file() and p.suffix == ".csv":
                _write(D["func"] / p.name, of(read(p), samples), _head(p))
        for s in samples:
            mp = fd / s / f"{s}_metaphlan.tsv"
            if mp.exists():                         # its second line is the command, with the server's paths
                (D["func"] / "MetaPhlAn").mkdir(parents=True, exist_ok=True)
                (D["func"] / "MetaPhlAn" / f"{safe(s)}_metaphlan.tsv").write_text("".join(
                    x for x in mp.read_text(encoding="utf-8", errors="replace").splitlines(True) if not x.startswith("#/")),
                    encoding="utf-8")
        m["func"] = [rel(D["func"])]

    # genomes
    b = run_dir / "mags_summary.csv"
    if b.exists():
        for f in ("mags_summary.csv", "mags_amr.csv"):
            if (run_dir / f).exists():
                _write(D["mags"] / f, of(read(run_dir / f), samples), _head(run_dir / f))
                m[f] = [rel(D["mags"] / f)]
        for s in samples:
            gd = run_dir / "mags" / s
            for p in sorted(gd.rglob("*")) if gd.is_dir() else []:
                if p.is_file() and p.suffix != ".log":
                    put(p, D["mags"] / "genomes" / safe(s) / p.relative_to(gd))
            if (D["mags"] / "genomes" / safe(s)).is_dir():
                m["mags"] = [rel(D["mags"] / "genomes")]
    return m


def domain_of(run_dir: Path) -> dict:
    """{taxid: Bacteria | Archaea | Eukaryota | Viruses …} (amp_data's ranks start at the phylum)."""
    out = {}
    for r in read(Path(run_dir) / "taxonomy.csv"):
        out[next(iter(r.values()), "")] = r.get("Kingdom") or r.get("Domain") or ""
    return out


def domains(run, samples, dom: dict) -> list[list]:
    """[domain, reads per sample ...] of the species table."""
    tot: dict = {}
    for a in run.asvs:
        v = tot.setdefault(dom.get(a.get("id")) or "Unknown", dict.fromkeys(samples, 0))
        for s in samples:
            v[s] += a["counts"].get(s, 0)
    return sorted(([k] + [v[s] for s in samples] for k, v in tot.items() if sum(v.values())),
                  key=lambda r: -sum(r[1:]))


# ── the result page ──────────────────────────────────────────────────────────
def preview(run_dir: Path, samples, fmt, table) -> dict:
    """{part: function -> (items, summary)} for the result page, the parts this run made: steps, kraken, amr,
    func, mags. Functions, so that a table that cannot be read costs its own section only."""
    run_dir = Path(run_dir)
    try:
        sm = json.loads((run_dir / "summary.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        sm = {}
    pc = lambda v: "—" if v in ("", None) else f"{v:.1f}%"

    def steps_():
        head, rows = steps(run_dir, samples)
        nice = {"After_QC": "After QC", "Host_removed": "Host removed", "Classified_Kraken2": "Classified",
                "Unclassified_Kraken2": "Not classified", "Host_by_Kraken2": "Host (Kraken 2)",
                "Below_min_abundance": "Below min. abundance", "Species_reads": "Species reads",
                "QC_passed_%": "QC passed", "Classified_%_of_QC_passed_host_free": "Classified share"}
        body = [[r[0]] + [fmt(v) if v != "" else "—" for v in r[1:-2]] + [pc(r[-2]), pc(r[-1])] for r in rows]
        items = [table("Reads at each step", [nice.get(h, h) for h in head], body)]
        tot = lambda k: sum(r[1 + [x for x, _ in STEPS].index(k)] or 0 for r in rows)
        import shotgun_report as SR
        gone = tot("host_removed")
        items += [{"kind": "note", "text": t} for t in
                  SR.why_unclassified(dict(sm, _host_seen=tot("host_classified")), {}, tot("classified"), tot("after_qc") - gone, sm.get("host"), bool(gone))]
        qc = [r[-2] for r in rows if r[-2] != ""]
        cl = [r[-1] for r in rows if r[-1] != ""]
        rng = lambda v: f"{min(v):.0f}%" if round(min(v)) == round(max(v)) else f"{min(v):.0f}–{max(v):.0f}%"
        return items, " · ".join(([f"QC passed {rng(qc)}"] if qc else []) + ([f"classified {rng(cl)}"] if cl else []))

    def kraken():
        tv = sm.get("tools") or {}
        n = sum(1 for s in samples if (run_dir / "shotgun" / s / "kraken2.report").exists())
        return [table("Classification", ["Setting", "Used"], [
            ["Kraken 2 index", str(sm.get("kraken_db_name") or "—")],
            ["Kraken 2 / Bracken", f"{tv.get('kraken2', '—')} / {tv.get('bracken', '—')}"],
            ["Confidence", str(sm.get("confidence", "—"))],
            ["Host removal", str(sm.get("host") or "none")],
            ["Lowest abundance kept", f"{sm.get('min_abundance_pct', '—')}%"]]),
            {"kind": "note", "text": f"Kraken 2 and Bracken reports of {n} sample(s) are in "
                                     "3.Kraken2_Bracken/<sample>/ of Download results."}], str(sm.get("kraken_db_name") or "")

    def amr():
        g = sorted((r for r in of(read(run_dir / "amr_genes.csv"), samples) if r.get("type") == "AMR"),
                   key=lambda r: -(_num(r.get("rpkm")) or 0))
        host = lambda r: (("mixed, top: " if r.get("host_status") == "mixed" else "") + r["host_taxon"]) \
            if r.get("host_taxon") else "unresolved"
        items = [table(f"AMR genes in the reads{' (top 30 by RPKM)' if len(g) > 30 else ''}",
                       ["Sample", "Gene", "Class", "Reads", "Gene covered", "Identity", "RPKM", "Likely host"],
                       [[r["sample"], r.get("gene", ""), (r.get("class") or "").title(), fmt(_num(r.get("reads"))),
                         f"{_num(r.get('breadth')) or 0:.0f}%", f"{_num(r.get('identity')) or 0:.1f}%",
                         f"{_num(r.get('rpkm')) or 0:.1f}", host(r)] for r in g[:30]])] if g else \
            [{"kind": "note", "text": "No acquired AMR gene reached the identity and coverage thresholds."}]
        n = len({r.get("family_id") or r.get("gene") for r in g})
        return items, f"{n} AMR gene famil{'y' if n == 1 else 'ies'}"

    def func():
        import shotgun_func as FN
        tab = {k: v for k, v in FN.read_humann_table(run_dir / "func" / "pathways_unstratified.tsv").items()
               if k.split(":")[0] not in ("UNMAPPED", "UNINTEGRATED")}
        rows = sorted(tab.items(), key=lambda kv: -sum(kv[1].get(s, 0) for s in samples))
        few = samples[:8]
        more = f", first {len(few)} samples" if len(few) < len(samples) else ""
        return [table(f"MetaCyc pathways, top 20 (CPM){more}", ["Pathway"] + few,
                      [[k] + [f"{v.get(s, 0):,.0f}" for s in few] for k, v in rows[:20]])], f"{len(rows)} pathways"

    def mags():
        bins = of(read(run_dir / "mags_summary.csv"), samples)
        hi = sum(1 for b in bins if b.get("quality") == "High")
        return ([table("Genome bins", ["Bin", "Quality", "Complete", "Contam.", "Size (Mb)", "Taxon", "AMR genes"],
                       [[b.get("bin", ""), b.get("quality", ""), pc(_num(b.get("completeness"))),
                         pc(_num(b.get("contamination"))), f"{(_num(b.get('size_bp')) or 0) / 1e6:.2f}",
                         b.get("kraken2_taxon") or "—", str(len([x for x in (b.get("amr_genes") or "").split(";") if x]))]
                        for b in bins[:40]])] if bins else
                [{"kind": "note", "text": "No genome bins were formed (binning needs about 10x of a genome)."}],
                f"{len(bins)} bins, {hi} high quality")

    out = {"steps": steps_, "kraken": kraken}
    for k, fn, f in (("amr", amr, "amr_genes.csv"), ("func", func, "func/pathways_unstratified.tsv"),
                     ("mags", mags, "mags_summary.csv")):
        if (run_dir / f).exists():
            out[k] = fn
    return out
