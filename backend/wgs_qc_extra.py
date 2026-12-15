"""wgs_qc_extra.py — assembly checks a customer asks for after the standard WGS report (v2.67).

    self_mapping(...)      reads mapped back to the sample's own assembly: mapping rate, properly
                           paired, insert size (samtools stats) — every sample with reads
    organelle(...)         fungi: the mitochondrial genome among the contigs (AT-rich, many copies),
                           written apart, and why the reads' G+C differs from the assembly's
    contig_classes(...)    one class per contig for the G+C × depth (blob-style) plot: nuclear with
                           BUSCO genes, nuclear, mitochondrial, high-copy repeat, low coverage, off-G+C
    busco_contigs(...)     contigs that carry BUSCO genes (compleasm full_table)
"""
from __future__ import annotations

import re
import statistics
from pathlib import Path

H = None          # ont_wgs_pipeline (find_tool / run / warn), bound by bind()


def bind(module):
    global H
    H = module


# ── reads → own assembly ──────────────────────────────────────────────────────
def parse_flagstat(text: str) -> dict:
    def num(pat):
        m = re.search(pat, text)
        return int(m.group(1)) if m else None
    prim = num(r"(\d+) \+ \d+ primary\b(?! mapped| duplicates)")
    tot = prim if prim is not None else num(r"(\d+) \+ \d+ in total")
    mapped = num(r"(\d+) \+ \d+ primary mapped") or num(r"(\d+) \+ \d+ mapped \(")
    paired = num(r"(\d+) \+ \d+ paired in sequencing")
    proper = num(r"(\d+) \+ \d+ properly paired")
    out = {"reads_total": tot, "reads_mapped": mapped,
           "mapped_pct": round(100.0 * mapped / tot, 2) if tot and mapped is not None else None}
    if paired:
        out["properly_paired_pct"] = round(100.0 * (proper or 0) / paired, 2)
    return out


def parse_samtools_stats(text: str) -> dict:
    """SN lines of samtools stats: insert size average / sd, read length, error rate."""
    want = {"insert size average": "insert_mean", "insert size standard deviation": "insert_sd",
            "average length": "read_length_mean", "maximum length": "read_length_max",
            "error rate": "error_rate", "average quality": "mean_quality"}
    out = {}
    for line in text.splitlines():
        if not line.startswith("SN\t"):
            continue
        v = line.split("\t")
        k = v[1].rstrip(":").strip()
        if k in want and len(v) > 2:
            try:
                out[want[k]] = round(float(v[2]), 4 if k == "error rate" else 1)
            except ValueError:
                pass
    # insert size mode from the IS lines (the peak)
    best, bn = None, -1
    for line in text.splitlines():
        if line.startswith("IS\t"):
            v = line.split("\t")
            try:
                n = int(v[2])
            except (IndexError, ValueError):
                continue
            if n > bn:
                best, bn = int(v[1]), n
    if best is not None and bn > 0:
        out["insert_peak"] = best
    return out


def self_mapping(reads: Path, reads2, asm: Path, preset: str, outdir: Path, work: Path, threads: int,
                 logf: Path) -> dict:
    """minimap2 the (trimmed) reads back to the assembly: how much of the data the assembly explains, and
    the real insert size of a paired library (fastp only estimates it from overlapping pairs)."""
    mm, st = H.find_tool("minimap2"), H.find_tool("samtools")
    if not mm or not st:
        H.warn("minimap2 / samtools not installed — reads were not mapped back to the assembly")
        return {}
    outdir.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    import wgs_taxonomy as WT
    run_shell, q = WT.run_shell, WT._q
    t = max(1, int(threads))
    bam = work / "reads_vs_assembly.bam"
    rc = run_shell(f"minimap2 -ax {preset} -t {t} --secondary=no {q(asm)} {q(reads)} "
                     + (f"{q(reads2)} " if reads2 else "")
                     + f"| samtools view -@ {min(4, t)} -b -o {q(bam)} -", [st, mm], logf)  # no sort needed
    if rc != 0 or not bam.exists():
        H.warn("mapping the reads back to the assembly failed — see " + logf.name)
        return {}
    fs, ss = work / "flagstat.txt", work / "stats.txt"
    run_shell(f"samtools flagstat -@ {min(4, t)} {q(bam)} > {q(fs)}", [st], logf)
    run_shell(f"samtools stats -@ {min(4, t)} {q(bam)} > {q(ss)}", [st], logf)
    res = {"preset": preset, "paired": bool(reads2)}
    res.update(parse_flagstat(fs.read_text() if fs.exists() else ""))
    res.update(parse_samtools_stats(ss.read_text() if ss.exists() else ""))
    for f in (fs, ss):
        if f.exists():
            (outdir / f"reads_vs_assembly_{f.stem}.txt").write_text(f.read_text())
    try:
        bam.unlink()
    except OSError:
        pass
    return res


# ── contigs: organelle, classes, BUSCO ────────────────────────────────────────
def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def nuclear_stats(contigs: list[dict]) -> tuple[float, float]:
    """(median depth, length-weighted G+C) of the bulk of the assembly."""
    # length-weighted median: half of the assembly's bases sit on contigs at or below this depth, so a few
    # small high-copy contigs (plasmids, mitochondrion, repeats) do not move it
    ds = sorted((d, int(c.get("length") or 0)) for c in contigs if (d := _f(c.get("depth"))) is not None)
    half, acc, med = sum(L for _, L in ds) / 2, 0, 0.0
    for d, Ln in ds:
        acc += Ln
        if acc >= half:
            med = d
            break
    L = sum(int(c.get("length") or 0) for c in contigs if _f(c.get("gc")) is not None) or 1
    gc = sum(_f(c.get("gc")) * int(c.get("length") or 0) for c in contigs if _f(c.get("gc")) is not None) / L
    return med, gc


def organelle(contigs: list[dict], reads_gc=None, min_fold: float = 5.0, gc_drop: float = 10.0) -> dict:
    """Fungal mtDNA: contigs well below the nuclear G+C (≥ 10 points) at ≥ 5× the median depth, or
    already called mitochondrial. Also the G+C the reads should have from what was assembled (each contig
    weighted by length × depth), with and without them — which explains reads richer in A+T than the
    assembly."""
    med, ngc = nuclear_stats(contigs)
    mito = []
    for c in contigs:
        d, gc = _f(c.get("depth")), _f(c.get("gc"))
        if str(c.get("type", "")).startswith("mitochondrial") or (
                d is not None and gc is not None and med and d >= min_fold * med and gc <= ngc - gc_drop):
            mito.append(c)
    w = [(int(c.get("length") or 0) * (_f(c.get("depth")) or 0), _f(c.get("gc"))) for c in contigs
         if _f(c.get("gc")) is not None and _f(c.get("depth")) is not None]
    tot = sum(x for x, _ in w)
    ids = {c["contig"] for c in mito}
    exp_all = sum(x * g for x, g in w) / tot if tot else None
    nuc = [(int(c.get("length") or 0) * (_f(c.get("depth")) or 0), _f(c.get("gc"))) for c in contigs
           if c["contig"] not in ids and _f(c.get("gc")) is not None and _f(c.get("depth")) is not None]
    nt = sum(x for x, _ in nuc)
    m_bases = sum(int(c.get("length") or 0) * (_f(c.get("depth")) or 0) for c in mito)
    out = {"contigs": [c["contig"] for c in mito],
           "length": sum(int(c.get("length") or 0) for c in mito),
           "gc": round(sum(_f(c.get("gc")) * int(c.get("length") or 0) for c in mito)
                       / max(1, sum(int(c.get("length") or 0) for c in mito)), 2) if mito else None,
           "mean_depth": round(statistics.mean(_f(c.get("depth")) or 0 for c in mito), 1) if mito else None,
           "nuclear_median_depth": round(med, 1), "assembly_gc": round(ngc, 2),
           "read_share_pct": round(100.0 * m_bases / tot, 2) if tot and mito else 0.0,
           "expected_read_gc": round(exp_all, 2) if exp_all is not None else None,
           "expected_read_gc_nuclear": round(sum(x * g for x, g in nuc) / nt, 2) if nt else None,
           "reads_gc": round(float(reads_gc), 2) if reads_gc not in (None, "") else None}
    return out


def busco_contigs(full_table: Path) -> dict:
    """{contig: number of BUSCO genes} from a compleasm / BUSCO full table."""
    out = {}
    try:
        lines = Path(full_table).read_text().splitlines()
    except OSError:
        return out
    hdr = None
    for line in lines:
        if not line.strip():
            continue
        v = line.rstrip("\n").split("\t")
        if line.startswith("#") or hdr is None and v and v[0].lower() in ("gene", "busco id"):
            if not line.startswith("# BUSCO version") and len(v) > 2:
                hdr = [x.strip("# ").lower() for x in v]
            continue
        if hdr is None:
            hdr = ["busco id", "status", "sequence"]
        col = next((i for i, h in enumerate(hdr) if h in ("sequence", "contig", "contig id")), 2)
        st = next((i for i, h in enumerate(hdr) if h == "status"), 1)
        if len(v) > col and v[st].lower() in ("single", "complete", "duplicated", "fragmented"):
            out[v[col]] = out.get(v[col], 0) + 1
    return out


CLASS_COLOURS = {"nuclear (BUSCO genes)": "#1f78b4", "nuclear": "#7fb3d5", "mitochondrial": "#e6550d",
                 "high-copy repeat": "#9e6bc0", "low coverage": "#bdbdbd", "off G+C": "#d62728"}


def contig_classes(contigs: list[dict], busco: dict | None = None, mito: set | None = None) -> dict:
    """{contig: class} for the blob-style plot. 'off G+C': ≥ 8 points from the nuclear G+C without BUSCO genes,
    not mitochondrial — what a contaminant looks like."""
    busco, mito = busco or {}, mito or set()
    med, ngc = nuclear_stats(contigs)
    out = {}
    for c in contigs:
        d, gc = _f(c.get("depth")), _f(c.get("gc"))
        n = c["contig"]
        if n in mito:
            k = "mitochondrial"
        elif busco.get(n):
            k = "nuclear (BUSCO genes)"
        elif gc is not None and abs(gc - ngc) >= 8:
            k = "off G+C"
        elif d is not None and med and d >= 5 * med:
            k = "high-copy repeat"
        elif d is not None and med and d < 0.3 * med:
            k = "low coverage"
        else:
            k = "nuclear"
        out[n] = k
    return out
