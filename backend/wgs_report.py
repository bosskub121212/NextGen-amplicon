#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
wgs_report.py — HTML (and, through the app's /report endpoint, PDF) report for an
ONT-WGS isolate run. Reads only what ont_wgs_pipeline.py leaves in the result
folder (summary.json + wgs_results.json), so it can be rebuilt at any time:

    python3 wgs_report.py RESULTS_DIR [-o report.html]

Styling comes from report_builder.py so amplicon and genome reports look like
the same product.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from report_builder import (ACC, FAINT, INK, MUT, RULE, STOP, WARN, _css, _tbl,  # noqa: E402
                            esc, fmt)

GOOD = "#2E6B46"


# ── formatting ────────────────────────────────────────────────────────────────
def bp(n) -> str:
    try:
        n = float(n)
    except (TypeError, ValueError):
        return "—"
    if n >= 1e9:
        return f"{n / 1e9:.2f} Gb"
    if n >= 1e6:
        return f"{n / 1e6:.2f} Mb"
    if n >= 1e3:
        return f"{n / 1e3:.1f} kb"
    return f"{int(n)} bp"


def pct(v, d=1) -> str:
    try:
        return f"{float(v):.{d}f}%"
    except (TypeError, ValueError):
        return "—"


def num(v, d=1) -> str:
    try:
        return f"{float(v):.{d}f}"
    except (TypeError, ValueError):
        return "—"


def ital(species: str) -> str:
    """Binomials in italics, GTDB placeholder suffixes (_A) kept upright."""
    if not species:
        return "—"
    return f"<i>{esc(species)}</i>"


def call_badge(call: str) -> str:
    col = GOOD if call == "species" else (
        WARN if call.startswith(("genus", "16S", "species (")) else
        ACC if call.startswith("potential novel") else STOP)
    return f'<span style="color:{col};font-weight:700">{esc(call)}</span>'


# ── figures ───────────────────────────────────────────────────────────────────
def svg_length_hist(rp: dict, w=330, h=150) -> str:
    bins, vals = rp.get("len_bins", []), rp.get("len_hist_bp", [])
    if not bins or not any(vals):
        return ""
    labels = []
    for b in bins:
        labels.append("0" if b == 0 else (f"{b // 1000}k" if b >= 1000 else str(b)))
    mx = max(vals) or 1
    pl, pb, pt = 34, 26, 10
    bw = (w - pl - 6) / len(vals)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
           f'viewBox="0 0 {w} {h}" font-family="DejaVu Sans" font-size="7">']
    for i, v in enumerate(vals):
        bh = (h - pb - pt) * v / mx
        x = pl + i * bw
        out.append(f'<rect x="{x + 1:.1f}" y="{h - pb - bh:.1f}" width="{bw - 2:.1f}" '
                   f'height="{bh:.1f}" fill="{ACC}"/>')
        out.append(f'<text x="{x + bw / 2:.1f}" y="{h - pb + 9}" text-anchor="middle" '
                   f'fill="{MUT}">{labels[i]}</text>')
    out.append(f'<line x1="{pl}" y1="{h - pb}" x2="{w - 4}" y2="{h - pb}" stroke="{INK}" '
               f'stroke-width=".6"/>')
    out.append(f'<text x="{pl}" y="{pt - 2}" fill="{MUT}">bases per read-length bin '
               f'(max {bp(mx)})</text>')
    out.append(f'<text x="{(w + pl) / 2}" y="{h - 4}" text-anchor="middle" fill="{MUT}">'
               f'read length (bp, bin start)</text>')
    out.append("</svg>")
    return "".join(out)


def svg_gc_hist(rp: dict, asm_gc=None, w=250, h=150) -> str:
    vals = rp.get("gc_hist", [])
    if not vals or not any(vals):
        return ""
    lo, hi = 15, 80
    vals = vals[lo:hi + 1]
    mx = max(vals) or 1
    pl, pb, pt = 10, 26, 10
    bw = (w - pl - 6) / len(vals)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
           f'viewBox="0 0 {w} {h}" font-family="DejaVu Sans" font-size="7">']
    for i, v in enumerate(vals):
        bh = (h - pb - pt) * v / mx
        out.append(f'<rect x="{pl + i * bw:.1f}" y="{h - pb - bh:.1f}" width="{bw:.2f}" '
                   f'height="{bh:.1f}" fill="{GOOD}"/>')
    for g in range(20, 81, 10):
        x = pl + (g - lo + .5) * bw
        out.append(f'<text x="{x:.1f}" y="{h - pb + 9}" text-anchor="middle" '
                   f'fill="{MUT}">{g}</text>')
    if asm_gc:
        x = pl + (float(asm_gc) - lo + .5) * bw
        out.append(f'<line x1="{x:.1f}" y1="{pt}" x2="{x:.1f}" y2="{h - pb}" '
                   f'stroke="{STOP}" stroke-dasharray="2,2" stroke-width=".8"/>')
    out.append(f'<line x1="{pl}" y1="{h - pb}" x2="{w - 4}" y2="{h - pb}" stroke="{INK}" '
               f'stroke-width=".6"/>')
    out.append(f'<text x="{pl}" y="{pt - 2}" fill="{MUT}">bases by read GC</text>')
    out.append(f'<text x="{(w + pl) / 2}" y="{h - 4}" text-anchor="middle" fill="{MUT}">'
               f'read GC (%) — dashed: assembly GC</text>')
    out.append("</svg>")
    return "".join(out)


def _wedge(cx, cy, r0, r1, a0, a1) -> str:
    def pt(r, a):
        return f"{cx + r * math.cos(a):.2f},{cy + r * math.sin(a):.2f}"
    return f"M{pt(r0, a0)} L{pt(r1, a0)} L{pt(r1, a1)} L{pt(r0, a1)} Z"


def svg_genome_map(r: dict, size=330) -> str:
    """Circular map of the chromosome: GC content and GC skew per window, rRNA
    operons, AMR and virulence genes. Plasmids are listed beside it."""
    contigs = r.get("contigs", [])
    if not contigs:
        return ""
    chrom = max(contigs, key=lambda c: c["length"])
    gw = r.get("gc_windows", {}).get(chrom["contig"])
    if not gw or not gw.get("gc"):
        return ""
    L = chrom["length"]
    cx = cy = size / 2
    R = size / 2 - 30
    tau = 2 * math.pi
    ang = lambda pos: tau * pos / L - math.pi / 2   # noqa: E731
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" '
           f'viewBox="0 0 {size} {size}" font-family="DejaVu Sans" font-size="7">']
    # backbone + Mb ticks
    out.append(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="{INK}" '
               f'stroke-width="1.4"/>')
    step = 500_000 if L > 2_000_000 else 250_000
    for pos in range(0, L, step):
        a = ang(pos)
        major = pos % 1_000_000 == 0
        r1 = R + (6 if major else 3)
        out.append(f'<line x1="{cx + R * math.cos(a):.1f}" y1="{cy + R * math.sin(a):.1f}" '
                   f'x2="{cx + r1 * math.cos(a):.1f}" y2="{cy + r1 * math.sin(a):.1f}" '
                   f'stroke="{INK}" stroke-width=".6"/>')
        if major:
            out.append(f'<text x="{cx + (R + 14) * math.cos(a):.1f}" '
                       f'y="{cy + (R + 14) * math.sin(a) + 2.5:.1f}" text-anchor="middle" '
                       f'fill="{MUT}">{pos // 1_000_000} Mb</text>')
    # features on the backbone
    feats = []
    for f in r.get("rrna_features", []):
        if f["contig"] == chrom["contig"] and f["name"].startswith("16S"):
            feats.append((f["start"], ACC, 9))
    for x in r.get("amrfinder", []):
        if x.get("contig") == chrom["contig"] and x.get("type") == "AMR":
            feats.append((int(float(x.get("start") or 0)), STOP, 11))
    for x in r.get("vfdb", []):
        if x.get("contig") == chrom["contig"]:
            feats.append((int(float(x.get("start") or 0)), WARN, 7))
    for pos, col, ln in feats:
        a = ang(pos)
        out.append(f'<line x1="{cx + (R - ln / 2) * math.cos(a):.1f}" '
                   f'y1="{cy + (R - ln / 2) * math.sin(a):.1f}" '
                   f'x2="{cx + (R + ln / 2) * math.cos(a):.1f}" '
                   f'y2="{cy + (R + ln / 2) * math.sin(a):.1f}" stroke="{col}" '
                   f'stroke-width="1.3"/>')
    # GC content (deviation from mean) ring
    gc = gw["gc"]
    n = len(gc)
    mean = sum(gc) / n
    dev = max(1e-6, max(abs(g - mean) for g in gc))
    r_gc = R - 26
    for i, g in enumerate(gc):
        a0, a1 = tau * i / n - math.pi / 2, tau * (i + 1) / n - math.pi / 2
        h = 16 * (g - mean) / dev
        col = GOOD if h >= 0 else "#8FA8B2"
        out.append(f'<path d="{_wedge(cx, cy, r_gc, r_gc + h, a0, a1)}" fill="{col}"/>')
    # GC skew ring
    sk = gw["skew"]
    smax = max(1e-6, max(abs(s) for s in sk))
    r_sk = R - 62
    for i, s in enumerate(sk):
        a0, a1 = tau * i / n - math.pi / 2, tau * (i + 1) / n - math.pi / 2
        h = 14 * s / smax
        col = "#6B4E8C" if h >= 0 else "#C9A227"
        out.append(f'<path d="{_wedge(cx, cy, r_sk, r_sk + h, a0, a1)}" fill="{col}"/>')
    out.append(f'<text x="{cx}" y="{cy - 4}" text-anchor="middle" font-size="9" '
               f'font-weight="bold" fill="{INK}">{esc(chrom["contig"])}</text>')
    out.append(f'<text x="{cx}" y="{cy + 8}" text-anchor="middle" font-size="8" '
               f'fill="{MUT}">{bp(L)} · {"circular" if chrom.get("circular") else "linear"}'
               f'</text>')
    out.append("</svg>")
    return "".join(out)


def map_legend() -> str:
    items = [(ACC, "16S rRNA gene"), (STOP, "AMR gene (AMRFinderPlus)"),
             (WARN, "virulence factor (VFDB)"), (GOOD, "GC content above mean"),
             ("#8FA8B2", "GC content below mean"), ("#6B4E8C", "GC skew +"),
             ("#C9A227", "GC skew −")]
    return "".join(f'<div style="font-size:7.6pt;margin:.6mm 0"><span style="display:'
                   f'inline-block;width:9px;height:9px;background:{c};margin-right:4px">'
                   f'</span>{esc(t)}</div>' for c, t in items)


def tbl(head, rows, caption=None, left=(), nowrap=()) -> str:
    """_tbl with chosen columns left-aligned (text) and/or kept on one line."""
    def st(i):
        css = []
        if i in left:
            css.append("text-align:left")
        if i in nowrap:
            css.append("white-space:nowrap")
        return f' style="{";".join(css)}"' if css else ""
    h = "".join(f"<th{st(i)}>{c}</th>" for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f"<td{st(i)}>{c}</td>" for i, c in enumerate(r)) + "</tr>"
                for r in rows)
    cap = f"<caption>{caption}</caption>" if caption else ""
    return f"<table><thead><tr>{h}</tr></thead><tbody>{b}</tbody>{cap}</table>"


def vf_product(p: str) -> str:
    """VFDB products read '(gene) description [gene (VFxxxx) - category (VFCxxxx)]
    [organism]' — keep the description and the category, drop the organism."""
    import re
    m = re.match(r"^\(\S+\)\s*(.*?)\s*\[[^\]]*?-\s*([^\[\]]+?)\s*\(VFC\d+\)\]", p or "")
    if m:
        return f"{m.group(1)} — {m.group(2)}"
    return re.sub(r"\s*\[[^\]]*\]\s*$", "", p or "")


# ── type strains, trees, mapping ─────────────────────────────────────────────
def _split_label(name: str):
    """'Genus species [subsp. x] strainT ACC' → (binomial, strain, is_type, acc)."""
    import re
    w = name.split()
    acc = w.pop() if w and re.match(r"^(GC[AF]_\d+|NR_\d+)", w[-1]) else ""
    n = 4 if len(w) >= 4 and w[2] in ("subsp.", "pv.", "bv.", "serovar") else 2
    sp, rest = " ".join(w[:n]), " ".join(w[n:])
    is_t = rest.endswith("T")
    if is_t:
        rest = rest[:-1]
    return sp, rest, is_t, acc


def _cs(strain) -> str:
    import wgs_taxonomy as WT
    return WT.clean_strain(strain or "")


def svg_tree(newick: str, isolate: str, w: int = 640, title: str = "",
             highlight=(), plain: bool = False) -> str:
    """Rectangular phylogram; the isolate in accent colour, type strains with ᵀ.
    highlight: further leaf names drawn like the isolate (other isolates of the run);
    plain: labels are not binomials (MLST sequence types)."""
    if not newick:
        return ""
    import wgs_taxonomy as WT
    try:
        root = WT.parse_newick(newick)
    except Exception:
        return ""
    lay = WT.tree_layout(root)
    rows, mx = lay["rows"], lay["max_x"] or 1.0
    rh, top, left = 13, 16, 8
    lab_w = 170 if plain else 330
    tw = w - lab_w - left - 10
    h = top + rows * rh + 26

    def X(x):
        return left + tw * x / mx

    def Y(y):
        return top + y * rh + rh / 2
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
         f'viewBox="0 0 {w} {h}" font-family="DejaVu Sans" font-size="7.4">']
    if title:
        o.append(f'<text x="{left}" y="10" fill="{MUT}" font-size="7">{esc(title)}</text>')
    for e in lay["edges"]:
        if "y0" in e:
            o.append(f'<line x1="{X(e["x0"]):.1f}" y1="{Y(e["y0"]):.1f}" x2="{X(e["x0"]):.1f}" '
                     f'y2="{Y(e["y1"]):.1f}" stroke="{INK}" stroke-width=".7"/>')
            sup = e.get("support")
            if sup is not None and sup >= 50 and e["x0"] > 0:
                o.append(f'<text x="{X(e["x0"]) - 2:.1f}" y="{Y(e["yn"]) - 2:.1f}" '
                         f'text-anchor="end" fill="{MUT}" font-size="6">{sup:.0f}</text>')
        else:
            o.append(f'<line x1="{X(e["x0"]):.1f}" y1="{Y(e["y"]):.1f}" x2="{X(e["x1"]):.1f}" '
                     f'y2="{Y(e["y"]):.1f}" stroke="{INK}" stroke-width=".7"/>')
    for lf in lay["leaves"]:
        x, y = X(lf["x"]) + 3, Y(lf["y"]) + 2.6
        nm = lf["name"]
        if nm.startswith(isolate) or nm in highlight:
            o.append(f'<circle cx="{X(lf["x"]):.1f}" cy="{Y(lf["y"]):.1f}" r="2.4" fill="{ACC}"/>'
                     f'<text x="{x + 2:.1f}" y="{y:.1f}" fill="{ACC}" font-weight="bold">'
                     f'{esc(nm)}</text>')
            continue
        if plain:
            o.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{INK}">{esc(nm)}</text>')
            continue
        sp, strain, is_t, acc = _split_label(nm)
        t = (f'<tspan font-style="italic">{esc(sp)}</tspan>'
             + (f' {esc(strain)}' if strain else "")
             + ('<tspan baseline-shift="super" font-size="5.5">T</tspan>' if is_t else "")
             + (f' <tspan fill="{MUT}" font-size="6.4">{esc(acc)}</tspan>' if acc else ""))
        o.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{INK}">{t}</text>')
    # scale bar
    nice = [0.0001, 0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
    sb = next((v for v in nice if tw * v / mx >= 30), nice[-1])
    yb = h - 10
    o.append(f'<line x1="{left}" y1="{yb}" x2="{left + tw * sb / mx:.1f}" y2="{yb}" '
             f'stroke="{INK}" stroke-width=".8"/><text x="{left + tw * sb / mx + 4:.1f}" '
             f'y="{yb + 2.5}" fill="{MUT}" font-size="6.5">{sb:g}</text>')
    o.append("</svg>")
    return "".join(o)


def svg_coverage(m: dict, w: int = 640, h: int = 150) -> str:
    bins = m.get("coverage_bins") or []
    seqs = m.get("ref_seqs") or []
    if not bins:
        return ""
    if not seqs:
        lens = {}
        for c, st_, _ in bins:
            lens[c] = max(lens.get(c, 0), st_ + m.get("bin_size", 1000))
        seqs = list(lens.items())
    off, tot = {}, 0
    for c, L in seqs:
        off[c] = tot
        tot += L
    tot = tot or 1
    asm_mode = m.get("mode") == "assembly"      # v2.70: % of each window the contigs cover
    mean = (m.get("breadth_1x") if asm_mode else m.get("mean_depth")) or (sum(d for _, _, d in bins) / len(bins))
    cap = 100.0 if asm_mode else max(1.0, 3 * (mean or 1))
    pl, pr, pt, pb = 34, 8, 12, 30
    W, Hh = w - pl - pr, h - pt - pb

    def X(c, pos):
        return pl + W * (off.get(c, 0) + pos) / tot
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
         f'viewBox="0 0 {w} {h}" font-family="DejaVu Sans" font-size="7">']
    pts = []
    for c, st_, d in bins:
        y = pt + Hh * (1 - min(d, cap) / cap)
        pts.append(f"{X(c, st_):.1f},{y:.1f}")
    o.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{ACC}" '
             f'stroke-width=".8"/>')
    ym = pt + Hh * (1 - min(mean, cap) / cap)
    o.append(f'<line x1="{pl}" y1="{ym:.1f}" x2="{w - pr}" y2="{ym:.1f}" stroke="{MUT}" '
             f'stroke-dasharray="2,2" stroke-width=".5"/>')
    for c, s0, e0 in m.get("absent") or []:
        x0, x1 = X(c, s0), X(c, e0)
        o.append(f'<rect x="{x0:.1f}" y="{pt + Hh + 2}" width="{max(.8, x1 - x0):.1f}" '
                 f'height="5" fill="{STOP}"/>')
    for c, L in seqs:
        if off[c] > 0 and L / tot > 0.002:
            o.append(f'<line x1="{X(c, 0):.1f}" y1="{pt}" x2="{X(c, 0):.1f}" y2="{pt + Hh}" '
                     f'stroke="{RULE}" stroke-width=".4"/>')
    step = 0.5 if tot <= 3e6 else (1 if tot <= 8e6 else 2)
    v = 0.0
    while v * 1e6 <= tot:
        x = pl + W * v * 1e6 / tot
        o.append(f'<text x="{x:.1f}" y="{h - pb + 17}" text-anchor="middle" '
                 f'fill="{MUT}">{v:g}</text>')
        v += step
    o.append(f'<line x1="{pl}" y1="{pt + Hh}" x2="{w - pr}" y2="{pt + Hh}" stroke="{INK}" '
             f'stroke-width=".6"/>')
    o.append(f'<text x="{pl - 3}" y="{pt + 4}" text-anchor="end" fill="{MUT}">{cap:.0f}{"%" if asm_mode else "x"}</text>'
             f'<text x="{pl - 3}" y="{pt + Hh}" text-anchor="end" fill="{MUT}">0</text>')
    o.append((f'<text x="{pl}" y="{pt - 3}" fill="{MUT}">share of the reference covered by the assembly '
              f'(dashed: {mean:.0f} % overall; red: ≥ 1 kb no contig covers — absent from the isolate)'
              if asm_mode else
              f'<text x="{pl}" y="{pt - 3}" fill="{MUT}">read depth along the reference '
              f'(dashed: mean {mean:.0f}x; red: ≥ 1 kb with ≤ 2x — absent from the isolate)')
             + f'</text><text x="{pl + W / 2:.0f}" y="{h - 3}" text-anchor="middle" '
             f'fill="{MUT}">reference position (Mb)</text>')
    o.append("</svg>")
    return "".join(o)


def svg_dotplot(m: dict, size: int = 300) -> str:
    blocks = m.get("synteny_blocks") or []
    rs, qs = m.get("ref_seqs") or [], m.get("query_seqs") or []
    if not blocks or not rs or not qs:
        return ""
    ro, qo, rt, qt = {}, {}, 0, 0
    for c, L in rs:
        ro[c] = rt
        rt += L
    for c, L in qs:
        qo[c] = qt
        qt += L
    pl, pb, pt, pr = 30, 26, 8, 8
    W, Hh = size - pl - pr, size - pt - pb

    def X(c, p):
        return pl + W * (ro.get(c, 0) + p) / (rt or 1)

    def Y(c, p):
        return pt + Hh - Hh * (qo.get(c, 0) + p) / (qt or 1)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" '
         f'viewBox="0 0 {size} {size}" font-family="DejaVu Sans" font-size="7">',
         f'<rect x="{pl}" y="{pt}" width="{W}" height="{Hh}" fill="none" stroke="{INK}" '
         f'stroke-width=".5"/>']
    for c, L in qs:
        if qo[c] > 0 and L / (qt or 1) > 0.003:
            o.append(f'<line x1="{pl}" y1="{Y(c, 0):.1f}" x2="{pl + W}" y2="{Y(c, 0):.1f}" '
                     f'stroke="{RULE}" stroke-width=".4"/>')
    for c, L in rs:
        if ro[c] > 0 and L / (rt or 1) > 0.003:
            o.append(f'<line x1="{X(c, 0):.1f}" y1="{pt}" x2="{X(c, 0):.1f}" y2="{pt + Hh}" '
                     f'stroke="{RULE}" stroke-width=".4"/>')
    for tn, ts, te, qn, qs_, qe, strand in blocks:
        if strand == "+":
            x0, y0, x1, y1, col = X(tn, ts), Y(qn, qs_), X(tn, te), Y(qn, qe), ACC
        else:
            x0, y0, x1, y1, col = X(tn, ts), Y(qn, qe), X(tn, te), Y(qn, qs_), STOP
        o.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" '
                 f'stroke="{col}" stroke-width="1"/>')
    o.append(f'<text x="{pl + W / 2:.0f}" y="{size - 6}" text-anchor="middle" fill="{MUT}">'
             f'reference ({rt / 1e6:.2f} Mb)</text>'
             f'<text x="9" y="{pt + Hh / 2:.0f}" text-anchor="middle" fill="{MUT}" '
             f'transform="rotate(-90 9 {pt + Hh / 2:.0f})">isolate ({qt / 1e6:.2f} Mb)</text>')
    o.append("</svg>")
    return "".join(o)


def _cell(v, ok, warn=None, d=2, suffix=""):
    if v is None or v == "":
        return "—"
    try:
        f = float(v)
    except (TypeError, ValueError):
        return esc(str(v))
    col = GOOD if ok(f) else (WARN if warn and warn(f) else INK)
    wt = "700" if ok(f) else "400"
    return f'<span style="color:{col};font-weight:{wt}">{f:.{d}f}{suffix}</span>'


def section_anib_top(r: dict, n: int = 10) -> str:
    """Species identification by ANIb: the closest type strains (top n) with the call each gives."""
    ts = [p for p in ((r.get("typestrain") or {}).get("type_strains") or [])
          if p.get("anib") is not None or p.get("skani_ani") is not None]
    if not ts:
        return ""

    def a(p):
        return p.get("anib") if p.get("anib") is not None else p.get("skani_ani")
    ts = sorted(ts, key=lambda p: -(a(p) or 0))[:n]
    lab = "ANIb" if any(p.get("anib") is not None for p in ts) else "ANI (skani)"
    rows = []
    for i, p in enumerate(ts, 1):
        v = a(p)
        call = ("same species" if v >= 96 else "same species (95–96 %, confirm by dDDH)" if v >= 95
                else "different species, same genus" if v >= 80 else "different species")
        strain = _cs(p.get("strain"))
        rows.append([str(i), f"<i>{esc(p.get('organism', ''))}</i>" + (f" {esc(strain)}" if strain else "")
                     + "<sup>T</sup>", f"<span class='mono'>{esc(p.get('accession', ''))}</span>",
                     _cell(v, lambda x: x >= 95, lambda x: x >= 90),
                     _cell(p.get("anib_cov_q"), lambda x: False, d=1), esc(call)])
    return (f"<h3>Species identification by {lab} — closest {len(rows)} type strains</h3>"
            + tbl(["#", "Type strain", "Genome", f"{lab} %", "aligned %", "Interpretation"], rows,
                  left=(1, 2, 5), nowrap=(2,),
                  caption=f"{lab} of the assembly against the closest type-strain genomes (NCBI 'assembly from "
                  "type material'), best first. ≥ 95–96 % = same species (Richter &amp; Rosselló-Móra 2009); the "
                  "full comparison (ANIm, TETRA, skani, 16S) follows under Comparison with type strains."))


def section_typestrain(r: dict) -> str:
    t = r.get("typestrain") or {}
    if not t or (not t.get("type_strains") and not t.get("rrna_type")):
        return ""
    S = r["sample"]
    out = ["<h3>Comparison with type strains (JSpecies / TYGS-style)</h3>"]
    v = t.get("verdict") or {}
    if v:
        col = {"known": GOOD, "borderline": WARN, "novel": ACC}.get(v.get("level"), MUT)
        out.append(f'<div class="note" style="border-left:3px solid {col}"><b style="color:'
                   f'{col}">{esc(v.get("call", "").capitalize())}</b> — {esc(v.get("text", ""))}'
                   f'</div>')
    ts = t.get("type_strains") or []
    if ts:
        rows = []
        for i, p in enumerate(ts, 1):
            sp, strain = p.get("organism", ""), _cs(p.get("strain"))
            rows.append([
                str(i), f"<i>{esc(sp)}</i>" + (f" {esc(strain)}" if strain else "") + "<sup>T</sup>",
                f"<span class='mono'>{esc(p.get('accession', ''))}</span>",
                _cell(p.get("anib"), lambda x: x >= 95, lambda x: x >= 90),
                _cell(p.get("anib_cov_q"), lambda x: False, d=1),
                _cell(p.get("anim"), lambda x: x >= 95, lambda x: x >= 90),
                _cell(p.get("tetra"), lambda x: x >= 0.999, lambda x: x >= 0.989, d=4),
                _cell(p.get("skani_ani"), lambda x: x >= 95, lambda x: x >= 90),
                _cell(p.get("rrna_identity"), lambda x: x >= 98.65, d=2)])
        out.append(tbl(["#", "Type strain", "Genome", "ANIb %", "aligned %", "ANIm %",
                        "TETRA", "skani %", "16S %"], rows, left=(1, 2), nowrap=(2,),
                       caption="ANIb: mean identity of 1020-nt fragments (blastn, ≥ 70 % "
                       "coverage, ≥ 30 % identity), average of both directions; aligned = "
                       "share of the isolate genome in accepted fragments. ANIm: nucmer "
                       "--mum + delta-filter -1. TETRA: tetranucleotide z-score correlation. "
                       "Green = above the species threshold (ANI ≥ 95 %, TETRA ≥ 0.999, "
                       "16S ≥ 98.65 %); amber = transition zone. Type-strain genomes: NCBI "
                       "'assembly from type material'."))
    gt, rt = t.get("genome_tree"), t.get("rrna_tree")
    if gt:
        out.append(f'<figure>{svg_tree(gt, S)}<figcaption>Genome tree of the isolate and '
                   f'its closest type strains — {esc(t.get("genome_tree_method", ""))}. '
                   f'Comparable to the TYGS genome tree, but built from ANI distances '
                   f'rather than GBDP; no branch support.</figcaption></figure>')
    if rt:
        out.append(f'<figure>{svg_tree(rt, S)}<figcaption>16S rRNA gene tree — '
                   f'{esc(t.get("rrna_tree_method", ""))}; numbers are bootstrap support '
                   f'(≥ 50 shown). Type-strain sequences: NCBI RefSeq 16S.</figcaption>'
                   f'</figure>')
    r16 = t.get("rrna_type") or []
    if r16:
        rows = [[f"<i>{esc(x['species'])}</i>" + (f" {esc(_cs(x.get('strain')))}"
                 if _cs(x.get("strain")) else "") + "<sup>T</sup>",
                 f"<span class='mono'>{esc(x['accession'])}</span>",
                 _cell(x.get("identity"), lambda y: y >= 98.65, d=2),
                 str(x.get("aln_len", ""))] for x in r16[:10]]
        out.append(tbl(["Closest type strains by 16S", "Record", "Identity %", "Aligned bp"],
                       rows, left=(0, 1), caption="Best of all 16S copies against NCBI "
                       "RefSeq 16S (type material). ≥ 98.65 % is compatible with the same "
                       "species but does not prove it."))
    out.append('<p class="dim" style="font-size:7.6pt">Files (in <span class="mono">samples/'
               f'{esc(S)}/taxonomy/</span> of the result folder): <span class="mono">'
               'type_strain_ani.csv, type_strain_16S.csv, ani_matrix_skani.tsv, '
               f'{esc(S)}_genome_tree.nwk, {esc(S)}_16S_tree.nwk, {esc(S)}_16S_alignment.fasta'
               '</span>. dDDH (TYGS/GGDC) is not computed here — submit the assembly to TYGS '
               'when a formal dDDH value is required.</p>')
    return "".join(out)


def _rel(out_dir, p) -> str:
    """A result path as the customer sees it (relative to the result folder)."""
    try:
        return str(Path(p).resolve().relative_to(Path(out_dir).resolve()))
    except Exception:
        return Path(p).name if p else ""


def section_mlst_tree(r: dict) -> str:
    m = r.get("mlst_tree") or {}
    if not m:
        return ""
    if m.get("status") != "ok":
        return (f"<p class='dim'>MLST tree: {esc(m.get('status', 'not built'))}.</p>")
    others = [x for x in m.get("isolates", []) if not x.startswith(r["sample"] + " ")]
    out = [f'<figure>{svg_tree(m["newick"], r["sample"] + " ", highlight=set(m.get("isolates", [])), plain=True)}'
           f'<figcaption>MLST tree (MLSA, the 7 housekeeping genes) — {esc(m.get("method", ""))}. '
           f'The isolate{"s of this run" if others else ""} in colour, with the '
           f'{esc(m.get("n_sts", ""))} closest sequence types of the PubMLST profile table '
           f'(identical, single-, double- … locus variants); CC = clonal complex. Branch '
           f'numbers: bootstrap support ≥ 50. An MLST tree places the isolate among known '
           f'lineages of its species — the core-gene tree below resolves deeper '
           f'relationships.</figcaption></figure>']
    cl = m.get("closest") or []
    if cl:
        rows = [[f"ST{esc(x['st'])}", esc(x.get("clonal_complex") or "—"),
                 f"{esc(x['shared_alleles'])}/{len(m.get('genes') or []) or 7}",
                 f"<span class='mono'>{esc(x.get('profile', ''))}</span>"] for x in cl[:6]]
        out.append(tbl(["ST", "Clonal complex", "Shared alleles", "Allelic profile"], rows,
                       left=(1, 3), nowrap=(0,), caption="Closest sequence types in the "
                       "PubMLST profile table (all STs in the tree: mlst_tree/ folder of the "
                       "results)."))
    return "".join(out)


def section_core_tree(r: dict) -> str:
    c = r.get("core_tree") or {}
    if not c:
        return ""
    out = ["<h3>Core-gene phylogeny (autoMLST-style)</h3>"]
    if c.get("status") != "ok":
        out.append(f"<p class='dim'>{esc(c.get('status', 'not built'))}.</p>")
        return "".join(out)
    out.append(f'<figure>{svg_tree(c["newick"], r["sample"] + " ", highlight=set(c.get("isolates", [])))}'
               f'<figcaption>Multi-locus species tree from conserved single-copy '
               f'housekeeping genes, after autoMLST (Alanjary et al. 2019) — '
               f'{esc(c.get("method", ""))}. {esc(c.get("n_genomes", ""))} genomes: this isolate, its closest '
               f'type strains (<sup>T</sup>), the GTDB species representatives and, to reach the 15–20 '
               f'genomes autoMLST uses, other strains of the species (NCBI RefSeq complete genomes). '
               f'Branch numbers: bootstrap support ≥ 50.</figcaption></figure>')
    mk = c.get("markers") or []
    if mk:
        out.append(f"<p class='dim' style='font-size:7.6pt'>Markers ({len(mk)}): "
                   + esc(", ".join(mk[:40])) + (" …" if len(mk) > 40 else "")
                   + ". Full list: core_gene_tree/ folder of the results.</p>")
    return "".join(out)


def section_card(r: dict) -> str:
    if "card" not in r:
        return ""
    hits = r.get("card") or []
    out = ["<h3>Resistance genes — CARD</h3>"]
    if not hits:
        out.append("<p>No CARD reference gene at ≥ 80 % identity and coverage.</p>")
        return "".join(out)
    rows = [[f"<b>{esc(h.get('gene', ''))}</b>", esc((h.get("drug_class") or "")[:90]),
             pct(h.get("identity")), pct(h.get("coverage")),
             f"<span class='mono'>{esc(h.get('contig', ''))}</span>"] for h in hits[:60]]
    out.append(tbl(["Gene (CARD)", "Drug class", "Identity", "Coverage", "Contig"], rows,
                   left=(0, 1), nowrap=(4,), caption=f"abricate against the Comprehensive "
                   f"Antibiotic Resistance Database (CARD; protein homolog models as "
                   f"nucleotide sequences), ≥ 80 % identity and coverage. {len(hits)} hit(s)"
                   + (" — first 60 shown; all in amr_card.csv." if len(hits) > 60 else ".")
                   + " CARD also lists intrinsic efflux pumps and their regulators (acr, mdt, "
                   "emr, mar…), present in every strain of a species; acquired genes are "
                   "the ones that matter clinically. Point-mutation models are not screened "
                   "here (AMRFinderPlus covers them for the species it knows)."))
    return "".join(out)


COG_GROUP_ORDER = ("INFORMATION STORAGE AND PROCESSING", "CELLULAR PROCESSES AND SIGNALING",
                   "METABOLISM", "POORLY CHARACTERIZED")


def _cog_col(x: dict) -> str:
    """The genome map's colour for a COG letter (same legend in the map and the bar chart)."""
    try:
        from wgs_extras import COG_COLORS
        return COG_COLORS.get(x.get("letter", ""), "") or x.get("color") or "#888"
    except Exception:
        return x.get("color") or "#888"


def section_cog(r: dict) -> str:
    """Genes per COG functional category (COGclassifier), grouped as NCBI groups them."""
    c = r.get("cog") or {}
    if c.get("status") != "ok":
        return ""
    cnt = [x for x in c.get("counts") or [] if x.get("count")]
    tot = c.get("n_classified") or sum(x["count"] for x in cnt) or 1
    nprot = c.get("n_proteins") or 0
    grp = {g: i for i, g in enumerate(COG_GROUP_ORDER)}
    cnt.sort(key=lambda x: (grp.get((x.get("group") or "").upper(), 9), x.get("letter", "")))
    mx = max((x["count"] for x in cnt), default=1)
    rows, last = [], None
    for x in cnt:
        g = (x.get("group") or "").capitalize()
        col = _cog_col(x)
        bar = (f"<span style='display:inline-block;height:7px;width:{max(1, round(34 * x['count'] / mx))}mm;"
               f"background:{esc(col)};border-radius:2px'></span>")
        rows.append([esc(g) if g != last else "", f"<b>{esc(x.get('letter', ''))}</b>",
                     esc(x.get("description", "")), fmt(x["count"]),
                     "&lt; 0.1%" if 100 * x["count"] / tot < 0.05 else pct(100 * x["count"] / tot, 1), bar])
        last = g
    src = "Bakta proteins" if c.get("source") == "Bakta proteins" else "proteins predicted with prodigal"
    return ("<h3>Functional categories (COG)</h3>"
            + tbl(["Group", "COG", "Category", "Genes", "% of classified", ""], rows,
                  left=(0, 2, 5), nowrap=(1, 3, 4),
                  caption=f"COGclassifier: {src} searched with RPS-BLAST against the COG "
                  f"profiles of NCBI CDD (best hit, e ≤ 0.01); each COG maps to one functional "
                  f"category. {fmt(tot)} of {fmt(nprot)} proteins "
                  f"({pct(100 * tot / nprot, 1) if nprot else '—'}) classified; the rest match no "
                  f"COG. Per-gene assignments: samples/{esc(r['sample'])}/cog/cog_classify.tsv; all "
                  "samples: cog_categories.csv."))


GENOME_MAPS = ("both", "cog", "genes")       # which CGView map(s) a report shows


def _cg_png(r: dict, cg: dict, out_dir) -> Path | None:
    f = (cg.get("files") or {})
    p = f.get("png_small") or f.get("png")
    if not p:
        return None
    pp = Path(p)
    if not pp.exists() and out_dir:
        pp = Path(out_dir) / "samples" / r["sample"] / "cgview" / Path(p).name
    return pp if pp.exists() else None


def figure_cgview(r: dict, out_dir=None, genome_map: str = "both") -> str:
    """The CGView map(s) as embedded PNGs: genome_map 'cog' (genes coloured by COG category),
    'genes' (the annotated genes) or 'both'; '' when nothing was drawn. A run from before the
    'genes' map existed shows its COG map whatever is asked."""
    cg = r.get("cgview") or {}
    gm = genome_map if genome_map in GENOME_MAPS else "both"
    gg = cg.get("genes") or {}
    have_genes = gg.get("status") == "ok" and _cg_png(r, gg, out_dir) is not None
    out = []
    if gm in ("both", "cog") or not have_genes:
        out.append(_figure_cgview_cog(r, out_dir))
    if gm in ("both", "genes") and have_genes:
        out.append(_figure_cgview_genes(r, gg, out_dir))
    return "".join(x for x in out if x)


def _rings_note(cg: dict) -> str:
    """v2.81: the map marks one gene source. Say which, so nobody reads a quiet map as a clean
    genome — the other screens keep their own tables."""
    rings = cg.get("gene_rings")
    if not rings or len(rings) >= 3:
        return ""
    lab = {"card": "CARD resistance", "amr": "AMRFinderPlus AMR", "vf": "VFDB virulence"}
    names = ", ".join(lab.get(x, x) for x in rings)
    return (f" Only the {esc(names)} genes are marked on this map; the other screens are "
            "reported in the tables of this section.")


def _figure_cgview_genes(r: dict, gg: dict, out_dir) -> str:
    import base64
    pp = _cg_png(r, gg, out_dir)
    if not pp:
        return ""
    b64 = base64.b64encode(pp.read_bytes()).decode()
    marks = gg.get("marks") or {}
    bits = []
    if marks.get("card"):
        bits.append(f"{marks['card']} CARD gene(s) (red, labelled)")
    if marks.get("amr"):
        bits.append(f"{marks['amr']} AMRFinderPlus AMR gene(s)")
    if marks.get("vf"):
        bits.append(f"{marks['vf']} VFDB hit(s) (orange)")
    bk = r.get("bakta") or {}
    src = "Bakta" if (bk.get("summary") or bk.get("files")) else "prodigal"
    lab = gg.get("labelled_genes") or 0
    return (f'<figure><img src="data:image/png;base64,{b64}" style="width:150mm;max-width:100%">'
            f'<figcaption>Circular genome map — annotated genes (CGView; Stothard &amp; Wishart 2005). '
            f'From the outside in: {", ".join(bits) + "; " if bits else ""}coding sequences on the forward '
            f'and reverse strand from the {src} annotation'
            + (" — dark / light blue: a protein of known function, grey: hypothetical protein"
               if src == "Bakta" else "")
            + (f"; {lab} named genes labelled, spread evenly round the genome" if lab else "")
            + "; tRNA / rRNA genes (rRNA labelled 16S / 23S / 5S); "
            + ("contigs; " if (r.get("assembly") or {}).get("contigs", 1) > 1 else "")
            + "GC content and GC skew. Full-size PNG / SVG: "
            f"samples/{esc(r['sample'])}/cgview/{esc(r['sample'])}_cgview_genes.*"
            + _rings_note(gg) + "</figcaption></figure>")


def _figure_cgview_cog(r: dict, out_dir=None) -> str:
    """The COG-coloured CGView map as an embedded PNG (base64), or '' when it was not drawn."""
    import base64
    cg = r.get("cgview") or {}
    pp = _cg_png(r, cg, out_dir)
    if not pp:
        return ""
    b64 = base64.b64encode(pp.read_bytes()).decode()
    marks = cg.get("marks") or {}
    bits = []
    if marks.get("card"):
        bits.append(f"{marks['card']} CARD gene(s) (red, labelled)")
    if marks.get("amr"):
        bits.append(f"{marks['amr']} AMRFinderPlus AMR gene(s)")
    if marks.get("vf"):
        bits.append(f"{marks['vf']} VFDB hit(s) (orange)")
    bk = r.get("bakta") or {}
    from_bakta = bool(bk.get("summary") or bk.get("files"))
    atool = bk.get("tool") or (r.get("annotation_tool") or "Bakta")
    if cg.get("cog_categories"):
        genes = (f"coding sequences on the forward and reverse strand "
                 f"({atool if from_bakta else 'prodigal'}), coloured by COG category"
                 + (" (COGclassifier)" if (r.get("cog") or {}).get("status") == "ok" else "")
                 + "; " + ("tRNA / rRNA genes; " if from_bakta else ""))
    elif cg.get("annotated") and not from_bakta:
        genes = "coding sequences predicted with prodigal (not coloured — COG classification failed); "
    elif cg.get("annotated"):
        genes = ("coding sequences on the forward (dark blue) and reverse (light blue) strand "
                 "(Bakta; not coloured by function — COG categories were not assigned); "
                 "tRNA / rRNA genes; ")
    else:
        genes = "(no Bakta annotation — genes not drawn); "
    return (f'<figure><img src="data:image/png;base64,{b64}" style="width:150mm;max-width:100%">'
            f'<figcaption>Circular genome map{" — COG categories" if cg.get("cog_categories") else ""} drawn with CGView (Stothard &amp; Wishart 2005). '
            f'From the outside in: {", ".join(bits) + "; " if bits else ""}' + genes
            + ("contigs; " if (r.get("assembly") or {}).get("contigs", 1) > 1 else "")
            + "GC content and GC skew as deviation from the genome average. Full-size PNG / "
            f"SVG: samples/{esc(r['sample'])}/cgview/." + _rings_note(cg)
            + "</figcaption></figure>")


def variants_html(m: dict, tblf, top: int = 25) -> str:
    """v2.72: consensus + variant table against the mapping reference (wgs_variants.py)."""
    vs = m.get("variants") or {}
    if not vs:
        return ""
    reads = vs.get("mode") == "reads"
    eff = vs.get("effects") or {}
    order = ["nonsense (stop gained)", "start lost", "stop lost", "missense", "synonymous", "non-coding gene",
             "intergenic"]
    fs = sum(x for k, x in eff.items() if k.startswith("frameshift"))
    inf = sum(x for k, x in eff.items() if k.startswith("in-frame"))
    parts = [f"{esc(k)} {eff[k]:,}" for k in order if eff.get(k)]
    parts += ([f"frameshift {fs:,}"] if fs else []) + ([f"in-frame indel {inf:,}"] if inf else [])
    o = [f"<h4>Variants and consensus against {esc(m.get('accession', ''))}</h4>",
         "<p>" + (f"Called from the reads (samtools mpileup, haploid): a base or indel is called where ≥ "
                  f"{int(100 * (vs.get('min_af') or 0.8))} % of ≥ {vs.get('min_dp') or 10} reads agree; a second base at "
                  "20–80 % is listed as a mixed site (IUPAC code in the consensus); positions under 5 reads are N. "
                  if reads else "From the alignment of the contigs (minimap2 asm20 cs tags); reference stretches no "
                  "contig covers are N in the consensus. ")
         + f"SNPs <b>{vs.get('snp', 0):,}</b> · insertions <b>{vs.get('ins', 0):,}</b> · deletions "
           f"<b>{vs.get('del', 0):,}</b>" + (f" · mixed sites <b>{vs.get('mixed', 0):,}</b>" if reads else "")
         + (f". Effects: {'; '.join(parts)}." if parts and vs.get("annotated") else
            ". No reference annotation (GFF3) was available — variants are not placed in genes.")
         + "</p>"]
    rows = []
    for v in (vs.get("top") or [])[:top]:
        rows.append([f"<span class='mono'>{esc(v.get('contig', ''))}:{v.get('position', '')}</span>",
                     f"<span class='mono'>{esc(str(v.get('ref', ''))[:12])}&gt;{esc(str(v.get('alt', ''))[:12])}</span>",
                     esc(v.get("type", "")),
                     f"<i>{esc(v.get('gene', ''))}</i> {esc(v.get('locus_tag', ''))}".strip(),
                     esc((v.get("product") or "")[:60]), esc(v.get("aa_change", "") or ""), esc(v.get("effect", "")),
                     f"{float(v['alt_freq']) * 100:.0f} %" if v.get("alt_freq") not in (None, "") else "—"])
    if rows:
        o.append(tblf(["Position", "Change", "Type", "Gene", "Product", "AA change", "Effect", "Reads"], rows,
                      caption=f"Variants with the largest effect first (top {len(rows)} of "
                              f"{vs.get('snp', 0) + vs.get('ins', 0) + vs.get('del', 0):,}; all in variants.tsv / .xlsx)",
                      left=(0, 3, 4, 6)))
    o.append('<p class="dim" style="font-size:7.6pt">Files: <span class="mono">reference_consensus.fasta, '
             'variants.vcf, variants.tsv, variants.xlsx</span> (the reference sequence with the isolate\'s bases; '
             'every variant with gene, codon and amino-acid change).</p>')
    return "".join(o)


def section_serovar(r: dict) -> str:
    """Salmonella serovar from two tools (v2.81). SISTR is the primary; SeqSero2 is the check.
    When they differ the row is marked and neither is printed as the serovar."""
    sv = r.get("serovar") or {}
    if not sv or "not applicable" in str(sv.get("status", "")):
        return ""
    out = ["<h3>Serovar (Salmonella)</h3>"]
    si, ss = sv.get("sistr") or {}, sv.get("seqsero2") or {}
    if si.get("status") != "ok" and ss.get("status") != "ok":
        return "".join(out) + ("<p class='dim'>" + esc(sv.get("status") or sv.get("note")
                               or "not run") + "</p>")
    rows = [["SISTR (cgMLST)", esc(si.get("serovar") or "—"),
             esc(si.get("serovar_antigen") or "—"),
             esc(" ".join(x for x in (si.get("serogroup"), si.get("h1"), si.get("h2")) if x) or "—"),
             esc(si.get("qc_status") or "—") if si.get("status") == "ok"
             else f"<span style='color:{STOP}'>{esc(si.get('status', ''))}</span>"],
            ["SeqSero2 (k-mer)", esc(ss.get("serovar") or "—"),
             esc(ss.get("antigenic_profile") or "—"), "—",
             esc(ss.get("note") or "—") if ss.get("status") == "ok"
             else f"<span style='color:{STOP}'>{esc(ss.get('status', ''))}</span>"]]
    agree = sv.get("agree")
    both = sv.get("both_run")
    head = (f"<p><b>Serovar: {esc(sv.get('serovar') or '—')}</b> — both tools agree.</p>"
            if agree else
            f'<div class="note" style="border-color:{STOP}"><b>The two tools disagree — '
            f'no serovar is reported for this isolate without confirmation.</b><br>'
            f'{esc(sv.get("disagreement", ""))}</div>' if both else
            f"<p><b>Serovar: {esc(sv.get('serovar') or '—')}</b> — one tool only "
            f"({esc(sv.get('note', ''))}).</p>")
    out.append(head)
    out.append(_tbl(["Tool", "Serovar", "Antigenic formula", "O / H antigens", "QC"], rows,
                    "SISTR assigns the serovar from its cgMLST profile and from the antigen "
                    "genes; SeqSero2 reads the antigen k-mers of the same assembly. They are "
                    "independent, so agreement is evidence and disagreement is a reason to "
                    "serotype by slide agglutination. Table: serovar.csv."))
    return "".join(out)


# ── colistin: the LPS-modification genes (v2.82) ──────────────────────────────
COLISTIN_BAD = ("absent", "truncated", "frameshift", "interrupted by an insertion", "pseudogene")


def _lolliplot(gene: str, length: int, subs: list, width: int = 520) -> str:
    """The substitutions of one protein on its own axis: the protein as a bar, a lollipop per
    change, taller where more isolates of the run carry it. Drawn here rather than with
    trackViewer so the WGS report keeps its one way of drawing a figure."""
    if not length or not subs:
        return ""
    top = max(1, max(int(s.get("isolates_in_run") or 1) for s in subs))
    x0, x1 = 34, width - 14
    scale = (x1 - x0) / max(1, length)
    # work out how high the labels will stack before deciding how tall the canvas must be,
    # or a crowded protein pushes its topmost labels off the picture
    order = sorted(subs, key=lambda z: z.get("pos") or 0)
    lv: dict = {}
    spread: list = []
    for s in order:
        x = x0 + scale * max(0, min(length, int(s.get("pos") or 0)))
        w = 6 * max(4, len(str(s.get("label", ""))))
        k = 0
        while any(abs(px - x) < w for px in lv.get(k, [])):
            k += 1
        lv.setdefault(k, []).append(x)
        spread.append(k)
    h = 70 + 12 * min(top, 6) + 10 * max(spread or [0])
    base = h - 22
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{h}" '
           f'viewBox="0 0 {width} {h}" font-family="DejaVu Sans" font-size="7.5">']
    out.append(f'<rect x="{x0}" y="{base - 5}" width="{x1 - x0}" height="10" rx="3" '
               f'fill="{FAINT}" stroke="{RULE}" stroke-width=".7"/>')
    out.append(f'<text x="{x0 - 4}" y="{base + 3}" text-anchor="end" fill="{MUT}">{esc(gene)}</text>')
    out.append(f'<text x="{x1}" y="{base + 16}" text-anchor="end" fill="{MUT}">{length} aa</text>')
    out.append(f'<text x="{x0}" y="{base + 16}" fill="{MUT}">1</text>')
    labels: list[str] = []
    for s, lvl in zip(order, spread):
        pos = int(s.get("pos") or 0)
        x = x0 + scale * max(0, min(length, pos))
        n = int(s.get("isolates_in_run") or 1)
        stem = 14 + 11 * min(n, 6)
        y = base - 5 - stem
        col = (STOP if s.get("kind") != "substitution"
               or s.get("provean_verdict") == "deleterious"
               or s.get("sift_verdict") == "affects function"
               else ACC if s.get("in_second_reference") is False else MUT)
        dy = -10 * lvl
        out.append(f'<line x1="{x:.1f}" y1="{base - 5}" x2="{x:.1f}" y2="{y + dy:.1f}" '
                   f'stroke="{col}" stroke-width="1.1"/>')
        out.append(f'<circle cx="{x:.1f}" cy="{y + dy:.1f}" r="{3 + min(n - 1, 3)}" fill="{col}"/>')
        # the labels go on last, each on a white halo, so a neighbour's stem cannot cross one
        labels.append(f'<text x="{x:.1f}" y="{y + dy - 6:.1f}" text-anchor="middle" fill="{INK}" '
                      f'stroke="#fff" stroke-width="2.6" paint-order="stroke">'
                      f'{esc(s.get("label", ""))}' + (f' ×{n}' if n > 1 else "") + '</text>')
    out += labels
    out.append("</svg>")
    return "".join(out)


def _colistin_tools(c: dict) -> str:
    """Which of the scoring tools ran, and the one that cannot: PolyPhen-2 scores human proteins
    only, so it is named here rather than left as a blank column."""
    db = Path(c.get("provean_db", "")).name
    ran, silent, missing = [], [], []
    for key, label in (("provean", "PROVEAN (deleterious below −2.5)"),
                       ("sift", "SIFT4G (affects function below 0.05)")):
        if c.get(key):
            ran.append(label)
        elif c.get(key + "_installed"):
            silent.append(label.split(" (")[0])
        else:
            missing.append(label.split(" (")[0])
    out = ""
    if ran:
        out += ("Substitutions scored with " + " and ".join(ran)
                + (f", homologs from <span class='mono'>{esc(db)}</span>" if db else "") + ". ")
    if silent:
        out += (", ".join(silent) + (" is" if len(silent) == 1 else " are")
                + " installed but returned no score for this run, so "
                + ("that column is" if len(silent) == 1 else "those columns are")
                + " empty — see logs_colistin.log. ")
    if missing:
        out += ("Not installed on the computer that ran this, so "
                + ("that column is" if len(missing) == 1 else "those columns are")
                + " empty: " + ", ".join(missing) + " (setup_wgs.sh --colistin). ")
    out += ("PolyPhen-2 is not run on any computer: it scores human proteins only — its training "
            "set, its features and its databases are human — so it cannot be applied to a "
            "bacterial protein. ")
    if c.get("isescan"):
        out += "Insertion sequences named by ISEScan. "
    return out


def section_colistin(r: dict) -> str:
    """mgrB, phoP, phoQ, pmrA and pmrB against the reference strain. The verdict first, because a
    disrupted gene matters more than any substitution; then the substitutions with their
    evidence; then one figure per gene that has something on it."""
    c = r.get("colistin") or {}
    if not c:
        return ""
    out = ["<h3>Colistin resistance — the LPS-modification genes</h3>"]
    if c.get("status") != "ok":
        return "".join(out) + f"<p class='dim'>{esc(c.get('status', 'not run'))}</p>"
    ref = c.get("reference") or {}
    sec = c.get("second_reference") or {}
    out.append("<p>mgrB, phoP, phoQ, pmrA (basR) and pmrB (basS) compared with "
               f"<i>{esc(ref.get('organism', ''))}</i> {esc(ref.get('strain', ''))} "
               f"<span class='mono'>{esc(ref.get('accession', ''))}</span>"
               + (f", with <span class='mono'>{esc(sec.get('accession', ''))}</span> as the second "
                  "opinion" if sec else "") + ". "
               + _colistin_tools(c)
               + "A gene that differs from the reference is not by itself a resistant isolate: "
               "read this beside the colistin MIC.</p>")
    genes = c.get("genes") or []
    rows = []
    for g in genes:
        v = g.get("verdict", "")
        mark = (f"<span style='color:{STOP}'><b>{esc(v)}</b></span>" if v in COLISTIN_BAD
                else f"<b>{esc(v)}</b>" if v == "substitutions" else esc(v))
        rows.append([f"<i>{esc(g['gene'])}</i>", mark, esc(g.get("detail", "")) or "—",
                     str(len([s for s in g.get("substitutions", [])
                              if s.get("kind") == "substitution"])),
                     esc("; ".join(g.get("amrfinder", []) or [])) or "—",
                     esc(g.get("source", "")) or "—"])
    out.append(tbl(["Gene", "Verdict", "What was found", "Substitutions", "AMRFinderPlus",
                    "Read from"], rows, left=(1, 2, 4), nowrap=(0,), caption=
                   "'Read from': the isolate's own annotation, or the reference gene found in the "
                   "assembly by BLAST. A verdict in red is a disrupted gene — for mgrB that is the "
                   "usual route to colistin resistance in Klebsiella, and it matters more than any "
                   "substitution. Table: colistin_summary.csv."))
    subs = [(g["gene"], s) for g in genes for s in g.get("substitutions", [])]
    if subs:
        rows = []
        for gene, s in subs:
            ev = []
            if s.get("in_second_reference") is True:
                ev.append("also in the second reference")
            elif s.get("in_second_reference") is False:
                ev.append("not in the second reference")
            if s.get("isolates_in_run", 0) > 1:
                ev.append(f"{s['isolates_in_run']} isolates of this run")
            rows.append([f"<i>{esc(gene)}</i>",
                         f"<span class='mono'>{esc(s.get('label', ''))}</span>",
                         esc(s.get("kind", "")),
                         (f"{s['provean']:.2f} ({esc(s.get('provean_verdict', ''))})"
                          if s.get("provean") is not None else "—"),
                         (f"{s['sift']:.3f} ({esc(s.get('sift_verdict', ''))})"
                          if s.get("sift") is not None else "—"),
                         esc("; ".join(ev)) or "—"])
        out.append(tbl(["Gene", "Change", "Kind", "PROVEAN", "SIFT", "Evidence"], rows,
                       left=(2, 3, 4, 5), nowrap=(0, 1), caption=
                       "Numbering is the reference protein's. A change the second reference "
                       "carries too is a difference between reference strains, not a finding of "
                       "this isolate. Table: colistin_variants.csv — the same rows, for "
                       "trackViewer or any other plotting tool."))
    figs = []
    for g in genes:
        ss = g.get("substitutions") or []
        if ss and g.get("ref_length"):
            figs.append(f'<figure>{_lolliplot(g["gene"], g["ref_length"], ss)}'
                        f'<figcaption>{esc(g["gene"])} — where each change sits on the protein. '
                        "A taller lollipop is carried by more isolates of this run; red marks a "
                        "change PROVEAN or SIFT calls damaging, or one that is not a plain "
                        "substitution.</figcaption></figure>")
    out += figs
    return "".join(out)


def section_qrdr(r: dict) -> str:
    """The quinolone-resistance point mutations, from the AMRFinderPlus rows of this run."""
    try:
        import wgs_extras as WX
        rows_ = WX.qrdr_rows(r)
    except Exception:
        return ""
    org = r.get("amr_organism")
    if not rows_:
        if not org:
            return ""
        return ("<h4>QRDR point mutations</h4><p class='dim'>None found in gyrA, gyrB, parC or "
                f"parE (AMRFinderPlus, organism <i>{esc(org)}</i>).</p>")
    rows = [[f"<b>{esc(x['gene'])}</b>",
             f"<span class='mono'>{esc(x['mutation'])}</span>" if x["mutation"] else "—",
             esc(x.get("subclass") or x.get("class", "")), esc(x.get("method", "")),
             pct(x.get("identity")),
             f"<span class='mono'>{esc(x.get('contig', ''))}</span>"] for x in rows_]
    return ("<h4>QRDR point mutations</h4>" + tbl(
        ["Gene", "Substitution", "Resistance", "Method", "Identity", "Contig"], rows,
        left=(2, 3), nowrap=(0, 1, 5), caption=
        "The quinolone resistance-determining regions of gyrA, gyrB, parC and parE, taken from "
        "the point-mutation rows AMRFinderPlus reported for this organism — the same screen as "
        "the table above, not a second one. Table: qrdr_mutations.csv."))


def section_mapping(r: dict) -> str:
    m = r.get("mapping") or {}
    if not m:
        return ""
    asm_mode = m.get("mode") == "assembly"
    user = m.get("chosen_by") == "user"
    out = ["<h3>Mapping to " + ("the reference genome chosen by the user" if user else
                                "the closest reference genome") + "</h3>"]
    ref = (f"<i>{esc(m.get('reference', ''))}</i>"
           + (f" {esc(_cs(m.get('strain')))}" if _cs(m.get("strain")) and _cs(m.get("strain"))
              not in m.get("reference", "") else "")
           + ("<sup>T</sup>" if m.get("type_strain") else "")
           + f" (<span class='mono'>{esc(m.get('accession', ''))}</span>, "
             f"{bp(m.get('ref_length'))}, {m.get('ref_contigs', '?')} sequence(s))")
    out.append(f"<p>Reference: {ref}"
               + (" — chosen by the user" if user else
                  " — picked automatically (closest type strain, else the closest GTDB genome)") + ".</p>")
    if asm_mode:
        out.append('<p class="dim">' + ("The reads of this run are no longer in its upload folder" if
                                        m.get("reads_unavailable") else "No reads in this run (an assembly was supplied)")
                   + ' — the contigs alone are aligned to the reference: coverage is the share of the reference '
                   'the assembly covers.</p>')
    elif m.get("ref_note"):
        out.append(f'<p class="dim">{esc(m["ref_note"])}.</p>')
    rows = [
        ["Reads mapped", pct(m.get("reads_mapped_pct"), 1),
         "Assembly aligned to reference", pct(m.get("asm_query_aligned_pct"), 1)],
        ["Mean depth on reference", f"{num(m.get('mean_depth'), 0)}x",
         "Reference covered by assembly", pct(m.get("asm_ref_aligned_pct"), 1)],
        ["Reference covered ≥ 1x / ≥ 10x",
         f"{pct(m.get('breadth_1x'), 1)} / {pct(m.get('breadth_10x'), 1)}",
         "Identity in aligned blocks (gap-compressed)", pct(m.get("alignment_identity"), 2)],
        ["Reference regions absent (≥ 1 kb)",
         f"{m.get('absent_regions', '—')} ({bp(m.get('absent_bp'))})",
         "SNPs / indels vs reference",
         f"{fmt(m.get('snps'))} / {fmt(m.get('indels'))} "
         f"({num(m.get('snps_per_100kb'), 0)} SNPs per 100 kb)"],
        ["", "", "Isolate-specific regions (≥ 5 kb)",
         f"{m.get('isolate_unique_regions', '—')} ({bp(m.get('isolate_unique_bp'))})"],
    ]
    if asm_mode:
        rows = [["Reference covered by assembly", pct(m.get("asm_ref_aligned_pct"), 1),
                 "Assembly aligned to reference", pct(m.get("asm_query_aligned_pct"), 1)],
                ["Reference regions absent (≥ 1 kb)", f"{m.get('absent_regions', '—')} ({bp(m.get('absent_bp'))})",
                 "Identity in aligned blocks (gap-compressed)", pct(m.get("alignment_identity"), 2)],
                ["SNPs / indels vs reference", f"{fmt(m.get('snps'))} / {fmt(m.get('indels'))} "
                 f"({num(m.get('snps_per_100kb'), 0)} SNPs per 100 kb)",
                 "Isolate-specific regions (≥ 5 kb)",
                 f"{m.get('isolate_unique_regions', '—')} ({bp(m.get('isolate_unique_bp'))})"]]
        out.append(tbl(["Assembly → reference", "", "", ""], rows, left=(0, 2)))
    else:
        out.append(tbl(["Reads → reference", "", "Assembly → reference", ""], rows,
                       left=(0, 2)))
    out.append(variants_html(m, tbl))
    cv = svg_coverage(m)
    if cv and asm_mode:
        out.append(f"<figure>{cv}<figcaption>Share of each {fmt(m.get('bin_size'))}-bp reference window "
                   f"covered by the contigs (minimap2 asm20). Gaps mark reference genes the isolate lacks "
                   f"(or that fall between contigs).</figcaption></figure>")
    elif cv:
        out.append(f"<figure>{cv}<figcaption>Read depth along the reference "
                   f"(minimap2 {esc(m.get('preset') or 'map-ont')}, {fmt(m.get('bin_size'))}-bp windows). Gaps mark "
                   f"reference genes the isolate lacks; peaks mark repeats or plasmid "
                   f"copy number.</figcaption></figure>")
    dp = svg_dotplot(m)
    if dp:
        out.append(f'<figure style="display:flex;gap:5mm;align-items:center">{dp}'
                   f'<figcaption style="max-width:70mm">Synteny dot plot of the polished '
                   f'assembly against the reference (minimap2 asm20, blocks ≥ 2 kb). '
                   f'<span style="color:{ACC}">Blue</span>: same orientation; '
                   f'<span style="color:{STOP}">red</span>: inverted. A straight diagonal '
                   f'means conserved gene order (a diagonal split in two on a circular '
                   f'chromosome only reflects a different start position); other breaks are '
                   f'rearrangements, insertions or replicons the other genome lacks.'
                   f'</figcaption></figure>')
    out.append('<p class="dim" style="font-size:7.6pt">SNP counts against a reference '
               'of the same species at 97–99 % ANI measure species-level divergence '
               '(thousands of SNPs are normal) — they are not an outbreak SNP distance, '
               'which needs isolates compared with each other. Files (in <span class="mono">samples/'
               f'{esc(r.get("sample", ""))}/mapping/</span> of the result folder): <span class="mono">'
               'reference_coverage_bins.tsv, reference_absent_regions.csv, '
               'isolate_unique_regions.csv, assembly_vs_reference.paf</span>.</p>')
    return "".join(out)


# ── sections ──────────────────────────────────────────────────────────────────
def kpis(items) -> str:
    return '<div class="kpis">' + "".join(
        f'<div class="kpi"><div class="v">{v}</div><div class="l">{esc(l)}</div></div>'
        for v, l in items) + "</div>"


def _short_qc(r) -> str:
    q = r.get("short_qc") or {}
    if not q:
        return ""
    b, a = q.get("before") or {}, q.get("after") or {}
    rows = [[lab, fmt(d.get("reads")), bp(d.get("bases")), fmt(d.get("mean_len")), pct(d.get("q20")),
             pct(d.get("q30")), pct(d.get("gc"))] for lab, d in (("raw", b), ("after fastp", a))]
    extra = []
    if q.get("insert_peak"):
        extra.append(f"insert size peak {fmt(q['insert_peak'])} bp")
    if q.get("duplication") is not None:
        extra.append(f"duplication {pct(q['duplication'])}")
    if q.get("adapter_trimmed_reads"):
        extra.append(f"{fmt(q['adapter_trimmed_reads'])} reads adapter-trimmed")
    alen = (r.get("assembly") or {}).get("total_length") or 0
    cov = f"; ≈ {a.get('bases', 0) / alen:.0f}x of the assembly" if alen and a.get("bases") else ""
    return ("<p><b>Illumina reads</b> (" + ("paired-end" if r.get("short_paired") else "single-end")
            + f", {len(r.get('short_files') or [])} file(s){cov})</p>"
            + _tbl(["Reads", "Count", "Bases", "Mean len", "≥Q20", "≥Q30", "GC"], rows,
                   "fastp: adapters removed, 3′ ends trimmed at a sliding-window mean quality, short reads "
                   "dropped (see Methods)" + (" — " + ", ".join(extra) if extra else "") + ". Full fastp "
                   f"report: samples/{esc(r['sample'])}/short_read_qc/fastp.html."))


def _seq_data(r, rq, fq, ri, a) -> str:
    out = []
    rows = []
    lk = r.get("long_kind") or "ont"
    if r.get("seq_mode") == "hybrid":
        out.append("<p><b>" + esc({"ont": "Oxford Nanopore", "pacbio-hifi": "PacBio HiFi",
                                    "pacbio-clr": "PacBio CLR"}.get(lk, "Long")) + " reads</b></p>")
    for lab, d in (("raw (merged)", rq), ("after filtering", fq)):
        rows.append([lab, fmt(d.get("reads")), bp(d.get("bases")), fmt(d.get("mean_len")),
                     fmt(d.get("n50")), num(d.get("mean_q")), pct(d.get("pct_q20")),
                     pct(d.get("gc"))])
    out.append(_tbl(["Reads", "Count", "Bases", "Mean len", "N50", "Mean Q", "≥Q20",
                     "GC"], rows,
                    ((f"Basecall model {esc(ri.get('basecall_model') or 'not recorded')}; "
                      f"flow cell {esc(ri.get('flow_cell_id') or '—')}. ") if lk == "ont" else
                     ("PacBio HiFi (CCS) reads. " if lk == "pacbio-hifi" else
                      "PacBio CLR subreads (no base qualities: length filter only). "))
                    + "Filter: reads ≥ min length and ≥ min mean Q (see Methods)."))
    peaks = rq.get("gc_peaks", [])
    out.append('<figure><div style="display:flex;gap:6mm;align-items:flex-end">'
               f'{svg_length_hist(rq)}{svg_gc_hist(rq, a.get("gc"))}</div>'
               '<figcaption>Left: sequenced bases by read length. Right: bases by read GC '
               '— a pure culture gives one peak'
               + (f"; this sample shows {len(peaks)} peaks ("
                  + ", ".join(f"{p['gc']}%" for p in peaks) + ")" if len(peaks) > 1 else
                  "; one peak here") + ".</figcaption></figure>")

    return "".join(out)


def _qv(v) -> str:
    if isinstance(v, int):
        return f"{v:,}"
    if isinstance(v, float):
        return f"{v:,.2f}"
    return esc(str(v)) if v not in (None, "") else "—"


def section_quast(r: dict) -> str:
    """v2.58: the QUAST table (metrics × assemblies) and, in a comparison, which assembly was used and why —
    the decision is printed even when QUAST is missing."""
    q = r.get("quast") or {}
    out = []
    if q.get("labels"):
        ref = q.get("reference")
        cap = (f"QUAST{(' ' + esc(q['version'])) if q.get('version') else ''} — "
               + (f"reference: <i>{esc(ref.get('organism', ''))}</i> {esc(ref.get('accession', ''))}" if ref else
                  "no reference genome was found, so only the statistics without reference are shown")
               + ". Full report: 2.Assembly/QUAST/report.html.")
        out += ["<h3>Assembly quality (QUAST)</h3>",
                tbl(["Metric"] + [esc(x) for x in q["labels"]], [[esc(row[0])] + [_qv(v) for v in row[1:]]
                                                               for row in q.get("rows", [])], caption=cap, left=(0,))]
    ch = r.get("assembler_choice") or {}
    if ch.get("selection"):
        sel = ch["selection"]
        out.append(f"<p><b>Assembly used:</b> {esc(sel.get('reason_en') or sel.get('reason', ''))} "
                   f"(the other assembly: 2.Assembly/Other_assembler/).</p>")
    elif ch.get("note"):
        out.append(f"<p>{esc(ch['note'])}</p>")
    return "".join(out)


def _methods_unicycler_quast(ok: list, tv) -> str:
    """Methods: QUAST when it ran; Unicycler and the selection rule only for samples that used them."""
    uni = [r for r in ok if (r.get("assembler_choice") or {}).get("applied") in ("unicycler", "both")]
    has_q = any((r.get("quast") or {}).get("labels") for r in ok)
    parts = []
    if uni:
        polished = any(r.get("seq_mode") == "hybrid" and (r.get("assembler_choice") or {}).get("uni_polish")
                       for r in uni)
        parts.append(f"Illumina-only and hybrid bacterial samples were also assembled with Unicycler{tv('unicycler')} "
                     "(Wick et al. 2017)" + (" — hybrid samples from the Illumina reads with the filtered long reads"
                                             if any(r.get("seq_mode") == "hybrid" for r in uni) else "")
                     + (", then polished with Polypolish and Pypolca like the Flye assembly" if polished else "") + ".")
        if any((r.get("assembler_choice") or {}).get("applied") == "both" for r in uni):
            parts.append("When both assemblers were run, the assembly used for every later step was chosen by, in "
                         "order: a circular chromosome in one assembly only; CheckM2 completeness higher by at least "
                         "1 percentage point; fewer contigs; otherwise the Flye / SPAdes assembly.")
    if has_q:
        parts.append(f"Assemblies were evaluated with QUAST{tv('quast.py')} (Gurevich et al. 2013) against the "
                     "closest reference genome when one was found, with the run's minimum contig length.")
    return ("<p><b>" + ("Unicycler and QUAST" if uni else "QUAST") + "</b>: " + " ".join(parts) + "</p>") if parts else ""


def _asm_text(r, a, asm_in) -> str:
    out = []
    # assembly
    out.append("<h3>Assembly</h3>")
    if r.get("assembler") == "Unicycler":
        how = ("<p>Unicycler from the Illumina reads"
               + (" with the long reads bridging the repeats" if r.get("seq_mode") == "hybrid" else "")
               + f", followed by {esc(a.get('polish') or r.get('polish', '') or 'no further polishing')}. ")
    elif asm_in:
        how = "<p>Supplied assembly, analysed as given. "
    elif r.get("seq_mode") == "short":
        how = ("<p>SPAdes (<span class='mono'>--isolate</span>) from the trimmed Illumina reads; contigs "
               "shorter than the minimum length or with k-mer coverage below 2 were removed, and the "
               "depth column is read depth estimated from SPAdes' k-mer coverage. A short-read assembly "
               "breaks at every repeat longer than the reads (rRNA operons, IS elements), so many "
               "contigs are expected. ")
    else:
        how = (f"<p>Flye (<span class='mono'>--{esc(r.get('flye_mode', ''))}</span>) "
               f"followed by {esc(a.get('polish', ''))}. ")
        if r.get("seq_mode") == "hybrid" and r.get("short_polish"):
            how += ("The long reads give the structure (repeats spanned, replicons closed); the short "
                    "reads correct the remaining small errors (Polypolish, then Pypolca). ")
    out.append(how + f"N50 {bp(a.get('n50'))}, "
               f"GC {pct(a.get('gc'), 2)}. "
               + (f"{fmt(a.get('contigs'))} contigs; a fungal genome has several chromosomes, so the "
                  "number of contigs is compared with the expected karyotype rather than with one."
                  if r.get("kingdom") == "fungi" else
                  "The chromosome closed into a single circular contig." if
                  a.get("chromosome_closed") else
                  "<b>The chromosome did not close</b> — the genome is in pieces; gene "
                  "content is still reliable, synteny and copy number less so.")
               + "</p>")
    npct = a.get("n_pct")
    if npct is not None and npct >= 1:
        out.append(f'<div class="note"><b>{npct:.1f} % of the sequence is N</b> '
                   f'({fmt(a.get("n_gaps") or 0)} unresolved stretches). Such gaps are typical of a '
                   'reference-mapping consensus rather than a de novo assembly: genes inside them are '
                   'missing, so a 16S gene, the aligned share in ANI, CheckM2 completeness and AMR / '
                   'virulence genes can be under-reported, and genes the isolate has but the reference '
                   'lacks are absent altogether.</div>')
    out.append(section_quast(r))
    return "".join(out)


def _n_content(fa: Path):
    """(% N, gaps of ≥ 10 N) of an assembly FASTA — for results made before the pipeline stored it."""
    import re
    try:
        seq = "".join(l.strip() for l in open(fa) if not l.startswith(">")).upper()
    except OSError:
        return None, None
    if not seq:
        return None, None
    return round(100 * seq.count("N") / len(seq), 2), len(re.findall(r"N{10,}", seq))


def _tech_line(ok, ri) -> str:
    """'Oxford Nanopore R10.4.1 SUP · flow cell …' for an ONT-only run, else the read
    technologies of the samples: '2 × ONT + Illumina PE (hybrid) · 1 × Illumina PE'."""
    from collections import Counter
    labs = Counter(r.get("seq_label") or "Oxford Nanopore" for r in ok)
    if not labs or set(labs) <= {"ONT", "Oxford Nanopore"}:
        return (f'Oxford Nanopore {esc(ri.get("chemistry", ""))} {esc(ri.get("accuracy", "").upper())} · '
                f'flow cell {esc(ri.get("flow_cell_id") or "—")}')
    return " · ".join(f"{n} × {esc(l)}" for l, n in labs.most_common())


def _fungi_identification(r: dict) -> str:
    """ITS from the assembly's rDNA, its BLAST hits and the call; bacterial k-mers."""
    idn, rr, its = r.get("identification", {}), r.get("rrna", {}), r.get("its") or {}
    out = ["<h3>Species identification (ITS)</h3>"]
    out.append(f"<p>rDNA genes in the assembly (barrnap, fungal models): {rr.get('n18S', 0)} × 18S, "
               f"{rr.get('n28S', 0)} × 28S, {rr.get('n5S', 0)} × 5S; {rr.get('its_copies', 0)} distinct ITS "
               "sequence(s) cut between 18S and 28S (ITS1–5.8S–ITS2 with ~60 bp of both genes). "
               "The rDNA is a tandem array, often collapsed or broken in an assembly.</p>")
    if idn.get("method", "").startswith("ITS"):
        line = (f"<p><b>{ital(idn.get('species'))}</b> — ITS {esc(idn.get('its_level', ''))}: "
                f"{pct(idn.get('its_identity'), 2)} identity over {pct(idn.get('its_coverage'), 0)} of the ITS to "
                f"<span class='mono'>{esc(idn.get('accession', ''))}</span> ({esc(idn.get('reference', ''))}).")
        if idn.get("its_level") == "species (ambiguous)" and idn.get("its_tied"):
            line += " Species matching equally well: " + ", ".join(ital(x) for x in idn["its_tied"][:5]) + "."
        out.append(line + "</p>")
    elif its.get("error"):
        out.append(f"<p class='dim'>ITS BLAST failed: {esc(its['error'])}.</p>")
    for c in (its.get("copies") or [])[:3]:
        rows = [[f"<span class='mono'>{esc(h['accession'])}</span>",
                 ital(h.get("species")) + (f" {esc(h['strain'])}" if h.get("strain") else "")
                 + (" <sup>T</sup>" if h.get("type_material") else ""),
                 pct(h.get("pident"), 2), pct(h.get("query_coverage"), 0), fmt(h.get("alignment_length"))]
                for h in c.get("hits", [])[:8]]
        if rows:
            out.append(tbl(["Accession", "Organism", "Identity", "Cover", "Aln"], rows, left=(1,),
                           caption=f"{esc(c['id'])} ({fmt(c.get('length'))} bp, {esc(c.get('location', ''))}) — "
                                   f"BLAST against {esc(its.get('db', ''))}. ᵀ = type material."))
    out.append('<div class="note acc">ITS is the fungal barcode (Schoch et al. 2012) and identifies most '
               'fungi to genus, and many to species (≥ 98.4 % identity, Vu et al. 2019); in genera such as '
               '<i>Aspergillus</i>, <i>Penicillium</i>, <i>Fusarium</i> and <i>Trichoderma</i> close species share '
               'their ITS, so the genome comparison with type material below decides (ANI ≥ 95 %).</div>')
    if r.get("bacterial_kmers_pct") is not None:
        bp_ = r["bacterial_kmers_pct"]
        out.append(f"<p class='dim' style='font-size:8pt'>Bacterial k-mers (sourmash vs GTDB): {bp_:.2f} % of the "
                   "assembly" + (" — <b>bacterial contamination</b>." if bp_ >= 1 else " — no bacterial "
                                 "contamination detected.") + "</p>")
    return "".join(out)


def _fungi_genome(r: dict) -> str:
    """BUSCO completeness and AUGUSTUS genes; what is not done for fungi."""
    bu, gn, S = r.get("busco") or {}, r.get("genes") or {}, r["sample"]
    out = ["<h3>Completeness (BUSCO)</h3>"]
    if bu:
        rows = [[esc(k), pct(bu.get(v), 2), fmt(bu.get(v + "_n"))] for k, v in (
            ("Complete, single copy", "single"), ("Complete, duplicated", "duplicated"),
            ("Fragmented", "fragmented"), ("Incomplete", "incomplete"), ("Missing", "missing")) if bu.get(v) is not None]
        out.append(tbl(["BUSCO genes", "%", "n"], rows, left=(0,),
                       caption=f"compleasm with the {esc(bu.get('lineage', ''))} BUSCO set ({fmt(bu.get('n'))} genes). "
                               "Complete ≥ 95 % is a near-complete genome; more than ~10 % duplicated points to a mixed "
                               "culture, a diploid / hybrid genome assembled as two haplotypes, or a genome duplication."))
    else:
        out.append("<p class='dim'>Not run (compleasm not installed: setup_wgs.sh ngamp-fungi).</p>")
    out.append("<h3>Gene prediction</h3>")
    if gn:
        out.append(tbl(["Feature", "Value"], [
            ["Genes", fmt(gn.get("genes"))], ["Proteins", fmt(gn.get("proteins"))],
            ["Mean protein length (aa)", num(gn.get("mean_protein_length"), 0)],
            ["Exons per gene", num(gn.get("exons_per_gene"), 2)], ["Coding bases", bp(gn.get("coding_bp"))],
            ["AUGUSTUS model", f"<span class='mono'>{esc(gn.get('model', ''))}</span> ({esc(gn.get('model_reason', ''))})"]],
            left=(0, 1), caption=f"AUGUSTUS ab initio (no RNA-seq evidence). GFF3 and proteins: samples/{esc(S)}/genes/."))
    else:
        out.append("<p class='dim'>Not run (AUGUSTUS not installed: setup_wgs.sh ngamp-fungi).</p>")
    out.append("<p class='dim' style='font-size:8pt'>MLST, AMR, virulence, plasmid, CARD and COG analyses describe "
               "bacteria and are not run for fungal isolates.</p>")
    return "".join(out)


def section_sample(r: dict, out_dir=None, genome_map: str = "both") -> str:
    S = r["sample"]
    if r.get("status") != "ok":
        return (f'<h2 class="pbreak">{esc(r.get("_disp", S))}</h2><div class="note"><b>Sample failed.</b> '
                f'{esc(r.get("error", ""))}</div>')
    idn, a = r.get("identification", {}), r.get("assembly", {})
    ck, ml = r.get("checkm2", {}), r.get("mlst", {})
    rq, fq = r.get("reads_raw", {}), r.get("reads_filtered", {})
    ri = r.get("run_info", {})
    fungi = r.get("kingdom") == "fungi"
    bu = r.get("busco") or {}
    out = [f'<h2 class="pbreak">{esc(r.get("_disp", S))} — {ital(idn.get("species"))}</h2>']
    src = []
    if r.get("barcode"):
        src.append(f"barcode <span class='mono'>{esc(r['barcode'])}</span>")
    if r.get("folder"):
        src.append(f"folder <span class='mono'>{esc(r['folder'])}</span>")
    asm_in = r.get("input_type") == "assembly"
    if asm_in and a.get("n_pct") is None and out_dir:
        npct, ngaps = _n_content(Path(out_dir) / "samples" / S / f"{S}_assembly.fasta")
        if npct is not None:
            a = dict(a, n_pct=npct, n_gaps=ngaps)
    src.append(f"assembly supplied: <span class='mono'>{esc(r.get('input_file', ''))}</span>"
               if asm_in else f"{esc(r.get('seq_label') or 'Oxford Nanopore')} · "
               f"{r.get('n_files', 0)} FASTQ file(s) merged")
    out.append(f'<p class="sub">{" · ".join(src)}</p>')
    ani = idn.get("ani")
    out.append(kpis([
        (bp(a.get("total_length")), "genome size"),
        (f"{a.get('contigs', '—')} / {a.get('circular', '—')}", "contigs / circular"),
        (f"{num(a.get('mean_depth'), 0)}x" if a.get("mean_depth") is not None else "—",
         "mean depth"),
        (pct(ani, 2) if ani is not None else "—", "ANI to closest reference"),
        ((f"{num(bu.get('complete'))} / {num(bu.get('duplicated'))}" if bu else "—",
          "BUSCO complete / duplicated (%)") if fungi else
         (f"{num(ck.get('completeness'))} / {num(ck.get('contamination'))}"
          if ck else "—", "CheckM2 complete / contam. (%)")),
        ((fmt((r.get("genes") or {}).get("genes")) if r.get("genes") else "—", "genes (AUGUSTUS)") if fungi else
         (f"ST{esc(ml.get('st'))}" if ml.get("st") not in (None, "", "-") else "—",
          f"MLST {ml.get('scheme', '')}")),
    ]))
    if r.get("warnings"):
        out.append('<div class="note"><b>Check before reporting:</b><ul>' + "".join(
            f"<li>{esc(w)}</li>" for w in r["warnings"]) + "</ul></div>")

    # sequencing data
    out.append("<h3>Sequencing data</h3>")
    if asm_in:
        out.append("<p>The genome was supplied as an assembly, so read QC, assembly, polishing, "
                   "read mapping and read-based taxonomy were not run. Contigs shorter than 200 bp "
                   "were left out; depth and circularity are taken from the FASTA headers where "
                   "the assembler wrote them (Flye, Unicycler, SPAdes, NCBI 'complete genome').</p>")
    else:
        if rq:
            out.append(_seq_data(r, rq, fq, ri, a))
        out.append(_short_qc(r))
    out.append(_asm_text(r, a, asm_in))
    crow = []
    for c in r.get("contigs", [])[:40]:
        crow.append([f"<span class='mono'>{esc(c['contig'])}</span>", esc(c.get("type", "")),
                     fmt(c["length"]), pct(c.get("gc"), 2),
                     f"{num(c.get('depth'), 0)}x" if c.get("depth") not in (None, "") else "—",
                     "yes" if c.get("circular") else "no", esc(c.get("replicons", "")) or
                     "—"])
    out.append(tbl(["Contig", "Type", "Length", "GC", "Depth", "Circular", "Replicons"],
                   crow, left=(1, 6), nowrap=(0,), caption=(("Type: mitochondrial (putative) = circular contig of "
                           "15–250 kb, which in a fungal isolate is almost always the mitochondrial genome; "
                           "chromosomes are not named from the assembly alone.") if fungi else "Type: chromosome = largest replicon ≥ 1 Mb that is circular or holds at least half of the genome (in a fragmented draft the largest piece is just a contig); plasmid = MOB-suite "
                           "call or a circular contig carrying a PlasmidFinder replicon; "
                           "plasmid (putative) = circular replicon < 1 Mb with no MOB-suite / "
                           "PlasmidFinder support (common for Bacillales megaplasmids, which "
                           "these Enterobacterales-centred databases miss; may also be a "
                           "circular prophage).")
                    + (f" {len(r['contigs']) - 40} more contigs in assembly_contigs.csv."
                       if len(r.get("contigs", [])) > 40 else "")))
    cgv = figure_cgview(r, out_dir, genome_map)
    gm = "" if cgv or fungi else svg_genome_map(r)
    if cgv:
        out.append(cgv)
    if gm:
        out.append(f'<figure><div style="display:flex;gap:6mm;align-items:center">{gm}'
                   f'<div>{map_legend()}</div></div><figcaption>Chromosome map. Outer '
                   f'ring: position (Mb) with 16S, AMR and virulence genes; middle: GC '
                   f'content per window relative to the genome mean; inner: GC skew '
                   f'(its sign change marks the replication origin and terminus).'
                   f'</figcaption></figure>')

    # identification
    if fungi:
        out.append(_fungi_identification(r))
        out.append(section_anib_top(r))
        out.append(section_typestrain(r))
        out.append(section_mapping(r))
        out.append(_fungi_genome(r))
        return "\n".join(out)
    out.append("<h3>Species identification</h3>")
    if idn.get("method"):
        line = (f"<p><b>{ital(idn.get('species'))}</b> — {call_badge(idn.get('call', ''))}"
                f" by {esc(idn['method'])}")
        if ani is not None:
            line += f", ANI {pct(ani, 2)}"
        if idn.get("af") is not None:
            line += f" over {pct(float(idn['af']), 1)} of the assembly"
        if idn.get("reference"):
            line += (f" to <span class='mono'>{esc(idn.get('accession', ''))}</span> "
                     f"({esc(idn['reference'])})")
        out.append(line + ".</p>")
        if idn.get("gtdb_species") and idn.get("gtdb_species") != idn.get("species"):
            out.append(f"<p class='dim' style='font-size:8pt'>GTDB name: "
                       f"{ital(idn['gtdb_species'])}</p>")
        if idn.get("lineage"):
            out.append(f"<p class='dim' style='font-size:8pt'>GTDB lineage: "
                       f"{esc(idn['lineage'])}</p>")
    sm = r.get("sourmash", [])
    if sm:
        rows = [[str(h["rank"]), ital(h.get("gtdb_species") or h.get("reference_name")),
                 f"<span class='mono'>{esc(h['accession'])}</span>", pct(h.get("ani"), 2),
                 pct(h.get("f_query"), 1)] for h in sm[:10]]
        out.append(tbl(["#", "GTDB species", "Reference", "ANI (est.)", "% of assembly"],
                       rows, left=(1, 2), caption= "sourmash gather against GTDB species representatives "
                        "(k=31). A second species holding a real share of the assembly "
                        "points to a mixed culture."))
    elif r.get("sourmash_note"):                 # v2.72: say why, the run continued without it
        out.append(f"<div class='note'>GTDB (sourmash) gave no result: {esc(r['sourmash_note'])}</div>")
    ct = r.get("contig_tax") or {}
    if not sm and ct.get("status") == "ok":
        sp = (ct.get("ranks") or {}).get("species", [])[:8]
        out.append(tbl(["Species", "% of assembly pieces"], [[ital(n), f"{v:.1f} %"] for n, v in sp], left=(0,),
                       caption=f"Contig-based composition: Centrifuger ({esc(ct.get('db', ''))}) on "
                               f"{ct.get('fragments', 0):,} pieces of {ct.get('frag_len', 2000):,} bp"))
    gh = r.get("genus_hint") or {}
    if gh:
        out.append(f"<p class='dim' style='font-size:8pt'>Type strains chosen from the genus "
                   f"<i>{esc(gh.get('genus', ''))}</i> given by the {esc(gh.get('source', ''))}.</p>")
    out.append(section_anib_top(r))
    out.append('<div class="note acc">ANI ≥ 95 % to a species representative is the '
               'accepted species boundary for prokaryotes; 16S rRNA identity alone cannot '
               'separate many close species (e.g. <i>Cronobacter sakazakii</i> / <i>C. '
               'malonaticus</i>, the <i>Bacillus cereus</i> group, <i>Enterobacter cloacae'
               '</i> complex), so the genome call takes precedence.</div>')

    # 16S
    rr = r.get("rrna", {})
    out.append("<h3>16S rRNA genes</h3>")
    if rr.get("copies"):
        out.append(f"<p>{rr['copies']} full-length 16S copies in the assembly "
                   f"({rr.get('distinct_sequences', '?')} distinct sequence(s)); "
                   f"{rr.get('operons_23S', 0)} 23S and {rr.get('operons_5S', 0)} 5S genes"
                   + (f"; {rr['partial']} partial 16S fragment(s) not used" if rr.get("partial")
                      else "") + ". Sequences delivered as "
                   f"<span class='mono'>{esc(S)}_16S.fasta</span>.</p>")
        hits = rr.get("hits", [])
        if rr.get("consensus_species"):
            if rr.get("resolved"):
                out.append(f"<p>All copies agree on {ital(rr['consensus_species'])}.</p>")
            else:
                out.append(f"<p><b>16S alone resolves only to genus:</b> "
                           f"{esc(rr['consensus_species'])}. The ‘best match’ column differs "
                           f"by ≤ 0.2 % between these species and must not be read as an "
                           f"identification — the genome result above decides.</p>")
        if rr.get("off_genus"):
            out.append(f"<p class='dim'>Also matched at the same identity: "
                       f"{esc(', '.join(rr['off_genus'][:4]))} — a minority of reference names "
                       f"outside the majority genus, most likely mislabelled database entries; "
                       f"ignored for the genus call.</p>")
        if hits:
            rows = [[f"<span class='mono'>{esc(h['copy'])}</span>", ital(h.get("best_species")),
                     pct(h.get("best_identity"), 2), str(h.get("n_tied", "")),
                     esc(h.get("tied_species", ""))[:160]] for h in hits]
            out.append(tbl(["Copy", "Best 16S match", "Identity", "Tied", "Species within "
                            "0.2 % of best"], rows, left=(1, 4), nowrap=(0,), caption=
                            f"vsearch global alignment against {esc(rr.get('db', ''))}."))
    else:
        out.append("<p class='dim'>No full-length 16S gene recovered.</p>")

    out.append(section_typestrain(r))
    out.append(section_mapping(r))

    # MLST
    out.append("<h3>MLST</h3>")
    if ml:
        out.append(_tbl(["Scheme", "ST", "Alleles"], [[esc(ml.get("scheme")),
                    esc(ml.get("st")), f"<span class='mono'>{esc(ml.get('alleles'))}</span>"]],
                        "'-' = no scheme or novel allele combination; '~' = novel allele; "
                        "'?' = partial match."))
    else:
        out.append("<p class='dim'>Not run.</p>")
    out.append(section_serovar(r))
    out.append(section_mlst_tree(r))
    out.append(section_core_tree(r))

    # AMR
    amr = r.get("amrfinder", [])
    out.append("<h3>Antimicrobial resistance</h3>")
    core = [x for x in amr if x.get("type") == "AMR"]
    if amr or r.get("amr_organism") is not None:
        org = r.get("amr_organism")
        out.append(f"<p>AMRFinderPlus (<span class='mono'>--plus</span>"
                   + (f", organism <i>{esc(org)}</i>: point mutations screened" if org else
                      ", no organism-specific point-mutation set for this species")
                   + f"): {len(core)} AMR determinant(s).</p>")
        if core:
            rows = [[f"<b>{esc(x['gene'])}</b>", esc(x.get("class", "")),
                     esc(x.get("subclass", "")), esc(x.get("method", "")),
                     pct(x.get("identity")), pct(x.get("coverage")),
                     f"<span class='mono'>{esc(x.get('contig', ''))}</span>"] for x in core]
            out.append(tbl(["Gene", "Class", "Subclass", "Method", "Identity", "Coverage",
                            "Contig"], rows, left=(1, 2, 3), nowrap=(6,), caption=
                            "Genotype only: presence of a gene predicts, but does not prove, "
                            "phenotypic resistance — confirm by AST where it matters."))
        other = [x for x in amr if x.get("type") in ("STRESS", "VIRULENCE")]
        if other:
            rows = [[esc(x.get("type", "")).title(), f"<b>{esc(x['gene'])}</b>",
                     esc(x.get("name", ""))[:70], esc(x.get("subclass", "")),
                     pct(x.get("identity"))] for x in other[:40]]
            out.append(tbl(["Type", "Gene", "Name", "Subclass", "Identity"], rows,
                           left=(1, 2, 3), caption=
                            "Stress-response (metal, biocide, heat, acid) and virulence genes "
                            "from the AMRFinderPlus 'plus' set."))
        out.append(section_qrdr(r))
    else:
        out.append("<p class='dim'>Not run.</p>")
    out.append(section_colistin(r))

    out.append(section_card(r))

    # VFDB
    vf = r.get("vfdb", [])
    out.append("<h3>Virulence factors (VFDB)</h3>")
    if vf:
        rows = [[f"<b>{esc(x['gene'])}</b>", esc(vf_product(x.get("product", "")))[:110],
                 pct(x.get("identity")), pct(x.get("coverage")),
                 f"<span class='mono'>{esc(x.get('contig', ''))}</span>"] for x in vf[:60]]
        out.append(tbl(["Gene", "Product — VFDB category", "Identity", "Coverage", "Contig"],
                       rows, f"abricate + VFDB, ≥ 80 % identity and coverage. {len(vf)} hit(s)"
                       + (" — first 60 shown; all in virulence_vfdb.csv." if len(vf) > 60
                          else ".") + " Many are genes shared with related non-pathogens "
                       "(flagella, chemotaxis, LPS); presence alone is not proof of "
                       "virulence.", left=(1,), nowrap=(0, 4)))
    else:
        out.append("<p class='dim'>No VFDB hits at ≥ 80 % identity / coverage "
                   "(or screen not run).</p>")

    # plasmids
    out.append("<h3>Plasmids</h3>")
    mob = r.get("mobsuite", {}).get("plasmids", [])
    pf = r.get("plasmidfinder", [])
    if mob:
        rows = [[esc(p.get("plasmid", "")), fmt(p.get("size")), esc(p.get("rep_types", "")),
                 esc(p.get("relaxase", "")), esc(p.get("mobility", "")),
                 esc(p.get("host_range", ""))] for p in mob]
        out.append(_tbl(["Plasmid", "Size", "Replicon", "Relaxase", "Mobility",
                         "Predicted host range"], rows, "MOB-suite mob_recon / mob_typer."))
    if pf:
        rows = [[f"<b>{esc(x['gene'])}</b>", f"<span class='mono'>{esc(x['contig'])}</span>",
                 pct(x.get("identity")), pct(x.get("coverage"))] for x in pf]
        out.append(_tbl(["Replicon", "Contig", "Identity", "Coverage"], rows,
                        "PlasmidFinder replicons (Enterobacterales and Gram-positive "
                        "schemes; other taxa may carry plasmids it does not recognise)."))
    put = [c for c in r.get("contigs", []) if c.get("type") == "plasmid (putative)"
           or (c.get("type") in ("contig", "plasmid?") and c.get("circular")
               and c.get("length", 0) < 1_000_000)]
    if put:
        out.append(f"<p>{len(put)} putative plasmid(s) — circular replicons below 1 Mb "
                   "without a MOB-suite or PlasmidFinder match: " + ", ".join(
                       f"<span class='mono'>{esc(c['contig'])}</span> ({fmt(c['length'])} bp)"
                       for c in put) + ".</p>")
    if not mob and not pf and not put:
        out.append(f"<p>{a.get('plasmids', 0)} plasmid(s) called; no replicon matched "
                   "PlasmidFinder.</p>")

    # annotation
    ann = r.get("bakta") or {}
    bk = ann.get("summary", {})
    atool = ann.get("tool") or r.get("annotation_tool") or "Bakta"
    adir = ann.get("dir") or "bakta"
    out.append("<h3>Genome annotation</h3>")
    if bk:
        keys = [k for k in ("CDSs", "hypotheticals", "pseudogenes", "tRNAs", "tmRNAs",
                            "rRNAs", "ncRNAs", "ncRNA regions", "CRISPR arrays", "sORFs",
                            "gaps", "oriCs", "oriVs", "oriTs") if k in bk]
        sec = r.get("annotation_second") or {}
        if sec.get("summary"):                 # --annotator both: the other tool's counts beside it
            keys = [k for k in keys if k in bk or k in sec["summary"]]
            out.append(_tbl(["Feature", atool, esc(sec.get("tool", ""))],
                            [[esc(k), fmt(bk.get(k)), fmt(sec["summary"].get(k))] for k in keys],
                            f"{atool} (used in this report) and {esc(sec.get('tool', ''))}. Files: "
                            f"samples/{esc(S)}/{esc(adir)}/ and samples/{esc(S)}/prokka/."))
        else:
            out.append(_tbl(["Feature", "Count"], [[esc(k), fmt(bk[k])] for k in keys],
                            f"{atool}. GenBank/GFF3/protein files: samples/{esc(S)}/{esc(adir)}/."))
    else:
        out.append("<p class='dim'>Not run (the annotation tool or its database is not installed).</p>")
    out.append(section_cog(r))
    return "\n".join(out)


def load_runs(runs) -> tuple[dict, list[dict]]:
    """runs: [(result dir, samples or None, label)] → (merged summary, results).
    The samples of each run are kept in the order the run lists them; a sample name used by
    two runs gets its run's label in the headings (files stay where each run wrote them)."""
    summ, results, jobs_ = {}, [], []
    for i, (d, want, label) in enumerate(runs):
        d = Path(d)
        sm = json.loads((d / "summary.json").read_text())
        rs = json.loads((d / "wgs_results.json").read_text())
        if want:
            keep = set(want)
            rs = [r for r in rs if r.get("sample") in keep]
        for r in rs:
            r["_out"] = str(d)
            r["_job"] = label or sm.get("job_name") or d.name
        results += rs
        jobs_.append(label or sm.get("job_name") or d.name)
        if i == 0:
            summ = dict(sm)
            summ["tool_versions"] = dict(sm.get("tool_versions") or {})
            summ["warnings"] = list(sm.get("warnings") or [])
            summ["extras"] = list(sm.get("extras") or [])
        else:
            for k, v in (sm.get("tool_versions") or {}).items():
                summ["tool_versions"].setdefault(k, v)
            summ["warnings"] += [w for w in sm.get("warnings") or [] if w not in summ["warnings"]]
            summ["extras"] = sorted(set(summ["extras"]) | set(sm.get("extras") or []))
            if sm.get("input") != summ.get("input"):
                summ["input"] = "mixed"
            summ["timestamp"] = max(str(summ.get("timestamp", "")), str(sm.get("timestamp", "")))
    if len(runs) > 1:
        summ["job_name"] = " + ".join(jobs_)
    names = [r["sample"] for r in results]
    for r in results:
        r["_disp"] = f'{r["sample"]} ({r["_job"]})' if names.count(r["sample"]) > 1 else r["sample"]
    return summ, results


def section_isolates(out_dir, results) -> str:
    """The isolate table the BI writes her paper from (v2.81): the customer's metadata and this
    run in one table, editable on the job page without re-running anything."""
    try:
        import wgs_isolate_table as WIT
        t = WIT.build(Path(out_dir), results)
    except Exception:
        return ""
    cols = t.get("columns") or []
    rows_ = t.get("rows") or []
    if not rows_ or not any(c["cells"].get(k["key"], {}).get("value") for c in rows_
                            for k in cols if k["key"] != "code"):
        return ""
    body, conflicts, edits = [], 0, 0
    for row in rows_:
        cells = []
        for c in cols:
            cell = row["cells"].get(c["key"], {})
            v = esc(cell.get("value") or "—")
            if cell.get("from") == "edited":
                edits += 1
                v += '<br><span class="dim" style="font-size:7pt">edited by hand</span>'
            if cell.get("conflict"):
                conflicts += 1
                v = (f'<span style="color:{STOP}">{v}</span><br><span class="dim" '
                     f'style="font-size:7pt">this run: {esc(cell.get("run", ""))}</span>')
            cells.append(f"<b>{v}</b>" if c["key"] == "code" else v)
        body.append(cells)
    cap = ("Each value is the one the uploaded metadata.csv gives, else what this run found; a "
           "cell corrected by hand on the job page wins over both and is marked. Source and the "
           "MIC columns can only come from the metadata. "
           + (f"{conflicts} cell(s) in red differ from what this run found — the run's value is "
              "shown underneath. " if conflicts else "")
           + (f"{edits} cell(s) edited on the job page, " + esc(t.get("saved_at", "")[:16]) + ". "
              if edits else "")
           + ("Isolates in the metadata that this run has no result for: "
              + esc(", ".join(t.get("not_in_run") or [])) + ". " if t.get("not_in_run") else "")
           + "Table: isolate_table.csv.")
    return ("<h2>Isolates</h2>" + tbl([esc(c["label"]) for c in cols], body,
                                      left=tuple(range(len(cols))), caption=cap))


def section_mcr(summ: dict) -> str:
    """Which mcr genes the AMRFinderPlus database on the analysing computer can find (v2.81) —
    so 'no mcr found' is never read as 'every mcr was looked for'."""
    m = summ.get("mcr_screen") or {}
    if not m or m.get("status") != "ok":
        return ""
    got, miss = m.get("screened") or [], m.get("missing") or []
    if not got:
        return ('<div class="note"><b>Colistin (mcr):</b> the AMRFinderPlus database used for '
                'this run carries none of mcr-1 to mcr-13, so none of them were looked for.'
                "</div>")
    txt = (f"<b>Colistin (mcr):</b> {esc(', '.join(got))} are in the AMRFinderPlus database "
           "used for this run")
    if miss:
        one = len(miss) == 1
        txt += (f"; {esc(', '.join(miss))} " + ("is" if one else "are") + " not, so "
                + ("it was" if one else "they were") + " not looked for.")
    else:
        txt += " — mcr-1 to mcr-13 were all looked for."
    return f'<div class="note">{txt}</div>'


def build_html(out_dir, title: str | None = None, company: str = "",
               app: str = "NextGen-Amplicon", subtitle: str | None = None,
               samples=None, more=None, genome_map: str = "both") -> str:
    """out_dir: a WGS result folder; samples: report only these of its samples; more: further
    runs in the same report, [(result dir, samples or None, label)]; genome_map: the CGView
    map(s) shown — 'cog', 'genes' or 'both'."""
    out_dir = Path(out_dir)
    summ, results = load_runs([(out_dir, samples, None)] + list(more or []))
    if not results:
        raise ValueError("none of the chosen samples is in these runs")
    ok = [r for r in results if r.get("status") == "ok"]
    job = summ.get("job_name", out_dir.name)
    if summ.get("app_version") and "v" not in app:
        app = f"{app} v{summ['app_version']}"
    fungal = bool(ok) and all(r.get("kingdom") == "fungi" for r in ok)
    title = title or ("Whole-genome sequencing report — fungal isolates" if fungal else
                      "Whole-genome sequencing report — bacterial isolates")
    ri = next((r.get("run_info", {}) for r in ok if r.get("run_info")), {})
    body = [f'<div class="eyebrow">{esc(job)} &middot; ONT-WGS &middot; '
            f'{esc(summ.get("timestamp", "")[:10])}</div>', f"<h1>{esc(title)}</h1>",
            f'<p class="sub">{esc(subtitle) if subtitle else ""}'
            f'{len(results)} sample(s) · ' + ('genome assemblies supplied (FASTA)' if summ.get("input") == "assembly" else
            _tech_line(ok, ri)) + '</p>']
    closed = sum(1 for r in ok if r["assembly"].get("chromosome_closed"))
    sp_ok = sum(1 for r in ok if str(r["identification"].get("call", "")).startswith("species"))
    body.append(kpis([(f"{len(ok)}/{len(results)}", "samples analysed" if summ.get("input") == "assembly"
                       else "samples assembled"),
                      ((str(sum(1 for r in ok for c in r.get("contigs", []) if c.get("type", "").startswith("mito"))),
                        "mitochondrial genomes") if fungal else (str(closed), "closed chromosomes")),
                      (str(sp_ok), "species-level IDs (ANI ≥ 95 %)"),
                      (f"{sum(len([x for x in r.get('amrfinder', []) if x.get('type') == 'AMR']) for r in ok)}",
                       "AMR determinants (all samples)")]))
    rows = []
    for r in results:
        if r.get("status") != "ok":
            rows.append([f"<b>{esc(r.get('_disp', r['sample']))}</b>", esc(r.get("barcode", "")),
                         f"<span style='color:{STOP}'>failed</span>"] + ["—"] * 6)
            continue
        idn, a, ck = r["identification"], r["assembly"], r.get("checkm2", {})
        nam = len([x for x in r.get("amrfinder", []) if x.get("type") == "AMR"])
        rows.append([f"<b>{esc(r.get('_disp', r['sample']))}</b>", esc(r.get("barcode", "")),
                     ital(idn.get("species")) + f"<br><span class='dim' style='font-size:7pt'>"
                     f"{esc(idn.get('call', ''))}</span>",
                     pct(idn.get("ani"), 2) if idn.get("ani") is not None else "—",
                     bp(a.get("total_length")),
                     f"{a.get('contigs')} ({a.get('circular')} circ.)",
                     (f"{num(a.get('mean_depth'), 0)}x" if a.get("mean_depth") is not None
                      else "—"),
                     ((f"{num((r.get('busco') or {}).get('complete'))}/{num((r.get('busco') or {}).get('duplicated'))}"
                       if r.get("busco") else "—") if r.get("kingdom") == "fungi" else
                      (f"{num(ck.get('completeness'))}/{num(ck.get('contamination'))}" if ck else "—")),
                     (f"{fmt((r.get('genes') or {}).get('genes'))} genes" if r.get("kingdom") == "fungi" else
                      f"{esc(r.get('mlst', {}).get('st') or '—')} · {nam} · "
                      f"{a.get('plasmids', 0)}"
                      + (f" (+{a['putative_plasmids']}?)" if a.get("putative_plasmids") else ""))])
    body.append("<h2>Summary</h2>")
    body.append(_tbl(["Sample", "Barcode", "Species", "ANI", "Genome", "Contigs", "Depth",
                      "BUSCO C/D %" if fungal else "Compl./Cont. %",
                      "Genes" if fungal else "ST · AMR · plasmids"], rows,
                     "Species from ANIb against the closest type-strain genome (NCBI type "
                     "material) where available, else ANI to the GTDB species "
                     "representative, else 16S rRNA (marked)."))
    body.append(section_isolates(out_dir, results))
    body.append(section_mcr(summ))
    if summ.get("warnings"):
        gen = list(dict.fromkeys(w for w in summ["warnings"] if not w.startswith("[")))
        if gen:
            body.append('<div class="note"><b>Run notes:</b><ul>' + "".join(
                f"<li>{esc(w)}</li>" for w in gen) + "</ul></div>")
    for r in results:
        body.append(section_sample(r, r.get("_out") or out_dir, genome_map))

    # methods
    v = summ.get("tool_versions", {})
    st = summ.get("settings", {})
    dbs = summ.get("databases", {})

    def tv(t):
        return f" {esc(v[t])}" if t in v else " (not installed)"
    body.append('<h2 class="pbreak">Methods</h2>')
    asm_run = summ.get("input") == "assembly"
    reads_part = (
        "<p>MinKNOW chunk files were merged per sample (file list in "
        "<span class='mono'>sample_map.csv</span>). Reads were profiled and filtered with "
        f"seqkit{tv('seqkit')} (length ≥ {esc(st.get('min_read_len'))} bp, mean "
        f"Q ≥ {esc(st.get('min_read_q'))}). Genomes were assembled de novo with "
        f"Flye{tv('flye')}"
        + (f" using the longest {esc(st.get('asm_coverage'))}x of reads for the initial "
           f"disjointigs" if st.get("asm_coverage") else "")
        + f", and polished with Medaka{tv('medaka')} "
        "(bacterial methylation-aware model where compatible with the basecaller). ")
    modes = {r.get("seq_mode") or "long" for r in ok}
    kinds = {r.get("long_kind") or "ont" for r in ok if (r.get("seq_mode") or "long") in ("long", "hybrid")}
    if modes - {"long"} or kinds - {"ont"}:
        parts = []
        if modes & {"long", "hybrid"}:
            parts.append(
                "Long reads were merged per sample (file list in <span class='mono'>sample_map.csv</span>), "
                f"profiled and filtered with seqkit{tv('seqkit')} (length ≥ {esc(st.get('min_read_len'))} bp, "
                f"mean Q ≥ {esc(st.get('min_read_q'))}; PacBio CLR subreads, which carry no qualities, by "
                f"length only) and assembled de novo with Flye{tv('flye')} in the mode of the read type "
                "(--nano-hq / --nano-raw for Oxford Nanopore, --pacbio-hifi, --pacbio-raw)"
                + (f", using the longest {esc(st.get('asm_coverage'))}x of reads for the initial "
                   "disjointigs" if st.get("asm_coverage") else "") + ". "
                + (f"Nanopore assemblies were polished with Medaka{tv('medaka')} (bacterial methylation-"
                   "aware model where compatible with the basecaller); PacBio assemblies keep Flye's "
                   "consensus. " if "ont" in kinds else "PacBio assemblies keep Flye's consensus. "))
        if modes & {"short", "hybrid"}:
            parts.append(
                "Illumina reads were merged per mate (lanes), and adapters, low-quality 3′ ends "
                f"(sliding-window mean Q &lt; {esc(st.get('short_min_q', 20))}) and reads shorter than "
                f"{esc(st.get('short_min_len', 50))} bp removed with fastp{tv('fastp')}. ")
        if "short" in modes:
            parts.append(
                f"Samples with short reads only were assembled with SPAdes{tv('spades.py')} (--isolate); "
                f"contigs &lt; {esc(st.get('min_contig', 500))} bp or with k-mer coverage &lt; 2 were removed. ")
        if "hybrid" in modes:
            parts.append(
                "Hybrid samples (long + short reads of the same isolate) were assembled from the long "
                "reads as above and then polished with the short reads, following Bouras et al. (2024): "
                f"Polypolish{tv('polypolish')} on all-alignment BWA-MEM{tv('bwa')} mappings of each mate "
                f"(pairs filtered by insert size), then Pypolca{tv('pypolca')} --careful. ")
        reads_part = "<p>" + "".join(parts)
    if asm_run:
        reads_part = ("<p>Genome assemblies were supplied (one FASTA per sample) and analysed as "
                      "given: contigs shorter than 200 bp were left out; no reads were analysed, so "
                      "read QC, assembly, polishing, read mapping and read-based taxonomy did not run. ")
    if fungal:
        body.append(
            reads_part + "<b>Fungal isolates.</b> rDNA genes were found with barrnap"
            f"{tv('barrnap')} (fungal / eukaryote models) and the ITS (ITS1–5.8S–ITS2) cut between 18S and 28S was "
            f"searched with BLAST (blastn{tv('blastn')}) against NCBI ITS RefSeq (fungal type and reference material; "
            "UNITE when that was not installed). The ITS call follows Vu et al. (2019): ≥ 98.41 % identity for species, "
            "≥ 94.3 % for genus, species tied within 0.5 % reported at genus level. Type-material genomes of the ITS genus "
            "(NCBI 'assembly from type material') were compared with skani"
            f"{tv('skani')} (ANI; species ≥ 95 %) and placed in a FastME genome tree. Completeness: compleasm"
            f"{tv('compleasm')} (BUSCO lineage {esc(next((r['busco'].get('lineage') for r in ok if r.get('busco')), st.get('busco_lineage') or 'fungi'))}). Genes: AUGUSTUS"
            f"{tv('augustus')} ab initio with the species model closest to the genus. Bacterial contamination: "
            "share of k-mers matching GTDB genomes (sourmash), when that database is installed.</p>")
    else:
        body.append(
        reads_part +
        f"Completeness and contamination: CheckM2{tv('checkm2')}. Species: sourmash"
        f"{tv('sourmash')} gather against GTDB species representatives, with ANI to the "
        f"closest reference genome confirmed by skani{tv('skani')} when the reference "
        f"could be retrieved from NCBI. 16S rRNA genes: barrnap{tv('barrnap')}, "
        f"classified with vsearch{tv('vsearch')}. MLST: mlst{tv('mlst')} (PubMLST "
        f"schemes). AMR, stress and virulence genes: AMRFinderPlus{tv('amrfinder')} "
        f"with --plus. Virulence factors: abricate{tv('abricate')} with VFDB; plasmid "
        f"replicons with PlasmidFinder. Plasmid reconstruction: MOB-suite"
        f"{tv('mob_recon')}. Annotation: " + (", ".join(
            f"{t}{tv(t.lower())}" for t in dict.fromkeys(
                (x.get("bakta") or {}).get("tool") or x.get("annotation_tool") or "Bakta" for x in ok)
        ) or f"Bakta{tv('bakta')}") + ".</p>")
    if any(r.get("typestrain") for r in ok) and not fungal:
        iq = v.get("iqtree3") or v.get("iqtree2") or v.get("iqtree")
        body.append(
            "<p><b>Comparison with type strains</b> (after the DSMZ TYGS workflow and "
            "JSpeciesWS, rebuilt from open tools): all 16S copies were searched with vsearch "
            "against NCBI RefSeq 16S (type material). Type-strain genomes ('assembly from type "
            "material', one per species, most complete assembly first) of the candidate "
            "genera were downloaded from NCBI Datasets and screened with skani (-s 70, so type strains down to "
            "~70 % ANI are reported); for the "
            f"{esc(st.get('ts_max', 10))} closest, ANIb (Goris et al. 2007: 1020-nt "
            f"fragments, blastn{tv('blastn')} -task blastn -xdrop_gap_final 150 -dust no "
            "-evalue 1e-15, fragments with ≥ 70 % coverage and ≥ 30 % identity, mean "
            "pident; as implemented in pyANI), ANIm (nucmer"
            f"{tv('nucmer')} --mum, delta-filter -1) and TETRA (Teeling et al. 2004) were "
            "computed in both directions. Genome tree: FastME"
            f"{tv('fastme')} (BioNJ + SPR) on skani distances (1 − ANI/100); 16S tree: "
            f"MAFFT{tv('mafft')} (--auto), columns with ≥ 50 % bases, IQ-TREE"
            f"{' ' + esc(iq) if iq else ' (not installed)'} with ModelFinder and 1000 "
            "ultrafast bootstraps; both midpoint-rooted. Species verdict: ANIb ≥ 96 % (or "
            "≥ 95 % with TETRA ≥ 0.99) to a type strain = known species; 95–96 % = "
            "transition zone; < 95 % = potential novel species. dDDH (GBDP) is not computed "
            "because the DSMZ software is not distributed.</p>")
    if any(r.get("mapping") for r in ok):
        body.append(
            f"<p><b>Reference mapping</b>: filtered reads were mapped with minimap2"
            f"{tv('minimap2')} (-ax map-ont for Nanopore, map-hifi / map-pb for PacBio, sr for "
            "Illumina-only samples; hybrid samples map their long reads) to the closest genome found above (the most "
            f"complete assembly within 0.3 % ANI of the best), sorted and summarised with "
            f"samtools{tv('samtools')} (depth, flagstat; ≥ 1 kb at ≤ 2x = absent region). "
            "The polished assembly was aligned to the same genome with minimap2 -cx asm20 "
            "--cs; SNPs and indels were counted from primary alignments and isolate-specific "
            "regions are assembly stretches ≥ 5 kb without an alignment."
            + (" Where no reads were available (an assembly supplied without reads, or reads no longer kept) "
               "the contigs alone were aligned (asm20) and coverage is the share of the reference they cover "
               "(≥ 1 kb uncovered = absent region)." if any((r.get("mapping") or {}).get("mode") == "assembly"
                                                          for r in ok) else "")
            + (" Where the analyst chose the reference genome (" + ", ".join(
                f"{esc(r['sample'])}: {esc(r['mapping'].get('accession', ''))}" for r in ok
                if (r.get("mapping") or {}).get("chosen_by") == "user") + ") it replaces the closest genome."
               if any((r.get("mapping") or {}).get("chosen_by") == "user" for r in ok) else "")
            + (" Variants and consensus (v2.72): with reads, samtools mpileup (BAQ off, base Q ≥ 13, MAPQ ≥ 20) "
               "and a haploid call — a base or indel where ≥ 80 % of ≥ 10 reads agree, a second base at 20–80 % "
               "listed as a mixed site (IUPAC in the consensus), positions under 5 reads N; without reads, the "
               "differences in the contig alignment (minimap2 cs). Variants were placed in the reference's NCBI "
               "annotation (GFF3): gene, codon and amino-acid change, translation table 11."
               if any((r.get("mapping") or {}).get("variants") for r in ok) else "")
            + "</p>")
    ex = []
    if any("card" in r for r in ok):
        ex.append(f"CARD resistance genes: abricate{tv('abricate')} with the CARD database "
                  "(≥ 80 % identity and coverage).")
    if any((r.get("mlst_tree") or {}).get("status") == "ok" for r in ok):
        ex.append("MLST tree: the isolate's seven alleles (novel alleles cut from the "
                  "assembly with blastn) and the closest sequence types of the PubMLST profile "
                  f"table, each locus aligned with MAFFT{tv('mafft')}, concatenated, IQ-TREE "
                  "with ModelFinder and 1000 ultrafast bootstraps, midpoint-rooted.")
    if any((r.get("core_tree") or {}).get("status") == "ok" for r in ok):
        ex.append("Core-gene tree (after autoMLST): up to "
                  f"{esc(st.get('core_max', 20))} genomes — the isolate(s), the closest type strains, the GTDB "
                  "species representatives found by sourmash and, to reach that number, other strains of the "
                  "species (NCBI RefSeq complete genomes, the reference genome and the most recent first); "
                  "proteins predicted with prodigal"
                  f"{tv('prodigal')} in every genome; the 124 single-copy marker families of "
                  f"BUSCO bacteria_odb10 found with hmmsearch{tv('hmmsearch')} above the BUSCO "
                  "score cut-offs (families with a second copy scoring ≥ 90 % of the best "
                  "left out for that genome); families present in ≥ 80 % of the genomes and in "
                  "every isolate aligned per family with MAFFT, columns with ≥ 50 % residues "
                  "kept, concatenated; IQ-TREE LG+F+G4 with 1000 ultrafast bootstraps, "
                  "midpoint-rooted.")
    if any((r.get("cgview") or {}).get("status") == "ok" for r in ok):
        ex.append(f"Genome maps: CGView{tv('cgview')} from the Bakta annotation, drawn twice — genes "
                  "coloured by COG category (COGclassifier) and the annotated genes (known function / "
                  "hypothetical protein, named genes labelled, rRNA genes named) — with the CARD / "
                  "AMRFinderPlus / VFDB hits and GC content / skew in sliding windows.")
    if any((r.get("cog") or {}).get("status") == "ok" for r in ok):
        ex.insert(len(ex) - (1 if any((r.get("cgview") or {}).get("status") == "ok" for r in ok)
                             else 0),
                  f"COG functional categories: COGclassifier{tv('COGclassifier')} (Shimoyama 2022) — "
                  "every protein (Bakta's, else prodigal's) searched with RPS-BLAST against the "
                  "COG position-specific scoring matrices of NCBI CDD (COG 2020 release), best hit "
                  "with e ≤ 0.01, COG mapped to its functional category.")
    if ex:
        body.append("<p><b>Typing trees, CARD, COG and genome maps</b>: " + " ".join(ex) + "</p>")
    _mq = _methods_unicycler_quast(ok, tv)
    if _mq:
        body.append(_mq)
    dbrows = [[esc(k), f"<span class='mono'>{esc(Path(p).name if p else ('bundled default' if k == 'amrfinder_db' else 'not configured'))}</span>"]
              for k, p in dbs.items()]
    if any((r.get("cog") or {}).get("status") == "ok" for r in ok):
        dbrows.append(["cog (COGclassifier)", "<span class='mono'>COG 2020 + NCBI CDD COG PSSMs (Cog_LE)</span>"])
    if dbrows:
        body.append(_tbl(["Database", "Version / file"], dbrows))
    body.append(
        "<h3>Interpretation thresholds</h3><ul>"
        "<li>Species: ANI (ANIb / ANIm / skani) ≥ 95–96 % to the type strain with "
        "≥ ~60 % of the genome aligned; TETRA ≥ 0.989–0.999 supports it (Richter & "
        "Rosselló-Móra 2009); 16S ≥ 98.65 % is compatible with, but not proof of, the "
        "same species (Kim et al. 2014). dDDH ≥ 70 % (TYGS) is the formal criterion when "
        "ANI falls in 95–96 %.</li>"
        "<li>Isolate purity: CheckM2 contamination ≤ 5 %, one read-GC peak, and no "
        "second species with ≥ 5 % of the assembly.</li>"
        "<li>Assembly: a closed (circular) chromosome at ≥ 50x is complete; "
        "fragmented assemblies remain valid for gene content.</li>"
        "<li>AMR genotypes predict phenotype imperfectly and need AST to confirm.</li>"
        "</ul>")
    body.append(
        "<h3>Files delivered</h3><ul>"
        "<li><span class='mono'>wgs_summary.csv</span> — one row per sample</li>"
        "<li><span class='mono'>samples/&lt;sample&gt;/&lt;sample&gt;_assembly.fasta</span>"
        + (" — the supplied genome (contigs ≥ 200 bp, renamed); " if asm_run else " — polished genome; ")
        + "<span class='mono'>_16S.fasta</span> — 16S copies; "
        "<span class='mono'>bakta/</span> or <span class='mono'>prokka/</span> — annotation (GenBank, GFF3, proteins)"
        + ("; <span class='mono'>short_read_qc/</span> — fastp report (HTML, JSON)"
           if any(r.get("short_qc") for r in ok) else "") + "</li>"
        "<li><span class='mono'>assembly_contigs.csv, species_id_gtdb.csv, "
        "rrna_16S_hits.csv, mlst.csv, amr_stress_virulence_amrfinder.csv, "
        "virulence_vfdb.csv, plasmids_mobsuite.csv, "
        + ("" if asm_run else "read_qc.csv, sample_map.csv, ")
        + "type_strain_comparison.csv" + ("" if asm_run else ", reference_mapping.csv")
        + "</span></li>"
        "<li><span class='mono'>samples/&lt;sample&gt;/taxonomy/</span> — ANI tables, "
        "trees (Newick), 16S alignment"
        + ("" if asm_run else "; <span class='mono'>mapping/</span> — coverage, "
           "absent and isolate-specific regions, assembly-vs-reference PAF") + "</li>"
        + ("<li><span class='mono'>amr_card.csv</span> — CARD hits</li>"
           if any("card" in r for r in ok) else "")
        + ("<li><span class='mono'>mlst_tree/&lt;scheme&gt;/</span> (one tree per sample: "
           "<span class='mono'>mlst_tree/per_sample/&lt;sample&gt;/&lt;scheme&gt;/</span>) — MLST tree (Newick), "
           "concatenated alleles, STs in the tree</li>"
           if any((r.get("mlst_tree") or {}).get("status") == "ok" for r in ok) else "")
        + ("<li><span class='mono'>core_gene_tree/&lt;genus&gt;/</span> (one tree per sample: "
           "<span class='mono'>core_gene_tree/per_sample/&lt;sample&gt;/</span>) — core-gene tree "
           "(Newick), concatenated protein alignment, marker and genome lists</li>"
           if any((r.get("core_tree") or {}).get("status") == "ok" for r in ok) else "")
        + ("<li><span class='mono'>samples/&lt;sample&gt;/cog/</span> — COG assignment per "
           "protein (cog_classify.tsv), counts per category, bar and pie charts; "
           "<span class='mono'>cog_categories.csv</span> — all samples</li>"
           if any((r.get("cog") or {}).get("status") == "ok" for r in ok) else "")
        + ("<li><span class='mono'>samples/&lt;sample&gt;/cgview/</span> — genome map "
           "(PNG, SVG, CGView XML)</li>"
           if any((r.get("cgview") or {}).get("status") == "ok" for r in ok) else "")
        + "</ul>")
    css = _css(app, company, f"{job} · ONT-WGS")
    return (f'<!DOCTYPE html><html><head><meta charset="utf-8"><title>{esc(title)}</title>'
            f'<style>{css}\n@media screen {{ body {{ max-width: 190mm; margin: 10mm auto; '
            f'padding: 0 6mm; }} }}</style></head><body>' + "\n".join(body)
            + "</body></html>")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("-o", "--out", default="")
    a = ap.parse_args(argv)
    html = build_html(Path(a.results))
    outp = Path(a.out) if a.out else Path(a.results) / "wgs_report.html"
    outp.write_text(html, encoding="utf-8")
    print(outp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
