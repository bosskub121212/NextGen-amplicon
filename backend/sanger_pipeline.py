#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NextGen-Amplicon — Sanger identification and phylogeny (SANGER)

    python sanger_pipeline.py --input <upload_dir> --output <results_dir> [--threads 4] [...]

Any primer pair, any locus (16S, ITS, COI, rbcL, matK, trnH-psbA, LSU, tef1 …). Per sample:

   1  read QC            every .ab1: base calls, qualities and the four traces read from the
                         ABIF file; ends trimmed until a 20-base window reaches mean Q20;
                         length / mean Q / ≥Q20 / N / secondary-peak (mixed template) checks;
                         chromatogram figures (overview + detail)
   2  merge F + R        the reverse read is reverse-complemented and aligned to the forward
                         read (overlap alignment); in the overlap, disagreements go to the base
                         with clearly higher quality, else N; overlap length / identity checked
   3  identification     BLAST of the consensus — NCBI web BLAST (core_nt, 16S rRNA type
                         material, ITS RefSeq …) or a local database; top hit, species- and
                         genus-level thresholds, ties between species reported
   4  phylogeny          per locus: the samples + reference sequences (closest BLAST hits, one
                         per species, type material first, and any accession numbers the
                         customer asked for, optional outgroup) fetched from NCBI, trimmed to
                         the region the samples cover, MAFFT, query-anchored trimming,
                         post-alignment QC, IQ-TREE (ModelFinder, 1000 UFBoot + SH-aLRT)
   5  outputs            Sanger_QC_Merge_Results.xlsx, consensus FASTA, per-sample BLAST
                         tables, Tree/<locus>/, sanger_results.json → sanger_report.py

Samples and loci come from the request form (.xlsx in the upload: 'Sample Name', 'Sample Name
in result file', 'Primer Name', accession numbers in 'Description' / 'Additional Request'),
from the sample table edited in the app (--samples JSON), or from the file names
(54-1-rbcL_1F.ab1 + 54-1-rbcL724_R.ab1 → sample 54-1, locus rbcL).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import os
import re
import shutil
import struct
import sys
import time
import urllib.parse
import urllib.request
import zipfile
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

__version__ = "1.0.0"
UA = "NextGen-Amplicon-Sanger/1.0"
NCBI_TOOL, NCBI_EMAIL = "nextgen_amplicon", "bioinfo@nextgen.local"

# ══════════════════════════════════════════════════════════════════════════════
#  Logging / progress (main.py parses "PROGRESS:<pct>|<label>")
# ══════════════════════════════════════════════════════════════════════════════
WARNINGS: list[str] = []


def progress(pct: float, label: str):
    print(f"PROGRESS:{int(max(0, min(100, pct)))}|{label}", flush=True)


def log(msg: str = ""):
    print(msg, flush=True)


def warn(msg: str):
    WARNINGS.append(msg)
    print(f"[WARN] {msg}", flush=True)


# ══════════════════════════════════════════════════════════════════════════════
#  ABIF (.ab1) reader — no Biopython needed
# ══════════════════════════════════════════════════════════════════════════════
def read_abif(path: Path) -> dict:
    """Base calls (PBAS2), qualities (PCON2), peak positions (PLOC2), the four analysed
    traces (DATA9-12 in the order of FWO_1) and a few run fields."""
    b = Path(path).read_bytes()
    if b[:4] != b"ABIF":
        raise ValueError(f"{Path(path).name}: not an ABIF (.ab1) file")
    _n, _no, _et, _es, nelem, _ds, doff = struct.unpack(">4sIHHIII", b[6:30])
    tags = {}
    for i in range(nelem):
        e = b[doff + 28 * i: doff + 28 * (i + 1)]
        if len(e) < 28:
            break
        name, num, etype, esize, cnt, dsize, off = struct.unpack(">4sIHHIII", e[:24])
        raw = e[20:24] if dsize <= 4 else b[off: off + dsize]
        tags[(name.decode("latin-1"), num)] = (etype, esize, cnt, raw)

    def get(name, num):
        t = tags.get((name, num))
        if not t:
            return None
        etype, esize, cnt, raw = t
        if etype == 4:
            return list(struct.unpack(f">{cnt}h", raw[:2 * cnt]))
        if etype == 5:
            return list(struct.unpack(f">{cnt}i", raw[:4 * cnt]))
        if etype in (1, 2):
            return raw[:cnt]
        if etype == 18:
            return raw[1:1 + raw[0]].decode("latin-1", "replace") if raw else ""
        if etype == 19:
            return raw[:cnt].rstrip(b"\0").decode("latin-1", "replace")
        if etype == 7:
            return list(struct.unpack(f">{cnt}f", raw[:4 * cnt]))
        if etype == 10 and len(raw) >= 4:
            y, m, d = struct.unpack(">hbb", raw[:4])
            return f"{y:04d}-{m:02d}-{d:02d}"
        return raw

    seq = get("PBAS", 2) or get("PBAS", 1) or b""
    seq = seq.decode("latin-1") if isinstance(seq, (bytes, bytearray)) else str(seq)
    qual = get("PCON", 2) or get("PCON", 1)
    qual = list(qual) if qual is not None else []
    seq_s = seq.decode("latin-1") if isinstance(seq, (bytes, bytearray)) else str(seq)
    no_q = not qual or max(qual) == 0
    if no_q:                      # old instruments (ABI 310) store no base qualities
        qual = [20 if c in "ACGTacgt" else 0 for c in seq_s]
    ploc = get("PLOC", 2) or get("PLOC", 1) or []
    order = get("FWO_", 1) or b"GATC"
    order = order.decode("latin-1") if isinstance(order, (bytes, bytearray)) else str(order)
    traces = {}
    for i, base in enumerate(order[:4]):
        tr = get("DATA", 9 + i) or get("DATA", 1 + i)
        if tr:
            traces[base.upper()] = tr
    n = min(len(seq), len(qual), len(ploc) if ploc else len(seq))
    return {"file": Path(path).name, "seq": seq[:n].upper(), "qual": [int(q) for q in qual[:n]],
            "ploc": list(ploc[:n]) if ploc else [], "traces": traces,
            "sample_name": get("SMPL", 1) or "", "machine": get("MCHN", 1) or "",
            "run_date": get("RUND", 1) or "", "dye": get("DySN", 1) or "",
            "basecaller": get("SPAC", 2) or "", "no_quality": no_q}


# ══════════════════════════════════════════════════════════════════════════════
#  Read QC: end trimming, statistics, secondary peaks
# ══════════════════════════════════════════════════════════════════════════════
DEFAULTS = {
    "END_WINDOW": 20, "END_WINDOW_MEAN_Q": 20, "MIN_TRIMMED_LENGTH": 200, "MIN_MEAN_Q": 20,
    "MIN_Q20_PERCENT": 80, "MAX_N_PERCENT": 1, "MAX_SECONDARY_PEAK_PERCENT": 5,
    "SECONDARY_PEAK_RATIO": 0.33, "MIN_OVERLAP": 40, "MIN_OVERLAP_IDENTITY": 95,
    "MAX_OVERLAP_GAP_PERCENT": 8, "QUALITY_ADVANTAGE": 3, "MAX_CONSENSUS_LENGTH": 2200,
    "EVALUE": 1e-20, "MAX_BLAST_HITS": 50, "SPECIES_IDENTITY": 99.0, "GENUS_IDENTITY": 95.0,
    "MIN_ID_COVERAGE": 80, "TREE_REFERENCE_COUNT": 18, "TREE_MAX_PER_SPECIES": 1,
    "TREE_MIN_IDENTITY": 90, "TREE_MIN_QUERY_COVERAGE": 80, "TREE_MIN_REFERENCES": 3,
    "REF_MIN_IDENTITY": 60, "REF_MIN_COVERAGE": 70, "REQ_MIN_COVERAGE": 20.0, "OUTGROUP_MIN_IDENTITY": 35,
    "OUTGROUP_MIN_COVERAGE": 40, "UFBOOT": 1000, "ALRT": 1000,
}
# identity thresholds by locus (16S: Kim et al. 2014 species 98.65 %, Yarza et al. 2014 genus 94.5 %)
LOCUS_THRESHOLDS = {"16S": (98.65, 94.5), "ITS": (98.41, 94.3)}


def end_trim(qual: list[int], win: int, minq: float) -> tuple[int, int]:
    """[start, end): ends cut until a window of `win` bases reaches mean quality `minq`."""
    n = len(qual)
    if n < win:
        return (0, 0) if not n or sum(qual) / n < minq else (0, n)
    s = next((i for i in range(0, n - win + 1) if sum(qual[i:i + win]) / win >= minq), None)
    if s is None:
        return 0, 0
    e = next((j for j in range(n, win - 1, -1) if sum(qual[j - win:j]) / win >= minq), s)
    # the window can start on a few poor bases at its edge: step past them
    while s < e and qual[s] < minq:
        s += 1
    while e > s and qual[e - 1] < minq:
        e -= 1
    return (s, e) if e > s else (0, 0)


def secondary_peaks(r: dict, s: int, e: int, ratio: float) -> tuple[int, list[int]]:
    """Positions (in the trimmed read) where a second dye peaks at ≥ ratio of the called one —
    mixed template, a heterozygous site, or a second amplicon."""
    tr, pl = r["traces"], r["ploc"]
    if len(tr) < 4 or not pl:
        return 0, []
    hits = []
    for i in range(s, e):
        p = pl[i]
        vals = {b: (t[p] if p < len(t) else 0) for b, t in tr.items()}
        called = r["seq"][i]
        prim = vals.get(called) if called in vals else max(vals.values())
        if not prim or prim <= 0:
            continue
        sec = max(v for b, v in vals.items() if b != called) if called in vals else \
            sorted(vals.values())[-2]
        if sec >= ratio * prim and prim > 50:
            hits.append(i - s)
    return len(hits), hits


def read_qc(r: dict, P: dict) -> dict:
    q = r["qual"]
    s, e = end_trim(q, P["END_WINDOW"], P["END_WINDOW_MEAN_Q"])
    seq, tq = r["seq"][s:e], q[s:e]
    L = len(seq)
    mq = sum(tq) / L if L else 0.0
    q20 = 100.0 * sum(1 for x in tq if x >= 20) / L if L else 0.0
    npct = 100.0 * sum(1 for c in seq if c not in "ACGT") / L if L else 100.0
    nsec, secpos = secondary_peaks(r, s, e, P["SECONDARY_PEAK_RATIO"]) if L else (0, [])
    secpct = 100.0 * nsec / L if L else 0.0
    reasons = []
    if L < P["MIN_TRIMMED_LENGTH"]:
        reasons.append(f"TRIMMED_LENGTH<{P['MIN_TRIMMED_LENGTH']}")
    if mq < P["MIN_MEAN_Q"]:
        reasons.append(f"MEAN_Q<{P['MIN_MEAN_Q']}")
    if q20 < P["MIN_Q20_PERCENT"]:
        reasons.append(f"Q20<{P['MIN_Q20_PERCENT']}%")
    if npct > P["MAX_N_PERCENT"]:
        reasons.append(f"N>{P['MAX_N_PERCENT']}%")
    if r.get("no_quality"):
        reasons = [x for x in reasons if not x.startswith(("MEAN_Q", "Q20"))]
    status = "FAIL" if reasons else "PASS"
    if r.get("no_quality") and status == "PASS":
        status, reasons = "WARNING", reasons + ["NO_BASE_QUALITIES_IN_FILE"]
    if status == "PASS" and secpct > P["MAX_SECONDARY_PEAK_PERCENT"]:
        status = "WARNING"
        reasons.append(f"SECONDARY_PEAKS>{P['MAX_SECONDARY_PEAK_PERCENT']}%")
    return {"file": r["file"], "status": status, "reason": ";".join(reasons) or "PASS",
            "raw_length": len(r["seq"]), "trim_start": s, "trim_end": e, "trimmed_length": L,
            "mean_q": round(mq, 2), "q20_percent": round(q20, 2), "n_percent": round(npct, 2),
            "secondary_peaks": nsec, "secondary_peak_percent": round(secpct, 2),
            "secondary_positions": secpos[:500], "seq": seq, "qual": tq,
            "raw_mean_q": round(sum(q) / len(q), 2) if q else 0.0,
            "machine": r.get("machine", ""), "run_date": r.get("run_date", "")}


# ══════════════════════════════════════════════════════════════════════════════
#  Chromatogram figures (SVG)
# ══════════════════════════════════════════════════════════════════════════════
DYE = {"A": "#1a9850", "C": "#2c7bb6", "G": "#222222", "T": "#d7301f", "N": "#999999"}


def _esc(s) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def svg_chromatogram(r: dict, qc: dict, w: int = 760, h: int = 134, title: str = "") -> str:
    """Whole read: the four traces (max per pixel column), base qualities as bars below,
    the trimmed-off ends shaded, secondary-peak positions ticked."""
    tr, pl = r["traces"], r["ploc"]
    if not tr or not pl:
        return ""
    npts = max(len(t) for t in tr.values())
    x0 = max(0, pl[0] - 40)
    x1 = min(npts, pl[-1] + 40)
    span = max(1, x1 - x0)
    th, qh, top = h - 46, 18, 12
    ymax = 1
    cols = {}
    for b, t in tr.items():
        c = [0] * w
        for i in range(x0, min(x1, len(t))):
            px = (i - x0) * w // span
            if t[i] > c[px]:
                c[px] = t[i]
        cols[b] = c
        ymax = max(ymax, sorted(c)[int(len(c) * 0.995)] if c else 1)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
         f'font-family="DejaVu Sans, Arial" font-size="9">', f'<rect width="{w}" height="{h}" fill="#fff"/>']
    if title:
        o.append(f'<text x="2" y="9" fill="#333" font-weight="bold">{_esc(title)}</text>')
    s, e = qc["trim_start"], qc["trim_end"]

    def X(trace_pos):
        return (trace_pos - x0) * w / span
    if e > s:
        xs, xe = X(pl[s]) - 2, X(pl[e - 1]) + 2
        o.append(f'<rect x="0" y="{top}" width="{max(0, xs):.1f}" height="{th}" fill="#eceff1"/>')
        o.append(f'<rect x="{xe:.1f}" y="{top}" width="{max(0, w - xe):.1f}" height="{th}" fill="#eceff1"/>')
    else:
        o.append(f'<rect x="0" y="{top}" width="{w}" height="{th}" fill="#fbe9e7"/>')
    for b in "GATC":
        c = cols.get(b)
        if not c:
            continue
        pts = " ".join(f"{i},{top + th - min(th, th * v / ymax):.1f}" for i, v in enumerate(c))
        o.append(f'<polyline points="{pts}" fill="none" stroke="{DYE[b]}" stroke-width="0.7"/>')
    qy = top + th + 2
    for i, q in enumerate(r["qual"]):
        if i >= len(pl):
            break
        x = X(pl[i])
        hh = qh * min(q, 60) / 60
        col = "#4caf50" if q >= 20 else ("#ffb300" if q >= 10 else "#e53935")
        o.append(f'<rect x="{x:.1f}" y="{qy + qh - hh:.1f}" width="1" height="{hh:.1f}" fill="{col}"/>')
    for i in qc.get("secondary_positions", [])[:400]:
        j = s + i
        if j < len(pl):
            o.append(f'<line x1="{X(pl[j]):.1f}" y1="{top}" x2="{X(pl[j]):.1f}" y2="{top + 4}" '
                     f'stroke="#8e24aa" stroke-width="1"/>')
    o.append(f'<text x="{w - 2}" y="{h - 3}" text-anchor="end" fill="#666" font-size="8">'
             f'{qc["raw_length"]} bases called · kept {s + 1}–{e} ({qc["trimmed_length"]} bp, mean Q'
             f'{qc["mean_q"]:.0f}) · shaded = trimmed · purple ticks = secondary peaks</text>')
    o.append("</svg>")
    return "".join(o)


def svg_chromatogram_detail(r: dict, start: int, n: int = 70, w: int = 760, h: int = 110,
                            title: str = "") -> str:
    """A stretch of n called bases at full resolution, with the calls written above the peaks."""
    tr, pl = r["traces"], r["ploc"]
    if not tr or not pl or start >= len(pl):
        return ""
    end = min(len(pl), start + n)
    x0 = max(0, pl[start] - 6)
    x1 = pl[end - 1] + 6
    span = max(1, x1 - x0)
    top, th = 22, h - 34
    ymax = max(1, max(max(t[x0:x1] or [1]) for t in tr.values()))

    def X(p):
        return (p - x0) * w / span
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
         f'font-family="DejaVu Sans Mono, monospace" font-size="9">', f'<rect width="{w}" height="{h}" fill="#fff"/>']
    if title:
        o.append(f'<text x="2" y="9" fill="#333" font-family="DejaVu Sans, Arial" '
                 f'font-weight="bold">{_esc(title)}</text>')
    for b in "GATC":
        t = tr.get(b)
        if not t:
            continue
        pts = " ".join(f"{X(i):.1f},{top + th - th * t[i] / ymax:.1f}" for i in range(x0, min(x1, len(t))))
        o.append(f'<polyline points="{pts}" fill="none" stroke="{DYE[b]}" stroke-width="0.9"/>')
    for i in range(start, end):
        c = r["seq"][i]
        o.append(f'<text x="{X(pl[i]):.1f}" y="19" text-anchor="middle" fill="{DYE.get(c, "#999")}">{_esc(c)}</text>')
        if (i + 1) % 10 == 0:
            o.append(f'<text x="{X(pl[i]):.1f}" y="{h - 2}" text-anchor="middle" fill="#888" '
                     f'font-size="7">{i + 1}</text>')
    o.append("</svg>")
    return "".join(o)


def svg_to_png(svg: str, dest: Path, scale: float = 2.0) -> bool:
    try:
        import cairosvg
        cairosvg.svg2png(bytestring=svg.encode("utf-8"), write_to=str(dest), scale=scale)
        return True
    except Exception:
        return False


# ══════════════════════════════════════════════════════════════════════════════
#  Merge forward + reverse
# ══════════════════════════════════════════════════════════════════════════════
COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def overlap_align(a: str, b: str, match=2, mis=-3, gap=-5):
    """Overlap (semi-global) alignment: end gaps free on both sequences. Returns
    (score, aligned_a, aligned_b) with '-' for gaps."""
    n, m = len(a), len(b)
    NEG = -10 ** 9
    H = [[0] * (m + 1) for _ in range(n + 1)]
    T = [bytearray(m + 1) for _ in range(n + 1)]      # 1 diag, 2 up (gap in b), 3 left
    for i in range(1, n + 1):
        T[i][0] = 2
    for j in range(1, m + 1):
        T[0][j] = 3
    for i in range(1, n + 1):
        ai = a[i - 1]
        Hi, Hp, Ti = H[i], H[i - 1], T[i]
        for j in range(1, m + 1):
            d = Hp[j - 1] + (match if ai == b[j - 1] and ai != "N" else mis)
            u = Hp[j] + (gap if j < m else 0)
            l = Hi[j - 1] + (gap if i < n else 0)
            if d >= u and d >= l:
                Hi[j], Ti[j] = d, 1
            elif u >= l:
                Hi[j], Ti[j] = u, 2
            else:
                Hi[j], Ti[j] = l, 3
    i, j = n, m
    best = H[n][m]
    # free end gaps: best cell on the last row / column
    for jj in range(m + 1):
        if H[n][jj] > best:
            best, i, j = H[n][jj], n, jj
    for ii in range(n + 1):
        if H[ii][m] > best:
            best, i, j = H[ii][m], ii, m
    A, B = [], []
    for k in range(n, i, -1):
        A.append(a[k - 1]); B.append("-")
    for k in range(m, j, -1):
        A.append("-"); B.append(b[k - 1])
    while i > 0 or j > 0:
        t = T[i][j] if i > 0 and j > 0 else (2 if i > 0 else 3)
        if t == 1:
            A.append(a[i - 1]); B.append(b[j - 1]); i -= 1; j -= 1
        elif t == 2:
            A.append(a[i - 1]); B.append("-"); i -= 1
        else:
            A.append("-"); B.append(b[j - 1]); j -= 1
    return best, "".join(reversed(A)), "".join(reversed(B))


def merge_pair(f: dict, r: dict, P: dict) -> dict:
    """f, r: read_qc() results (trimmed seq/qual). The reverse read is used reverse-
    complemented; if it aligns better as given (primer mislabelled), that is used and said."""
    fs, fq = f["seq"], f["qual"]
    best = None
    for orient, (rs, rq) in (("REVERSE_COMPLEMENTED", (revcomp(r["seq"]), r["qual"][::-1])),
                             ("AS_GIVEN", (r["seq"], r["qual"]))):
        sc, A, B = overlap_align(fs, rs)
        if best is None or sc > best[0]:
            best = (sc, A, B, rs, rq, orient)
    sc, A, B, rs, rq, orient = best
    ia = ib = 0
    cols = []
    for x, y in zip(A, B):
        qa = fq[ia] if x != "-" else None
        qb = rq[ib] if y != "-" else None
        cols.append((x, qa, y, qb))
        ia += x != "-"
        ib += y != "-"
    both = [k for k, (x, _qa, y, _qb) in enumerate(cols) if x != "-" and y != "-"]
    if both:
        o0, o1 = both[0], both[-1]
        ov = cols[o0:o1 + 1]
    else:
        o0, o1, ov = 0, -1, []
    mism = sum(1 for x, _a, y, _b in ov if x != "-" and y != "-" and x != y)
    gaps = sum(1 for x, _a, y, _b in ov if x == "-" or y == "-")
    olen = len(ov)
    ident = 100.0 * sum(1 for x, _a, y, _b in ov if x == y and x != "-") / olen if olen else 0.0
    seq, qual, conflicts = [], [], 0
    adv = P["QUALITY_ADVANTAGE"]
    for k, (x, qa, y, qb) in enumerate(cols):
        if x != "-" and y != "-":
            if x == y:
                seq.append(x); qual.append(max(qa, qb))
            else:
                conflicts += 1
                if qa - qb >= adv:
                    seq.append(x); qual.append(qa)
                elif qb - qa >= adv:
                    seq.append(y); qual.append(qb)
                else:
                    seq.append("N"); qual.append(0)
        elif x != "-" or y != "-":
            base, q = (x, qa) if x != "-" else (y, qb)
            inside = o0 <= k <= o1
            if not inside or q >= 20:          # single coverage, or an insertion called well
                seq.append(base); qual.append(q)
    cons = "".join(seq)
    gp = 100.0 * gaps / olen if olen else 100.0
    ok = olen >= P["MIN_OVERLAP"] and ident >= P["MIN_OVERLAP_IDENTITY"] and gp <= P["MAX_OVERLAP_GAP_PERCENT"]
    return {"consensus": cons, "consensus_qual": qual, "overlap_length": olen,
            "overlap_identity": round(ident, 2), "overlap_mismatches": mism, "overlap_gaps": gaps,
            "overlap_gap_percent": round(gp, 2), "consensus_conflicts": conflicts,
            "reverse_orientation_used": orient, "overlap_ok": ok, "score": sc}


def complexity(seq: str, win: int = 40) -> tuple[float, float]:
    """(lowest Shannon entropy of any 40-bp window, highest single-base %)."""
    s = re.sub(r"[^ACGT]", "", seq)
    if not s:
        return 0.0, 100.0
    mx = 100.0 * max(Counter(s).values()) / len(s)
    lo = 2.0
    for i in range(0, max(1, len(s) - win + 1), 5):
        c = Counter(s[i:i + win])
        t = sum(c.values())
        lo = min(lo, -sum(v / t * math.log2(v / t) for v in c.values()))
    return round(lo, 3), round(mx, 2)


# ══════════════════════════════════════════════════════════════════════════════
#  Samples: which files are one sample, which locus, which direction
# ══════════════════════════════════════════════════════════════════════════════
LOCI = [  # (label, regex on a token / primer name)
    ("16S rRNA", r"^16s|^(27|8|63|338|341|515|518|533|785|799|800|806|907|926|1100|1391|1406|1492|1525)[fr]$|^(fd1|rd1|pa|pc5)$"),
    ("ITS region", r"^its\\d*[a-z]?$|^its$|^(nl1|nl4)$"),
    ("LSU D1/D2 (28S)", r"^(lsu|28s|d1d2|lr0r|lr5|lr3|lr7)$"),
    ("18S rRNA", r"^(18s|ns\\d+|ssu|euk)"),
    ("COI", r"^(coi|co1|cox1|lco1490|hco2198|lco|hco|mlcoi.*|jgl.*|folmer)$"),
    ("cytb", r"^(cytb|cyb)"),
    ("12S rRNA", r"^12s"),
    ("rbcL", r"^rbcl"),
    ("matK", r"^matk"),
    ("trnH-psbA", r"^(trnh|psba|trnhpsba)"),
    ("trnL", r"^trnl"),
    ("tef1", r"^(tef|ef1|tef1|ef1a|ef-1)"),
    ("rpb2", r"^rpb2"),
    ("gyrB", r"^gyrb"),
    ("rpoB", r"^rpob"),
    ("tub2", r"^(tub|bt2|benA|btub)"),
]
# primers whose direction is not in the name
R_PRIMERS = {"its4", "its2", "nl4", "lr5", "lr3", "lr7", "hco2198", "hco", "ns4", "ns8", "rd1",
             "pc5", "1492", "1525"}
F_PRIMERS = {"its1", "its1f", "its5", "its3", "nl1", "lr0r", "lco1490", "lco", "ns1", "ns3",
             "fd1", "pa", "27"}


def locus_of(text: str) -> str:
    for tok in re.split(r"[\s_\-./(),;]+", text or ""):
        t = tok.lower()
        if not t:
            continue
        for lab, rx in LOCI:
            if re.match(rx, t, re.I):
                return lab
    return ""


def _stem(fname: str) -> str:
    s = re.sub(r"\.(ab1|abi|scf)$", "", Path(fname).name, flags=re.I)
    return re.sub(r"\s*\(\d+\)$", "", s).strip()


def direction_of(stem: str, primers: tuple[str, str] | None = None) -> str:
    """'F', 'R' or '' — from the primer pair of the form when given, else from the name."""
    low = re.sub(r"[^a-z0-9]", "", stem.lower())
    if primers:
        pf, pr = (re.sub(r"[^a-z0-9]", "", p.lower()) for p in primers)
        hf, hr = bool(pf) and low.endswith(pf), bool(pr) and low.endswith(pr)
        if hf != hr:
            return "F" if hf else "R"
        hf, hr = bool(pf) and pf in low, bool(pr) and pr in low
        if hf != hr:
            return "F" if hf else "R"
    last = re.split(r"[\s_\-.]+", stem)[-1].lower()
    if last in R_PRIMERS or low.endswith(tuple(R_PRIMERS)):
        return "R"
    if last in F_PRIMERS:
        return "F"
    if re.search(r"(^|[^a-z])r$|\d+r$|rev(erse)?$|_r$", last) or last == "r":
        return "R"
    if re.search(r"(^|[^a-z])f$|\d+f$|fwd$|forward$", last) or last == "f":
        return "F"
    m = re.search(r"([fr])$", low)
    return m.group(1).upper() if m else ""


def sample_of(stem: str) -> tuple[str, str]:
    """(sample, locus) from a file name: the part before the locus token, else before the
    last token (the primer). 54-1-rbcL_1F → (54-1, rbcL); MH-518F → (MH, 16S rRNA)."""
    toks = list(re.finditer(r"[^\s_\-.]+", stem))
    for i, m in enumerate(toks):
        lab = locus_of(m.group(0))
        if lab and i > 0:
            return stem[:m.start()].rstrip(" _-."), lab
    if len(toks) >= 2:
        return stem[:toks[-1].start()].rstrip(" _-."), locus_of(toks[-1].group(0))
    return stem, ""


ACC_RE = re.compile(r"\b((?:[A-Z]{1,2}_?\d{5,8}|[A-Z]{4,6}\d{8,10}|NR_\d{6}|N[CTZ]_\d{6,9})(?:\.\d+)?)\b")


def split_primers(pr: str) -> tuple:
    """'rbcL_1F-rbcL724_R' / 'ITS-1F-ITS-4' / '27F/1492R' / 'ITS1F, ITS4' → (forward, reverse)."""
    pr = (pr or "").strip()
    if not pr:
        return ()
    for sep in ("/", ",", ";", " & ", " and ", " - ", " "):
        if sep in pr:
            a, b = pr.split(sep, 1)
            if a.strip() and b.strip():
                return a.strip(" -"), b.strip(" -")
    cands = [m.start() for m in re.finditer("-", pr)]
    for i in cands:
        a, b = pr[:i], pr[i + 1:]
        if re.search(r"f$", a, re.I) or re.search(r"r$", b, re.I) and not re.search(r"r$", a, re.I):
            return a, b
    if cands:
        i = cands[len(cands) // 2]
        return pr[:i], pr[i + 1:]
    return ()


def xlsx_sheets(path: Path) -> list:
    """[(sheet title, rows)] of a workbook — openpyxl when installed, else read from the
    XML inside the .xlsx (shared strings, inline strings, numbers), which is all a form needs."""
    try:
        import openpyxl
    except ImportError:
        openpyxl = None
    if openpyxl is not None:
        wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
        return [(ws.title, [list(r) for r in ws.iter_rows(values_only=True)]) for ws in wb.worksheets]
    return _xlsx_plain(path)


def _xlsx_plain(path: Path) -> list:
    import xml.etree.ElementTree as ET
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
          "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
          "p": "http://schemas.openxmlformats.org/package/2006/relationships"}
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        shared = []
        if "xl/sharedStrings.xml" in names:
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns):
                shared.append("".join(t.text or "" for t in si.iter(f"{{{ns['m']}}}t")))
        rels = {}
        if "xl/_rels/workbook.xml.rels" in names:
            for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels")).findall("p:Relationship", ns):
                t = r.get("Target", "")
                rels[r.get("Id")] = t.lstrip("/") if t.startswith("/") else "xl/" + t
        out = []
        for sh in ET.fromstring(z.read("xl/workbook.xml")).find("m:sheets", ns):
            target = rels.get(sh.get(f"{{{ns['r']}}}id"), "")
            if target not in names:
                continue
            rows = []
            for row in ET.fromstring(z.read(target)).iter(f"{{{ns['m']}}}row"):
                vals = {}
                for c in row.findall("m:c", ns):
                    ref = re.match(r"([A-Z]+)", c.get("r") or "A")
                    col = 0
                    for ch in ref.group(1):
                        col = col * 26 + ord(ch) - 64
                    t, v = c.get("t"), c.find("m:v", ns)
                    if t == "s" and v is not None:
                        val = shared[int(v.text)]
                    elif t == "inlineStr":
                        val = "".join(x.text or "" for x in c.iter(f"{{{ns['m']}}}t"))
                    elif v is not None:
                        val = v.text
                        if t == "b":
                            val = "TRUE" if val == "1" else "FALSE"
                        elif re.fullmatch(r"-?\d+\.0+", val or ""):
                            val = val.split(".")[0]
                    else:
                        val = None
                    vals[col - 1] = val
                n = max(vals) + 1 if vals else 0
                ri = int(row.get("r") or len(rows) + 1)
                while len(rows) < ri - 1:
                    rows.append([])
                rows.append([vals.get(i) for i in range(n)])
            out.append((sh.get("name") or f"Sheet{len(out) + 1}", rows))
    return out


def write_xlsx_plain(path: Path, sheets: "OrderedDict[str, list[list]]") -> None:
    """A minimal valid .xlsx (inline strings, numbers, bold header row) — for machines without
    openpyxl; Excel and LibreOffice open it."""
    def esc(x):
        return (str(x).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace('"', "&quot;"))

    def colname(i):
        s_ = ""
        i += 1
        while i:
            i, r = divmod(i - 1, 26)
            s_ = chr(65 + r) + s_
        return s_
    names = [re.sub(r"[\\/?*\[\]:]", "_", n)[:31] or f"Sheet{i + 1}" for i, n in enumerate(sheets)]
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="xml" ContentType="application/xml"/>'
                   '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                   '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
                   + "".join(f'<Override PartName="/xl/worksheets/sheet{i + 1}.xml" ContentType="application/'
                             'vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' for i in range(len(names)))
                   + "</Types>")
        z.writestr("_rels/.rels", '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
                   'officeDocument" Target="xl/workbook.xml"/></Relationships>')
        z.writestr("xl/workbook.xml", '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
                   'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
                   + "".join(f'<sheet name="{esc(n)}" sheetId="{i + 1}" r:id="rId{i + 1}"/>' for i, n in enumerate(names))
                   + "</sheets></workbook>")
        z.writestr("xl/_rels/workbook.xml.rels", '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   + "".join(f'<Relationship Id="rId{i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/'
                             f'2006/relationships/worksheet" Target="worksheets/sheet{i + 1}.xml"/>' for i in range(len(names)))
                   + f'<Relationship Id="rId{len(names) + 1}" Type="http://schemas.openxmlformats.org/officeDocument/'
                     '2006/relationships/styles" Target="styles.xml"/></Relationships>')
        z.writestr("xl/styles.xml", '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                   '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/>'
                   '<name val="Calibri"/></font></fonts><fills count="2"><fill><patternFill patternType="none"/></fill>'
                   '<fill><patternFill patternType="gray125"/></fill></fills><borders count="1"><border/></borders>'
                   '<cellStyleXfs count="1"><xf/></cellStyleXfs><cellXfs count="2"><xf/><xf fontId="1" applyFont="1"/>'
                   '</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
        for i, rows in enumerate(sheets.values()):
            xml = []
            for ri, row in enumerate(rows, 1):
                cells = []
                for ci, v in enumerate(row):
                    ref = f"{colname(ci)}{ri}"
                    st = ' s="1"' if ri == 1 else ""
                    if isinstance(v, bool) or v is None or not isinstance(v, (int, float)):
                        if v is None or v == "":
                            continue
                        cells.append(f'<c r="{ref}" t="inlineStr"{st}><is><t xml:space="preserve">{esc(v)}</t></is></c>')
                    elif isinstance(v, float) and not math.isfinite(v):
                        cells.append(f'<c r="{ref}" t="inlineStr"{st}><is><t>{esc(v)}</t></is></c>')
                    else:
                        cells.append(f'<c r="{ref}"{st}><v>{v}</v></c>')
                xml.append(f'<row r="{ri}">' + "".join(cells) + "</row>")
            z.writestr(f"xl/worksheets/sheet{i + 1}.xml", '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                       '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
                       + "".join(xml) + "</sheetData></worksheet>")


def read_request_form(path: Path) -> dict:
    """The lab's request form (.xlsx): rows under '*Sample Name' → [{sample, file_name, primers,
    locus, accessions}], plus accession numbers anywhere in Description / Additional Request."""
    try:
        sheets = xlsx_sheets(path)
    except Exception as e:
        warn(f"request form {path.name} unreadable: {e}")
        return {}
    best = {}
    for title, rows in sheets:
        rows = [[("" if c is None else str(c)).strip() for c in r] for r in rows]
        hdr_i = next((i for i, r in enumerate(rows) if any(re.sub(r"[*\s]", "", c).lower() == "samplename"
                                                             for c in r)), None)
        if hdr_i is None:
            continue
        hdr = [re.sub(r"[*\s]+", " ", c).strip().lower() for c in rows[hdr_i]]

        def col(*names):
            for nm in names:
                for k, h in enumerate(hdr):
                    if h == nm or h.startswith(nm):
                        return k
            return None
        c_s, c_f = col("sample name"), col("sample name in result file")
        if c_f == c_s:
            c_f = next((k for k, h in enumerate(hdr) if "result file" in h), None)
        c_p, c_d = col("primer name", "primer"), col("description")
        c_a, c_g = col("additional request"), col("genus/species", "genus")
        samples, accs, outgroup = [], [], []
        for r in rows[hdr_i + 1:]:
            get = (lambda k: r[k] if k is not None and k < len(r) else "")
            s, fnm, pr = get(c_s), get(c_f), get(c_p)
            text = " ".join(x for x in (get(c_d), get(c_a)) if x)
            found = ACC_RE.findall(text)
            # an accession number typed in the Sample Name column (U2BI-163: one per row) is a reference
            if s and ACC_RE.fullmatch(s) and not fnm:
                accs.append(s)
                s = ""
            if re.search(r"out\s*group", text, re.I):
                outgroup += found
            else:
                accs += found
            if not s and not fnm:
                continue
            prs = split_primers(pr)
            samples.append({"sample": s or fnm, "file_name": fnm or s, "primer_pair": pr,
                            "primers": list(prs), "locus": locus_of(pr) or locus_of(get(c_d)),
                            "species_hint": get(c_g), "accessions": found})
        if len(samples) + len(accs) > len(best.get("samples", [])) + len(best.get("accessions", [])):
            best = {"sheet": title, "samples": samples, "accessions_given": list(accs),
                    "accessions": list(dict.fromkeys(accs)), "outgroup": list(dict.fromkeys(outgroup))}
    return best


def group_reads(files: list[str], form: dict | None = None, overrides: list | None = None) -> list[dict]:
    """→ [{key, sample, report_name, locus, F: file|None, R: file|None, extra: [files],
    primers}] — one row per sample × locus.

    overrides: the table edited in the app [{key, sample, locus, F, R}] wins outright."""
    form = form or {}
    rows = form.get("samples") or []
    if overrides:
        out = []
        for o in overrides:
            if not (o.get("F") or o.get("R")):
                continue
            out.append({"key": o.get("key") or f"{o.get('sample')}|{o.get('locus')}",
                        "sample": str(o.get("sample") or "").strip() or "sample",
                        "locus": str(o.get("locus") or "").strip(), "F": o.get("F") or None,
                        "R": o.get("R") or None, "extra": [], "primers": o.get("primers") or []})
        # the table edited in the app keeps the request form's row order too (Run again sends it)
        return _form_order(out, rows)
    byfile = {}
    # longest result-file names first so 54-1 never claims 54-10's files
    for fr in sorted(rows, key=lambda x: -len(x["file_name"])):
        fn = fr["file_name"]
        rx = re.compile(r"^" + re.escape(fn) + r"(?=[\s_\-.]|$)", re.I)
        for f in files:
            if f not in byfile and rx.match(_stem(f)):
                byfile[f] = fr
    groups: "OrderedDict[str, dict]" = OrderedDict()
    for f in sorted(files, key=lambda x: [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", x)]):
        st = _stem(f)
        fr = byfile.get(f)
        if fr:
            sample, locus = fr["sample"], fr["locus"] or sample_of(st)[1]
            d = direction_of(st, tuple(fr["primers"]) if len(fr["primers"]) == 2 else None)
            rep = fr["sample"]
            key = f"form|{fr['sample']}|{locus}"
        else:
            sample, locus = sample_of(st)
            d = direction_of(st)
            rep = sample
            key = f"name|{sample}|{locus}"
        g = groups.setdefault(key, {"key": key, "sample": rep, "locus": locus, "F": None, "R": None,
                                    "extra": [], "primers": list(fr["primers"]) if fr else []})
        slot = d if d in ("F", "R") else ("F" if not g["F"] else "R")
        if g[slot] is None:
            g[slot] = f
        else:
            g["extra"].append(f)
    return _form_order(list(groups.values()), rows)


def _form_order(groups: list[dict], rows: list[dict]) -> list[dict]:
    """The request form's row order (No. 1, 2, 3 …), not the file names' ('9-Phnka' sorts before
    '54-1'); by (sample, locus) of the form, then by sample; the rest after them, as they came."""
    if not rows:
        return groups
    order = {}
    for i, fr in enumerate(rows):
        order.setdefault((fr["sample"], fr["locus"] or ""), i)
        order.setdefault((fr["sample"], ""), i)
    big = len(rows) + 1

    def at(g):
        # a sample renamed in the app is still the form's row: its key keeps the form's name
        k = str(g.get("key") or "").split("|")
        s = k[1] if len(k) == 3 and k[0] == "form" else g["sample"]
        return order.get((s, g.get("locus") or ""), order.get((s, ""), big))
    return sorted(groups, key=at)


# ══════════════════════════════════════════════════════════════════════════════
#  BLAST — NCBI web (URL API) or local blastn; one XML parser for both
# ══════════════════════════════════════════════════════════════════════════════
BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
WEB_DBS = {"core_nt": "NCBI core nucleotide (core_nt)", "nt": "NCBI nucleotide (nt)",
           "rRNA_typestrains/16S_ribosomal_RNA": "16S rRNA of bacterial / archaeal type strains (NCBI)",
           "ITS_RefSeq_Fungi": "ITS from fungal type and reference material (NCBI RefSeq)",
           "28S_fungal_sequences": "28S (LSU) rRNA of fungal type and reference material (NCBI RefSeq)",
           "LSU_eukaryote_rRNA": "28S (LSU) rRNA of eukaryotes (NCBI; not type material)",
           "SSU_eukaryote_rRNA": "18S (SSU) rRNA of eukaryotes (NCBI)"}


def _http(url: str, data: dict | None = None, timeout: int = 120) -> str:
    body = urllib.parse.urlencode(data).encode() if data is not None else None
    req = urllib.request.Request(url, data=body, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def _md5(t: str) -> str:
    import hashlib
    return hashlib.md5(t.encode()).hexdigest()


def web_blast(fasta: str, db: str, P: dict, work: Path, max_wait: int = 3600,
              megablast: bool = True) -> str:
    """Submit all queries as one search (one RID), poll politely, return BLAST XML."""
    cache = work / "blast_rid.txt"
    rid = ""
    if cache.exists():
        old = cache.read_text().split("\n")
        if len(old) >= 3 and old[1] == _md5(fasta + db) and time.time() - float(old[2] or 0) < 86400 * 0.9:
            rid = old[0]
    if not rid:
        params = {"CMD": "Put", "PROGRAM": "blastn", "DATABASE": db, "QUERY": fasta,
                  "HITLIST_SIZE": str(P["MAX_BLAST_HITS"]), "EXPECT": str(P["EVALUE"]),
                  "FORMAT_TYPE": "XML", "TOOL": NCBI_TOOL, "EMAIL": NCBI_EMAIL}
        if megablast:
            params["MEGABLAST"] = "on"
        txt = _http(BLAST_URL, params, timeout=180)
        m = re.search(r"RID = (\S+)", txt)
        if not m:
            raise RuntimeError("NCBI BLAST did not accept the search: " + re.sub(r"\s+", " ", txt[:300]))
        rid = m.group(1)
        cache.write_text(f"{rid}\n{_md5(fasta + db)}\n{time.time()}")
        log(f"  NCBI BLAST RID {rid} ({db})")
    t0, delay = time.time(), 20
    while time.time() - t0 < max_wait:
        time.sleep(delay)
        delay = min(60, delay + 10)
        st = _http(f"{BLAST_URL}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}", timeout=60)
        m = re.search(r"Status=(\w+)", st)
        s = m.group(1) if m else "UNKNOWN"
        progress(40 + min(14, (time.time() - t0) / 60), f"NCBI BLAST running ({int(time.time() - t0)} s)")
        if s == "READY":
            return _http(f"{BLAST_URL}?CMD=Get&FORMAT_TYPE=XML&RID={rid}", timeout=300)
        if s in ("FAILED", "UNKNOWN"):
            cache.unlink(missing_ok=True)
            raise RuntimeError(f"NCBI BLAST search {rid} {s.lower()}")
    raise RuntimeError(f"NCBI BLAST search {rid} still running after {max_wait // 60} min")


def local_blast(fasta: str, db: str, P: dict, work: Path, threads: int) -> str:
    import ont_wgs_pipeline as W
    bn = W.find_tool("blastn")
    if not bn:
        raise RuntimeError("blastn not installed (setup_wgs.sh: ngamp-phylo)")
    q = work / "blast_query.fasta"
    q.write_text(fasta)
    target = Path(db)
    args = ["-query", q, "-outfmt", "5", "-max_target_seqs", P["MAX_BLAST_HITS"],
            "-evalue", P["EVALUE"], "-num_threads", max(1, int(threads)), "-out", work / "blast.xml"]
    if target.suffix.lower() in (".fa", ".fasta", ".fna") and not any(
            target.with_suffix(target.suffix + x).exists() for x in (".nsq", ".00.nsq", ".nal")):
        mk = W.find_tool("makeblastdb")
        if mk and W.run(mk, ["-in", target, "-dbtype", "nucl", "-parse_seqids"], work / "blast.log") != 0:
            W.run(mk, ["-in", target, "-dbtype", "nucl"], work / "blast.log")
    args += ["-db", target]
    if W.run(bn, args, work / "blast.log", timeout=6 * 3600) != 0:
        raise RuntimeError("local blastn failed — see blast.log")
    return (work / "blast.xml").read_text()


def _species_of(title: str) -> tuple[str, str]:
    """(species, strain) from a GenBank title: 'Bacillus velezensis strain FZB42 16S …'."""
    t = re.sub(r"^(PREDICTED|UNVERIFIED|TPA_?\w*):\s*", "", title.strip())
    w = t.split()
    if not w:
        return "", ""
    if w[0].lower() == "uncultured":
        sp = " ".join(w[:2])
    elif len(w) > 1 and w[1] in ("sp.", "cf.", "aff.") and len(w) > 2:
        sp = " ".join(w[:2] if w[1] == "sp." else w[:3])
    else:
        sp = " ".join(w[:2])
        if len(w) > 3 and w[2] in ("subsp.", "var.", "pv.", "f.") :
            sp = " ".join(w[:4])
    m = re.search(r"\b(?:strain|isolate|voucher|culture[- ]collection|clone|specimen|str\.)[: ]+"
                  r"((?:[A-Z]{1,6}[ :_-](?=\d))?[A-Za-z0-9][\w.:/\-]*)", t) or \
        re.search(r"\b((?:CBS|ATCC|DSM|NBRC|JCM|KCTC|LMG|NRRL|IFO|CECT|NCTC|CCUG)[ :_-]?\d[\w.\-]*)", t)
    strain = m.group(1).rstrip(".,;") if m else ""
    if ACC_RE.fullmatch(strain.split(":")[0]) or re.match(r"^[A-Z]{1,2}_?\d{5,}", strain):
        strain = ""                    # an accession used as a strain name says nothing
    return sp.rstrip(",;"), strain


def parse_blast_xml(xml: str) -> dict:
    """{query_id: {"length": n, "hits": [...]}} — one row per subject, its best HSP."""
    import xml.etree.ElementTree as ET
    out = {}
    root = ET.fromstring(xml)
    for it in root.iter("Iteration"):
        qid = (it.findtext("Iteration_query-def") or "").split()[0]
        qlen = int(it.findtext("Iteration_query-len") or 0)
        hits = []
        for h in it.iter("Hit"):
            acc = h.findtext("Hit_accession") or ""
            hid = h.findtext("Hit_id") or ""
            m = re.search(r"\|([A-Z0-9_]+\.\d+)\|", hid)
            if m:
                acc = m.group(1)
            elif "." not in acc:
                m = re.search(r"([A-Z]{1,2}_?\d+\.\d+)", hid + " " + (h.findtext("Hit_def") or ""))
                acc = m.group(1) if m and m.group(1).startswith(acc) else acc
            title = (h.findtext("Hit_def") or "").split(" >")[0]
            slen = int(h.findtext("Hit_len") or 0)
            hsps = list(h.iter("Hsp"))
            if not hsps:
                continue
            best = max(hsps, key=lambda x: float(x.findtext("Hsp_bit-score") or 0))
            g = lambda k: best.findtext(k) or "0"
            alen = int(g("Hsp_align-len"))
            ident = int(g("Hsp_identity"))
            qs, qe = sorted((int(g("Hsp_query-from")), int(g("Hsp_query-to"))))
            covered = set()
            for x in hsps:
                a, b = sorted((int(x.findtext("Hsp_query-from") or 0), int(x.findtext("Hsp_query-to") or 0)))
                covered.update(range(a, b + 1))
            sp, strain = _species_of(title)
            hits.append({"accession": acc, "title": title, "species": sp, "strain": strain,
                         "pident": round(100.0 * ident / alen, 2) if alen else 0.0,
                         "query_coverage": round(100.0 * len(covered) / qlen, 1) if qlen else 0.0,
                         "alignment_length": alen, "mismatches": alen - ident - int(g("Hsp_gaps")),
                         "gaps": int(g("Hsp_gaps")), "evalue": float(g("Hsp_evalue")),
                         "bitscore": float(g("Hsp_bit-score")), "total_score": round(sum(
                             float(x.findtext("Hsp_bit-score") or 0) for x in hsps), 1),
                         "query_start": qs, "query_end": qe,
                         "subject_start": int(g("Hsp_hit-from")), "subject_end": int(g("Hsp_hit-to")),
                         "subject_length": slen,
                         "type_material": bool(re.search(r"\btype (strain|material)\b|\bex-type\b", title, re.I))
                         or acc.startswith("NR_")})
        out[qid] = {"length": qlen, "hits": hits}
    return out


def _binomial(name: str) -> bool:
    w = (name or "").split()
    return len(w) >= 2 and w[0][:1].isupper() and w[1][:1].islower() and w[1] not in ("sp.", "cf.", "aff.", "x")


def current_names(hits: list[dict], work: Path | None = None) -> dict:
    """GenBank titles keep the name a record was submitted under; NCBI Taxonomy follows later
    revisions (Baphicacanthus cusia → Strobilanthes cusia). accession → taxid (nuccore esummary)
    → current scientific name (taxonomy esummary), cached. Each renamed hit keeps the submitted
    name in 'species_submitted'. Returns {submitted: current}; {} when NCBI is not reachable."""
    accs = list(dict.fromkeys(h["accession"] for h in hits if h.get("accession")
                              and not re.match(r"(?i)uncultured|unidentified|environmental", h.get("title", ""))))
    if not accs:
        return {}
    cf = _cache_dir() / "current_names.json"
    try:
        cache = json.loads(cf.read_text())
    except Exception:
        cache = {}
    need = [a for a in accs if a not in cache]
    try:
        for i in range(0, len(need), 150):
            part = need[i:i + 150]
            js = json.loads(_http(EUTILS + "esummary.fcgi", {"db": "nuccore", "id": ",".join(part),
                                                             "retmode": "json", "tool": NCBI_TOOL, "email": NCBI_EMAIL}, timeout=60))
            res = js.get("result") or {}
            tax = {}
            for uid in res.get("uids", []):
                d = res.get(uid) or {}
                a = d.get("accessionversion") or ""
                if a and d.get("taxid"):
                    tax[a] = str(d["taxid"])
            names = {}
            ids = sorted(set(tax.values()))
            if ids:
                tj = json.loads(_http(EUTILS + "esummary.fcgi", {"db": "taxonomy", "id": ",".join(ids),
                                                                 "retmode": "json", "tool": NCBI_TOOL, "email": NCBI_EMAIL}, timeout=60))
                tr = tj.get("result") or {}
                for uid in tr.get("uids", []):
                    names[uid] = (tr.get(uid) or {}).get("scientificname", "")
            for a in part:
                cache[a] = names.get(tax.get(a, ""), "")
            time.sleep(0.4)
    except Exception as e:
        warn(f"current NCBI Taxonomy names not checked ({e}) — species names as in the GenBank titles")
        return {}
    try:
        cf.write_text(json.dumps(cache))
    except Exception:
        pass
    renamed = {}
    for h in hits:
        cur = cache.get(h.get("accession", ""), "")
        old = h.get("species", "")
        if not cur or not _binomial(cur) or not _binomial(old) or cur == old:
            continue
        # a subspecies / variety of the same species is not a rename
        if " ".join(cur.split()[:2]) == " ".join(old.split()[:2]):
            continue
        h["species_submitted"], h["species"] = old, cur
        renamed[old] = cur
    return renamed


def identify(hits: list[dict], P: dict, locus: str, exclude_uncultured: bool = True) -> dict:
    """Top hit and the call: species / genus / above genus, with ties between species."""
    sp_t, ge_t = LOCUS_THRESHOLDS.get(locus.split()[0] if locus else "", (P["SPECIES_IDENTITY"], P["GENUS_IDENTITY"]))
    if P.get("_user_species_t"):
        sp_t = P["SPECIES_IDENTITY"]
    if P.get("_user_genus_t"):
        ge_t = P["GENUS_IDENTITY"]
    use = [h for h in hits if not (exclude_uncultured and re.match(r"(?i)uncultured|unidentified|environmental", h["title"]))]
    use = [h for h in use if h["query_coverage"] >= P["MIN_ID_COVERAGE"]] or use
    if not use:
        return {"call": "no hit", "level": "none", "species_threshold": sp_t, "genus_threshold": ge_t}
    use = sorted(use, key=lambda h: (-h["bitscore"], -h["pident"]))
    top = use[0]
    near = [h for h in use if h["pident"] >= top["pident"] - 0.5 and h["query_coverage"] >= P["MIN_ID_COVERAGE"]]
    spp = list(dict.fromkeys(h["species"] for h in near if h["species"] and not h["species"].endswith(" sp.")))
    gc = Counter(s.split()[0] for s in spp)
    minority = []
    if len(gc) > 1:
        # one genus holding most of the tied species, with the top hit in it: the others are
        # usually mislabelled / reclassified records (e.g. Calidifontibacillus among Bacillus)
        tg = (top["species"] or " ").split()[0]
        if gc.get(tg, 0) > sum(gc.values()) / 2:
            minority = [s for s in spp if s.split()[0] != tg]
            spp = [s for s in spp if s.split()[0] == tg]
            gc = Counter({tg: gc[tg]})
    genera = list(gc)
    if top["pident"] >= sp_t:
        level = "species" if len(spp) <= 1 else "species (ambiguous)"
    elif top["pident"] >= ge_t:
        level = "genus"
    else:
        level = "above genus"
    if level.startswith("species") and len(genera) > 1:
        level = "genus (ambiguous)" if top["pident"] >= ge_t else level
    g = (top["species"] or "").split()
    return {"top": top, "level": level, "species_threshold": sp_t, "genus_threshold": ge_t,
            "genus": g[0] if g else "", "species": top["species"], "strain": top["strain"],
            "tied_species": spp[:8], "minority_matches": minority[:6], "call": {
                "species": top["species"],
                "species (ambiguous)": " / ".join(spp[:4]),
                "genus": f"{g[0]} sp." if g else "",
                "genus (ambiguous)": " / ".join(genera[:4]) + " (genus unresolved)",
                "above genus": f"unresolved (best match {top['species']}, {top['pident']:.1f} %)",
            }[level]}


# ══════════════════════════════════════════════════════════════════════════════
#  Reference sequences from NCBI (efetch), cached
# ══════════════════════════════════════════════════════════════════════════════
def _cache_dir() -> Path:
    d = Path(os.environ.get("NGAMP_SANGER_CACHE") or (Path.home() / ".ngamp_sanger_refs"))
    d.mkdir(parents=True, exist_ok=True)
    return d


_last_call = [0.0]


def efetch_fasta(acc: str, start: int | None = None, stop: int | None = None,
                 strand: int = 1) -> tuple[str, str]:
    """(header, sequence) of an NCBI nucleotide record or a region of it."""
    key = re.sub(r"[^A-Za-z0-9_.]", "_", f"{acc}_{start or ''}_{stop or ''}_{strand}")
    cf = _cache_dir() / f"{key}.fa"
    if cf.exists() and cf.stat().st_size > 20:
        txt = cf.read_text()
    else:
        q = {"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text",
             "tool": NCBI_TOOL, "email": NCBI_EMAIL}
        if start and stop:
            q.update({"seq_start": str(start), "seq_stop": str(stop), "strand": str(strand)})
        if os.environ.get("NCBI_API_KEY"):
            q["api_key"] = os.environ["NCBI_API_KEY"]
        wait = 0.35 - (time.time() - _last_call[0])
        if wait > 0:
            time.sleep(wait)
        txt = ""
        for attempt in range(3):
            try:
                txt = _http(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(q), timeout=180)
                break
            except Exception:
                time.sleep(2 + 3 * attempt)
        _last_call[0] = time.time()
        if not txt.startswith(">"):
            return "", ""
        cf.write_text(txt)
    lines = txt.strip().splitlines()
    return lines[0][1:].strip(), "".join(l.strip() for l in lines[1:]).upper()


def locate_in(query: str, subject: str, work: Path) -> tuple[int, int, int] | None:
    """Best local match of query in a (long) subject: (start, end, strand), 1-based, via blastn."""
    import ont_wgs_pipeline as W
    bn = W.find_tool("blastn")
    if not bn:
        return None
    work.mkdir(parents=True, exist_ok=True)
    (work / "q.fa").write_text(f">q\n{query}\n")
    (work / "s.fa").write_text(f">s\n{subject}\n")
    if W.run(bn, ["-query", work / "q.fa", "-subject", work / "s.fa", "-outfmt",
                  "6 qstart qend sstart send bitscore", "-max_hsps", 1, "-out", work / "o.tsv"],
             work / "blast_locate.log", quiet_ok=True) != 0:
        return None
    rows = [l.split("\t") for l in (work / "o.tsv").read_text().splitlines() if l.strip()]
    if not rows:
        return None
    qs, qe, ss, se, _b = rows[0]
    qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
    strand = 1 if se >= ss else 2
    L = len(query)
    if strand == 1:
        a, b = ss - (qs - 1), se + (L - qe)
    else:
        a, b = se - (L - qe), ss + (qs - 1)
    return max(1, a - 10), min(len(subject), b + 10), strand


# ══════════════════════════════════════════════════════════════════════════════
#  Phylogeny per locus
# ══════════════════════════════════════════════════════════════════════════════
def slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9.-]+", "_", s or "").strip("_") or "x"


def read_fasta_text(txt: str) -> "OrderedDict[str, str]":
    out, name = OrderedDict(), None
    for line in txt.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name is not None:
            out[name].append(line.strip())
    return OrderedDict((k, "".join(v)) for k, v in out.items())


def pick_refs(items: list[dict], P: dict) -> list[dict]:
    """Closest BLAST hits of the locus's samples as tree references: identity / coverage
    floors, uncultured left out, at most N per species, type material first, taken in
    turn from each sample's list so every sample gets its neighbours."""
    lists = []
    for it in items:
        c = [h for h in (it.get("hits") or [])
             if h["pident"] >= P["TREE_MIN_IDENTITY"] and h["query_coverage"] >= P["TREE_MIN_QUERY_COVERAGE"]
             and not re.match(r"(?i)uncultured|unidentified|environmental|synthetic|vector", h["title"])
             and h["species"] and not h["species"].endswith(" sp.")]
        c.sort(key=lambda h: (not h["type_material"], -h["bitscore"]))
        lists.append((it, c))
    chosen, per_sp, seen = [], Counter(), set()
    k = 0
    while len(chosen) < P["TREE_REFERENCE_COUNT"] and any(k < len(c) for _, c in lists):
        for it, c in lists:
            if k < len(c) and len(chosen) < P["TREE_REFERENCE_COUNT"]:
                h = c[k]
                acc = h["accession"].split(".")[0]
                if acc in seen or per_sp[h["species"]] >= P["TREE_MAX_PER_SPECIES"]:
                    continue
                seen.add(acc)
                per_sp[h["species"]] += 1
                chosen.append(dict(h, _qlen=it["consensus_length"], source="BLAST"))
        k += 1
    return chosen


def fetch_ref(h: dict, query: str, work: Path) -> dict:
    """Sequence of a reference over the region the query covers (plus 20 bp each side)."""
    if h.get("source") == "BLAST":
        qlen, qs, qe = h["_qlen"], h["query_start"], h["query_end"]
        ss, se, slen = h["subject_start"], h["subject_end"], h["subject_length"] or 10 ** 9
        if se >= ss:
            a, b, strand = ss - (qs - 1) - 20, se + (qlen - qe) + 20, 1
        else:
            a, b, strand = se - (qlen - qe) - 20, ss + (qs - 1) + 20, 2
        hdr, seq = efetch_fasta(h["accession"], max(1, a), min(slen, b), strand)
        return dict(h, seq=seq, header=hdr, fetched=bool(seq))
    hdr, seq = efetch_fasta(h["accession"])
    if not seq:
        return dict(h, seq="", fetched=False, why="not found at NCBI")
    sp, strain = _species_of(re.sub(r"^\S+\s+", "", hdr))
    h = dict(h, header=hdr, species=h.get("species") or sp, strain=h.get("strain") or strain,
             title=re.sub(r"^\S+\s+", "", hdr))
    if len(seq) > len(query) * 1.6:
        loc = locate_in(query, seq, work / f"loc_{slug(h['accession'])}")
        if not loc:
            return dict(h, seq="", fetched=False, why="no match to the sample sequence")
        a, b, strand = loc
        seq = seq[a - 1:b]
        if strand == 2:
            seq = revcomp(seq)
    else:
        loc = locate_in(query, seq, work / f"loc_{slug(h['accession'])}")
        if loc and loc[2] == 2:
            seq = revcomp(seq)
    return dict(h, seq=seq, fetched=True)


def ref_label(h: dict) -> str:
    sp = h.get("species") or "unknown"
    st = h.get("strain") or ""
    return f"{sp}{(' ' + st) if st else ''} {h['accession']}".strip()


def _pairwise(a: str, b: str) -> tuple[int, int, int]:
    """(query sites, comparable sites, identical) of two aligned rows."""
    qs = cmp_ = same = 0
    for x, y in zip(a, b):
        if x == "-":
            continue
        qs += 1
        if y != "-" and y != "N" and x != "N":
            cmp_ += 1
            same += x == y
    return qs, cmp_, same


def run_mafft(seqs: "OrderedDict[str, str]", work: Path, name: str, threads: int) -> "OrderedDict[str, str]":
    import ont_wgs_pipeline as W
    mf = W.find_tool("mafft")
    if not mf:
        raise RuntimeError("MAFFT not installed (setup_wgs.sh: ngamp-phylo)")
    inp, out = work / f"{name}.in.fasta", work / f"{name}.aln.fasta"
    inp.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    if W.run(mf, ["--auto", "--adjustdirection", "--thread", max(1, min(8, int(threads))), inp],
             work / "mafft.log", stdout_to=out) != 0 or not out.exists():
        raise RuntimeError("MAFFT failed — see mafft.log")
    aln = read_fasta_text(out.read_text())
    return OrderedDict((re.sub(r"^_R_", "", k), v.upper()) for k, v in aln.items())


def build_tree(locus: str, queries: list[dict], refs: list[dict], tdir: Path, threads: int,
               P: dict) -> dict:
    """queries: [{id, label, seq}], refs: [{..., seq, outgroup}] → tree files + summary."""
    import ont_wgs_pipeline as W
    import wgs_taxonomy as WT
    tdir.mkdir(parents=True, exist_ok=True)
    seqs, labels, kinds, types = OrderedDict(), {}, {}, set()
    requested = set()                       # accessions the customer asked for: own coverage floor
    for q in queries:
        seqs[q["id"]] = q["seq"]
        labels[q["id"]], kinds[q["id"]] = q["label"], "query"
    for i, r in enumerate(refs, 1):
        rid = ("O" if r.get("outgroup") else "R") + str(i)
        r["id"] = rid
        seqs[rid] = r["seq"]
        labels[rid], kinds[rid] = ref_label(r), "outgroup" if r.get("outgroup") else "reference"
        if r.get("source") == "requested":
            requested.add(rid)
        if r.get("type_material"):
            types.add(rid)
    (tdir / "tree_input.fasta").write_text("".join(f">{k} {labels[k]}\n{v}\n" for k, v in seqs.items()))
    qc_rows, rnd, keep = [], 0, list(seqs)
    while True:
        aln = run_mafft(OrderedDict((k, seqs[k]) for k in keep), tdir, f"round{rnd}", threads)
        qids = [k for k in aln if kinds[k] == "query"]
        firsts = [next((i for i, c in enumerate(aln[k]) if c != "-"), 0) for k in qids]
        lasts = [max((i for i, c in enumerate(aln[k]) if c != "-"), default=0) for k in qids]
        a0, a1 = min(firsts), max(lasts) + 1
        aln = OrderedDict((k, v[a0:a1]) for k, v in aln.items())
        drop = []
        for k, row in aln.items():
            if kinds[k] == "query":
                continue
            best = max((_pairwise(aln[q], row) for q in qids), key=lambda t: (t[2] / t[1] if t[1] else 0, t[1]))
            qs, cm, same = best
            ident = 100.0 * same / cm if cm else 0.0
            cov = 100.0 * cm / qs if qs else 0.0
            amb = sum(1 for c in row if c not in "ACGT-") / max(1, sum(1 for c in row if c != "-"))
            og = kinds[k] == "outgroup"
            mi, mc = (P["OUTGROUP_MIN_IDENTITY"], P["OUTGROUP_MIN_COVERAGE"]) if og else \
                (P["REF_MIN_IDENTITY"], P["REQ_MIN_COVERAGE"] if k in requested else P["REF_MIN_COVERAGE"])
            why = ("LOW_IDENTITY" if ident < mi else "LOW_COVERAGE" if cov < mc
                   else "AMBIGUOUS_BASES" if amb > 0.05 else "PASS")
            qc_rows.append({"alignment_round": rnd, "id": k, "label": labels[k], "outgroup": og,
                            "source": "outgroup" if og else "requested" if k in requested else "BLAST",
                            "min_identity_pct": mi, "min_coverage_pct": mc,
                            "query_sites": qs, "comparable_sites": cm, "identical_sites": same,
                            "identity_pct": round(ident, 2), "coverage_pct": round(cov, 2),
                            "ambiguous_fraction": round(amb, 4), "qc_status": "PASS" if why == "PASS" else "REJECT",
                            "qc_reason": why})
            if why != "PASS":
                drop.append(k)
        if not drop or rnd >= 2:
            break
        keep = [k for k in keep if k not in drop]
        rnd += 1
    final = OrderedDict((k, v) for k, v in aln.items() if k in keep)
    last = {}
    for q in qc_rows:                        # each reference's last verdict
        last[q["id"]] = q
    rejected = [{"id": q["id"], "label": q["label"], "source": q["source"], "reason": q["qc_reason"],
                 "qc_reason": q["qc_reason"],
                 "identity_pct": q["identity_pct"], "coverage_pct": q["coverage_pct"],
                 "min_identity_pct": q["min_identity_pct"], "min_coverage_pct": q["min_coverage_pct"]}
                for q in last.values() if q["id"] not in final]
    afile = tdir / "tree_alignment_query_anchored.fasta"
    afile.write_text("".join(f">{k}\n{v}\n" for k, v in final.items()))
    with open(tdir / "post_alignment_qc.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0]) if qc_rows else ["id"])
        w.writeheader()
        w.writerows(qc_rows)
    res = {"locus": locus, "rejected": rejected, "n_queries": sum(1 for k in final if kinds[k] == "query"),
           "n_references": sum(1 for k in final if kinds[k] == "reference"),
           "n_outgroup": sum(1 for k in final if kinds[k] == "outgroup"),
           "alignment_length": len(next(iter(final.values()))) if final else 0,
           "labels": {k: labels[k] for k in final}, "kinds": {k: kinds[k] for k in final},
           "types": sorted(t for t in types if t in final)}
    if len(final) < 4:
        res["status"] = f"too few sequences for a tree ({len(final)}; at least 4 needed)"
        return res
    iq = W.find_tool("iqtree3") or W.find_tool("iqtree2") or W.find_tool("iqtree")
    if not iq:
        res["status"] = "IQ-TREE not installed (setup_wgs.sh: ngamp-phylo)"
        return res
    pre = tdir / "iqtree_ml"
    args = ["-s", afile, "-m", "MFP", "-B", P["UFBOOT"], "-alrt", P["ALRT"],
            "-T", max(1, min(8, int(threads))), "--prefix", pre, "-redo", "--quiet"]
    ogs = [k for k in final if kinds[k] == "outgroup"]
    if ogs:
        args += ["-o", ",".join(ogs)]
    (tdir / "iqtree_command.txt").write_text(f"{iq.name} " + " ".join(str(a) for a in args) + "\n")
    if W.run(iq, args, tdir / "iqtree_stdout_stderr.txt", timeout=6 * 3600, quiet_ok=True) != 0 \
            or not Path(str(pre) + ".treefile").exists():
        res["status"] = "IQ-TREE failed — see iqtree_stdout_stderr.txt"
        return res
    nwk = Path(str(pre) + ".treefile").read_text().strip()
    model = ""
    rep = Path(str(pre) + ".iqtree")
    if rep.exists():
        m = re.search(r"Best-fit model according to BIC:\s*(\S+)", rep.read_text())
        model = m.group(1) if m else ""
    root = WT.parse_newick(nwk)
    rooted = "outgroup" if ogs else "midpoint (display only — the analysis is unrooted)"
    if not ogs:
        root = WT.midpoint_root(root)
    disp = WT.to_newick(root)
    (tdir / "tree_ids.nwk").write_text(disp + "\n")
    named = disp
    for k in sorted(labels, key=len, reverse=True):
        named = re.sub(rf"(?<=[(,]){re.escape(k)}(?=:)",
                       "'" + labels[k].replace("'", "") + (" (T)" if k in types else "") + "'", named)
    (tdir / ("tree_rooted_ufboot.nwk" if ogs else "tree_midpoint_ufboot.nwk")).write_text(named + "\n")
    # IQ-TREE's own (unrooted) tree with the UFBoot / SH-aLRT support and the real names — as the lab delivers it
    sup = nwk
    for k in sorted(labels, key=len, reverse=True):
        sup = re.sub(rf"(?<=[(,]){re.escape(k)}(?=:)", "'" + labels[k].replace("'", "") + "'", sup)
    (tdir / "tree_ufboot_support.nwk").write_text(sup + "\n")
    write_csv(tdir / "branch_length_audit.csv", branch_audit(root, labels))
    qs = [labels[k] for k in final if kinds[k] == "query"]
    ttl = (f"{qs[0]} — {'Rooted' if ogs else 'Unrooted'} maximum likelihood tree ({model or 'IQ-TREE'})"
           if len(qs) == 1 else f"{locus} — maximum likelihood ({model or 'IQ-TREE'})")
    svg = svg_tree(disp, labels, kinds, title=ttl, types=types)
    (tdir / "tree.svg").write_text(svg)
    svg_to_png(svg, tdir / "tree.png")
    res.update({"status": "ok", "model": model, "rooting": rooted, "newick": disp,
                "files": {"svg": str(tdir / "tree.svg"), "png": str(tdir / "tree.png")}})
    return res


def branch_audit(root, labels: dict) -> list[dict]:
    """Every branch: node (sample / reference name, INTERNAL), terminal, length (substitutions /
    site) and a flag — LONG when > 5 × the median terminal branch and > 0.02 (a misidentified or
    poor reference, a contaminated or chimeric read), ZERO when < 1e-5 (identical sequences)."""
    rows = []

    def walk(n):
        for c in n.children:
            rows.append({"node": labels.get(c.name, c.name) if not c.children else "INTERNAL",
                         "terminal": not c.children, "branch_length_subs_per_site": round(c.length, 10)})
            walk(c)
    walk(root)
    term = sorted(r["branch_length_subs_per_site"] for r in rows if r["terminal"])
    med = term[len(term) // 2] if term else 0.0
    for r in rows:
        bl = r["branch_length_subs_per_site"]
        r["flag"] = ("LONG — check before release" if bl > 0.02 and bl > 5 * max(med, 1e-6)
                     else "ZERO (identical)" if bl < 1e-5 else "OK")
    return rows


def svg_tree(newick: str, labels: dict, kinds: dict, w: int = 760, title: str = "",
             types=()) -> str:
    """Rectangular phylogram: samples in orange, references in italics with strain and accession,
    UFBoot support as purple circles (size ∝ support, value written when ≥ 50)."""
    import wgs_taxonomy as WT
    root = WT.parse_newick(newick)
    # a distant outgroup squashes the ingroup: draw its branch shortened, with a break mark
    cut = {}

    def depth(n, d=0.0):
        return max([depth(c, d + c.length) for c in n.children]) if n.children else d
    for c in root.children:
        if not c.children and kinds.get(c.name) == "outgroup":
            rest = max([depth(x, x.length) for x in root.children if x is not c] or [0.0])
            if rest > 0 and c.length > 3 * rest:
                cut[c.name] = c.length
                c.length = 1.4 * rest
    lay = WT.tree_layout(root)
    rows, mx = lay["rows"], lay["max_x"] or 1.0
    rh, top, left, lab_w = 15, 20, 10, 330
    tw = w - lab_w - left - 10
    h = top + rows * rh + 30
    X = lambda x: left + tw * x / mx
    Y = lambda y: top + y * rh + rh / 2
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans, Arial" font-size="9">', f'<rect width="{w}" height="{h}" fill="#fff"/>']
    if title:
        o.append(f'<text x="{left}" y="11" fill="#555" font-size="8.5">{_esc(title)}</text>')
    for e in lay["edges"]:
        if "y0" in e:
            o.append(f'<line x1="{X(e["x0"]):.1f}" y1="{Y(e["y0"]):.1f}" x2="{X(e["x0"]):.1f}" '
                     f'y2="{Y(e["y1"]):.1f}" stroke="#333" stroke-width=".8"/>')
        else:
            o.append(f'<line x1="{X(e["x0"]):.1f}" y1="{Y(e["y"]):.1f}" x2="{X(e["x1"]):.1f}" '
                     f'y2="{Y(e["y"]):.1f}" stroke="#333" stroke-width=".8"/>')
    for e in lay["edges"]:
        sup = e.get("support")
        if "y0" in e and sup is not None and e["x0"] > 0:
            r = 1.5 + 3.0 * max(0.0, min(100.0, sup) - 50) / 50 if sup >= 50 else 1.2
            o.append(f'<circle cx="{X(e["x0"]):.1f}" cy="{Y(e["yn"]):.1f}" r="{r:.1f}" fill="#7b1fa2" '
                     f'fill-opacity="{0.85 if sup >= 70 else 0.35}"/>')
            if sup >= 70:
                o.append(f'<text x="{X(e["x0"]) - 3:.1f}" y="{Y(e["yn"]) - 4:.1f}" text-anchor="end" '
                         f'fill="#7b1fa2" font-size="7">{sup:.0f}</text>')
    for lf in lay["leaves"]:
        x, y = X(lf["x"]) + 4, Y(lf["y"]) + 3
        k = lf["name"]
        lab, kind = labels.get(k, k), kinds.get(k, "reference")
        if kind == "query":
            o.append(f'<circle cx="{X(lf["x"]):.1f}" cy="{Y(lf["y"]):.1f}" r="3" fill="#ef6c00"/>'
                     f'<text x="{x + 2:.1f}" y="{y:.1f}" fill="#ef6c00" font-weight="bold">{_esc(lab)}</text>')
            continue
        wds = lab.split()
        acc = wds.pop() if wds else ""
        n = 2 if len(wds) >= 2 and wds[1] != "sp." else min(2, len(wds))
        if len(wds) >= 4 and wds[2] in ("subsp.", "var.", "pv."):
            n = 4
        sp, rest = " ".join(wds[:n]), " ".join(wds[n:])
        is_t = k in types
        col = "#1565c0" if kind == "outgroup" else "#222"
        if k in cut:
            xm = (X(0) + X(lf["x"])) / 2
            o.append(f'<rect x="{xm - 3:.1f}" y="{Y(lf["y"]) - 4:.1f}" width="6" height="8" fill="#fff"/>'
                     f'<line x1="{xm - 4:.1f}" y1="{Y(lf["y"]) + 4:.1f}" x2="{xm - 1:.1f}" y2="{Y(lf["y"]) - 4:.1f}" stroke="#333"/>'
                     f'<line x1="{xm + 1:.1f}" y1="{Y(lf["y"]) + 4:.1f}" x2="{xm + 4:.1f}" y2="{Y(lf["y"]) - 4:.1f}" stroke="#333"/>')
            acc = acc + f" (branch {cut[k]:.2f}, cut)"
        o.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{col}"><tspan font-style="italic">{_esc(sp)}</tspan>'
                 + (f" {_esc(rest)}" if rest else "")
                 + ('<tspan baseline-shift="super" font-size="6">T</tspan>' if is_t else "")
                 + f' <tspan fill="#888" font-size="7.5">{_esc(acc)}</tspan>'
                 + (' <tspan fill="#1565c0" font-size="7">outgroup</tspan>' if kind == "outgroup" else "")
                 + "</text>")
    nice = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
    sb = next((v for v in nice if tw * v / mx >= 40), nice[-1])
    yb = h - 12
    o.append(f'<line x1="{left}" y1="{yb}" x2="{left + tw * sb / mx:.1f}" y2="{yb}" stroke="#333"/>'
             f'<text x="{left + tw * sb / mx + 4:.1f}" y="{yb + 3}" fill="#666" font-size="8">{sb:g} '
             f'substitutions / site</text>')
    o.append("</svg>")
    return "".join(o)


# ══════════════════════════════════════════════════════════════════════════════
#  Outputs
# ══════════════════════════════════════════════════════════════════════════════
def write_csv(path: Path, rows: list[dict], cols: list[str] | None = None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols or ["-"], extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def alignment_descriptions(hits: list[dict]) -> list[dict]:
    """The columns of NCBI's 'Alignment-Descriptions.csv' download."""
    return [{"Description": h["title"], "Scientific Name": h["species"], "Max Score": round(h["bitscore"]),
             "Total Score": round(h.get("total_score") or h["bitscore"]),
             "Query Cover": f"{h['query_coverage']:.0f}%",
             "E value": "0.0" if not h["evalue"] else f"{h['evalue']:.0e}",
             "Per. ident": f"{h['pident']:.2f}", "Acc. Len": h["subject_length"],
             "Accession": h["accession"]} for h in hits]


def write_xlsx(path: Path, sheets: "OrderedDict[str, list[dict]]") -> bool:
    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        tab = OrderedDict()
        for name, rows in sheets.items():
            cols = list(dict.fromkeys(k for r in rows for k in r)) or ["(none)"]
            tab[name] = [cols] + [[r.get(c) if isinstance(r.get(c), (int, float, str)) or r.get(c) is None
                                   else str(r.get(c)) for c in cols] for r in rows]
        write_xlsx_plain(path, tab)
        return True
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, rows in sheets.items():
        ws = wb.create_sheet(name[:31])
        cols = list(dict.fromkeys(k for r in rows for k in r)) or ["(none)"]
        ws.append(cols)
        for c in ws[1]:
            c.font = Font(bold=True, color="FFFFFF")
            c.fill = PatternFill("solid", fgColor="3C9FAE")
        for r in rows:
            ws.append([("" if r.get(c) is None else (r.get(c) if isinstance(r.get(c), (int, float, str))
                                                     else str(r.get(c)))) for c in cols])
        for i, c in enumerate(cols, 1):
            ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = min(60, max(10, len(str(c)) + 2))
        ws.freeze_panes = "A2"
    wb.save(path)
    return True


def parse_accessions(text: str) -> dict:
    """'CP114281.1, GU475462.1' → {'*': [...]}; 'rbcL: AB1, AB2; matK: …' → per locus."""
    out = defaultdict(list)
    for part in re.split(r"[;\n]+", text or ""):
        m = re.match(r"\s*([^:]+):\s*(.*)$", part)
        key, body = (m.group(1).strip(), m.group(2)) if m and not ACC_RE.fullmatch(m.group(1).strip()) else ("*", part)
        for a in ACC_RE.findall(body):
            if a not in out[key]:
                out[key].append(a)
    return dict(out)


def accession_notes(given: list) -> list[str]:
    """What happened to the accession numbers given: how many, how many distinct, which were repeated
    (each is used once)."""
    if not given:
        return []
    c = Counter(given)
    out = [f"reference accessions: {len(given)} given, {len(c)} distinct" + (" (each used once)" if len(c) < len(given) else "")]
    rep = [f"{k} ×{n}" for k, n in c.items() if n > 1]
    if rep:
        out.append("repeated: " + ", ".join(rep))
    return out


def _acc_for(locus: str, accs: dict) -> list[str]:
    got = list(accs.get("*", []))
    for k, v in accs.items():
        if k != "*" and (locus_of(k) == locus or k.lower() == locus.lower() or k.lower() in locus.lower()):
            got += v
    return list(dict.fromkeys(got))


# ══════════════════════════════════════════════════════════════════════════════
#  Main
# ══════════════════════════════════════════════════════════════════════════════
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Sanger identification and phylogeny")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work_dir", default="")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--samples", default="", help="JSON (or a file) — the sample table edited in the app")
    p.add_argument("--form", default="auto", help="request form .xlsx; auto = the one in the upload")
    p.add_argument("--target", default="", help="locus when neither the names nor the form say (e.g. 16S rRNA)")
    p.add_argument("--blast", default="web:core_nt",
                   help="web:<NCBI database> | local:<BLAST db or FASTA> | none")
    p.add_argument("--keep_uncultured", action="store_true", help="identification may use uncultured / environmental hits")
    p.add_argument("--accessions", default="", help="reference accessions for the trees ('rbcL: A, B; matK: C' or 'A, B')")
    p.add_argument("--outgroup", default="", help="outgroup accession(s), same syntax")
    p.add_argument("--no_blast_refs", action="store_true", help="trees from the given accessions only")
    p.add_argument("--skip_tree", action="store_true")
    p.add_argument("--tree_scope", default="sample", choices=["auto", "locus", "sample"],
                   help="auto = per locus, split by the samples' top-hit genus; locus = one tree per locus; "
                        "sample = one tree per sample")
    for k in ("MIN_TRIMMED_LENGTH", "MIN_MEAN_Q", "MIN_Q20_PERCENT", "MIN_OVERLAP", "MIN_OVERLAP_IDENTITY",
              "TREE_REFERENCE_COUNT", "TREE_MAX_PER_SPECIES", "TREE_MIN_IDENTITY", "REQ_MIN_COVERAGE", "UFBOOT"):
        p.add_argument("--" + k.lower(), type=type(DEFAULTS[k]), default=None)
    p.add_argument("--species_identity", type=float, default=None)
    p.add_argument("--genus_identity", type=float, default=None)
    p.add_argument("--app_version", default="")
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    inp, out = Path(a.input), Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(a.work_dir) if a.work_dir else out / "_work"
    work.mkdir(parents=True, exist_ok=True)
    P = dict(DEFAULTS)
    for k in DEFAULTS:
        v = getattr(a, k.lower(), None)
        if v is not None:
            P[k] = v
    if a.species_identity:
        P["SPECIES_IDENTITY"], P["_user_species_t"] = a.species_identity, True
    if a.genus_identity:
        P["GENUS_IDENTITY"], P["_user_genus_t"] = a.genus_identity, True
    import ont_wgs_pipeline as W
    import wgs_taxonomy as WT
    WT.bind(find_tool=W.find_tool, run=W.run, log=W.log, warn=W.warn, fetch_genome=W.fetch_ncbi_genome,
            read_fasta=W.read_fasta, write_fasta=W.write_fasta)
    log("=" * 70)
    log(f"  NextGen-Amplicon Sanger identification / phylogeny v{__version__}")
    log("=" * 70)
    progress(1, "Reading the chromatograms")

    # ── inputs: .ab1 (also inside .zip), the request form ───────────────────
    ab1 = sorted(p for p in inp.rglob("*") if p.is_file() and p.suffix.lower() in (".ab1", ".abi"))
    for z in inp.rglob("*.zip"):
        try:
            with zipfile.ZipFile(z) as zf:
                for n in zf.namelist():
                    if n.lower().endswith((".ab1", ".abi")) and not n.startswith("__MACOSX"):
                        dest = work / "unzipped" / Path(n).name
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        if not dest.exists():
                            dest.write_bytes(zf.read(n))
                        ab1.append(dest)
        except zipfile.BadZipFile:
            warn(f"{z.name}: not a readable zip")
    byname = OrderedDict()
    for p in ab1:
        byname.setdefault(p.name, p)
    if not byname:
        log("ERROR: no .ab1 chromatogram in the upload")
        return 2
    form = {}
    fpath = None
    if a.form and a.form != "auto":
        fpath = Path(a.form)
    else:
        xl = sorted(p for p in inp.rglob("*.xlsx") if not p.name.startswith("~$"))
        fpath = xl[0] if xl else None
    if fpath and fpath.exists():
        form = read_request_form(fpath)
        if form.get("samples") or form.get("accessions"):
            log(f"  request form {fpath.name} (sheet {form.get('sheet')}): {len(form.get('samples', []))} row(s), "
                f"{len(form.get('accessions', []))} reference accession(s)")
    overrides = None
    if a.samples:
        try:
            overrides = json.loads(a.samples) if a.samples.strip().startswith("[") else json.loads(Path(a.samples).read_text())
        except Exception as e:
            warn(f"sample table unreadable ({e}) — grouping from the file names")
    groups = group_reads(list(byname), form, overrides)
    for g in groups:
        if not g["locus"]:
            g["locus"] = a.target or locus_of(" ".join(g.get("primers") or [])) or "target region"
    accs = parse_accessions(a.accessions)
    if form.get("accessions"):
        accs.setdefault("*", [])
        accs["*"] = list(dict.fromkeys(accs["*"] + form["accessions"]))
    for line in accession_notes(ACC_RE.findall(a.accessions or "") or form.get("accessions_given") or []):
        log("  " + line)
    ogs = parse_accessions(a.outgroup)
    if form.get("outgroup"):
        ogs.setdefault("*", []).extend(form["outgroup"])
    used_files = {f for g in groups for f in (g["F"], g["R"]) if f} | {f for g in groups for f in g["extra"]}
    unused = [f for f in byname if f not in used_files]
    log(f"  {len(byname)} chromatogram(s) → {len(groups)} sample × locus")
    for g in groups:
        log(f"    {g['sample']:<22} {g['locus']:<18} F={g['F'] or '-'}  R={g['R'] or '-'}"
            + (f"  (+{len(g['extra'])} more)" if g["extra"] else ""))
    if unused:
        warn(f"{len(unused)} chromatogram(s) not assigned to a sample: {', '.join(unused[:6])}")

    # ── 1-2. QC and merge ───────────────────────────────────────────────────
    results, read_rows = [], []
    n = len(groups)
    for i, g in enumerate(groups):
        progress(3 + 35 * i / max(1, n), f"[{g['sample']}] QC and merge")
        sid = slug(f"{g['sample']}_{g['locus']}")
        sdir = out / "samples" / sid
        sdir.mkdir(parents=True, exist_ok=True)
        res = {"id": sid, "key": g["key"], "sample": g["sample"], "locus": g["locus"], "F_file": g["F"] or "",
               "R_file": g["R"] or "", "extra_files": g["extra"], "primers": g.get("primers", []), "warnings": []}
        qcs, raws = {}, {}
        for d in ("F", "R"):
            f = g[d]
            if not f:
                continue
            try:
                r = read_abif(byname[f])
            except Exception as e:
                res["warnings"].append(f"{f}: {e}")
                qcs[d] = {"file": f, "status": "FAIL", "reason": f"UNREADABLE ({e})", "trimmed_length": 0}
                continue
            q = read_qc(r, P)
            raws[d], qcs[d] = r, q
            read_rows.append({"file": f, "status": q["status"], "reason": q["reason"],
                              "raw_length": q["raw_length"], "trimmed_length": q["trimmed_length"],
                              "trim_start": q["trim_start"] + 1, "trim_end": q["trim_end"],
                              "mean_q": q["mean_q"], "q20_percent": q["q20_percent"], "n_percent": q["n_percent"],
                              "secondary_peak_percent": q["secondary_peak_percent"], "sample": g["sample"],
                              "target": g["locus"], "orientation": d, "machine": q["machine"],
                              "run_date": q["run_date"]})
            sv = svg_chromatogram(r, q, title=f"{f} ({'forward' if d == 'F' else 'reverse'})")
            (sdir / f"chromatogram_{d}.svg").write_text(sv)
            svg_to_png(sv, sdir / f"chromatogram_{d}.png")
            if q["trimmed_length"]:
                mid = q["trim_start"] + max(0, (q["trimmed_length"] - 70) // 3)
                dv = svg_chromatogram_detail(r, mid, 70, title=f"{f}: bases {mid + 1}–{mid + 70}")
                (sdir / f"chromatogram_{d}_detail.svg").write_text(dv)
        usable = {d: q for d, q in qcs.items() if q.get("status") in ("PASS", "WARNING")}
        res["F_qc"] = {k: v for k, v in qcs.get("F", {}).items() if k not in ("seq", "qual", "secondary_positions")}
        res["R_qc"] = {k: v for k, v in qcs.get("R", {}).items() if k not in ("seq", "qual", "secondary_positions")}
        cons, cq = "", []
        if len(usable) == 2:
            m = merge_pair(usable["F"], usable["R"], P)
            res["merge"] = {k: v for k, v in m.items() if k not in ("consensus", "consensus_qual")}
            if m["overlap_ok"]:
                cons, cq = m["consensus"], m["consensus_qual"]
                res["assembly_status"] = "PAIRED_CONSENSUS"
            else:
                d = max(usable, key=lambda k: (usable[k]["trimmed_length"] * usable[k]["mean_q"]))
                q = usable[d]
                cons, cq = (q["seq"], q["qual"]) if d == "F" else (revcomp(q["seq"]), q["qual"][::-1])
                res["assembly_status"] = f"SINGLE_READ_{d} (NO_RELIABLE_OVERLAP)"
                res["warnings"].append(f"forward and reverse reads do not overlap reliably (overlap {m['overlap_length']} bp, "
                                       f"{m['overlap_identity']} % identity) — the {d} read is used alone")
        elif len(usable) == 1:
            d = next(iter(usable))
            q = usable[d]
            cons, cq = (q["seq"], q["qual"]) if d == "F" else (revcomp(q["seq"]), q["qual"][::-1])
            res["assembly_status"] = f"SINGLE_READ_{d}"
            other = "R" if d == "F" else "F"
            res["warnings"].append(f"only the {'forward' if d == 'F' else 'reverse'} read is usable"
                                   + (f" ({qcs[other]['reason']})" if other in qcs else " (no second read)"))
        else:
            res["assembly_status"] = "FAILED"
            res["warnings"].append("no usable read — " + "; ".join(f"{d}: {q.get('reason')}" for d, q in qcs.items()))
        if len(cons) > P["MAX_CONSENSUS_LENGTH"]:
            res["warnings"].append(f"consensus {len(cons)} bp is longer than {P['MAX_CONSENSUS_LENGTH']} bp — check the pairing")
        res["consensus"] = cons
        res["consensus_length"] = len(cons)
        res["consensus_n_percent"] = round(100.0 * sum(1 for c in cons if c not in "ACGT") / len(cons), 2) if cons else 0
        ent, mx = complexity(cons) if cons else (0, 0)
        res["min_40bp_entropy"], res["max_base_percent"] = ent, mx
        if cons and ent < 1.0:
            res["warnings"].append(f"low-complexity stretch in the consensus (entropy {ent}) — review the BLAST hits")
        st = [q.get("status") for q in qcs.values()]
        res["qc_status"] = ("FAIL" if res["assembly_status"] == "FAILED" else
                            "PASS" if res["assembly_status"] == "PAIRED_CONSENSUS" and all(s == "PASS" for s in st)
                            and res["consensus_n_percent"] <= 1 else "WARNING")
        if cons:
            (sdir / f"{sid}_consensus.fasta").write_text(f">{sid}\n" + "\n".join(cons[i:i + 70] for i in range(0, len(cons), 70)) + "\n")
        for w_ in res["warnings"]:
            warn(f"[{g['sample']} {g['locus']}] {w_}")
        results.append(res)
    ok = [r for r in results if r["consensus"]]
    (out / "consensus_sequences.fasta").write_text("".join(f">{r['id']}\n{r['consensus']}\n" for r in ok))

    # ── 3. BLAST ────────────────────────────────────────────────────────────
    blast_db = (a.blast or "none").strip()
    blast_info = {"mode": blast_db}
    if ok and blast_db != "none":
        progress(40, "BLAST identification")
        fasta = "".join(f">{r['id']}\n{r['consensus']}\n" for r in ok)
        try:
            if blast_db.startswith("local:"):
                xml = local_blast(fasta, blast_db[6:], P, work, a.threads)
                blast_info["label"] = f"local BLAST database {Path(blast_db[6:]).name}"
            else:
                db = blast_db.split(":", 1)[1] if ":" in blast_db else blast_db
                xml = web_blast(fasta, db, P, work, megablast=True)
                blast_info["label"] = f"NCBI web BLAST (megablast) — {WEB_DBS.get(db, db)}"
                blast_info["database"] = db
            (out / "blast_results.xml").write_text(xml)
            parsed = parse_blast_xml(xml)
        except Exception as e:
            warn(f"BLAST failed: {e}")
            blast_info["error"] = str(e)
            parsed = {}
        renamed = current_names([h for v in parsed.values() for h in v.get("hits", [])], work)
        if renamed:
            blast_info["renamed"] = renamed
            log("  current NCBI Taxonomy names: " + "; ".join(f"{a} → {b}" for a, b in list(renamed.items())[:8]))
        for r in ok:
            hits = (parsed.get(r["id"]) or {}).get("hits", [])
            r["hits"] = hits
            r["identification"] = identify(hits, P, r["locus"], exclude_uncultured=not a.keep_uncultured) \
                if hits else {"call": "no hit" if parsed else (
                    "BLAST unavailable — " + blast_info["error"][:120] + " (Run again later: the same NCBI search "
                    "is collected if it finished within a day)" if blast_info.get("error") else "BLAST not run"),
                    "level": "none"}
            sdir = out / "samples" / r["id"]
            write_csv(sdir / "Alignment-Descriptions.csv", alignment_descriptions(hits))
            write_csv(sdir / "blast_hits.csv", [{k: v for k, v in h.items()} for h in hits])
            idn = r["identification"]
            log(f"  [{r['sample']} {r['locus']}] {idn.get('level')}: {idn.get('call')}"
                + (f" — {idn['top']['pident']:.2f} % to {idn['top']['accession']}" if idn.get("top") else ""))
    # ── 4. trees per locus ──────────────────────────────────────────────────
    trees = {}
    if ok and not a.skip_tree:
        sets = tree_sets(ok, a.tree_scope)
        for li, (name, locus, items) in enumerate(sets):
            progress(56 + 38 * li / len(sets), f"Tree: {name} ({len(items)} sample(s))")
            tdir = out / "Tree" / slug(name)
            try:
                refs = [] if a.no_blast_refs else pick_refs(items, P)
                want = _acc_for(locus, accs)
                have = {h["accession"].split(".")[0] for h in refs}
                refs += [{"accession": x, "source": "requested", "species": "", "strain": "",
                          "type_material": False} for x in want if x.split(".")[0] not in have]
                for x in _acc_for(locus, ogs):
                    same = [h for h in refs if h["accession"].split(".")[0] == x.split(".")[0]]
                    if same:
                        same[0]["outgroup"], same[0]["source"] = True, "outgroup"
                    else:
                        refs.append({"accession": x, "source": "outgroup", "species": "", "strain": "",
                                     "type_material": False, "outgroup": True})
                q0 = max(items, key=lambda r: r["consensus_length"])["consensus"]
                fetched, missing = [], []
                for h in refs:
                    fr = fetch_ref(h, q0, work / "refs")
                    (fetched if fr.get("seq") else missing).append(fr)
                for m_ in missing:
                    warn(f"[{locus}] reference {m_['accession']} left out: {m_.get('why', 'not retrieved from NCBI')}")
                queries = [{"id": f"Q{i + 1}", "label": r["sample"], "seq": r["consensus"]} for i, r in enumerate(items)]
                tr = build_tree(name, queries, fetched, tdir, a.threads, P)
                tr["locus"] = locus
                tr["references"] = [{k: v for k, v in h.items() if k not in ("seq", "_qlen")} for h in fetched]
                tr["missing"] = [{"accession": m_["accession"], "why": m_.get("why", "not retrieved")} for m_ in missing]
                tr["samples"] = [r["id"] for r in items]
                trees[name] = tr
                for r in items:
                    r["tree"] = name
                (tdir / "README_tree_method.txt").write_text(tree_readme(name, tr, items, P))
                log(f"  tree {name}: {tr.get('status')} — {tr.get('n_queries')} sample(s), "
                    f"{tr.get('n_references')} reference(s), model {tr.get('model', '-')}")
                for rj in tr.get("rejected") or []:
                    warn(f"[{name}] reference {rj['label']} left out after alignment: {rj['reason']} — "
                         f"identity {rj['identity_pct']} % (min {rj['min_identity_pct']}), coverage of the sample "
                         f"region {rj['coverage_pct']} % (min {rj['min_coverage_pct']}; {rj['source']} reference)")
            except Exception as e:
                import traceback
                traceback.print_exc()
                warn(f"[{name}] tree failed: {e}")
                trees[name] = {"status": f"failed: {e}", "locus": locus, "samples": [r["id"] for r in items]}
                for r in items:
                    r["tree"] = name
        for r in ok:
            t = trees.get(r.get("tree", "")) or {}
            r["tree_status"] = t.get("status", "not run")
    # ── 5. tables, JSON ─────────────────────────────────────────────────────
    progress(95, "Writing tables")
    summ_rows = []
    for r in results:
        m, idn = r.get("merge") or {}, r.get("identification") or {}
        top = idn.get("top") or {}
        ol = m.get("overlap_length") or 0
        tr_ = trees.get(r.get("tree", "")) or {}
        # the lab's column order (Example_result/U2BI-180 Sample_Summary), then the identification
        summ_rows.append({"sample": r["sample"], "target": r["locus"], "F_file": r["F_file"], "R_file": r["R_file"],
                          "F_status": (r["F_qc"] or {}).get("status", "-"), "R_status": (r["R_qc"] or {}).get("status", "-"),
                          "overlap_length": m.get("overlap_length"), "overlap_identity": m.get("overlap_identity"),
                          "overlap_mismatches": m.get("overlap_mismatches"), "overlap_gaps": m.get("overlap_gaps"),
                          "overlap_gap_percent": round(100.0 * (m.get("overlap_gaps") or 0) / ol, 2) if ol else "",
                          "consensus_conflicts": m.get("consensus_conflicts"), "consensus_length": r["consensus_length"],
                          "min_40bp_entropy": r["min_40bp_entropy"], "max_base_percent": r.get("max_base_percent", ""),
                          "low_complexity_flag": bool(r["consensus_length"]) and (r["min_40bp_entropy"] or 0) < 1.0,
                          "reverse_orientation_used": m.get("reverse_orientation_used", ""),
                          "assembly_status": r["assembly_status"], "qc_status": r["qc_status"],
                          "blast_status": ("NOT_RUN" if blast_db == "none" else "ERROR" if blast_info.get("error")
                                           else "OK" if r.get("hits") else "NO_HIT" if r.get("consensus") else "-"),
                          "tree_status": r.get("tree_status", ""),
                          "database_source": ("" if blast_db == "none" else "local BLAST" if blast_db.startswith("local:")
                                              else "NCBI web BLAST"),
                          "database_name": blast_info.get("database") or (Path(blast_db[6:]).name if blast_db.startswith("local:") else ""),
                          "tree_reference_count": tr_.get("n_references", ""),
                          "reason": " | ".join(r["warnings"]) or "PASS",
                          "consensus_n_percent": r["consensus_n_percent"],
                          "identification_level": idn.get("level", ""), "identification": idn.get("call", ""),
                          "top_hit_accession": top.get("accession", ""), "top_hit_species": top.get("species", ""),
                          "top_hit_identity": top.get("pident", ""), "top_hit_coverage": top.get("query_coverage", "")})
    hit_rows = [dict(sample=r["sample"], target=r["locus"], rank=i + 1,
                     **{k: h[k] for k in ("accession", "species", "strain", "pident", "query_coverage", "alignment_length",
                                          "evalue", "bitscore", "type_material", "title")},
                     name_in_genbank_title=h.get("species_submitted", ""))
                for r in ok for i, h in enumerate(r.get("hits") or [])]
    ref_rows = [dict(tree=locus, **{k: h.get(k, "") for k in ("accession", "species", "strain", "source", "pident",
                                                               "query_coverage", "type_material", "title")},
                     in_tree=("yes" if h.get("id") in (t.get("labels") or {}) else "no — " + next(
                         (x["qc_reason"] for x in t.get("rejected", []) if x["id"] == h.get("id")), "not used")))
                for locus, t in trees.items() for h in t.get("references", [])]
    write_csv(out / "sample_summary.csv", summ_rows)
    write_csv(out / "read_qc.csv", read_rows)
    write_csv(out / "blast_hits.csv", hit_rows)
    write_csv(out / "tree_references.csv", ref_rows)
    params = [{"Parameter": k, "Value": v} for k, v in P.items() if not k.startswith("_")] + \
        [{"Parameter": "BLAST", "Value": blast_info.get("label", blast_db)},
         {"Parameter": "EXCLUDE_UNCULTURED", "Value": not a.keep_uncultured}]
    write_xlsx(out / "Sanger_QC_Merge_Results.xlsx", OrderedDict(
        [("Sample_Summary", summ_rows), ("Read_QC", read_rows), ("BLAST_Hits", hit_rows),
         ("Tree_References", ref_rows),
         ("Filename_Errors", [{"file": f, "sample": "", "target": "",
                               "problem": "not assigned to a sample (name not in the request form)"} for f in unused]
          + [{"file": "", "sample": r["sample"], "target": r["locus"], "problem": f"no {d} read found for this sample"}
             for r in results for d, k in (("forward", "F_file"), ("reverse", "R_file")) if not r.get(k)]),
         ("Parameters", params)]))
    tools = {}
    for t in ("mafft", "iqtree3", "iqtree2", "iqtree", "blastn"):
        v = W.tool_version(t)
        if v:
            tools[t] = v
    summary = {"pipeline": "sanger", "version": __version__, "app_version": a.app_version,
               "timestamp": datetime.now().isoformat(timespec="seconds"), "n_files": len(byname),
               "unassigned_files": unused, "form": {"file": fpath.name if fpath else "", "sheet": form.get("sheet", ""),
                                                   "accessions": form.get("accessions", [])},
               "accessions": accs, "outgroup": ogs, "blast": blast_info, "parameters": {k: v for k, v in P.items()
                                                                                        if not k.startswith("_")},
               "tools": tools, "warnings": WARNINGS, "trees": {k: {kk: vv for kk, vv in v.items() if kk != "newick"}
                                                               for k, v in trees.items()}}
    (out / "sanger_results.json").write_text(json.dumps({"summary": summary, "samples": results,
                                                         "trees": trees}, indent=1, default=str))
    progress(97, "Building the report")
    try:
        import sanger_report
        (out / "sanger_report.html").write_text(sanger_report.build_html(out), encoding="utf-8")
        log("  Saved: sanger_report.html")
    except Exception as e:
        import traceback
        traceback.print_exc()
        warn(f"report not built: {e}")
    log("")
    log(f"  {sum(1 for r in results if r['consensus'])}/{len(results)} sample(s) with a consensus; "
        f"{sum(1 for t in trees.values() if t.get('status') == 'ok')} tree(s)")
    progress(100, "Complete")
    return 0


def tree_sets(ok: list[dict], scope: str) -> list[tuple[str, str, list[dict]]]:
    """[(tree name, locus, samples)]. auto: per locus, and within a locus one tree per genus of
    the samples' top hits, so an Escherichia and a Bacillus do not squash each other's clades."""
    out = []
    for locus in dict.fromkeys(r["locus"] for r in ok):
        items = [r for r in ok if r["locus"] == locus]
        if scope == "sample":
            out += [(f"{locus} - {r['sample']}", locus, [r]) for r in items]
            continue
        if scope == "locus":
            out.append((locus, locus, items))
            continue
        by = OrderedDict()
        for r in items:
            g = (r.get("identification") or {}).get("genus") or "unidentified"
            by.setdefault(g, []).append(r)
        if len(by) == 1:
            out.append((locus, locus, items))
        else:
            out += [(f"{locus} - {g}", locus, rs) for g, rs in by.items()]
    return out


def _rejected_text(t: dict) -> str:
    rj = t.get("rejected") or []
    if not rj:
        return "Every reference retrieved passed the alignment checks.\n"
    return ("References left out after alignment:\n" + "".join(
        f"  {r['label']} ({r['source']}): {r['reason']} — identity {r['identity_pct']} % (min {r['min_identity_pct']}), "
        f"coverage {r['coverage_pct']} % (min {r['min_coverage_pct']})\n" for r in rj)
        + "".join(f"  {m['accession']}: {m['why']}\n" for m in t.get("missing") or []))


def tree_readme(locus: str, t: dict, items: list[dict], P: dict) -> str:
    og = t.get("n_outgroup", 0)
    return f"""PHYLOGENETIC TREE — {locus}

Samples: {', '.join(r['sample'] for r in items)}
References in the tree: {t.get('n_references', 0)} (+ {og} outgroup)
Alignment length after query-anchored trimming: {t.get('alignment_length', 0)} bp
Substitution model (ModelFinder, BIC): {t.get('model') or '-'}
Rooting: {t.get('rooting') or '-'}
Status: {t.get('status')}

Method
Reference sequences were the closest BLAST hits of the samples (identity >= {P['TREE_MIN_IDENTITY']} %, query
coverage >= {P['TREE_MIN_QUERY_COVERAGE']} %, uncultured / environmental records excluded, at most
{P['TREE_MAX_PER_SPECIES']} per species, type material first, up to {P['TREE_REFERENCE_COUNT']}) and any accession
numbers requested, retrieved from NCBI Nucleotide over the region the samples cover. The samples and the
references were aligned with MAFFT (--auto --adjustdirection); columns outside the region covered by the
samples were removed (query-anchored trimming). References with < {P['REF_MIN_IDENTITY']} % identity or
< {P['REF_MIN_COVERAGE']} % coverage of the sample region (requested accessions: {P['REQ_MIN_COVERAGE']:g} %; outgroup: {P['OUTGROUP_MIN_IDENTITY']} % /
{P['OUTGROUP_MIN_COVERAGE']} %) or > 5 % ambiguous bases were removed and the alignment repeated
(post_alignment_qc.csv). The maximum-likelihood tree was inferred with IQ-TREE: ModelFinder Plus (BIC),
{P['UFBOOT']} ultrafast bootstrap and {P['ALRT']} SH-aLRT replicates. {'The tree is rooted on the outgroup.' if og else
'No outgroup was given: the tree is unrooted and drawn midpoint-rooted for display only.'}

{_rejected_text(t)}
Files
tree_input.fasta                     samples and references before alignment
tree_alignment_query_anchored.fasta  alignment used for the tree
iqtree_ml.*                          IQ-TREE output (.treefile, .iqtree report, .contree, .log)
tree_unrooted_ufboot.nwk / tree_rooted_ufboot.nwk  tree with sample / reference names and UFBoot support (as drawn)
tree_ufboot_support.nwk              IQ-TREE's tree with UFBoot / SH-aLRT support and the real names
tree_*_ufboot.png                    tree figure (purple circles = UFBoot, samples in orange)
post_alignment_qc.csv                identity / coverage of every reference against the samples
branch_length_audit.csv              every branch length, long / zero branches flagged
"""


if __name__ == "__main__":
    sys.exit(main())
