#!/usr/bin/env python3
"""ONT Long-PCR target sequencing (v2.69): consensus, depth, sequence groups and variants of
long PCR products (500 bp – 15 kb) sequenced on Oxford Nanopore, one FASTQ per sample.

Per set (an order: NPxxxxx with its request form "… Sample Info" sheet) and per sample:
  1. reads: length / quality; the wet-lab target sizes come from the request form (PCR product
     size; several sizes = several targets); the read-length peak near each size is found and the
     reads of that peak are the target's reads
  2. consensus: seed read (peak length, best quality) refined by 4 rounds of pileup majority
     (minimap2), optionally polished with medaka (model from the reads' basecaller)
  3. sequence groups: vsearch clusters of the target reads; groups ≥ 10 % / 20 reads get their own
     consensus; distinct when < 99 % identical (or ≥ 2 % longer / shorter) to the main one
  4. depth: ALL raw reads remapped to the final consensus — mean / median / breadth, 100x status
     (mean depth ≥ threshold)
  5. variants (--variant_mode):
       consensus  — alleles against the sample's own consensus (as the V10 lab pipeline)
       reference  — mutations against a reference / wild type (accession or FASTA), in reference
                    coordinates, with a VCF
       both
     SNP, insertion and deletion from the same pileup; indels need both read orientations and are
     flagged in homopolymer runs (Nanopore's typical indel errors)
Delivery as the lab's V10.4 layout: Final_Report_All_Sets/<Set>/<Sample>/ … + summary workbooks,
README, DELIVERY_CONTENTS.tsv, and an HTML / PDF report (U2Bio letterhead for U2BI orders).

Usage: longpcr_pipeline.py --input DIR --output DIR [--work_dir DIR] [--threads N]
       [--depth_threshold 100] [--variant_mode consensus|reference|both] [--references ACC,…]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import html
import json
import math
import re
import shutil
import statistics
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

VERSION = "LPCR-1.1"
FASTQ_EXTS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
WARNINGS: list = []


# ── logging / progress (main.py parses "PROGRESS:<pct>|<label>") ─────────────
import longpcr_crispr as LC
import ref_text as RT
from ref_text import FASTA_EXTS


def progress(pct: float, label: str):
    print(f"PROGRESS:{int(max(0, min(100, pct)))}|{label}", flush=True)


def log(msg: str = ""):
    print(msg, flush=True)


def warn(msg: str):
    WARNINGS.append(msg)
    print(f"[WARN] {msg}", flush=True)


# ── tools: the app's conda envs (ngamp-wgs: minimap2, samtools, vsearch; medaka) ──────
_TOOLS: dict = {}


def tool(name: str):
    if name not in _TOOLS:
        try:
            import ont_wgs_pipeline as OW
            _TOOLS[name] = OW.find_tool(name)
        except Exception:
            w = shutil.which(name)
            _TOOLS[name] = type("T", (), {"name": name, "path": Path(w), "env": lambda self: None})() if w else None
    return _TOOLS[name]


def run(name: str, args: list, logf: Path, stdout_to: Path | None = None, timeout: int = 6 * 3600) -> int:
    t = tool(name)
    if not t:
        return 127
    logf.parent.mkdir(parents=True, exist_ok=True)
    cmd = [str(t.path)] + [str(a) for a in args]
    with open(logf, "a") as lf:
        lf.write(f"\n### {' '.join(cmd)}\n")
        lf.flush()
        out = open(stdout_to, "w") if stdout_to else lf
        try:
            env = t.env() if hasattr(t, "env") else None
            return subprocess.run(cmd, stdout=out, stderr=lf, env=env, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            return 124
        finally:
            if stdout_to:
                out.close()


# ── sequence helpers ─────────────────────────────────────────────────────────
def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def _open(p: Path):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def read_fastq(p: Path):
    with _open(p) as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s, _plus, q = fh.readline().strip(), fh.readline(), fh.readline().strip()
            if h.startswith("@") and s:
                yield h[1:].split()[0], s.upper(), q, h


def read_fasta(p: Path) -> list:
    out, name, buf = [], None, []
    with _open(p) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf).upper()))
                name, buf = line[1:].split()[0] if line[1:].split() else "seq", []
            elif line:
                buf.append(line)
    if name is not None:
        out.append((name, "".join(buf).upper()))
    return out


def write_fasta(p: Path, recs: list, width: int = 0):
    with open(p, "w") as fh:
        for n, s in recs:
            if width:
                fh.write(f">{n}\n" + "\n".join(s[i:i + width] for i in range(0, len(s), width)) + "\n")
            else:
                fh.write(f">{n}\n{s}\n")


_ERR = [10 ** (-(i - 33) / 10) if i >= 33 else 1.0 for i in range(256)]


def mean_q(q: str) -> float:
    """Mean read quality as NanoPlot computes it: from the mean error probability."""
    if not q:
        return 0.0
    e = sum(map(_ERR.__getitem__, q.encode("latin-1", "replace"))) / len(q)
    return -10 * math.log10(e) if e > 0 else 60.0


def safe(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s or "")).strip("_") or "x"


def hp_run(seq: str, i: int) -> int:
    """Length of the homopolymer run that contains 0-based position i."""
    if not (0 <= i < len(seq)):
        return 0
    b, lo, hi = seq[i], i, i
    while lo > 0 and seq[lo - 1] == b:
        lo -= 1
    while hi + 1 < len(seq) and seq[hi + 1] == b:
        hi += 1
    return hi - lo + 1


# ── request form (… Sample Info: Sample Name, PCR product size) ─────────────
def parse_size(v) -> list:
    """'700' → [(700, 700)]; '4600-4700' → [(4600, 4700)]; '500, 750' / '500,750' / '500/750' / '500 and 750'
    → two targets; '3,000' → 3000; '1.5 kb' / '3kb' → 1500 / 3000."""
    s = re.sub(r"(?<!\d)(\d{1,2}),(\d{3})\b", r"\1\2", str(v or "")).strip()     # 3,000 → 3000 (not 500,750)
    if not s:
        return []
    out = []
    for part in re.split(r"\s*(?:,|/|;|\band\b|&|\+)\s*", s):
        kb = re.search(r"kb", part, re.I)
        nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", part)]
        if not nums:
            continue
        nums = [x * 1000 if kb and x < 100 else x for x in nums]
        if len(nums) >= 2 and re.search(r"\d\s*(?:kb)?\s*[-–~]\s*\d", part, re.I):
            out.append((int(min(nums[:2])), int(max(nums[:2]))))
        else:
            out.append((int(nums[0]), int(nums[0])))
    return [t for t in out if t[1] >= 50]


def parse_order_form(p: Path) -> dict:
    """{'file', 'set': 'NP25022', 'samples': {name: {'species', 'sizes': [(lo, hi)], 'raw_size'}}} from the lab's
    request form (a sheet with a 'Sample Name' column; merged cells are filled); {} when there is none."""
    try:
        import openpyxl
        wb = openpyxl.load_workbook(p, data_only=True)
    except Exception as e:
        warn(f"request form {p.name} not readable: {e}")
        return {}
    m = re.match(r"([A-Za-z]{1,6}\d{3,}[A-Za-z0-9-]*)", p.name)
    res = {"file": p.name, "set": m.group(1) if m else "", "samples": {}}
    for ws in wb.worksheets:
        merged = {}
        for rng in list(ws.merged_cells.ranges):
            v = ws.cell(rng.min_row, rng.min_col).value
            for r in range(rng.min_row, rng.max_row + 1):
                for c in range(rng.min_col, rng.max_col + 1):
                    merged[(r, c)] = v
        rows = []
        for r in range(1, min(ws.max_row, 3000) + 1):
            rows.append([merged.get((r, c), ws.cell(r, c).value) for c in range(1, min(ws.max_column, 40) + 1)])
        for i, r in enumerate(rows[:80]):
            cells = [re.sub(r"\s+", " ", str(c or "")).strip().lstrip("*").strip().lower() for c in r]
            ci = next((j for j, c in enumerate(cells) if c.startswith("sample name") or c in ("sample", "sample id")), None)
            if ci is None:
                continue
            si = next((j for j, c in enumerate(cells) if "size" in c and any(k in c for k in ("product", "expected",
                       "amplicon", "pcr", "target")) or c in ("size", "size (bp)")), None)
            sp = next((j for j, c in enumerate(cells) if c == "species"), None)
            if si is None:
                warn(f"request form {p.name}: no PCR product size column — target sizes come from the reads")
            for rr in rows[i + 1:]:
                if ci >= len(rr) or rr[ci] in (None, ""):
                    continue
                name = str(rr[ci]).strip()
                raw = rr[si] if si is not None and si < len(rr) else ""
                res["samples"][name] = {"species": str(rr[sp]).strip() if sp is not None and sp < len(rr)
                                        and rr[sp] else "", "sizes": parse_size(raw), "raw_size": str(raw or "")}
            if not res["set"]:
                for r2 in rows[:12]:
                    c2 = [str(c or "").strip() for c in r2]
                    if c2 and c2[0].lstrip("*").lower().startswith("full name") and len(c2) > 1 and c2[1]:
                        res["set"] = c2[1]
            return res
    return {}


# ── input discovery ───────────────────────────────────────────────────────────
def _stem(name: str) -> str:
    n = re.sub(r"^[^/]*?__", "", name)                 # the upload's duplicate-folder prefix
    for e in FASTQ_EXTS:
        if n.lower().endswith(e):
            return n[: -len(e)]
    return n


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())


_SKIP_DIR = re.compile(r"(^|/)(QcReads|AssemblyBasedAnalysis|JBrowse|HTML_Report|Final_Report_All_Sets|"
                       r"_lpcr_work)(/|$)")


def discover(input_dir: Path, default_set: str) -> list:
    """Sets → samples → FASTQ files. A set is the request form of the FASTQ's folder (or the nearest one
    above it; with several forms there, the one listing the sample); without a form the folder (or the
    job) is the set. MinKNOW barcode folders (barcode01/…_0.fastq.gz, _1, …) are one sample each.
    Identical copies of a file in two folders (two downloads of one order) are used once; EDGE result
    folders and an earlier delivery (Final_Report_All_Sets, *_fastQ.fastq.gz) are left out."""
    try:
        folders = json.loads((input_dir / "upload_folders.json").read_text())
    except Exception:
        folders = {}
    files = sorted(f for f in input_dir.iterdir() if f.is_file() or f.is_symlink())
    forms = defaultdict(list)                       # folder → [form]
    for f in files:
        if f.name.lower().endswith(".xlsx") and not f.name.startswith("~$"):
            fm = parse_order_form(f)
            if fm.get("samples"):
                forms[folders.get(f.name, "")].append(fm)
    all_forms = [fm for v in forms.values() for fm in v]
    sets: dict = {}
    seen = set()
    for f in files:
        if not f.name.lower().endswith(FASTQ_EXTS):
            continue
        rel = folders.get(f.name, "")
        if _SKIP_DIR.search(rel) or f.name.endswith("_fastQ.fastq.gz"):
            continue
        sample = _stem(f.name)
        if re.fullmatch(r"barcode\d+|unclassified", Path(rel).name or "", re.I):
            sample = Path(rel).name                 # MinKNOW: chunk files of one barcode
        form, up = None, rel
        while True:
            cand = forms.get(up, [])
            if cand:
                form = next((fm for fm in cand if any(_norm(k) == _norm(sample) for k in fm["samples"])), cand[0])
                break
            if not up:
                break
            up = str(Path(up).parent) if str(Path(up).parent) != "." else ""
        if form is None and all_forms:
            form = next((fm for fm in all_forms if any(_norm(k) == _norm(sample) for k in fm["samples"])), None)
        sname = (form or {}).get("set") or (Path(rel).name if rel else "") or default_set
        sname = re.sub(r"-\d{8}T\d{6}Z.*$", "", sname)  # Google Drive download suffix
        try:
            key = (sname, f.name if sample != _stem(f.name) else sample, f.stat().st_size)
        except OSError:
            key = (sname, sample, 0)
        if key in seen:
            log(f"  {f.name}: the same file as one already listed for set {sname} — used once")
            continue
        seen.add(key)
        st = sets.setdefault(sname, {"name": sname, "form": form, "samples": {}})
        st["samples"].setdefault(sample, []).append(f)
    for st in sets.values():                        # R1 + R2 (paired short reads) are one sample
        st["paired"] = pair_mates(st["samples"])
    out = []
    for sname in sorted(sets):
        st = sets[sname]
        info = (st["form"] or {}).get("samples", {})
        byn = {_norm(k): v for k, v in info.items()}
        samples = []
        for s in sorted(st["samples"]):
            meta = info.get(s) or byn.get(_norm(s)) or {}
            if st["form"] and not meta:
                warn(f"[{sname}] {s}: not in the request form {st['form']['file']} — target size from the reads")
            samples.append({"name": s, "files": st["samples"][s], "paired": s in st["paired"], "species": meta.get("species", ""),
                            "sizes": meta.get("sizes", []), "raw_size": meta.get("raw_size", ""),
                            "in_form": bool(meta)})
        out.append({"name": sname, "form": (st["form"] or {}).get("file", ""), "samples": samples})
    return out


def rename_samples(sets: list, names: dict) -> None:
    """The names given in the app, {name from the files: name to use}. Done after the request form was
    matched, which is by the name the files carry."""
    for st in sets:
        new = [str(names.get(sm["name"]) or sm["name"]) for sm in st["samples"]]
        if len(set(new)) != len(new):
            warn(f"[{st['name']}] two samples would get one name — the names of the files are kept")
            continue
        for sm, n in zip(st["samples"], new):
            if n != sm["name"]:
                log(f"  [{st['name']}] {sm['name']} is called {n} in this run")
                sm["name"] = n


_MATE = re.compile(r"^(.+?)[._-](?:R)?([12])(?:[._-]0*1)?$", re.I)


def pair_mates(samples: dict) -> set:
    """Merge 'X_R1' + 'X_R2' (also X.R1 / X_1 / X_R1_001) into one sample 'X'. Returns the paired names.
    Two Nanopore chunk files named _1 / _2 of one sample are one sample too, so merging is always right."""
    mates = defaultdict(dict)
    for name in list(samples):
        m = _MATE.match(name)
        if m:
            mates[m.group(1)][m.group(2)] = name
    paired = set()
    for base, mm in mates.items():
        if set(mm) == {"1", "2"} and base not in samples:
            files = samples.pop(mm["1"]) + samples.pop(mm["2"])
            samples[base] = files
            paired.add(base)
            log(f"  {mm['1']} + {mm['2']}: one sample {base} (read 1 + read 2)")
    return paired


# ── reads and target windows ─────────────────────────────────────────────────
def scan_lengths(files: list) -> list:
    """Every read's length (pass 1: no sequences kept)."""
    out = []
    for f in files:
        with _open(f) as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    out.append(len(line) - 1)
    return out


def basecall_model(files: list) -> str:
    for f in files:
        for _n, _s, _q, h in read_fastq(f):
            m = re.search(r"(dna_r\d+[.\d]*_e[\d.]+_\d+bps_(?:fast|hac|sup)@v[\d.]+)", h)
            return m.group(1) if m else ""
    return ""


def length_peak(lengths: list, lo: float, hi: float, claimed: list = ()) -> int | None:
    """The read-length peak between lo and hi (5 bp bins, smoothed): the bin with the most bases (count ×
    length, so a long product beats short junk at its edge); bins within ±8 % of a peak another target
    already took are skipped."""
    c = Counter(L // 5 for L in lengths if lo <= L <= hi)
    if not c:
        return None
    best, bs = None, -1
    for b in c:
        mid = b * 5 + 2
        if any(abs(mid - p) <= max(25, 0.08 * p) for p in claimed):
            continue
        sc = (c.get(b - 1, 0) + 2 * c[b] + c.get(b + 1, 0)) * mid
        if sc > bs or (sc == bs and mid < best):
            best, bs = mid, sc
    return best


def find_targets(lengths: list, sizes: list, window: float = 0.2) -> list:
    """[{'name', 'expected', 'peak', …}] — one per wet-lab target size: the read-length peak within ±20 %
    of the size (several sizes: each takes its own peak). No size in the form: the main peak (by bases)
    of the reads ≥ 200 bp."""
    targets, claimed = [], []
    auto = not sizes
    if auto:
        pk = length_peak(lengths, 200, 10 ** 6)
        if not pk:                                   # no read ≥ 200 bp: one empty target, reported as such
            return [{"name": "Target_auto", "expected": "", "expected_mid": 0, "peak": 0, "reads": [],
                     "auto": True, "n_size": 0, "n_q": 0}]
        sizes = [(pk, pk)]
    for lo, hi in sorted(sizes):
        mid = (lo + hi) / 2
        pk = length_peak(lengths, lo * (1 - window), hi * (1 + window), claimed) or int(mid)
        claimed.append(pk)
        name = f"Target_{lo}bp" if lo == hi else f"Target_{lo}-{hi}bp"
        targets.append({"name": name if not auto else f"Target_{pk}bp_auto", "expected": f"{lo}" if lo == hi
                        else f"{lo}-{hi}", "expected_mid": mid, "peak": pk, "reads": [], "auto": auto,
                        "n_size": 0, "n_q": 0})
    return targets


def collect_target_reads(files: list, targets: list, min_q: float, cap: int = 4000, seed: int = 1) -> None:
    """Pass 2: each read goes to the target whose peak is nearest, within ±8 % (≥ 50 bp) of it, and passes
    the quality filter; up to cap reads per target are kept (reservoir sample)."""
    import random
    rng = random.Random(seed)
    for f in files:
        for name, s, q, _h in read_fastq(f):
            n = len(s)
            best, bd = None, None
            for t in targets:
                d = abs(n - t["peak"])
                if t["peak"] and d <= max(50, 0.08 * t["peak"]) and (bd is None or d < bd):
                    best, bd = t, d
            if best is None:
                continue
            best["n_size"] += 1
            if mean_q(q) < min_q:
                continue
            best["n_q"] += 1
            if len(best["reads"]) < cap:
                best["reads"].append((name, s, q))
            else:
                j = rng.randrange(best["n_q"])
                if j < cap:
                    best["reads"][j] = (name, s, q)


# ── alignment + pileup ───────────────────────────────────────────────────────
_CIG = re.compile(r"(\d+)([MIDNSHP=X])")
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
BASES = "ACGT"


class Pile:
    """Per-position counts on one reference: A/C/G/T per strand, deletions covering the position,
    deletions starting at it (by length) and insertions after it (by sequence), per strand."""

    def __init__(self, ref: str):
        n = len(ref)
        self.ref = ref
        self.b = [[[0] * 4 for _ in range(n)] for _s in range(2)]   # [strand][pos][base]
        self.dcov = [[0] * n for _s in range(2)]                    # deletion covering pos
        self.dstart = [defaultdict(lambda: [0, 0]) for _ in range(n)]   # pos → {len: [fwd, rev]}
        self.ins = [defaultdict(lambda: [0, 0]) for _ in range(n)]      # after pos → {seq: [fwd, rev]}
        self.reads = 0
        self.mapq20 = 0

    def depth(self, i: int) -> int:
        return sum(self.b[0][i]) + sum(self.b[1][i]) + self.dcov[0][i] + self.dcov[1][i]

    def base_counts(self, i: int) -> list:
        return [self.b[0][i][k] + self.b[1][i][k] for k in range(4)]


def align(ref_fa: Path, queries, refs: dict, threads: int, logf: Path, preset: str = "map-ont") -> dict | None:
    """minimap2 straight into the pileup (no SAM on disk); queries: one path or a list (gzipped FASTQ is
    fine). None when minimap2 failed."""
    t = tool("minimap2")
    if not t:
        return None
    qs = queries if isinstance(queries, (list, tuple)) else [queries]
    cmd = [str(t.path), "-ax", preset, "-t", str(threads), "--secondary=no", str(ref_fa)] + [str(q) for q in qs]
    logf.parent.mkdir(parents=True, exist_ok=True)
    with open(logf, "a") as lf:
        lf.write(f"\n### {' '.join(cmd)}\n")
        lf.flush()
        env = t.env() if hasattr(t, "env") else None
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lf, env=env, text=True, bufsize=1 << 20)
        piles = pileup_sam(p.stdout, refs)
        rc_ = p.wait()
    return piles if rc_ == 0 else None


def pileup_sam(lines, refs: dict, min_mapq: int = 0) -> dict:
    """Pileup from SAM lines (a file object or minimap2's stdout)."""
    piles = {n: Pile(s) for n, s in refs.items()}
    for line in lines:
        if line.startswith("@"):
            continue
        f = line.split("\t", 11)
        if len(f) < 10:
            continue
        flag = int(f[1])
        if flag & (4 | 256 | 2048) or f[2] not in piles:
            continue
        mq = int(f[4])
        if mq < min_mapq:
            continue
        P = piles[f[2]]
        P.reads += 1
        P.mapq20 += mq >= 20
        st = 1 if flag & 16 else 0
        seq, rpos, qpos = f[9].upper(), int(f[3]) - 1, 0
        bst, dcov = P.b[st], P.dcov[st]
        n = len(P.ref)
        for ln, op in _CIG.findall(f[5]):
            ln = int(ln)
            if op in "M=X":
                end = min(ln, n - rpos)
                for k in range(end):
                    c = CODE.get(seq[qpos + k])
                    if c is not None:
                        bst[rpos + k][c] += 1
                rpos += ln
                qpos += ln
            elif op == "I":
                if 0 <= rpos - 1 < n:
                    P.ins[rpos - 1][seq[qpos:qpos + ln]][st] += 1
                qpos += ln
            elif op == "D":
                if rpos < n:
                    P.dstart[rpos][ln][st] += 1
                for k in range(min(ln, n - rpos)):
                    dcov[rpos + k] += 1
                rpos += ln
            elif op == "N":
                rpos += ln
            elif op == "S":
                qpos += ln
    return piles


def _tol(n: int) -> int:
    return 1 if n < 10 else max(1, round(0.1 * n))


def group_ins(d: dict) -> list:
    """Insertions after one position grouped by length (±1, ±10 % from 10 bp: a long insertion read with
    errors is one event): [(most common sequence, fwd, rev)], biggest first."""
    by_len = defaultdict(lambda: [0, 0, Counter()])
    for seq, (fw, rv) in d.items():
        g = by_len[len(seq)]
        g[0] += fw
        g[1] += rv
        g[2][seq] += fw + rv
    out, used = [], set()
    for L in sorted(by_len, key=lambda k: -(by_len[k][0] + by_len[k][1])):
        if L in used:
            continue
        fw = rv = 0
        seqs = Counter()
        for L2 in list(by_len):
            if L2 not in used and abs(L2 - L) <= _tol(L):
                used.add(L2)
                fw += by_len[L2][0]
                rv += by_len[L2][1]
                seqs.update(by_len[L2][2])
        top = max((q for q in seqs if len(q) == L), key=lambda q: seqs[q], default=seqs.most_common(1)[0][0])
        out.append((top, fw, rv))
    return out


def group_del(d: dict) -> list:
    """Deletions starting at one position grouped by length the same way: [(length, fwd, rev)]."""
    out, used = [], set()
    for L in sorted(d, key=lambda k: -sum(d[k])):
        if L in used:
            continue
        fw = rv = 0
        for L2 in list(d):
            if L2 not in used and abs(L2 - L) <= _tol(L):
                used.add(L2)
                fw += d[L2][0]
                rv += d[L2][1]
        out.append((L, fw, rv))
    return out


def majority_consensus(P: Pile) -> tuple:
    """(new sequence, n changes): per position the majority base or a deletion, and a majority
    insertion (grouped by length) after it."""
    out, changes = [], 0
    for i, refb in enumerate(P.ref):
        bc = P.base_counts(i)
        d = P.dcov[0][i] + P.dcov[1][i]
        tot = sum(bc) + d
        if tot == 0:
            out.append(refb)
            continue
        if d > sum(bc):
            changes += 1
        else:
            b = BASES[max(range(4), key=lambda k: bc[k])]
            changes += b != refb
            out.append(b)
        if P.ins[i]:
            seq, fw, rv = group_ins(P.ins[i])[0]
            if (fw + rv) * 2 > tot:
                out.append(seq)
                changes += 1
    return "".join(out), changes


def trim_low_ends(seq: str, P: Pile, frac: float = 0.2) -> str:
    """Consensus ends covered by < frac of the maximum depth are dropped (a seed read's untrusted tails)."""
    if not seq:
        return seq
    dep = [P.depth(i) for i in range(len(P.ref))]
    mx = max(dep) if dep else 0
    if mx == 0:
        return seq
    lo = next((i for i, d in enumerate(dep) if d >= frac * mx), 0)
    hi = len(dep) - next((i for i, d in enumerate(reversed(dep)) if d >= frac * mx), 0)
    return P.ref[lo:hi] if hi - lo >= 50 else P.ref


def build_consensus(reads: list, name: str, work: Path, threads: int, logf: Path, rounds: int = 4,
                    max_reads: int = 1500) -> tuple:
    """(consensus, n reads used). Seed: the best-quality read at the target's peak length; then pileup
    majority rounds with up to max_reads reads."""
    if not reads:
        return "", 0
    L = sorted(len(r[1]) for r in reads)
    med = L[len(L) // 2]
    near = [r for r in reads if abs(len(r[1]) - med) <= max(5, 0.01 * med)] or reads
    seed = max(near, key=lambda r: mean_q(r[2]))
    use = sorted(reads, key=lambda r: -mean_q(r[2]))[:max_reads]
    work.mkdir(parents=True, exist_ok=True)
    fq = work / f"{name}_reads.fastq"
    with open(fq, "w") as fh:
        for n, s, q in use:
            fh.write(f"@{n}\n{s}\n+\n{q}\n")
    cons = seed[1]
    for k in range(rounds):
        ref = work / f"{name}_r{k}.fa"
        write_fasta(ref, [(name, cons)])
        piles = align(ref, fq, {name: cons}, threads, logf)
        if piles is None:
            warn(f"{name}: minimap2 failed — see {logf}")
            break
        P = piles[name]
        if k == 0:
            cons = trim_low_ends(cons, P)
            continue
        new, ch = majority_consensus(P)
        cons = new
        if ch == 0:
            break
    return cons, len(use)


def medaka_polish(cons: str, name: str, reads: list, work: Path, threads: int, logf: Path, model: str) -> str:
    """medaka_consensus on the target reads (the model of the reads' basecaller; when medaka does not know
    it, medaka's own default); the draft unchanged when medaka fails."""
    if not tool("medaka_consensus"):
        return cons
    draft, fq = work / f"{name}_draft.fa", work / f"{name}_medaka_reads.fastq"
    write_fasta(draft, [(name, cons)])
    with open(fq, "w") as fh:
        for n, s, q in reads[:3000]:
            fh.write(f"@{n}\n{s}\n+\n{q}\n")
    m = model_for_medaka(model)
    for mm in ([m, ""] if m else [""]):
        d = work / f"{name}_medaka"
        shutil.rmtree(d, ignore_errors=True)
        args = ["-i", fq, "-d", draft, "-o", d, "-t", max(1, min(threads, 8))] + (["-m", mm] if mm else [])
        if run("medaka_consensus", args, logf, timeout=3 * 3600) == 0 and (d / "consensus.fasta").exists():
            rec = read_fasta(d / "consensus.fasta")
            if rec and len(rec[0][1]) > 0.8 * len(cons):
                return rec[0][1]
    warn(f"{name}: medaka polishing failed (model {m or 'default'}) — the pileup consensus is used")
    return cons


def model_for_medaka(rg: str) -> str:
    """dna_r10.4.1_e8.2_400bps_sup@v5.2.0 → r1041_e82_400bps_sup_v5.2.0 (medaka's model names)."""
    m = re.match(r"dna_r(\d+)\.(\d+)\.(\d+)_e(\d+)\.(\d+)_(\d+bps)_(fast|hac|sup)@v([\d.]+)", rg or "")
    if not m:
        return ""
    return f"r{m.group(1)}{m.group(2)}{m.group(3)}_e{m.group(4)}{m.group(5)}_{m.group(6)}_{m.group(7)}_v{m.group(8)}"


# ── sequence groups (vsearch) ────────────────────────────────────────────────
def sequence_groups(reads: list, name: str, work: Path, threads: int, logf: Path, ident: float,
                    min_frac: float, min_reads: int) -> tuple:
    """([(group reads, cluster size)], n clustered) — the clusters big enough to report, largest first;
    ([], 0) when vsearch is missing."""
    if not tool("vsearch") or len(reads) < 2 * min_reads:
        return [], 0
    sub = sorted(reads, key=lambda r: -mean_q(r[2]))[:800]   # enough to see a ≥ 10 % group; vsearch time grows ~n²
    fa = work / f"{name}_grp.fa"
    write_fasta(fa, [(f"r{i}", s) for i, (_n, s, _q) in enumerate(sub)])
    uc = work / f"{name}_grp.uc"
    if run("vsearch", ["--cluster_fast", fa, "--id", ident, "--strand", "both", "--uc", uc,
                       "--threads", threads, "--quiet"], logf) != 0 or not uc.exists():
        return [], 0
    cl = defaultdict(list)
    for line in open(uc):
        p = line.rstrip("\n").split("\t")
        if p[0] in ("S", "H"):
            cl[int(p[1])].append(int(p[8][1:]))
    tot = len(sub)
    big = sorted((v for v in cl.values() if len(v) >= min_reads and len(v) >= min_frac * tot), key=len, reverse=True)
    return [([sub[i] for i in v], len(v)) for v in big], tot


def identity(a: str, b: str, work: Path, logf: Path) -> float:
    """% identity of b on a (minimap2 asm20 alignment: matches / alignment block length)."""
    fa, fb, paf = work / "_id_a.fa", work / "_id_b.fa", work / "_id.paf"
    write_fasta(fa, [("a", a)])
    write_fasta(fb, [("b", b)])
    if run("minimap2", ["-cx", "asm20", fa, fb], logf, stdout_to=paf) != 0:
        return 0.0
    best = 0.0
    for line in open(paf):
        p = line.split("\t")
        if len(p) > 10 and int(p[10]) > 0:
            best = max(best, 100.0 * int(p[9]) / max(int(p[10]), len(a), len(b)))
    return best


# ── variants ─────────────────────────────────────────────────────────────────
def call_variants(P: Pile, chrom: str, th: dict, offset: int = 0) -> tuple:
    """(high-confidence, minor) alleles against P.ref. Rows: CHROM, POS (1-based, VCF anchor for
    indels), TYPE, REF, ALT, DEPTH, ALT_COUNT, ALT_AF, ALT_FWD, ALT_REV, BOTH_ORIENTATIONS,
    HOMOPOLYMER, EVIDENCE, NT_POS, FLAG. Insertions / deletions at a position are grouped by length."""
    ref = P.ref
    high, minor = [], []
    for i, rb in enumerate(ref):
        dep = P.depth(i)
        if dep == 0:
            continue
        bc = P.base_counts(i)
        ev = " ".join(f"{BASES[k]}:{bc[k]}" for k in sorted(range(4), key=lambda k: -bc[k]) if bc[k])
        cands = []
        for k in range(4):
            if BASES[k] == rb or bc[k] == 0:
                continue
            cands.append(("SNP", i + 1, rb, BASES[k], P.b[0][i][k], P.b[1][i][k], 0, f"{BASES[k]}:{bc[k]} {ev}"))
        if P.dstart[i]:
            for ln, fw, rv in group_del(P.dstart[i]):
                if i == 0 or i + ln > len(ref):
                    continue
                hp = max(hp_run(ref, i), hp_run(ref, i + ln - 1))
                cands.append(("DEL", i, ref[i - 1:i + ln], ref[i - 1], fw, rv, hp, f"del{ln}:{fw + rv} depth:{dep}"))
        if P.ins[i]:
            for s, fw, rv in group_ins(P.ins[i]):
                hp = 1
                if len(set(s)) == 1:
                    hp = max(hp_run(ref, i) if s[0] == rb else 0,
                             hp_run(ref, i + 1) if i + 1 < len(ref) and s[0] == ref[i + 1] else 0) + len(s)
                cands.append(("INS", i + 1, rb, rb + s, fw, rv, hp, f"ins{len(s)}:{fw + rv} depth:{dep}"))
        for typ, pos, r, a, fw, rv, hp, evd in cands:
            cnt = fw + rv
            if cnt < th["minor_alt"]:
                continue
            af = cnt / dep
            if af < th.get("minor_min_af", 0.0):
                continue
            both = fw > 0 and rv > 0
            bal = min(fw, rv) / cnt
            # near the end of an amplicon most reads run one way: an allele is biased when it is so against the
            # reads that cover the position, not against an even split
            weak = 0 if fw <= rv else 1
            share = (sum(P.b[weak][i]) + P.dcov[weak][i]) / dep
            flags = []
            if typ != "SNP" and hp >= th["hp_max"]:
                flags.append(f"homopolymer {hp} — typical indel error")
            if bal < th.get("min_strand", 0.15) and (
                    share < 0.02 or bal < 0.5 * share or min(fw, rv) < 3):      # one or two reads are no second strand
                flags.append(f"strand bias ({fw} fwd / {rv} rev)")
            row = {"CHROM": chrom, "POS": pos + offset, "TYPE": typ, "REF": r, "ALT": a, "DEPTH": dep,
                   "ALT_COUNT": cnt, "ALT_AF": round(af, 4), "ALT_FWD": fw, "ALT_REV": rv,
                   "BOTH_ORIENTATIONS": both, "HOMOPOLYMER": hp if typ != "SNP" else "", "EVIDENCE": evd,
                   "NT_POS": pos + offset, "FLAG": "; ".join(flags)}
            ok = dep >= th["min_depth"] and cnt >= th["min_alt"] and af >= th["min_af"] and not flags
            if typ != "SNP":
                ok = ok and af >= th["indel_min_af"]
            (high if ok else minor).append(row)
    return high, minor


def depth_stats(P: Pile, threshold: float) -> dict:
    d = [P.depth(i) for i in range(len(P.ref))]
    n = len(d) or 1
    mean = sum(d) / n
    return {"Length_bp": len(P.ref), "Mean_depth": round(mean, 2),
            "Median_depth": statistics.median(d) if d else 0, "Min_depth": min(d) if d else 0,
            "Max_depth": max(d) if d else 0,
            "Breadth_1x_percent": round(100 * sum(x >= 1 for x in d) / n, 2),
            "Breadth_10x_percent": round(100 * sum(x >= 10 for x in d) / n, 2),
            "Breadth_100x_percent": round(100 * sum(x >= threshold for x in d) / n, 2),
            "100x_Status": "PASS" if mean >= threshold else "NOT PASS", "_depths": d}


def per_position(P: Pile, seqid: str) -> list:
    rows = []
    for i in range(len(P.ref)):
        bc = P.base_counts(i)
        dl = P.dcov[0][i] + P.dcov[1][i]
        ins = sum(sum(v) for v in P.ins[i].values())
        dep = sum(bc) + dl
        al = [(BASES[k], bc[k]) for k in sorted(range(4), key=lambda k: -bc[k]) if bc[k]]
        rows.append([seqid, i + 1, bc[0], bc[3], bc[1], bc[2], dl, ins, dep,
                     "/".join(a for a, _c in al), "/".join(f"{c / dep:.6f}" for _a, c in al) if dep else ""])
    return rows


# ── references (reference mode) ──────────────────────────────────────────────
def fetch_accession(acc: str, cache: Path) -> list:
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / f"{safe(acc)}.fasta"
    if not f.exists() or f.stat().st_size < 50:
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
               + urllib.parse.quote(acc))
        for k in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "NextGen-Amplicon"}),
                                            timeout=60) as r:
                    txt = r.read().decode()
                if txt.startswith(">"):
                    f.write_text(txt)
                    break
            except Exception as e:
                if k == 2:
                    warn(f"reference {acc}: NCBI download failed ({e})")
                time.sleep(2 + 3 * k)
    return read_fasta(f) if f.exists() and f.stat().st_size > 50 else []


def load_references(spec: str, input_dir: Path, cache: Path) -> tuple:
    """(references [(name, seq)], per-sample pins {sample: name}). spec: a pasted sequence or FASTA, or 'ACC, ACC', or 'Sample=ACC; …'
    (accessions or names of records of a reference FASTA in the upload: a .fasta whose file name has
    'ref' in it)."""
    refs, pins = [], {}
    for f in sorted(input_dir.iterdir()):
        if f.name.lower().endswith(FASTA_EXTS) and re.search(r"ref|wild|wt", f.name, re.I):
            for n, s in read_fasta(f):
                refs.append((n, s))
            log(f"  reference FASTA {f.name}: {len(refs)} record(s)")
    pasted, given, names, bad = RT.split_references(spec)
    for n, s in pasted:
        old, k = n, 2                           # a file of the upload may hold it too, or another of the same name
        n = next((m for m, t in refs if t.upper().replace("U", "T") == s), n)
        while any(n == m and t.upper().replace("U", "T") != s for m, t in refs):
            n, k = f"{old}_{k}", k + 1
        for x, m in given.items():
            if m == old:
                pins[x] = n
        if not any(n == m for m, _t in refs):
            refs.append((n, s))
        log(f"  reference pasted in the settings: {n}, {len(s)} bp")
    for b in bad:
        warn(f"reference: {b}")
    for acc in names:
        have = {n for n, _s in refs}
        if acc not in have and not any(n.split(".")[0] == acc.split(".")[0] for n in have):
            for n, s in fetch_accession(acc, cache):
                refs.append((n, s))
    for smp, acc in given.items():
        pins.setdefault(smp, acc)
    return refs, pins


def pick_reference(cons: str, refs: list, pin: str, work: Path, logf: Path) -> tuple:
    """(ref name, ref sequence of the consensus' region ± 30 bp, offset, % identity, strand '+'/'-', full
    reference length) — the reference (pinned for the sample, else any) the consensus aligns best to."""
    cand = [r for r in refs if pin and (_norm(r[0]) == _norm(pin) or r[0].split(".")[0] == pin.split(".")[0])] or refs
    if not cand:
        return None
    rf, cf, paf = work / "_refs.fa", work / "_cons.fa", work / "_cons_vs_ref.paf"
    write_fasta(rf, cand)
    write_fasta(cf, [("c", cons)])
    if run("minimap2", ["-cx", "asm20", rf, cf], logf, stdout_to=paf) != 0:
        return None
    best = None
    for line in open(paf):
        p = line.split("\t")
        if len(p) < 12:
            continue
        m, blk = int(p[9]), int(p[10])
        if best is None or m > best[0]:
            best = (m, blk, p[5], int(p[7]), int(p[8]), p[4])
    if not best:
        return None
    m, blk, rname, ts, te, strand = best
    seq = dict(cand)[rname]
    lo, hi = max(0, ts - 30), min(len(seq), te + 30)
    return rname, seq[lo:hi], lo, round(100.0 * m / max(blk, 1), 2), strand, len(seq)


def write_vcf(p: Path, rows: list, refname: str, reflen: int, sample: str):
    rows = sorted(rows, key=lambda r: (r["POS"], r["REF"], r["ALT"]))
    with open(p, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##source=NextGen-Amplicon {VERSION}\n##contig=<ID={refname},length={reflen}>\n")
        fh.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele fraction">\n')
        fh.write('##INFO=<ID=SB,Number=2,Type=Integer,Description="ALT reads forward,reverse">\n')
        fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in rows:
            fh.write(f"{refname}\t{r['POS']}\t.\t{r['REF']}\t{r['ALT']}\t.\tPASS\t"
                     f"DP={r['DEPTH']};AF={r['ALT_AF']};SB={r['ALT_FWD']},{r['ALT_REV']}\n")


# ── Excel ────────────────────────────────────────────────────────────────────
def write_xlsx(p: Path, sheets: list):
    """sheets: [(name, header, rows)] — bold header, frozen first row, sensible widths."""
    import openpyxl
    from openpyxl.styles import Font, PatternFill
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, head, rows in sheets:
        ws = wb.create_sheet(name[:31])
        ws.append(head)
        for c in ws[1]:
            c.font = Font(bold=True)
            c.fill = PatternFill("solid", fgColor="E8F1F2")
        for r in rows:
            ws.append([("" if v is None else v) for v in r])
        ws.freeze_panes = "A2"
        for j, h in enumerate(head, 1):
            w = max([len(str(h))] + [len(str(r[j - 1])) for r in rows[:200] if j - 1 < len(r)])
            ws.column_dimensions[openpyxl.utils.get_column_letter(j)].width = min(70, max(9, w + 2))
    wb.save(p)


VAR_HEAD = ["CHROM", "POS", "TYPE", "REF", "ALT", "DEPTH", "ALT_COUNT", "ALT_AF", "ALT_FWD", "ALT_REV",
            "BOTH_ORIENTATIONS", "HOMOPOLYMER", "EVIDENCE", "NT_POS", "FLAG"]
MINOR_HEAD = ["CHROM", "POS", "TYPE", "REF", "ALT", "DEPTH", "ALT_COUNT", "ALT_AF", "HOMOPOLYMER", "EVIDENCE",
              "NT_POS", "FLAG"]


def defs_summary(th):
    return [["Set", "Project / order the sample belongs to (request form)."],
            ["Sample", "Sample name as in the request form / FASTQ file."],
            ["Target", "Wet-lab PCR target, named by its expected size (several sizes in the form = several targets)."],
            ["Expected_Target_bp", "PCR product size from the request form."],
            ["Consensus_Length_bp", "Length of the final target consensus."],
            ["Mean_depth_x", "Mean depth over the consensus: ALL raw reads remapped to it."],
            ["Breadth_100x_percent", f"Share of consensus positions with depth ≥ {th['depth']:g}x."],
            ["100x_Status", f"PASS = mean depth ≥ {th['depth']:g}x; NOT PASS = below."],
            ["Population_Status", "Single sequence group / Multiple distinct sequence groups / Possible mixed population - review."],
            ["QC_Status", "CLEAR = no QC concern; REVIEW = see QC_Review (does not by itself mean failure)."],
            ["Reference", "Reference / wild-type sequence the mutations are reported against (reference mode)."],
            ["Identity_to_reference_percent", "Identity of the consensus to the reference region it aligns to."],
            ["Mutations_vs_reference", "High-confidence differences from the reference with ALT_AF ≥ 50 % (SNP / INS / DEL)."],
            ["DEPTH_BELOW_100X", "Target mean depth below the threshold."],
            ["LOW_ASSIGNED_READ_SUPPORT", "Few reads of the target size for building the consensus (< 20)."],
            ["SIZE_DEVIATION_REVIEW", "Consensus length differs from the expected size by more than 15 %."],
            ["COVERAGE_UNEVEN_REVIEW", "Mean depth passes but < 80 % of positions reach the threshold."],
            ["POPULATION_REVIEW", "Sequence heterogeneity: borderline groups, or high-confidence alleles at 20-80 % (a mixture "
                                  "or a heterozygous position) in one sequence group."],
            ["NO_TARGET_READS", "No reads of the expected size: no consensus."],
            ["REFERENCE_NOT_MATCHED", "Reference mode: the consensus did not align to any reference given."]]


def defs_variants(th):
    return [["CHROM", "Sequence the positions refer to: the sample's consensus, or the reference (reference mode)."],
            ["POS", "1-based position; for INS / DEL the base before the event (VCF style), REF and ALT include it."],
            ["TYPE", "SNP, INS (insertion) or DEL (deletion)."],
            ["REF / ALT", "Reference allele / alternative allele (REF = consensus base in consensus mode)."],
            ["DEPTH", "Reads covering the position (bases + deletions)."],
            ["ALT_COUNT / ALT_AF", "Reads with the ALT allele / their share of DEPTH."],
            ["ALT_FWD / ALT_REV", "ALT reads on the forward / reverse strand."],
            ["BOTH_ORIENTATIONS", "ALT seen on both strands (required for high-confidence indels)."],
            ["HOMOPOLYMER", "Length of the homopolymer run at an indel; indel errors concentrate in runs."],
            ["EVIDENCE", "Allele counts at the position."],
            ["FLAG", "Why an allele is not high-confidence (e.g. homopolymer)."],
            ["HighConf_Alleles", f"Depth ≥ {th['min_depth']}x, ALT ≥ {th['min_alt']} reads, ALT_AF ≥ {th['min_af']:.0%}, and the "
                                 f"smaller strand carries ≥ {th.get('min_strand', 0.15):.0%} of the ALT reads (or half its share of the depth there); INS/DEL also "
                                 f"ALT_AF ≥ {th['indel_min_af']:.0%} and homopolymer < {th['hp_max']}. Insertions / deletions "
                                 "of nearly the same length at a position are one event."],
            ["Minor_Alleles", f"ALT ≥ {th['minor_alt']} reads and ALT_AF ≥ {th.get('minor_min_af', 0.01):.0%}: sensitive, "
                              "includes sequencing noise."],
            ["Mutations", "Reference mode: high-confidence differences from the reference with ALT_AF ≥ 50 % — "
                          "the sample's sequence differs there."],
            ["Minor_vs_reference", "Reference mode: lower-frequency differences from the reference (mixtures / noise)."]]


def defs_depth(th):
    return [["Target", "Target consensus."], ["Length_bp", "Consensus length."],
            ["Mean_depth / Median / Min / Max", "Depth over the consensus (all raw reads remapped)."],
            ["Breadth_Nx_percent", "Share of positions with depth ≥ N."],
            ["100x_Status", f"PASS = mean depth ≥ {th['depth']:g}x."],
            ["A / T / C / G", "Reads with that base at the position."], ["DEL", "Reads with a deletion over it."],
            ["INS_after", "Reads with an insertion after it."], ["depth", "A+T+C+G+DEL."],
            ["allele / ratio", "Observed bases, most frequent first, and their shares."]]


# ── one sample ───────────────────────────────────────────────────────────────
def strand_vs(a: str, b: str, work: Path, logf: Path) -> str:
    """'+' / '-': how b aligns to a ('' when it does not)."""
    fa, fb, paf = work / "_or_a.fa", work / "_or_b.fa", work / "_or.paf"
    write_fasta(fa, [("a", a)])
    write_fasta(fb, [("b", b)])
    if run("minimap2", ["-cx", "asm20", fa, fb], logf, stdout_to=paf) != 0:
        return ""
    best = max(([int(p[9]), p[4]] for p in (l.split("\t") for l in open(paf)) if len(p) > 10), default=None)
    return best[1] if best else ""


def crispr_reference(refs: list, pins: dict, sample: str, res: dict, guide: str = "", a=None) -> tuple | None:
    """The wild-type record the sample's reads are compared with: the reference pinned to the sample,
    else — when a guide is given — the record that holds the guide (a FASTA of several amplicons is
    normal), else the one a target consensus matched, else the first reference given."""
    pin = pins.get(sample, "") or pins.get(_norm(sample), "")
    if pin:
        for n, sq in refs:
            if _norm(n) == _norm(pin) or n.split(".")[0] == pin.split(".")[0]:
                return n, sq
    if guide and a is not None:
        hit = [(n, sq) for n, sq in refs if LC.find_cuts(sq, guide, a.pam, a.cut_offset, a.pam_side)]
        if len(hit) > 1:
            warn(f"[{sample}] the guide is in {len(hit)} of the reference records "
                 f"({', '.join(n for n, _q in hit[:4])}) — the first is used")
        if hit:
            return hit[0]
    named = {(t.get("reference") or {}).get("name") for t in res.get("targets", [])}
    for n, sq in refs:
        if n in named:
            return n, sq
    return refs[0] if refs else None


def majority_record(refs: list, files, sw: Path, S: str, a, logf: Path, preset: str) -> tuple | None:
    """The wild-type record most of the sample's reads map to. Without a guide nothing in the
    sequence says which record a region is on, and taking the first record of a multi-amplicon FASTA
    scored samples against the wrong amplicon — 0 reads spanning, or, between two similar alleles,
    the differences counted as edits — with no warning."""
    mm = tool("minimap2")
    if not mm:
        return None
    fa = sw / f"{safe(S)}_allrefs.fa"
    write_fasta(fa, refs)
    qs = files if isinstance(files, (list, tuple)) else [files]
    cnt = {}
    try:
        with open(logf, "a") as lf:
            pr = subprocess.run([str(mm.path), "-ax", preset, "-t", str(a.threads), "--secondary=no",
                                 str(fa)] + [str(q) for q in qs], stdout=subprocess.PIPE, stderr=lf,
                                text=True, env=mm.env() if hasattr(mm, "env") else None)
        for line in pr.stdout.splitlines():
            if line.startswith("@"):
                continue
            f = line.split("\t", 5)
            if len(f) > 4 and not int(f[1]) & (4 | 256 | 2048):
                cnt[f[2]] = cnt.get(f[2], 0) + 1
    except Exception as e:
        warn(f"[{S}] could not tell which reference record the reads are from: {e}")
        return None
    if not cnt:
        return None
    best = max(cnt, key=cnt.get)
    return next(((n, sq) for n, sq in refs if n == best), None)


def crispr_sample(S: str, sm: dict, res: dict, a, refs: list, pins: dict, sw: Path, logf: Path,
                  guide: str, region: tuple | None = None) -> dict:
    """% insertion / deletion / substitution at the cut site, from ALL the sample's reads against the
    wild type (not the target-size reads: a read with a large indel is not of target size)."""
    wt = None
    if region and not guide:
        named = LC.region_record(getattr(a, "crispr_region", ""), S)
        if named:
            wt = next(((n, sq) for n, sq in refs if n == named or n.split(".")[0] == named.split(".")[0]), None)
            if not wt:
                return {"sample": S, "set": res["set"], "error": f"the region names the record '{named}', "
                        f"which is not among the references ({', '.join(n for n, _q in refs[:6])})"}
        elif len(refs) > 1 and not (pins.get(S) or pins.get(_norm(S))):
            wt = majority_record(refs, sm["files"], sw, S, a, logf, sm.get("preset", "map-ont"))
            if wt:
                warn(f"[{S}] {len(refs)} reference records and a region with no record named: "
                     f"the region is taken on {wt[0]}, the record most reads map to "
                     f"(write {wt[0]}:{region[0] + 1}-{region[1] + 1} to say so)")
    wt = wt or crispr_reference(refs, pins, S, res, guide, a)
    if not wt:
        return {"sample": S, "set": res["set"], "error": "no wild-type reference for this sample"}
    wname, wseq = wt
    # No guide (the customer did not use one) but a region they expect the change in: the window is
    # the region itself and there is no cut site. Everything after this line is the same either way.
    gi = LC.region_site(wseq, *region) if (region and not guide) else find_cut_checked(wseq, guide, a)
    if isinstance(gi, str):
        return {"sample": S, "set": res["set"], "target": wname, "error": gi}
    mm = tool("minimap2")
    rfa = sw / f"{safe(S)}_wt.fa"
    write_fasta(rfa, [(wname, wseq)])
    P = LC.profile_reads(rfa, wname, wseq, sm["files"], gi["cut"], a.crispr_window, a.threads, logf, mm,
                         preset=sm.get("preset", "map-ont"), lo=gi.get("lo"), hi=gi.get("hi"),
                         sub_min_q=a.sub_min_q if sm.get("preset") == "sr" else 0)
    if P is None:
        return {"sample": S, "set": res["set"], "target": wname, "error": "minimap2 failed"}
    out = P.result(dict(gi, guide=guide))
    out.update(sample=S, set=res["set"], target=wname, reference=wname, ref=wseq, short=sm.get("preset") == "sr")
    if out["reads_spanning"] < 100:
        out["note"] = (f"only {out['reads_spanning']} read(s) span the window — the percentages are "
                       "indicative")
    if out.get("sub_min_q") and out.get("pct_weak_bases", 0) >= LC.WEAK_WARN:
        warn(f"[{S}] {out['pct_weak_bases']:g}% of the bases in the window are under Q{out['sub_min_q']} and were not judged — "
             "a real substitution is underestimated; a lower quality limit counts more of them")
    if gi.get("mode") == "region":
        log(f"  [{S}] CRISPR: region {wname}:{gi['region'][0]}-{gi['region'][1]} (no guide), "
            f"{out['reads_spanning']} reads span it — {out['pct_indel']:.2f}% indel, "
            f"{out['pct_substitution']:.2f}% substitution")
        return out
    log(f"  [{S}] CRISPR: cut at {wname}:{gi['cut'] + 1} ({gi['strand']} strand, PAM {gi['pam']}"
        + ("" if gi["pam_ok"] else ", no PAM next to the guide") + f"), {out['reads_spanning']} reads span "
        f"±{a.crispr_window} bp — {out['pct_indel']:.2f}% indel, {out['pct_substitution']:.2f}% substitution")
    return out


def crispr_is_control(S: str, a) -> bool:
    named = {c.strip().lower() for c in re.split(r"[;,\n]+", getattr(a, "control", "") or "") if c.strip()}
    return S.lower() in named if named else LC.is_control(S)


def common_spec(spec: str, getter) -> str:
    """The guide every per-sample entry agrees on (or the job-wide one), '' if they differ."""
    default, per = LC.parse_per_sample(spec)
    if default:
        return getter(spec, "\x00no-such-sample")
    vals = {getter(spec, k) for k in per}
    return vals.pop() if len(vals) == 1 else ""


def common_region(spec: str):
    default, per = LC.split_region_spec(spec)
    if default:
        return LC.parse_region(LC._strip_record(default))
    vals = {LC.parse_region(LC._strip_record(v)) for v in per.values()}
    vals.discard(None)
    return vals.pop() if len(vals) == 1 else None


def find_cut_checked(wseq: str, guide: str, a):
    gi = LC.find_cut(wseq, guide, a.pam, a.cut_offset, a.pam_side)
    if not gi:
        return f"the guide {guide} is in neither strand of the wild-type sequence"
    if not gi["pam_ok"]:
        warn(f"guide {guide}: no {a.pam} PAM beside the protospacer (found '{gi['pam']}') — the cut site "
             "is used as given")
    if gi["hits"] > 1:
        warn(f"guide {guide} is in the wild-type sequence {gi['hits']} times (cut before "
             + ", ".join(str(x) for x in [gi["cut"] + 1] + gi["other_cuts"]) + ") — the first is used")
    return gi


def write_crispr_files(tgt: Path, S: str, c: dict, a=None) -> None:
    tgt.mkdir(parents=True, exist_ok=True)
    pos = LC.position_rows(c)
    alle = LC.allele_rows(c)
    df = LC.defs(getattr(a, "cut_offset", 3), getattr(a, "pam_side", "3prime"),
                 bool(c.get("short")), c.get("sub_min_q", 0))
    sp = c.get("reads_spanning") or 1
    ind = [[k, v, round(100.0 * v / sp, 3)] for k, v in c.get("net_size", []) if k != 0]
    write_xlsx(tgt / f"{safe(S)}_CRISPR_editing.xlsx", [
        ("Editing_Summary", LC.SUMMARY_COLS, [LC.summary_row(c)]),
        ("Per_Position", pos[0], pos[1:]),
        ("Alleles", alle[0], alle[1:]),
        ("Indel_Sizes", ["Net_length_change_bp", "Reads", "Percent_of_spanning_reads"], ind),
        ("Definitions", df[0], df[1:])])
    for suffix, svg in (("positions", LC.svg_positions(c)), ("nucleotides", LC.svg_nucleotides(c)),
                        ("indel_sizes", LC.svg_hist(c))):
        if svg:
            (tgt / f"{safe(S)}_CRISPR_{suffix}.svg").write_text(svg)


def kmer_contig(files: list, k: int = 31, cap: int = 120_000) -> str:
    """The amplicon assembled from short reads: the path of the most frequent k-mers, extended both ways
    while the next k-mer keeps >= 0.4 % of the seed's count (stops at a loop or the product's ends)."""
    cnt = Counter()
    n = 0
    for f in files:
        for _name, sq, _q, _h in read_fastq(f):
            n += 1
            if n > cap:
                break
            sq = sq.upper()
            for j in range(len(sq) - k + 1):
                km = sq[j:j + k]
                if "N" in km:
                    continue
                r = rc(km)
                cnt[km if km < r else r] += 1
    if not cnt:
        return ""

    def c(km):
        r = rc(km)
        return cnt.get(km if km < r else r, 0)
    seed = max(cnt, key=cnt.get)
    thr = max(3, cnt[seed] * 0.004)

    def extend(sq):
        seen = {sq[-k:]}
        while len(sq) < 50_000:
            last = sq[-k + 1:]
            best = max("ACGT", key=lambda b: c(last + b))
            if c(last + best) < thr or (last + best) in seen:
                break
            seen.add(last + best)
            sq += best
        return sq
    right = extend(seed)
    left = extend(rc(seed))
    return rc(left)[:-k] + right


def short_amplicon(S: str, sm: dict, a, sw: Path, logf: Path, refs: list, pins: dict, res: dict, n_reads: int) -> dict:
    """Short reads (Illumina / MGI): no read-length peak to work from. The amplicon is the wild-type
    reference region the reads cover (its pileup majority = the sample's consensus), or, without a
    reference, the amplicon assembled from the reads."""
    chrom = f"{S}_Amplicon_consensus"
    tr = {"target": "Amplicon", "expected": sm.get("raw_size") or "", "peak": 0, "assigned": n_reads,
          "of_size": n_reads, "flags": [], "chrom": chrom, "groups": []}
    cons = ""
    if refs:
        g = LC.guide_for(a.guide, S) if getattr(a, "crispr", "off") == "on" else ""
        wname, wseq = crispr_reference(refs, pins, S, res, g, a)
        rf = sw / f"{safe(S)}_wtfull.fa"
        write_fasta(rf, [(wname, wseq)])
        piles = align(rf, sm["files"], {wname: wseq}, a.threads, logf, preset="sr") or {}
        P = piles.get(wname)
        if P is not None and P.reads:
            dep = [P.depth(i) for i in range(len(wseq))]
            mx = max(dep)
            lo = next(i for i, d in enumerate(dep) if d >= max(3, 0.003 * mx)) if mx else 0
            hi = len(dep) - next(i for i, d in enumerate(reversed(dep)) if d >= max(3, 0.003 * mx)) if mx else len(dep)
            sub = wseq[lo:hi] if hi - lo >= 50 else wseq
            rf2 = sw / f"{safe(S)}_wtregion.fa"
            write_fasta(rf2, [("wt", sub)])
            p2 = (align(rf2, sm["files"], {"wt": sub}, a.threads, logf, preset="sr") or {}).get("wt")
            if p2 is not None and p2.reads:
                cons, _n = majority_consensus(p2)
                log(f"  [{S}] short reads: amplicon = {wname}:{lo + 1}-{hi} ({len(sub)} bp) covered by the reads; "
                    f"consensus {len(cons)} bp")
        if not cons:
            log(f"  [{S}] short reads did not map to the reference {wname} — the amplicon is assembled from the reads")
    if not cons:
        cons = kmer_contig(sm["files"])
        if cons:
            log(f"  [{S}] short reads: amplicon assembled from the reads ({len(cons)} bp)")
    if len(cons) < 50:
        tr["flags"].append(("NO_TARGET_READS", "Short reads: no amplicon could be built from the reads — no consensus."))
        return tr
    tr.update(consensus=cons, used=n_reads)
    return tr


def process_sample(st: dict, sm: dict, a, work: Path, out: Path, refs: list, pins: dict, th: dict, model: str,
                   anchors: dict) -> dict:
    S = sm["name"]
    sw = work / safe(st["name"]) / safe(S)
    sw.mkdir(parents=True, exist_ok=True)
    logf = sw / "tools.log"
    L = scan_lengths(sm["files"])
    res = {"set": st["name"], "sample": S, "species": sm["species"], "reads": len(L), "bases": sum(L),
           "median_len": statistics.median(L) if L else 0, "in_form": sm["in_form"], "targets": []}
    if not L:
        warn(f"[{st['name']}/{S}] no reads")
        res["error"] = "NO_READS"
        return res
    short = a.read_type == "short" or (a.read_type == "auto" and res["median_len"] < 400)
    sm["preset"] = "sr" if short else "map-ont"
    res["read_type"] = ("Short reads" + (", paired-end" if sm.get("paired") else "")) if short else "Nanopore"
    if short:
        log(f"  {S}: short reads (median {res['median_len']:.0f} bp" + (", read 1 + read 2" if sm.get("paired") else "")
            + ") — the amplicon from the reference / the reads, minimap2 -x sr")
        targets = []
    else:
        if not sm["sizes"]:
            log(f"  {S}: no PCR product size in the request form — the main read-length peak is used")
        targets = find_targets(L, sm["sizes"])
    nL = len(L)
    del L
    if targets:
        collect_target_reads(sm["files"], targets, a.min_q)
    final_refs = {}
    for t in targets:
        tname = t["name"]
        chrom = f"{S}_{tname}_consensus"
        tr = {"target": tname, "expected": t["expected"], "peak": t["peak"], "assigned": t["n_q"],
              "of_size": t["n_size"], "flags": [], "chrom": chrom}
        log(f"  [{S}] {tname}: read-length peak {t['peak']} bp, {t['n_size']} reads of that size, "
            f"{t['n_q']} with mean Q ≥ {a.min_q:g}" + (f" (consensus from {len(t['reads'])})" if t["n_q"] > len(t["reads"]) else ""))
        if len(t["reads"]) < 3:
            tr["flags"].append(("NO_TARGET_READS", f"{t['n_q']} reads of ~{t['peak']} bp with mean Q ≥ {a.min_q:g} — no consensus."))
            res["targets"].append(tr)
            continue
        base = safe(f"{S}_{tname}")
        cons, used = build_consensus(t["reads"], base, sw, a.threads, logf)
        if a.medaka != "off" and cons:
            cons = medaka_polish(cons, base, t["reads"], sw, a.threads, logf, model)
        # one orientation for every sample: the reference's when it has one, else the set's first consensus
        # of this target
        pr = pick_reference(cons, refs, pins.get(_norm(S), ""), sw, logf) if refs else None
        if pr and pr[4] == "-":
            cons = rc(cons)
        elif not pr:
            key = (st["name"], tname)
            if key in anchors and strand_vs(anchors[key], cons, sw, logf) == "-":
                cons = rc(cons)
            anchors.setdefault(key, cons)
        tr.update(consensus=cons, used=used)
        # sequence groups: near-identical clusters (≥ distinct_id, length within 2 %) are one group
        groups, n_clu = sequence_groups(t["reads"], base, sw, a.threads, logf, a.group_id,
                                        a.group_min_frac, a.group_min_reads)
        gl = []
        if len(groups) > 1:
            for gi, (gr, size) in enumerate(groups, 1):
                gc, _u = build_consensus(gr, f"{base}_G{gi}", sw, a.threads, logf, rounds=3)
                if gl and strand_vs(gl[0]["consensus"], gc, sw, logf) == "-":
                    gc = rc(gc)
                same = None
                for g in gl:
                    ide = identity(g["consensus"], gc, sw, logf)
                    ld = abs(len(gc) - len(g["consensus"])) / max(1, len(g["consensus"]))
                    if ide >= a.distinct_id and ld <= 0.02:
                        same = g
                        break
                if same:
                    same["reads"] += size
                    same["merged"] = same.get("merged", 1) + 1
                else:
                    gl.append({"group": f"G{len(gl) + 1}", "reads": size, "consensus": gc,
                               "identity": 100.0 if not gl else round(identity(gl[0]["consensus"], gc, sw, logf), 2)})
            for g in gl:
                g["fraction"] = round(100 * g["reads"] / max(1, n_clu), 1)
                g["distinct"] = True
        tr["groups"] = gl if len(gl) > 1 else []
        res["targets"].append(tr)
        final_refs[chrom] = cons
    if short:
        tr = short_amplicon(S, sm, a, sw, logf, refs, pins, res, nL)
        res["targets"].append(tr)
        if tr.get("consensus"):
            final_refs[tr["chrom"]] = tr["consensus"]
    # depth + per-position: ALL raw reads (the files as received) on every target consensus of the sample
    if final_refs:
        rf = sw / f"{safe(S)}_targets.fa"
        write_fasta(rf, list(final_refs.items()))
        piles = align(rf, sm["files"], final_refs, a.threads, logf, preset=sm["preset"]) or {}
        if not piles:
            warn(f"[{S}] remapping the reads failed — see {logf}")
        for tr in res["targets"]:
            P = piles.get(tr["chrom"])
            if not P:
                continue
            ds = depth_stats(P, th["depth"])
            tr["depth"] = {k: v for k, v in ds.items() if k != "_depths"}
            tr["mapped_reads"], tr["mapq20"] = P.reads, P.mapq20
            tr["per_position"] = per_position(P, tr["chrom"])
            # always (the population call uses them); written out in consensus / both mode
            tr["high"], tr["minor"] = call_variants(P, tr["chrom"], th)
            tr["mid_af"] = sum(1 for r in tr["high"] if 0.2 <= r["ALT_AF"] <= 0.8)
        del piles
    # reference mode: the reads on the reference region the consensus aligns to
    if a.variant_mode in ("reference", "both"):
        for tr in res["targets"]:
            if not tr.get("consensus"):
                continue
            pr = pick_reference(tr["consensus"], refs, pins.get(_norm(S), ""), sw, logf) if refs else None
            if not pr:
                tr["flags"].append(("REFERENCE_NOT_MATCHED", "The consensus aligned to no reference given."
                                    if refs else "Reference mode, but no reference was given."))
                continue
            rname, rseq, off, ide, strand, rlen = pr
            loc = f"{rname}:{off + 1}-{off + len(rseq)}"
            rfa = sw / f"{safe(S)}_{safe(tr['target'])}_ref.fa"
            write_fasta(rfa, [(loc, rseq)])
            tr["reference"] = {"name": rname, "region": loc, "offset": off, "identity": ide, "strand": strand,
                               "length": len(rseq), "ref_length": rlen}
            piles = align(rfa, sm["files"], {loc: rseq}, a.threads, logf, preset=sm["preset"])
            if not piles:
                warn(f"[{S}] reads on reference {rname}: minimap2 failed")
                continue
            P = piles[loc]
            hi, mi = call_variants(P, rname, th, offset=off)
            tr["ref_mut"] = [dict(r, CALL="Mutation (sample's sequence, ALT_AF ≥ 50 %)") for r in hi if r["ALT_AF"] >= 0.5]
            tr["ref_minor"] = [dict(r, CALL="Minor / mixed (ALT_AF < 50 %)") for r in hi if r["ALT_AF"] < 0.5] + \
                [dict(r, CALL="Low support") for r in mi]
            dsr = depth_stats(P, th["depth"])
            tr["reference"]["mean_depth"] = dsr["Mean_depth"]
            tr["reference"]["breadth_1x"] = dsr["Breadth_1x_percent"]
    # CRISPR/Cas editing at the cut site, against the wild-type (unedited) reference
    if getattr(a, "crispr", "off") == "on" and refs:
        g = LC.guide_for(a.guide, S)
        rg = None if g else LC.region_for(getattr(a, "crispr_region", ""), S)   # a guide wins if both
        if not g and not rg and crispr_is_control(S, a):
            # Per-sample regions ('E1=208-227; E2=208-227') leave the control without one, and then it
            # gives no background at all. When the edited samples share one site, so does the control.
            g = common_spec(a.guide, LC.guide_for)
            rg = None if g else common_region(getattr(a, "crispr_region", ""))
            if g or rg:
                log(f"  [{S}] control: measured at the same "
                    + (f"guide as the other samples" if g else f"region {rg[0] + 1}-{rg[1] + 1}"))
        if g and len([t for t in res["targets"] if t.get("consensus")]) > 1:
            warn(f"[{S}] {len(res['targets'])} PCR targets but one guide: the CRISPR analysis is done "
                 "once, on the wild-type record that holds the guide")
        if not g and not rg:
            warn(f"[{S}] CRISPR analysis: no guide and no region for this sample")
        else:
            try:
                res["crispr"] = crispr_sample(S, sm, res, a, refs, pins, sw, logf, g, region=rg)
            except Exception as e:
                warn(f"[{S}] CRISPR analysis failed: {e}")
                res["crispr"] = {"sample": S, "set": res["set"], "error": str(e)}
    # QC / population
    for tr in res["targets"]:
        if not tr.get("consensus"):
            tr.update(population="—", status="NOT PASS", qc="REVIEW")
            continue
        d = tr.get("depth") or {}
        mean = d.get("Mean_depth", 0)
        tr["status"] = d.get("100x_Status", "NOT PASS")
        if mean < th["depth"]:
            tr["flags"].append(("DEPTH_BELOW_100X", f"Target mean depth {mean:.2f}x is below the {th['depth']:g}x threshold."))
        if tr["assigned"] < 20:
            tr["flags"].append(("LOW_ASSIGNED_READ_SUPPORT", f"{tr['assigned']} target-size reads built the consensus."))
        try:
            lo, hi = [float(x) for x in str(tr["expected"]).split("-")] if "-" in str(tr["expected"]) \
                else (float(tr["expected"]), float(tr["expected"]))
            mid = (lo + hi) / 2
            dev = abs(len(tr["consensus"]) - mid) / mid * 100
            if dev > 15 and not (lo <= len(tr["consensus"]) <= hi):
                tr["flags"].append(("SIZE_DEVIATION_REVIEW", f"Expected target={tr['expected']}; consensus="
                                    f"{len(tr['consensus'])} bp; absolute deviation={dev:.1f}%."))
        except ValueError:
            pass
        if mean >= th["depth"] and d.get("Breadth_100x_percent", 100) < 80:
            tr["flags"].append(("COVERAGE_UNEVEN_REVIEW", f"Only {d.get('Breadth_100x_percent')}% of positions ≥ {th['depth']:g}x."))
        if len(tr.get("groups") or []) >= 2:
            tr["population"] = "Multiple distinct sequence groups"
        elif tr.get("mid_af", 0) >= 1:
            tr["population"] = "Possible mixed population - review"
            tr["flags"].append(("POPULATION_REVIEW", f"{tr['mid_af']} high-confidence allele(s) at 20-80 % in one "
                                "sequence group: a mixture or a heterozygous position; distinct populations were "
                                "not resolved."))
        else:
            tr["population"] = "Single sequence group"
        tr["qc"] = "REVIEW" if tr["flags"] else "CLEAR"
    return res


# ── delivery (V10.4 layout) ──────────────────────────────────────────────────
def all_short(results: list, a=None) -> bool:
    """Every sample was short reads: nothing in the delivery may speak of Nanopore reads then."""
    if getattr(a, "read_type", "") == "short":
        return True
    kinds = [str(r.get("read_type", "")) for r in results if r.get("read_type")]
    return bool(kinds) and all(k.startswith("Short") for k in kinds)


README = """LONG-LENGTH PCR SEQUENCING (Oxford Nanopore) - RESULT GUIDE
=========================================================
NextGen-Amplicon {ver} · {date}

FOLDERS
  LongPCR_Final_Summary_{thr}x.xlsx  all sets: Summary, QC_Review, Definitions
  <Set>/<Set>_Summary.xlsx           one set
  <Set>/<Sample>/
     <Sample>_fastQ.fastq.gz        the reads as received
     <Sample>_Fasta.fasta           final target consensus (one record per PCR target)
     <Sample>_Depth.xlsx            depth summary and A/T/C/G/DEL/INS per position
     <Sample>_variants.xlsx         alleles against the sample's own consensus (consensus mode)
     <Sample>_mutations_vs_reference.xlsx / .vcf   mutations against the reference (reference mode)
     <Sample>_Sequence_Groups.xlsx / .fasta        when more than one sequence group was found
  Short reads (Illumina / MGI, read 1 + read 2 = one sample) are handled too: the amplicon comes from the
  wild-type reference the reads cover, or is assembled from the reads.
     <Sample>_CRISPR_editing.xlsx                  % insertion / deletion / substitution at the cut site
     <Sample>_CRISPR_*.svg                         the same as figures (open in a browser)

KEY POINTS
  100x_Status: PASS when the target's mean depth (all raw reads remapped) >= {thr}x.
  Variants: SNP, INS and DEL. High-confidence: depth >= {md}x, ALT >= {ma} reads, ALT_AF >= {af};
  indels also on both strands, ALT_AF >= {iaf} and not in a homopolymer run >= {hp}.
  Minor alleles are sensitive and include Nanopore sequencing noise.
  Consensus mode: REF is the sample's consensus base (within-sample variation, mixtures).
  Reference mode: REF is the reference / wild type; 'Mutations' are differences with ALT_AF >= 50 %.
Every workbook ends with a Definitions sheet.
"""


def write_sample_files(tgt: Path, st: dict, sm: dict, res: dict, a, th: dict) -> None:
    S = res["sample"]
    tgt.mkdir(parents=True, exist_ok=True)
    # reads as received (one file, gzipped)
    dst = tgt / f"{safe(S)}_fastQ.fastq.gz"
    if len(sm["files"]) == 1 and str(sm["files"][0]).endswith(".gz"):
        shutil.copyfile(sm["files"][0], dst)          # as received
    else:
        with gzip.open(dst, "wb", compresslevel=5) as out_fh:
            for f in sm["files"]:
                with (gzip.open(f, "rb") if str(f).endswith(".gz") else open(f, "rb")) as fh:
                    shutil.copyfileobj(fh, out_fh, 8 << 20)
    good = [t for t in res["targets"] if t.get("consensus")]
    if good:
        write_fasta(tgt / f"{safe(S)}_Fasta.fasta", [(t["chrom"], t["consensus"]) for t in good], 70)
        dsum = [[t["chrom"]] + [t["depth"].get(k, "") for k in ("Length_bp", "Mean_depth", "Median_depth", "Min_depth",
                                                                "Max_depth", "Breadth_1x_percent", "Breadth_10x_percent",
                                                                "Breadth_100x_percent", "100x_Status")]
                for t in good if t.get("depth")]
        per = [r for t in good for r in t.get("per_position", [])]
        write_xlsx(tgt / f"{safe(S)}_Depth.xlsx", [
            ("Depth_Summary", ["Target", "Length_bp", "Mean_depth", "Median_depth", "Min_depth", "Max_depth",
                               "Breadth_1x_percent", "Breadth_10x_percent", f"Breadth_{th['depth']:g}x_percent",
                               "100x_Status"], dsum),
            ("Depth_Per_Position", ["SeqID", "pos", "A", "T", "C", "G", "DEL", "INS_after", "depth", "allele", "ratio"], per),
            ("Definitions", ["Item", "Definition"], defs_depth(th))])
        if a.variant_mode in ("consensus", "both"):
            hi = [[r.get(k, "") for k in VAR_HEAD] for t in good for r in t.get("high", [])]
            mi = [[r.get(k, "") for k in MINOR_HEAD] for t in good for r in t.get("minor", [])]
            write_xlsx(tgt / f"{safe(S)}_variants.xlsx", [("HighConf_Alleles", VAR_HEAD, hi),
                                                          ("Minor_Alleles", MINOR_HEAD, mi),
                                                          ("Definitions", ["Item", "Definition"], defs_variants(th))])
        if a.variant_mode in ("reference", "both"):
            rt = [t for t in good if t.get("reference")]
            if rt:
                head = ["TARGET", "CALL"] + VAR_HEAD
                mut = [[t["target"], r["CALL"]] + [r.get(k, "") for k in VAR_HEAD] for t in rt for r in t.get("ref_mut", [])]
                mnr = [[t["target"], r["CALL"]] + [r.get(k, "") for k in VAR_HEAD] for t in rt for r in t.get("ref_minor", [])]
                cov = [[t["target"], t["reference"]["name"], t["reference"]["region"], t["reference"]["strand"],
                        t["reference"]["identity"], t["reference"].get("mean_depth", ""),
                        t["reference"].get("breadth_1x", ""), len(t.get("ref_mut", []))] for t in rt]
                write_xlsx(tgt / f"{safe(S)}_mutations_vs_reference.xlsx", [
                    ("Mutations", head, mut), ("Minor_vs_reference", head, mnr),
                    ("Reference", ["Target", "Reference", "Region", "Strand", "Identity_percent", "Mean_depth",
                                   "Breadth_1x_percent", "Mutations"], cov),
                    ("Definitions", ["Item", "Definition"], defs_variants(th))])
                for t in rt:
                    write_vcf(tgt / f"{safe(S)}_{safe(t['target'])}_vs_reference.vcf",
                              [r for r in t.get("ref_mut", []) + t.get("ref_minor", []) if r["CALL"] != "Low support"],
                              t["reference"]["name"], t["reference"].get("ref_length") or
                              t["reference"]["offset"] + t["reference"]["length"], S)
        multi = [t for t in good if t.get("population", "").startswith(("Multiple", "Possible"))]
        if multi:
            rows = []
            for t in multi:
                for g in t.get("groups") or []:
                    rows.append([t["target"], g["group"], "Distinct" if g.get("distinct") else "Near-identical to G1",
                                 len(g["consensus"]), g["reads"], g.get("fraction", ""), g.get("identity", ""),
                                 t["population"]])
                if not t.get("groups"):
                    rows.append([t["target"], "—", "", len(t["consensus"]), t["assigned"], 100, "",
                                 f"{t['population']} ({t.get('mid_af', 0)} high-confidence allele(s) at 20-80 %)"])
            write_xlsx(tgt / f"{safe(S)}_Sequence_Groups.xlsx", [
                ("Sequence_Groups", ["Target", "Sequence_Group", "Group_Status", "Consensus_Length_bp", "Read_Support",
                                     "Read_Fraction_percent", "Identity_to_G1_percent", "Interpretation"], rows),
                ("Definitions", ["Item", "Definition"],
                 [["Sequence_Group", "A sequence population within one PCR target (not another target)."],
                  ["Group_Status", "Distinct: < identity threshold or ≥ 2 % length difference to G1."],
                  ["Read_Fraction_percent", "Share of the clustered target reads in the group."]])])
            dist = [(f"{t['chrom']}_{g['group']}", g["consensus"]) for t in multi for g in t.get("groups") or []
                    if g.get("distinct")]
            if len(dist) >= 2:
                write_fasta(tgt / f"{safe(S)}_Sequence_Groups.fasta", dist, 70)


def summary_rows(results: list, a) -> tuple:
    rows, qc = [], []
    ref = a.variant_mode in ("reference", "both")
    for r in results:
        if not r.get("targets"):
            why = r.get("error") or "NO_READS"
            det = "No reads in the FASTQ." if why == "NO_READS" else f"The analysis failed: {why}"
            row = [r["set"], r["sample"], "—", "", 0, 0, 0, "NOT PASS", "—", "REVIEW", det]
            rows.append(row + (["", "", ""] if ref else []))
            qc.append([r["set"], r["sample"], "—", "NOT PASS", "NO_READS" if why == "NO_READS" else "ERROR", det])
            continue
        for t in r["targets"]:
            d = t.get("depth") or {}
            note = "; ".join(x[1] for x in t["flags"]) or "No additional QC concern detected."
            row = [r["set"], r["sample"], t["target"], t["expected"], len(t.get("consensus") or ""),
                   d.get("Mean_depth", 0), d.get("Breadth_100x_percent", 0), t.get("status", "NOT PASS"),
                   t.get("population", "—"), t.get("qc", "REVIEW"), note]
            if ref:
                rf = t.get("reference") or {}
                row += [rf.get("name", ""), rf.get("identity", ""), len(t.get("ref_mut", [])) if rf else ""]
            rows.append(row)
            for fl, det in t["flags"]:
                qc.append([r["set"], r["sample"], t["target"], t.get("status", "NOT PASS"), fl, det])
    head = ["Set", "Sample", "Target", "Expected_Target_bp", "Consensus_Length_bp", "Mean_depth_x",
            "Breadth_100x_percent", "100x_Status", "Population_Status", "QC_Status", "QC_Note"]
    if ref:
        head += ["Reference", "Identity_to_reference_percent", "Mutations_vs_reference"]
    return head, rows, qc


def write_summary(p: Path, results: list, a, th: dict):
    head, rows, qc = summary_rows(results, a)
    sheets = [("Summary", head, rows),
              ("QC_Review", ["Set", "Sample", "Target", "100x_Status", "QC_Flag", "Detail"], qc)]
    cr = [r["crispr"] for r in results if r.get("crispr") and not r["crispr"].get("error")]
    if cr:
        sheets.append(("CRISPR_Editing", LC.SUMMARY_COLS, [LC.summary_row(c) for c in cr]))
        df = LC.defs(getattr(a, "cut_offset", 3), getattr(a, "pam_side", "3prime"),
                     all(c.get("short") for c in cr), max(c.get("sub_min_q", 0) for c in cr))
        if any(c.get("short") for c in cr) and not all(c.get("short") for c in cr):
            df = df + [["Note (short reads)", LC.defs(short=True, sub_min_q=max(c.get("sub_min_q", 0) for c in cr))[-1][1]]]
        sheets.append(("CRISPR_Definitions", df[0], df[1:]))
    sheets.append(("Definitions", ["Item", "Definition"], defs_summary(th)))
    write_xlsx(p, sheets)


def html_report(results: list, a, th: dict, job: str) -> str:
    e = html.escape
    head, rows, qc = summary_rows(results, a)
    short = all_short(results, a)
    css = ("body{font-family:Sarabun,Arial,sans-serif;font-size:10pt;color:#1d2433;margin:18mm}"
           "h1{font-size:17pt;color:#0f5f63}h2{font-size:13pt;color:#0f5f63;border-bottom:1px solid #cfe0e1}"
           "table{border-collapse:collapse;width:100%;margin:6px 0 12px;font-size:8.6pt}"
           "th,td{border:1px solid #cfd8dc;padding:3px 5px;text-align:left}.w{overflow-wrap:anywhere}.n{white-space:nowrap}th{background:#e8f1f2}"
           ".pass{color:#0a7d34;font-weight:700}.fail{color:#b42318;font-weight:700}.m{color:#5b6475}"
           "svg{max-width:100%;height:auto;display:block;margin:0 0 8px}ul.m{padding-left:16px}"
           # the page has margins of its own: with the body's on top of them the tables and figures ran off the paper
           "@media print{body{margin:0}table{font-size:7.2pt}th,td{padding:2px 3px}h1,h2,h3{break-after:avoid}"
           "tr,svg{break-inside:avoid}}")
    o = [f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{e(job)}</title><style>{css}</style></head><body>",
         f"<h1>{'PCR amplicon' if short else 'Long-read PCR'} sequencing report</h1><p class='m'>{e(job)} · NextGen-Amplicon {VERSION} · "
         f"{datetime.now():%d %B %Y}</p>",
         "<h2>1. Methods</h2><p>"
         + ("Short reads (Illumina / MGI, paired-end) of each sample were mapped with minimap2 (-x sr), read 1 and read 2 "
            "taken as one sample. The amplicon is the region of the wild-type reference the reads cover (or, without a "
            "reference, the amplicon assembled from the reads), and the sample's consensus is the read pileup majority on "
            f"it. All reads were remapped to the consensus for depth; {th['depth']:g}x status is the mean depth. "
            if short else
            "Oxford Nanopore reads of each sample were grouped by PCR target from the read-length "
            "peak near the wet-lab product size; the target consensus was built from the best-quality read at the peak "
            "and refined by pileup majority (minimap2)"
            + (", then polished with medaka" if a.medaka != "off" else "") + ". All raw reads were remapped to the "
            f"consensus for depth; {th['depth']:g}x status is the mean depth. Sequence groups: vsearch clusters "
            f"({a.group_id:.2f} identity) with ≥ {a.group_min_frac:.0%} of the reads. ")
         + "Variants (SNP, INS, DEL) were "
         f"counted from the alignments: high-confidence at depth ≥ {th['min_depth']}x, ALT ≥ {th['min_alt']} reads, "
         f"ALT_AF ≥ {th['min_af']:.0%}; indels also on both strands, ALT_AF ≥ {th['indel_min_af']:.0%} and outside "
         f"homopolymer runs ≥ {th['hp_max']}."
         + {"consensus": " Variants are reported against each sample's own consensus.",
            "reference": " Mutations are reported against the reference sequence(s) given.",
            "both": " Variants are reported against each sample's own consensus and mutations against the "
                    "reference sequence(s) given."}[a.variant_mode] + "</p>",
         "<h2>2. Summary</h2><table><tr>" + "".join(f"<th>{e(h)}</th>" for h in head) + "</tr>"]
    shorts = [r["sample"] for r in results if str(r.get("read_type", "")).startswith("Short")]
    if shorts and not short:
        o.insert(len(o) - 1, "<p><b>Short-read samples</b> (" + e(", ".join(shorts)) + "): Illumina / MGI reads, read 1 and "
                 "read 2 taken as one sample. With no full-length reads to group, the amplicon is the region of the "
                 "wild-type reference the reads cover (or, without a reference, the amplicon assembled from the "
                 "reads); the sample's consensus is the read pileup majority on it, and every alignment used "
                 "minimap2 -x sr. In the CRISPR analysis a DNA fragment whose two reads both span the window is "
                 "counted once.</p>")
    # columns that say nothing are left out of the page (the workbook has them all), and long names may wrap
    same = {h: str(rows[0][i]) for i, h in enumerate(head) if h in ("Set", "Target", "Reference") and rows
            and len({r[i] for r in rows}) == 1}
    keep = [i for i, h in enumerate(head) if h not in same and not (h == "Expected_Target_bp" and not any(r[i] for r in rows))]
    wrap = lambda x: e(str(x)).replace("_", "_<wbr>")
    # a short name stays on one line; only a long one may break anywhere
    cell = lambda x: f" class='{'n' if len(str(x)) <= 26 else 'w'}'"
    name = lambda x: e(str(x)) if len(str(x)) <= 26 else wrap(x)
    head, rows = [head[i] for i in keep], [[r[i] for i in keep] for r in rows]
    o[-1] = "<h2>2. Summary</h2>" + ("<p class='m'>" + " · ".join(f"{h}: {e(v)}" for h, v in same.items() if v) + "</p>"
                                     if any(same.values()) else "") + "<table><tr>" + "".join(f"<th>{wrap(h)}</th>" for h in head) + "</tr>"
    for r in rows:
        cells = []
        for h, v in zip(head, r):
            v = f"{v:,.1f}" if isinstance(v, float) else v
            cls = (" class='pass'" if v == "PASS" else " class='fail'" if v == "NOT PASS" else
                   cell(v) if h in ("Sample", "Reference", "Set") else "")
            cells.append(f"<td{cls}>{name(v) if h in ('Sample', 'Reference', 'Set') else wrap(v)}</td>")
        o.append("<tr>" + "".join(cells) + "</tr>")
    o.append("</table>")
    if qc:
        o.append("<h2>3. QC review</h2><table><tr><th>Set</th><th>Sample</th><th>Target</th><th>Status</th>"
                 "<th>Flag</th><th>Detail</th></tr>" + "".join(
                     "<tr>" + "".join(f"<td{cell(x) if k < 3 else ''}>{name(x) if k < 3 else wrap(x)}</td>" for k, x in enumerate(q)) + "</tr>" for q in qc) + "</table>")
    sec = 4 if qc else 3
    if a.variant_mode in ("reference", "both"):
        o.append(f"<h2>{sec}. Mutations against the reference</h2>")
        sec += 1
        any_ = False
        for r in results:
            for t in r["targets"]:
                if not t.get("reference"):
                    continue
                any_ = True
                rf = t["reference"]
                o.append(f"<p><b>{e(r['sample'])}</b> · {e(t['target'])} — {e(rf['region'])} "
                         f"({rf['identity']} % identity, strand {e(rf['strand'])}): {len(t.get('ref_mut', []))} mutation(s)</p>")
                if t.get("ref_mut"):
                    o.append("<table><tr><th>POS</th><th>TYPE</th><th>REF</th><th>ALT</th><th>DEPTH</th><th>ALT_AF</th>"
                             "<th>FWD/REV</th></tr>" + "".join(
                                 f"<tr><td>{m['POS']}</td><td>{m['TYPE']}</td><td>{e(m['REF'][:30])}</td><td>{e(m['ALT'][:30])}</td>"
                                 f"<td>{m['DEPTH']}</td><td>{m['ALT_AF']:.3f}</td><td>{m['ALT_FWD']}/{m['ALT_REV']}</td></tr>"
                                 for m in t["ref_mut"][:200]) + "</table>")
        if not any_:
            o.append("<p>No consensus aligned to a reference.</p>")
    if a.variant_mode in ("consensus", "both"):
        o.append(f"<h2>{sec}. High-confidence alleles against each consensus</h2><table><tr><th>Sample</th><th>Target</th>"
                 "<th>SNP</th><th>INS</th><th>DEL</th><th>Minor alleles</th></tr>")
        for r in results:
            for t in r["targets"]:
                c = t.get("n_types") or Counter(x["TYPE"] for x in t.get("high", []))
                nm = t.get("n_minor", len(t.get("minor", [])))
                o.append(f"<tr><td{cell(r['sample'])}>{name(r['sample'])}</td><td>{e(t['target'])}</td><td>{c.get('SNP', 0)}</td>"
                         f"<td>{c.get('INS', 0)}</td><td>{c.get('DEL', 0)}</td><td>{nm}</td></tr>")
        o.append("</table>")
        if any(r.get("crispr") and not r["crispr"].get("error") for r in results):
            o.append("<p class='m'>This table compares each sample with itself: a change that most of its reads carry is in "
                     "its consensus and is not listed here. The comparison with the wild type is the next section.</p>")
        sec += 1
    cr = [r["crispr"] for r in results if r.get("crispr")]
    ok = [c for c in cr if not c.get("error")]
    if cr:
        o.append(f"<h2>{sec}. CRISPR/Cas editing against the wild-type sequence</h2>")
        sec += 1
        side = ("5\u2032 of the PAM" if a.pam_side == "3prime" else
                "into the protospacer from the PAM end")
        n_reg = [c for c in ok if c.get("mode") == "region"]
        n_gd = [c for c in ok if c.get("mode") != "region"]
        regs = sorted({f"{c['window_start']}-{c['window_end']}" for c in n_reg})
        g_txt = (f"for the samples made with a guide, the cut site is {a.cut_offset} bp {side} of the guide "
                 f"({e(a.pam)}) and the quantification window is \u00b1{a.crispr_window} bp around it")
        r_txt = (f"for the samples made without a guide RNA there is no cut site, and the window is the "
                 f"reference region given for the expected modification ({', '.join(regs)}, 1-based, both "
                 f"ends included)")
        if n_reg and n_gd:
            where = g_txt + "; " + r_txt + ". "
        elif n_reg:
            where = r_txt.replace("for the samples made without a guide RNA there is", "no guide RNA was "
                                  "used for these samples, so there is") + ". "
        else:
            where = g_txt.replace("for the samples made with a guide, the", "the") + ". "
        where += ("Every read that spans the window was compared with the wild type and counted as an "
                  "insertion, a deletion, a substitution or unmodified. In ")
        o.append(f"<p>All reads of each sample were mapped to the unedited (wild-type) sequence; " + where +
                 "the table a read with more than one kind of event is counted in each, so the columns can "
                 "add up to more than 100 %; in the figures each read is drawn in one class only "
                 "(deletion before insertion before substitution), so a bar is exactly 100 %. Every "
                 "percentage is of the reads that span the window."
                 + (" A DNA fragment whose two reads both span the window is counted once." if short else "")
                 + "".join(f" In the short-read samples a substitution is counted only at a base of quality ≥ Q{q} (an "
                           f"expected error of 1 in {round(10 ** (q / 10)):,} or less); a mismatch at a weaker base is taken as a "
                           "sequencing error. The value with every base is in the notes under the table."
                           for q in sorted({c["sub_min_q"] for c in ok if c.get("sub_min_q")})) + "</p>")
        if ok:
            o.append(LC.svg_stacked(ok))
            edited = [c for c in ok if not c.get("is_control") and c.get("control_sample")]
            if edited:
                o.append(f"<p class='m'>{'Reads' if short else 'Nanopore reads'} carry base-calling error, so part of the raw percentage "
                         "is not editing. The next figure subtracts the unedited control sample.</p>")
                o.append(LC.svg_stacked(edited, corrected=True))
            any_region = any(c.get("mode") == "region" for c in ok)
            many_wt = len({c.get("reference", "") for c in ok}) > 1
            if not many_wt:
                o.append(f"<p class='m'>Wild type: {e(str(ok[0].get('reference', '')))}</p>")
            o.append("<table><tr><th>Sample</th>" + ("<th>Wild type</th>" if many_wt else "")
                     + ("<th>Cut / region</th>" if any_region else "<th>Cut</th>") + "<th>Reads aligned</th>"
                     "<th>Reads in window</th><th>% insertion</th><th>% deletion</th><th>% substitution</th>"
                     "<th>% indel</th><th>% unmodified</th><th>Control-corrected % indel</th></tr>")
            dash = "\u2014"
            for c in ok:
                o.append(f"<tr><td{cell(c['sample'])}>{name(c['sample'])}" + (" <span class='m'>(control)</span>" if c.get("is_control") else "")
                         + "</td>" + (f"<td>{wrap(c.get('reference', ''))}</td>" if many_wt else "")
                         + f"<td>{LC.window_label(c) if c.get('mode') == 'region' else c['cut'] + 1}</td>"
                         f"<td>{c['reads_aligned']:,}</td><td>{c['reads_spanning']:,}</td>"
                         f"<td>{c['pct_insertion']:.2f}</td>"
                         f"<td>{c['pct_deletion']:.2f}</td><td>{c['pct_substitution']:.2f}</td>"
                         f"<td>{c['pct_indel']:.2f}</td><td>{c['pct_unmodified']:.2f}</td>"
                         f"<td>{c.get('corrected_pct_indel', dash)}</td></tr>")
            o.append("</table>")
            notes = [(c["sample"], LC.note_of(c)) for c in ok if LC.note_of(c)]
            if notes:
                o.append("<p class='m'>Notes</p><ul class='m'>" + "".join(f"<li><b>{wrap(s)}</b>: {e(n)}</li>" for s, n in notes) + "</ul>")
            for c in ok:
                g = c.get("guide") or {}
                if c.get("mode") == "region":
                    head = (f"no guide — region {c['window_start']}-{c['window_end']} of the wild type, ")
                else:
                    head = (f"guide {e(g.get('guide', ''))} ({e(g.get('strand', ''))} strand), "
                            f"PAM {e(g.get('pam', ''))}"
                            + ("" if g.get("pam_ok", True) else " — no PAM next to the protospacer")
                            + f", cut before position {c['cut'] + 1}, window {c['window_start']}-{c['window_end']}, ")
                o.append(f"<h3>{e(c['sample'])}</h3><p class='m'>" + head +
                         f"wild type in the window {e(c['wt_window'])}"
                         + (f" · control {e(str(c.get('control_sample')))}" if c.get("control_sample") else "")
                         + "</p>")
                for k in ("fig_positions", "fig_nucleotides", "fig_indel"):
                    if c.get(k):
                        o.append(c[k])
                if c.get("alleles"):
                    o.append("<table><tr><th>Allele in the window</th><th>Type</th><th>Reads</th><th>%</th></tr>"
                             + "".join(f"<tr><td style='font-family:monospace'>{e(x['allele'])}</td>"
                                       f"<td>{e(x['type'])}</td><td>{x['reads']:,}</td><td>{x['percent']:.2f}</td></tr>"
                                       for x in c["alleles"]) + "</table>")
        for c in cr:
            if c.get("error"):
                o.append(f"<p class='fail'>{e(c['sample'])}: the CRISPR analysis was not done — {e(c['error'])}</p>")
    o.append("<p class='m'>REF in consensus mode is the sample's own consensus base, not an external wild type. "
             f"Minor alleles include {'sequencing' if short else 'Nanopore'} noise; indels in homopolymer runs are flagged.</p></body></html>")
    return "".join(o)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="ONT Long-PCR target sequencing")
    ap.add_argument("--input", required=True)
    ap.add_argument("--sample_names", default="", help='JSON {"name from the files": "name to use"}')
    ap.add_argument("--output", required=True)
    ap.add_argument("--work_dir", default="")
    ap.add_argument("--job_name", default="LongPCR")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--depth_threshold", type=float, default=100)
    ap.add_argument("--min_q", type=float, default=10)
    ap.add_argument("--variant_mode", default="consensus", choices=["consensus", "reference", "both"])
    ap.add_argument("--references", default="", help="accessions: 'ACC, ACC' or 'Sample=ACC; …'; a reference FASTA "
                    "in the upload (file name with 'ref') is used too")
    ap.add_argument("--medaka", default="auto", choices=["auto", "on", "off"])
    ap.add_argument("--sub_min_q", type=int, default=30, help="short reads: base quality a substitution needs to be "
                    "counted in the CRISPR analysis (0 = every base)")
    ap.add_argument("--min_depth", type=int, default=20)
    ap.add_argument("--min_alt", type=int, default=5)
    ap.add_argument("--min_af", type=float, default=0.10)
    ap.add_argument("--indel_min_af", type=float, default=0.20)
    ap.add_argument("--hp_max", type=int, default=5)
    ap.add_argument("--minor_alt", type=int, default=2)
    ap.add_argument("--minor_min_af", type=float, default=0.01, help="minor alleles: ALT_AF floor (noise)")
    ap.add_argument("--min_strand", type=float, default=0.15,
                    help="high-confidence alleles: the smaller strand's share of the ALT reads")
    ap.add_argument("--group_id", type=float, default=0.96)
    ap.add_argument("--group_min_frac", type=float, default=0.10)
    ap.add_argument("--group_min_reads", type=int, default=20)
    ap.add_argument("--distinct_id", type=float, default=99.0)
    ap.add_argument("--read_type", default="auto", choices=["auto", "ont", "short"],
                    help="auto: short reads (median < 400 bp, e.g. Illumina / MGI 2x150) or Nanopore, per sample")
    ap.add_argument("--crispr", default="auto", choices=["auto", "on", "off"],
                    help="CRISPR editing at the cut site; auto = on when a guide is given")
    ap.add_argument("--guide", default="", help="protospacer (guide) 20 nt: one for the job, or "
                    "'Sample=ACGT…; Sample=ACGT…'")
    ap.add_argument("--pam", default="NGG")
    ap.add_argument("--pam_side", default="3prime", choices=["3prime", "5prime"],
                    help="3prime: PAM after the protospacer (Cas9); 5prime: before it (Cas12a)")
    ap.add_argument("--cut_offset", type=int, default=3, help="cut this many bp from the PAM end of the protospacer "
                    "(SpCas9: 3; Cas12a with --pam_side 5prime: about 18)")
    ap.add_argument("--crispr_window", type=int, default=10, help="quantification window: ± bp around the cut")
    ap.add_argument("--crispr_region", default="", help="no guide: the reference region to quantify, "
                    "1-based, both ends included — '160-180', or 'Sample=160-180; Sample=…'")
    ap.add_argument("--control", default="", help="unedited control sample name(s); empty = found by name "
                    "(WT, control, unedited …)")
    ap.add_argument("--ref_cache", default=str(Path.home() / ".ngamp_lpcr_refs"))
    ap.add_argument("--app_version", default="")
    a = ap.parse_args(argv)
    if a.crispr == "auto":
        a.crispr = "on" if ((a.guide or "").strip() or (a.crispr_region or "").strip()) else "off"
    a.crispr_window = max(1, min(500, int(a.crispr_window)))
    t0 = time.time()
    inp, out = Path(a.input), Path(a.output)
    work = Path(a.work_dir) if a.work_dir else inp / "_lpcr_work"
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    th = {"depth": a.depth_threshold, "min_depth": a.min_depth, "min_alt": a.min_alt, "min_af": a.min_af,
          "indel_min_af": a.indel_min_af, "hp_max": a.hp_max, "minor_alt": a.minor_alt,
          "minor_min_af": a.minor_min_af, "min_strand": a.min_strand}
    log("=" * 70)
    log(f"  NextGen-Amplicon ONT Long-PCR target sequencing {VERSION} (app {a.app_version})")
    log("=" * 70)
    progress(2, "Reading the request forms and the reads")
    for t in ("minimap2",):
        if not tool(t):
            log(f"ERROR: {t} not found — install the WGS tools (setup_wgs.sh)")
            return 2
    if not tool("vsearch"):
        warn("vsearch not found — sequence groups are not resolved")
    sets = discover(inp, a.job_name)
    if a.sample_names:
        try:
            rename_samples(sets, json.loads(a.sample_names))
        except (ValueError, AttributeError) as ex:
            warn(f"--sample_names unreadable ({ex}) — the names of the files are used")
    if not sets:
        log("ERROR: no FASTQ files in the upload")
        return 2
    for st in sets:
        log(f"  set {st['name']}: {len(st['samples'])} sample(s)"
            + (f", request form {st['form']}" if st["form"] else " — no request form (sizes from the reads)"))
    refs, pins = ([], {})
    if a.variant_mode in ("reference", "both") or a.crispr == "on":
        refs, pins = load_references(a.references, inp, Path(a.ref_cache))
        log(f"  references: {', '.join(n for n, _s in refs) or 'none'}")
        if not refs:
            warn("reference mode, but no reference sequence could be read — paste the sequence, give accessions or a FASTA "
                 "whose file name contains 'ref'")
    if a.crispr == "on" and not refs:
        warn("CRISPR analysis needs the unedited (wild-type) sequence: paste it, give an accession or a FASTA whose "
             "file name contains 'ref', 'wt' or 'wild' — the analysis is skipped")
        a.crispr = "off"
    if a.crispr == "on" and (a.guide or "").strip():
        gd, gp = LC.parse_per_sample(a.guide)
        log(f"  CRISPR: guide {gd or '(per sample)'}" + (f", {len(gp)} per-sample guide(s)" if gp else "")
            + f", PAM {a.pam}, cut {a.cut_offset} bp 5' of the PAM, window ±{a.crispr_window} bp")
    if a.crispr == "on" and (a.crispr_region or "").strip():
        rd, rp = LC.split_region_spec(a.crispr_region)
        for b in LC.region_problems(a.crispr_region):
            warn(f"CRISPR region {b} cannot be used — write it as 160-180; samples without a readable "
                 "region are skipped")
        log(f"  CRISPR: region {rd or '(per sample)'}"
            + (f", {len(rp)} per-sample region(s)" if rp else "")
            + " (1-based, both ends included) for samples with no guide")
    model = ""
    if a.medaka != "off":
        first = next((sm["files"] for st in sets for sm in st["samples"]), [])
        model = basecall_model(first)
        if not tool("medaka_consensus"):
            if a.medaka == "on":
                warn("medaka not installed — consensus without medaka polishing")
            a.medaka = "off"
        else:
            log(f"  medaka polishing: model {model_for_medaka(model) or 'default'} (reads: {model or 'unknown'})")
    results, anchors = [], {}
    (out / "logs").mkdir(exist_ok=True)
    n_all = sum(len(st["samples"]) for st in sets) or 1
    k = 0
    delivery = out / "Final_Report_All_Sets"
    shutil.rmtree(delivery, ignore_errors=True)
    for st in sets:
        for sm in st["samples"]:
            k += 1
            progress(5 + 85 * (k - 1) / n_all, f"[{st['name']}/{sm['name']}] consensus, depth and variants")
            log(f"── {st['name']} / {sm['name']} ({', '.join(f.name for f in sm['files'])}) "
                f"— expected {sm['raw_size'] or 'not given'}")
            try:
                res = process_sample(st, sm, a, work, out, refs, pins, th, model, anchors)
            except Exception as e:
                import traceback
                traceback.print_exc()
                warn(f"[{st['name']}/{sm['name']}] failed: {e}")
                res = {"set": st["name"], "sample": sm["name"], "targets": [], "error": str(e)}
            results.append(res)
            try:
                write_sample_files(delivery / safe(st["name"]) / safe(sm["name"]), st, sm, res, a, th)
            except Exception as e:
                warn(f"[{sm['name']}] writing its files failed: {e}")
            for tr in res.get("targets", []):                  # keep the run light: counts only
                tr["n_types"] = dict(Counter(x["TYPE"] for x in tr.get("high", [])))
                tr["n_minor"] = len(tr.get("minor", []))
                for big in ("per_position", "high", "minor"):
                    tr.pop(big, None)
            sw = work / safe(st["name"]) / safe(sm["name"])
            if (sw / "tools.log").exists():
                shutil.copy(sw / "tools.log", out / "logs" / f"{safe(st['name'])}_{safe(sm['name'])}.log")
            shutil.rmtree(sw, ignore_errors=True)
    # CRISPR: the control (unedited) sample gives the background, then the per-sample files
    crows = [r["crispr"] for r in results if r.get("crispr") and not r["crispr"].get("error")]
    if crows:
        names = {r["sample"] for r in results}
        ctrl = {c.strip() for c in re.split(r"[;,\n]+", a.control or "") if c.strip()}
        miss = {c for c in ctrl if c not in names}
        if miss:
            warn(f"control sample(s) not in this run: {', '.join(sorted(miss))}")
        ctrl &= names
        if not ctrl:
            ctrl = {n for n in names if LC.is_control(n)}
            if ctrl:
                warn("no control sample was named, so it was taken from the sample names: "
                     + ", ".join(sorted(ctrl)) + " — name the control in the job if that is wrong")
        else:
            log(f"  CRISPR control (unedited): {', '.join(sorted(ctrl))}")
            have = {c["sample"] for c in crows}
            for c in sorted(ctrl - have):
                warn(f"CRISPR control {c} has no editing result (no guide or region for it) — "
                     "nothing was subtracted from the other samples")
        if not ctrl:
            warn("CRISPR: no unedited control sample — the percentages are reported as they are; "
                 + ("read the substitutions with that in mind; the indels are robust" if all_short(results, a) else
                    "Nanopore sequencing error is not subtracted"))
        for d in LC.apply_control(crows, ctrl):
            warn(f"more than one control for {d} — the first is the background")
        for r in results:
            c = r.get("crispr")
            if not c or c.get("error"):
                continue
            try:
                write_crispr_files(delivery / safe(r["set"]) / safe(r["sample"]), r["sample"], c, a)
            except Exception as e:
                warn(f"[{r['sample']}] writing the CRISPR files failed: {e}")
            c["fig_positions"] = LC.svg_positions(c)
            c["fig_nucleotides"] = LC.svg_nucleotides(c)
            c["fig_indel"] = LC.svg_hist(c)
            for big in ("pos_sub", "pos_ins", "pos_del", "pos_cov", "pos_low", "base", "ref"):
                c.pop(big, None)
    progress(92, "Summary workbooks, report and delivery folder")
    for st in sets:
        rs = [r for r in results if r["set"] == st["name"]]
        write_summary(delivery / safe(st["name"]) / f"{safe(st['name'])}_Summary.xlsx", rs, a, th)
    thr = f"{a.depth_threshold:g}"
    write_summary(delivery / f"LongPCR_Final_Summary_{thr}x.xlsx", results, a, th)
    rd = README.format(ver=VERSION, date=datetime.now().strftime("%Y-%m-%d"), thr=thr, md=a.min_depth,
                       ma=a.min_alt, af=f"{a.min_af:.0%}", iaf=f"{a.indel_min_af:.0%}", hp=a.hp_max)
    if all_short(results, a):
        rd = (rd.replace("LONG-LENGTH PCR SEQUENCING (Oxford Nanopore) - RESULT GUIDE\n" + "=" * 57,
                         "PCR AMPLICON SEQUENCING (short reads) - RESULT GUIDE\n" + "=" * 52)
              .replace("  Short reads (Illumina / MGI, read 1 + read 2 = one sample) are handled too: the amplicon comes from the\n"
                       "  wild-type reference the reads cover, or is assembled from the reads.\n",
                       "  Read 1 + read 2 = one sample. The amplicon comes from the wild-type reference the reads cover, or is\n"
                       "  assembled from the reads.\n")
              .replace("include Nanopore sequencing noise", "include sequencing noise"))
    (delivery / "README.txt").write_text(rd)
    for st in sets:
        (delivery / safe(st["name"]) / "README.txt").write_text(rd)
    (delivery / "REPORT_VERSION.txt").write_text(
        f"NextGen-Amplicon {a.app_version} · {VERSION}\nvariant mode: {a.variant_mode}\n"
        f"depth threshold: {thr}x\n" + ("reads: short reads\n" if all_short(results, a) else
                                       f"medaka: {a.medaka} {model_for_medaka(model)}\n"))
    rep = html_report(results, a, th, a.job_name)
    try:
        import u2bio
        rep = (u2bio.brand(rep, "PCR AMPLICON SEQUENCING REPORT", a.job_name) if all_short(results, a) else
               u2bio.brand(rep, "LONG-READ PCR SEQUENCING REPORT", a.job_name))
    except Exception:
        pass
    (out / "longpcr_report.html").write_text(rep)
    shutil.copy(out / "longpcr_report.html", delivery / "LongPCR_Report.html")
    try:
        from weasyprint import HTML as _WH
        _WH(string=rep, base_url=str(out)).write_pdf(str(delivery / "LongPCR_Report.pdf"))
    except Exception as e:
        log(f"  (PDF report not written: {e})")
    with open(delivery / "DELIVERY_CONTENTS.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Set", "Sample", "File", "Relative_Path", "Size_bytes"])
        for p in sorted(delivery.rglob("*")):
            if p.is_file() and p.name != "DELIVERY_CONTENTS.tsv":
                rel = p.relative_to(delivery).parts
                w.writerow([rel[0] if len(rel) > 1 else "", rel[1] if len(rel) > 2 else "", p.name,
                            "/".join(rel), p.stat().st_size])
    # app-side summary (job page)
    head, rows, qc = summary_rows(results, a)
    (out / "longpcr_results.json").write_text(json.dumps({
        "version": VERSION, "variant_mode": a.variant_mode, "depth_threshold": a.depth_threshold,
        "head": head, "rows": rows, "qc": qc, "warnings": WARNINGS,
        "sets": [{"name": s["name"], "form": s["form"], "samples": [m["name"] for m in s["samples"]]} for s in sets],
        "references": [n for n, _s in refs], "medaka": a.medaka,
        "crispr_head": LC.SUMMARY_COLS if any(r.get("crispr") for r in results) else [],
        "crispr": [LC.summary_row(r["crispr"]) for r in results
                   if r.get("crispr") and not r["crispr"].get("error")],
        "crispr_errors": [[r["crispr"].get("sample", ""), r["crispr"]["error"]] for r in results
                          if r.get("crispr") and r["crispr"].get("error")],
        "seconds": round(time.time() - t0)}, indent=1, default=str))
    log(f"\nDone in {time.time() - t0:.0f} s — {len(rows)} target(s), "
        f"{sum(1 for r in rows if r[7] == 'PASS')} PASS; delivery: {delivery}")
    progress(100, "Done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
