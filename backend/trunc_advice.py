#!/usr/bin/env python3
"""trunc_advice.py — truncLen for these samples, before the run (v2.85.7).

The form used to suggest truncLen from the raw read length minus the primer length, over the pooled samples.
On 16S_N_PKM that said 236 / 232: the PKM samples were made with phased primers (0-7 spacer bases in front of
the primer), so after cutadapt their reads were 218-225 bp, and 94 of 176 samples kept nothing.

Here a subsample of EVERY sample goes through what the run will do to it — orientation repair when the run
would do it, the same cutadapt call, then filterAndTrim's rules (cut at the first base of Q <= 2, drop a read
shorter than truncLen, no N, expected errors <= maxEE, both mates) — and the amplicon length is measured from
the overlap of the trimmed pairs. truncLen is then the pair of values under which most reads pass the filter
AND are long enough to join, over all samples, with a sample lost counting for more than its reads.

  advise(input_dir, settings, rows=None) -> dict      see the end of the file for its shape

Nothing in the upload is changed. Standard library + cutadapt (which the run needs too).
"""
from __future__ import annotations

import bisect
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zlib
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
OVERLAP = 12            # mergePairs' minOverlap in dada2_pipeline.R
OVERLAP_COX1 = 20       # --merge_overlap of cox1_pipeline.R (main.py leaves its default)
COX1_PRIMERS = ("GGWACWGGWTGAACWGTWTAYCCYCC", "TANACYTCNGGRTGNCCRAARAAYCA")    # cox1_pipeline.R's own when none are given
KEEP_LONG = 0.90        # a sample's ceiling keeps this share of its long reads (qc_helpers.R QC_KEEP_TARGET)
LONG = 0.60             # reads under this share of the longest are a short tail (QC_LONG_FRACTION)
MIN_PAIRS = 100         # trimmed pairs a sample needs to be judged …
MIN_WHOLE = 500         # … or this many when that is all it has: a blank does not decide for the plate (QC_PLATE_MIN_READS)
WORTH = 1.5             # points of reads kept that a longer truncLen may cost
LOST = 30.0             # % kept under which a sample is called lost
MAX_LEN = 1000
_COMP = str.maketrans("ACGTUNRYSWKMBDHVacgtunryswkmbdhv", "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb")
_PE = [10 ** (-q / 10) for q in range(100)]


def rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def rc_run(s: str) -> str:
    """The reverse complement the R pipelines hand to cutadapt: A/C/G/T only, IUPAC codes left as they are."""
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def cutadapt_bin() -> str | None:
    for c in ("cutadapt", str(Path.home() / ".local/bin/cutadapt"), "/usr/local/bin/cutadapt"):
        p = shutil.which(c)
        if p:
            return p
    return None


# ── reading ──────────────────────────────────────────────────────────────────
def _open(p: Path):
    return gzip.open(p, "rt", errors="replace") if str(p).lower().endswith(".gz") else open(p, errors="replace")


def _records(p: Path, n: int):
    with _open(p) as fh:
        for _ in range(n):
            h = fh.readline()
            if not h.strip():
                return
            s = fh.readline().rstrip("\r\n")
            fh.readline()
            q = fh.readline().rstrip("\r\n")
            if len(q) != len(s) or h[0] != "@" or (s and not (s.isascii() and s.replace(".", "N").isalpha()
                                                              and q.isascii() and min(q) >= "!")):
                raise EOFError("not a whole FASTQ record")      # what was read before stands
            yield s, q


def pairs_of(input_dir: Path, rows: list | None) -> list:
    """[(sample, R1, R2)] of the paired samples: the form's table, else the manifest / file names."""
    d, out = Path(input_dir), []
    if rows:
        for r in rows:
            f1, f2 = str(r.get("file1") or ""), str(r.get("file2") or "")
            # a name of the upload, never a path
            if f1 and f2 and Path(f1).name == f1 and Path(f2).name == f2 and (d / f1).exists() and (d / f2).exists():
                out.append((str(r.get("sample") or f1), d / f1, d / f2))
        return out
    import read_qc
    return [(s, fs[0], fs[1]) for s, fs in read_qc.find_samples(d).items() if len(fs) == 2]


# ── one read under filterAndTrim ─────────────────────────────────────────────
def usable(seq: str, qual: str, max_ee: float, trim_left: int = 0) -> tuple[int, int]:
    """(the longest truncLen this read passes, 1 when it passes with no truncation).
    dada2 trims the left first, then cuts at the first base of Q <= 2, drops what is shorter than truncLen,
    then checks N and expected errors on the part it keeps."""
    ee, n = 0.0, 0
    whole = 1
    for i in range(trim_left, len(seq)):
        q = ord(qual[i]) - 33
        if q <= 2:                              # truncQ = 2: the read ends here
            break
        ee += _PE[q] if q < 100 else 0.0
        if seq[i] in "Nn" or ee > max_ee:
            whole = 0
            break
        n = i + 1
    return n, (1 if whole and n - trim_left >= 20 else 0)


def ceiling(lens: list, keep: float = KEEP_LONG) -> int:
    """The longest truncLen that keeps this share of a sample's long reads."""
    if not lens:
        return 0
    top = max(lens)
    long_ = sorted((x for x in lens if x >= top * LONG), reverse=True)
    return long_[min(len(long_) - 1, max(0, -(-int(1000 * keep) * len(long_) // 1000) - 1))]


# ── amplicon length from the overlap of a pair ───────────────────────────────
def insert_len(s1: str, s2: str, k: int = 11, min_ov: int = 16) -> int | None:
    """Length of the amplicon (primers off) when the two reads overlap; None when they do not."""
    r2 = rc(s2)
    if len(s1) < k or len(r2) < k:
        return None
    at: dict = {}
    for i in range(len(s1) - k + 1):
        at.setdefault(s1[i:i + k], []).append(i)
    votes: Counter = Counter()
    for j in range(0, len(r2) - k + 1, 2):
        for i in at.get(r2[j:j + k], ()):
            votes[i - j] += 1
    for off, _n in votes.most_common(3):
        a, b = max(0, off), max(0, -off)
        ov = min(len(s1) - a, len(r2) - b)
        if ov < min_ov:
            continue
        same = sum(1 for x, y in zip(s1[a:a + ov], r2[b:b + ov]) if x == y)
        if same >= 0.8 * ov:
            return off + len(r2)
    return None


# ── the run's own steps on the subsample ─────────────────────────────────────
def _write(samples: list, n: int, d: Path) -> tuple[dict, list]:
    """All samples in one pair of files, the sample's number in the read name.
    -> {number: pairs read}, the samples whose files are damaged."""
    got, broken = {}, []
    with open(d / "s_1.fastq", "w") as o1, open(d / "s_2.fastq", "w") as o2:
        for i, (_s, f1, f2) in enumerate(samples):
            k = 0
            try:
                for (s1, q1), (s2, q2) in zip(_records(f1, n), _records(f2, n)):
                    o1.write(f"@{i}:{k}\n{s1}\n+\n{q1}\n")
                    o2.write(f"@{i}:{k}\n{s2}\n+\n{q2}\n")
                    k += 1
            except (OSError, EOFError, zlib.error):         # a broken file is that sample's problem
                broken.append(_s)
            got[i] = k
    return got, broken


def _reorient(samples: list, d: Path, cfg: dict) -> float | None:
    """The run's orientation repair (reorient_reads.py), decided as the run decides it: on the first sample.
    -> % of that sample's pairs found reversed, when the repair is made."""
    mode = str(cfg.get("reorient") or "auto").upper()
    if mode == "FALSE" or cfg.get("marker") == "COX1" or not cfg.get("primer_f") or not cfg.get("primer_r") or not samples:
        return None
    sys.path.insert(0, str(HERE / "python_scripts"))
    try:
        import reorient_reads as RR
        chk = RR.analyze_and_fix(str(samples[0][1]), str(samples[0][2]), cfg["primer_f"], cfg["primer_r"],
                                 check_only=True, sample_size=3000)
        if mode != "TRUE" and chk["pct_flipped"] < cfg["reorientMinPct"]:
            return None
        r = RR.analyze_and_fix(str(d / "s_1.fastq"), str(d / "s_2.fastq"), cfg["primer_f"], cfg["primer_r"],
                               outdir=str(d / "ro"), ambiguous=str(cfg.get("reorientAmbiguous") or "keep"))
        for x, m in ((r["out_r1"], "1"), (r["out_r2"], "2")):
            with gzip.open(x, "rt") as i, open(d / f"s_{m}.fastq", "w") as o:
                shutil.copyfileobj(i, o)
        return chk["pct_flipped"]
    except Exception:
        return None
    finally:
        sys.path.remove(str(HERE / "python_scripts"))


def _cut(d: Path, cfg: dict, threads: int) -> tuple[dict, str]:
    """cutadapt as the R pipelines call it. -> ({"f", "r"}: % of pairs with the primer, or {}), problem)."""
    pf, pr = cfg.get("primer_f") or "", cfg.get("primer_r") or ""
    back = rc_run
    if cfg.get("marker") == "COX1":             # Biostrings' reverseComplement there, and untrimmed reads always go
        back = rc
    if not pf or not pr:
        return {}, "no primers are set, so none are removed"
    tool = cutadapt_bin()
    if not tool:
        return {}, "cutadapt is not installed on this computer, so primers are not removed"
    cmd = [tool, "-g", pf, "-a", back(pr), "-G", pr, "-A", back(pf), "-e", str(cfg["cutadaptErrorRate"]),
           "-O", str(int(cfg["cutadaptOverlap"])), "-n", "2", "-m", "50", f"--cores={threads}"]
    if cfg.get("discardUntrimmed") or cfg.get("marker") == "COX1":
        cmd.append("--discard-untrimmed")
    p = subprocess.run(cmd + ["-o", str(d / "c_1.fastq"), "-p", str(d / "c_2.fastq"),
                              str(d / "s_1.fastq"), str(d / "s_2.fastq")], capture_output=True, text=True, timeout=900)
    if p.returncode != 0 or not (d / "c_1.fastq").exists():
        raise RuntimeError("cutadapt could not read these primers: " + (p.stderr or p.stdout).strip()[-200:])
    os.replace(d / "c_1.fastq", d / "s_1.fastq")
    os.replace(d / "c_2.fastq", d / "s_2.fastq")
    return {k: float(m.group(1)) for k, m in
            (("f", re.search(r"Read 1 with adapter:.*\(([\d.]+)%\)", p.stdout)),
             ("r", re.search(r"Read 2 with adapter:.*\(([\d.]+)%\)", p.stdout))) if m}, ""


def measure(input_dir: Path, cfg: dict, rows: list | None = None, threads: int = 0) -> dict:
    """The subsample after the run's steps: per sample its trimmed lengths and, per pair, how far each read
    can be kept. Everything the advice and the live "how many are kept" need."""
    samples = pairs_of(input_dir, rows)
    if not samples:
        return {"samples": []}
    n = max(400, min(3000, 200000 // len(samples)))
    threads = threads or max(1, min(4, os.cpu_count() or 1))
    tl = (cfg["trimLeft_F"], cfg["trimLeft_R"])
    ee = (cfg["maxEE_F"], cfg["maxEE_R"])
    d = Path(tempfile.mkdtemp(prefix="trunc_advice_"))
    try:
        got, broken = _write(samples, n, d)
        flipped = _reorient(samples, d, cfg)
        primers, note = _cut(d, cfg, threads)
        per = [{"sample": s, "read": got[i], "lens": ([], []), "ok": [], "ins": []} for i, (s, _a, _b) in enumerate(samples)]
        each = max(10, min(400, 4000 // len(samples)))
        qual: tuple = ([], [])
        with open(d / "s_1.fastq") as a, open(d / "s_2.fastq") as b:
            while True:
                h = a.readline()
                b.readline()
                if not h:
                    break
                s1, s2 = a.readline().rstrip("\n"), b.readline().rstrip("\n")
                a.readline(); b.readline()
                q1, q2 = a.readline().rstrip("\n"), b.readline().rstrip("\n")
                x = per[int(h[1:].split(":", 1)[0])]
                x["lens"][0].append(len(s1))
                x["lens"][1].append(len(s2))
                f, r = usable(s1[:MAX_LEN], q1[:MAX_LEN], ee[0], tl[0]), usable(s2[:MAX_LEN], q2[:MAX_LEN], ee[1], tl[1])
                x["ok"].append((f[0], r[0], f[1], r[1]))
                for v, i in ((q1, 0), (q2, 1)):         # quality along the trimmed read, of a few reads per sample
                    if len(x["lens"][0]) <= each:
                        for j, c in enumerate(v[:MAX_LEN]):
                            while len(qual[i]) <= j:
                                qual[i].append([0] * 100)
                            qual[i][j][min(99, max(0, ord(c) - 33))] += 1
                if len(x["ins"]) < each:
                    x["ins"].append(insert_len(s1, s2) or 0)
    finally:
        shutil.rmtree(d, ignore_errors=True)
    out = []
    for x in per:
        a, b = x["lens"]
        med = lambda v: sorted(v)[len(v) // 2] if v else 0
        out.append({"sample": x["sample"], "read": x["read"], "trimmed": len(a), "len": [med(a), med(b)],
                    "few": len(a) < MIN_PAIRS or (x["read"] < n and len(a) < MIN_WHOLE),
                    "ceil": [ceiling(a), ceiling(b)], "half": [ceiling(a, 0.5), ceiling(b, 0.5)], "ok": x["ok"], "ins": x["ins"]})
    return {"samples": out, "primers": primers, "note": note, "flipped": flipped, "broken": broken, "qcut": [_qcut(qual[0]), _qcut(qual[1])]}


def _qcut(hist: list, floor: int = 25, window: int = 10) -> int:
    """Where the median quality of the trimmed reads falls under `floor` for good; the full length if never."""
    med = []
    for h in hist:
        half, acc = sum(h) / 2, 0
        for q, c in enumerate(h):
            acc += c
            if acc >= half:
                med.append(q)
                break
    for i in range(len(med) - window + 1):
        if sorted(med[i:i + window])[window // 2] < floor:
            return i
    return len(med)


# ── the advice ───────────────────────────────────────────────────────────────
def kept(x: dict, f: int, r: int) -> float:
    """% of the sample's pairs that pass filterAndTrim at truncLen f / r (0 = no truncation)."""
    if not x["read"]:
        return 0.0
    k = sum(1 for p in x["ok"] if (p[0] >= f if f > 0 else p[2]) and (p[1] >= r if r > 0 else p[3]))
    return round(100 * k / x["read"], 1)


def _expected(cfg: dict) -> int | None:
    import read_qc
    return read_qc.expected_insert(cfg.get("primer_f") or "", cfg.get("primer_r") or "")


def advise_from(M: dict, cfg: dict) -> dict:
    """truncLen from what measure() found."""
    import read_qc
    S = M.get("samples") or []
    res: dict = {"ok": False, "n_samples": len(S), "primers": M.get("primers") or {}, "flipped": M.get("flipped"),
                 "warnings": [], "short": [], "few": [], "left_out": []}
    if not S:
        res["reason"] = "No read pairs to look at."
        return res
    if M.get("note"):
        res["warnings"].append(M["note"][0].upper() + M["note"][1:] + ".")
    for k, nm in (("f", "forward"), ("r", "reverse")):
        v = (M.get("primers") or {}).get(k)
        if v is not None and v < 50:
            res["warnings"].append(f"The {nm} primer was found in only {v:.0f}% of the reads. Either the reads came with "
                                   "their primers already removed (then this is fine), or the amplicon region chosen is not theirs.")
    if M.get("broken"):
        res["warnings"].append(f"{', '.join(M['broken'][:8])}: the FASTQ files are damaged or cut off; only what could be read "
                               "was looked at. Upload them again.")
    if M.get("flipped") is not None:
        res["warnings"].append(f"{M['flipped']:.0f}% of the pairs start at the reverse primer; the run turns them round, "
                               "and so did this check.")
    if {str(cfg.get("primer_f") or "").upper(), str(cfg.get("primer_r") or "").upper()} & read_qc.ITS_PRIMERS:
        res.update(ok=True, truncLen_F=0, truncLen_R=0,
                   reason="ITS length varies between taxa, so reads are not truncated (maxEE filters them).")
        return res

    judged = [x for x in S if not x["few"]]
    if not judged:                              # a small test upload: what there is has to do
        judged = [x for x in S if x["trimmed"] >= MIN_PAIRS]
    res["few"] = [x["sample"] for x in S if x not in judged]
    ov_min = OVERLAP_COX1 if cfg.get("marker") == "COX1" else OVERLAP
    if not judged:
        res["reason"] = "Too few read pairs are left after primer removal to suggest anything."
        return res
    mid = [sorted(x["len"][i] for x in judged)[len(judged) // 2] for i in (0, 1)]
    res["short"] = [x["sample"] for x in judged if x["len"][0] < LONG * mid[0] or x["len"][1] < LONG * mid[1]]
    good = [x for x in judged if x["sample"] not in set(res["short"])] or judged

    # the amplicon: its length in the pairs that overlap
    ins = sorted(v for x in good for v in x["ins"] if v)
    tried = sum(len(x["ins"]) for x in good) or 1
    share = len(ins) / tried
    res["overlap_share"] = round(100 * share, 1)
    longest, typical = None, None
    if share >= 0.2 and len(ins) >= 50:
        # the length still seen in 1 pair of 200: one wrong overlap must not set it
        longest, typical = ins[-max(1, len(ins) // 200) - (1 if len(ins) >= 200 else 0)], ins[len(ins) // 2]
        res["measured"] = True
    elif _expected(cfg):
        longest = typical = _expected(cfg)
        res["measured"] = False
        res["warnings"].append(f"Few pairs overlap, so the amplicon length could not be measured; {longest} bp is the "
                               "usual length for these primers.")
    res["amplicon"] = {"typical": typical, "longest": longest}

    shortest = None
    through = sum(1 for x in good for v in x["ins"] if v and v <= min(x["len"]) + 2)
    if ins and res.get("measured") and through / len(ins) >= 0.5:
        # reads longer than the amplicon end where it ends: truncLen must not pass the shortest one, and no
        # truncation at all is right unless their tails are poor
        shortest = ins[len(ins) // 200]
        cf, cr = (min(shortest, min(x["ceil"][i] for x in good)) for i in (0, 1))
        half = max(50, -(-(longest + 20) // 2))
        cut_ = (min(cf, max(half, M["qcut"][0])), min(cr, max(half, M["qcut"][1])))
        avg = lambda a, b: sum(kept(x, a, b) for x in good) / len(good)
        if avg(0, 0) >= avg(*cut_) - 5 or sum(cut_) < longest + ov_min:
            res.update(ok=True, truncLen_F=0, truncLen_R=0, reason=(
                f"The reads run through the whole amplicon (about {typical} bp), so every read already ends at the "
                "primer: no truncation, or the shorter amplicons would be dropped."))
            return res

    # Of every truncLen pair: the share of reads that pass, over the samples (P), and the samples that lose reads
    # to it (more than a tenth / more than half of their long reads). Counted once, then summed from the long end.
    n = len(good)
    top = [max(50, max(x["ceil"][i] for x in good), max(x["half"][i] for x in good)) for i in (0, 1)]
    if shortest:
        top = [min(t, shortest) for t in top]
    P, C90, C50 = ([[0.0] * (top[1] + 2) for _ in range(top[0] + 2)] for _ in range(3))
    for x in good:
        w = 1 / len(x["ok"])
        for p in x["ok"]:
            P[min(p[0], top[0])][min(p[1], top[1])] += w
        for M_, k in ((C90, "ceil"), (C50, "half")):
            M_[min(x[k][0], top[0])][min(x[k][1], top[1])] += 1
    for M_ in (P, C90, C50):
        for f in range(top[0], -1, -1):
            row, nxt, acc = M_[f], M_[f + 1], 0.0
            for r in range(top[1], -1, -1):
                acc += row[r]
                row[r] = acc + nxt[r]

    seen = [v for v in ins if v <= longest] if res.get("measured") else []

    def joins(total):
        """Share of the amplicons that two reads of this length together still join over."""
        if seen:
            return bisect.bisect_right(seen, total - ov_min) / len(seen)
        return 1.0 if not longest or total >= longest + ov_min else 0.0

    def gain(passed, joined):
        # amplicons that are too long to join are lost as taxa, not at random: they count threefold
        return 100 * passed * max(0.0, 1 - 3 * (1 - joined))

    def weigh(passed, joined, l90, l50):        # a sample lost counts for more than its share of the reads
        return (gain(passed, joined) - (3 + 30 * l90 / n if l90 else 0) - (10 + 100 * l50 / n if l50 else 0))

    need = (longest + ov_min) if longest else None
    lo = [50, 50] if longest else [max(50, int(0.7 * min(x["ceil"][i] for x in good))) for i in (0, 1)]
    hi = list(top)
    q = [min(top[i], max(50, M["qcut"][i])) for i in (0, 1)]
    if need and sum(q) >= need + 8:             # poor tails are left out when the pairs overlap well without them
        hi = q
    J = [joins(t) for t in range(sum(hi) + 1)]
    cells = [(f, r) for f in range(min(lo[0], hi[0]), hi[0] + 1) for r in range(min(lo[1], hi[1]), hi[1] + 1)]
    hopeless = max(gain(P[f][r] / n, J[f + r]) for f, r in cells) < 5       # quality or length: by length alone, then
    grid = [(weigh(1 if hopeless else P[f][r] / n, J[f + r], n - C90[f][r], n - C50[f][r]), f, r) for f, r in cells]
    first = max(grid)[0]
    # the longest pair that costs next to nothing; of the same length the best, then the most even
    _s, f, r = max((c for c in grid if c[0] >= first - WORTH), key=lambda c: (c[1] + c[2], round(c[0], 1), -abs(c[1] - c[2])))

    if seen:
        # no truncation at all: each pair then joins or not by its own two lengths. Right for ragged or pre-trimmed
        # reads only, so it has to be clearly better, in reads and samples, than the best truncLen
        per = []
        for x in good:
            v = [p[0] + p[1] - ov_min >= i for p, i in zip(x["ok"], x["ins"]) if i and i <= longest and p[2] and p[3]]
            per.append((sum(1 for p in x["ok"] if p[2] and p[3]) / len(x["ok"]), sum(v) / len(v) if v else 0.0, len(v)))
        bad = sum(1 for p in per if p[1] < 0.5)
        fine = [p for p in per if p[1] >= 0.5]
        j0 = sum(p[1] * p[2] for p in fine) / max(1, sum(p[2] for p in fine))
        cut_ = gain(P[f][r] / n, J[f + r]) - 100 * (n - C50[f][r]) / n
        if fine and gain(sum(p[0] for p in fine) / n, j0) - 100 * bad / n > cut_ + 15:
            res.update(ok=True, truncLen_F=0, truncLen_R=0, reason=(
                "The reads end at many different lengths (they were trimmed before, or are of mixed runs), and any truncLen long "
                "enough for the pairs to join would drop too many: no truncation."))
            _poor(res, good, 0, 0)
            return res

    j = J[f + r]
    if j < 0.995:
        res["warnings"].append(
            f"{f} + {r} bp joins up to {f + r - ov_min} bp, and the amplicons go up to {longest} bp"
            + (f" ({100 - 100 * j:.0f}% of the pairs would not join)." if seen else ".") + (
                " The reads are too short for this amplicon." if j < 0.9 else ""))
    res["left_out"] = [x["sample"] for x in good if x["half"][0] < f or x["half"][1] < r]
    F, R = (min(x["ceil"][i] for x in good if x["sample"] not in res["left_out"]) if len(res["left_out"]) < n else top[i] for i in (0, 1))
    res.update(ok=j >= 0.9, truncLen_F=f, truncLen_R=r, joins_up_to=f + r - ov_min, ceiling=[F, R])
    in_ = [x for x in good if x["sample"] not in res["left_out"]] or good
    lens = [[min(x["len"][i] for x in in_), max(x["len"][i] for x in in_)] for i in (0, 1)]
    res["lengths"] = {"F": lens[0], "R": lens[1]}
    if max(lens[0][1] - lens[0][0], lens[1][1] - lens[1][0]) >= 3:
        res["warnings"].append(
            f"After primer removal the samples' reads differ in length (forward {lens[0][0]}–{lens[0][1]}, reverse "
            f"{lens[1][0]}–{lens[1][1]} bp), as phased (spacer) primers leave them. truncLen has to fit the shortest.")
    if res["left_out"]:
        res["warnings"].append(f"{', '.join(res['left_out'][:8])}: reads too short for this amplicon at any setting that "
                               "suits the others; most of their reads will be dropped.")
    if res["short"]:
        res["warnings"].append(f"{', '.join(res['short'][:8])}{' …' if len(res['short']) > 8 else ''}: mostly short fragments "
                               "(primer dimers or a failed PCR); no truncLen keeps them.")
    if res["few"]:
        res["warnings"].append(f"{', '.join(res['few'][:8])}{' …' if len(res['few']) > 8 else ''}: too few "
                               "read pairs to be judged (a blank, or a failed library).")
    if not res["ok"]:
        res["reason"] = "The most these reads can give; they do not cover the longest amplicons."
        return res
    if _poor(res, good, f, r):
        return res
    ov = f + r - longest if longest else 0
    res["reason"] = (("Every sample's reads" if not res["left_out"] else "The other samples' reads") + " are long enough for this" + (" and their poor ends are cut off" if f < F - 3 or r < R - 3 else "")
                     + (f"; the pairs still join over the longest amplicon {'seen' if res.get('measured') else 'expected'} "
                        f"({longest} bp, {ov} bp of overlap)." if longest and ov >= ov_min else "."))
    return res


def _poor(res: dict, good: list, f: int, r: int) -> bool:
    """Says so when even the advice keeps under half of a typical sample. -> whether it does."""
    v = sorted(kept(x, f, r) for x in good)[len(good) // 2]
    if v >= 50:
        return False
    cut = sorted(x["trimmed"] / x["read"] for x in good)[len(good) // 2]
    res["ok"], res["poor"] = False, True
    res["reason"] = f"Even at the best truncLen a typical sample keeps only {v:.0f}% of its reads."
    res["warnings"].insert(0, "Most reads are dropped at primer removal, before truncLen matters: check the primers and "
                              "\"Discard untrimmed\" in step 1." if cut < 0.6 else
                              "The reads are of poor quality: they hold more expected errors than maxEE allows. A higher maxEE in "
                              "step 2 (3 or 5, the reverse reads first) keeps more; the check runs again when you change it.")
    return True


def table(M: dict, f: int, r: int, adv: dict) -> list:
    """Per sample: trimmed lengths, % kept at f / r and at the advice."""
    af, ar = adv.get("truncLen_F"), adv.get("truncLen_R")
    out = []
    for x in M.get("samples") or []:
        now = kept(x, f, r)
        why = ""
        if x["sample"] in (adv.get("few") or []):
            why = "few reads are left after primer removal"
        elif now < LOST:
            cf, cr = x["ceil"]
            why = "reads shorter than truncLen" if (f > 0 and cf < f) or (r > 0 and cr < r) else "poor quality (maxEE)"
        out.append({"sample": x["sample"], "pairs": x["read"], "len": x["len"], "now": now,
                    "rec": kept(x, af, ar) if af is not None else None, "why": why})
    return out


CACHE = "_trunc_advice.json"
KEYS = ("primer_f", "primer_r", "cutadaptErrorRate", "cutadaptOverlap", "discardUntrimmed", "maxEE_F", "maxEE_R",
        "trimLeft_F", "trimLeft_R", "reorient", "reorientAmbiguous", "reorientMinPct", "marker")


def advise(input_dir: Path, settings: dict, rows: list | None = None, f: int | None = None, r: int | None = None,
           threads: int = 0) -> dict:
    """{"ok", "truncLen_F", "truncLen_R", "reason", "warnings", "amplicon", "joins_up_to", "table", "lost_now",
    "lost_rec", "median_now", "median_rec", …}. f / r: the values in the form, judged beside the advice.
    What was measured is kept in the upload folder until a file or a setting that matters changes."""
    d = Path(input_dir)
    cfg = {k: settings.get(k) for k in KEYS}
    cfg["primer_f"], cfg["primer_r"] = (re.sub(r"\s", "", str(cfg[k] or "")).upper() for k in ("primer_f", "primer_r"))
    for k in ("primer_f", "primer_r"):
        if not re.fullmatch(r"[ACGTURYSWKMBDHVNI]*", cfg[k]):
            raise ValueError(f"the {'forward' if k.endswith('f') else 'reverse'} primer holds letters that are not bases: {cfg[k][:40]}")
    num = lambda k, dflt: dflt if cfg.get(k) in (None, "") else float(cfg[k])
    cfg["marker"] = "COX1" if str(cfg.get("marker") or "").upper() == "COX1" else ""        # the others share dada2_pipeline.R
    try:
        cfg.update(cutadaptErrorRate=num("cutadaptErrorRate", 0.1), cutadaptOverlap=int(num("cutadaptOverlap", 3)),
                   maxEE_F=num("maxEE_F", 2.0), maxEE_R=num("maxEE_R", 2.0), trimLeft_F=int(num("trimLeft_F", 0)),
                   trimLeft_R=int(num("trimLeft_R", 0)), reorientMinPct=num("reorientMinPct", 5.0),
                   discardUntrimmed=cfg.get("discardUntrimmed") in (True, "true", "TRUE"),
                   reorient=str(cfg.get("reorient") or "auto"), reorientAmbiguous=str(cfg.get("reorientAmbiguous") or "keep"))
    except (TypeError, OverflowError) as e:
        raise ValueError(f"a setting of steps 1-2 is not a number ({e})")
    if cfg["marker"]:                           # cox1_pipeline.R has neither
        cfg.update(trimLeft_F=0, trimLeft_R=0, reorient="FALSE", primer_f=cfg["primer_f"] or COX1_PRIMERS[0],
                   primer_r=cfg["primer_r"] or COX1_PRIMERS[1])
    if not (0 <= cfg["cutadaptErrorRate"] < 1 and cfg["cutadaptOverlap"] >= 1 and min(cfg["maxEE_F"], cfg["maxEE_R"]) > 0
            and 0 <= min(cfg["trimLeft_F"], cfg["trimLeft_R"]) and max(cfg["trimLeft_F"], cfg["trimLeft_R"]) < 200):
        raise ValueError("a setting of steps 1-2 is outside what the run accepts")
    ov_min = OVERLAP_COX1 if cfg["marker"] else OVERLAP
    samples = pairs_of(d, rows)
    names = [s for s, _a, _b in samples]
    sig = json.dumps([4, cfg, [(a.name, b.name, a.stat().st_size, b.stat().st_size, int(a.stat().st_mtime))
                               for _s, a, b in samples]], sort_keys=True)
    M = adv = None
    try:
        c = json.loads((d / CACHE).read_text(encoding="utf-8"))
        if c.get("sig") == sig and len(c["measure"]["samples"]) == len(names):
            M = c["measure"]
            if [x["sample"] for x in M["samples"]] == names:
                adv = c["advice"]
            else:                                  # only the names changed in the form: nothing to read again
                for x, s in zip(M["samples"], names):
                    x["sample"] = s
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        M = adv = None
    if adv is None:
        t0 = time.time()
        M = M or measure(d, cfg, rows, threads)
        adv = advise_from(M, cfg)
        adv["seconds"] = round(time.time() - t0, 1)
        try:
            tmp = d / f"{CACHE}.{os.getpid()}.{int(time.time() * 1000)}"
            tmp.write_text(json.dumps({"sig": sig, "measure": M, "advice": adv}), encoding="utf-8")
            os.replace(tmp, d / CACHE)
        except OSError:
            pass
    out = dict(adv)
    f = adv.get("truncLen_F") if f is None else f
    r = adv.get("truncLen_R") if r is None else r
    if M.get("samples"):
        tab = table(M, int(f or 0), int(r or 0), adv)
        mid = lambda k: sorted(x[k] for x in tab)[len(tab) // 2] if tab and tab[0][k] is not None else None
        out.update(table=tab, median_now=mid("now"), median_rec=mid("rec"), now=[int(f or 0), int(r or 0)],
                   lost_now=[x["sample"] for x in tab if x["now"] < LOST],
                   lost_rec=[x["sample"] for x in tab if x["rec"] is not None and x["rec"] < LOST])
        top = (adv.get("amplicon") or {}).get("longest")
        if top and f and r and int(f) + int(r) - ov_min < top:
            v = [i for x in M["samples"] for i in x["ins"] if i]
            out["no_merge_now"] = round(100 * sum(1 for i in v if i > int(f) + int(r) - ov_min) / len(v), 1) if v else None
    return out


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="truncLen for the paired samples of a folder")
    ap.add_argument("input_dir")
    ap.add_argument("--primer_f", default="")
    ap.add_argument("--primer_r", default="")
    ap.add_argument("--truncLen", default="", help="F,R to judge beside the advice")
    ap.add_argument("--maxEE", default="2,2")
    a = ap.parse_args(argv)
    e1, e2 = (float(x) for x in a.maxEE.split(","))
    f, r = (int(x) for x in a.truncLen.split(",")) if a.truncLen else (None, None)
    v = advise(Path(a.input_dir), {"primer_f": a.primer_f, "primer_r": a.primer_r, "maxEE_F": e1, "maxEE_R": e2}, None, f, r)
    print(f"truncLen {v.get('truncLen_F')} / {v.get('truncLen_R')} — {v.get('reason')}")
    for w in v["warnings"]:
        print("  ! " + w)
    for x in v.get("table") or []:
        print(f"  {x['sample']:<28} {x['len'][0]:>4} / {x['len'][1]:<4} kept {x['now']:>5}%  (advice {x['rec']}%) {x['why']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
