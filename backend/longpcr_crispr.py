#!/usr/bin/env python3
"""CRISPR/Cas editing analysis for the ONT Long-PCR pipeline (v2.74).

For each sample, every read that spans the cut site is compared with the unedited (wild-type)
sequence and classified, the way CRISPResso does it for short reads:

  % insertion · % deletion · % substitution · % unmodified   (reads, inside the quantification window)
  indel size distribution, modification by position, nucleotide A/C/G/T/deletion per position,
  and the most frequent alleles around the cut site.

Two readings of the same reads are reported and they answer different questions:
  * the event percentages (a read with an insertion and a substitution is counted in both) — how often
    each kind of event is seen;
  * the exclusive classification (deletion > insertion > substitution > unmodified, one class per read,
    adds up to 100 %) — what the figures stack.

The cut site comes from the guide (protospacer): the guide is searched in the reference on both
strands, the PAM is checked beside it (3' for Cas9, 5' for Cas12a) and the cut is taken cut_offset bp
from that end. Without a guide, a REGION can be given instead (v2.85.3) — "160-180", the reference
positions the customer expects the modification in — and the window is exactly that region; nothing
else changes, the reads are classified the same way. A sample named as the control (unedited) gives the background that is subtracted from
the others — with ONT reads the raw substitution rate is mostly sequencing error.

Used by longpcr_pipeline.py; nothing here writes outside the paths it is given.
"""
from __future__ import annotations

import os
import re
import subprocess
from collections import Counter
from pathlib import Path

VERSION = "LPCR-CRISPR-1.0"
WEAK_WARN = 15          # % of weak bases in the window from which the substitutions are said to be underestimated
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
         "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
CONTROL_RX = re.compile(r"(?i)(^|[_\-. ])(wt|wild[_\- ]?type|control|ctrl|ctl|unedited|uncut|mock|neg)([_\-. ]|$)")
MAXP = 60            # positions kept and drawn on each side of the cut
MAX_ALLELE = 120     # an allele string is cut here (a huge insertion would break the workbook)


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def parse_per_sample(spec: str) -> tuple:
    """('ACGT…' for every sample, {sample: 'ACGT…'}) from 'ACGT…' or 'S1=ACGT…; S2=ACGT…'."""
    default, per = "", {}
    for tok in re.split(r"[;\n,]+", spec or ""):
        tok = tok.strip()
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
            if k.strip():
                per[k.strip()] = v.strip().upper()
        else:
            default = tok.upper()
    return default, per


def guide_for(spec: str, sample: str) -> str:
    default, per = parse_per_sample(spec)
    g = _per_sample_get(per, sample, default)
    return re.sub(r"[^ACGTUacgtu]", "", g or "").upper().replace("U", "T")


# what people type for "positions 160 to 180": 160-180, 160–180, 160−180 (minus sign), 160..180,
# 160:180, 160 to 180, with "pos" / "c." in front or "bp" behind
_REGION_RX = re.compile(r"^\s*(?:pos(?:itions?)?\.?|c\.)?\s*(\d+)\s*(?:-|–|—|−|\.\.|:|to)\s*(\d+)\s*(?:bp|nt)?\s*$",
                        re.I)
MAX_REGION = 2000     # bp: the per-position arrays and the figures grow with the region


def parse_region(text: str) -> tuple | None:
    """'160-180' (also 160–180, 160..180, 160:180, 160 to 180, '160-180 bp', 'pos 160-180') →
    (159, 179): 0-based, inclusive. Positions are 1-based reference positions, the way a customer reads
    them off the amplicon. None if not a region."""
    m = _REGION_RX.match(text or "")
    if not m:
        return None
    a, b = int(m.group(1)), int(m.group(2))
    if a < 1 or b < 1:
        return None
    lo, hi = min(a, b), max(a, b)
    return lo - 1, hi - 1


def split_region_spec(spec: str) -> tuple[str, dict]:
    """(region for every sample, {sample: region}). Unlike guides, a spec with no '=' is ONE region
    for the whole job and is not split on commas: "160-180, 200-220" must not quietly become the last
    of the two — it is reported as unreadable instead (see region_problems)."""
    spec = (spec or "").strip()
    if "=" not in spec:
        return spec, {}
    default, per = parse_per_sample(spec)
    return default, per


def _per_sample_get(per: dict, sample: str, default: str = "") -> str:
    """Exact name first, then the same name in any case — 's1=' meant S1."""
    if sample in per:
        return per[sample]
    low = {k.lower(): v for k, v in per.items()}
    return low.get((sample or "").lower(), default)


def region_for(spec: str, sample: str, record: str = "") -> tuple | None:
    """The region for this sample: one for the job ('160-180') or per sample ('S1=160-180; S2=…').
    A region may name the wild-type record it is on: 'WT_amplicon:160-180' (see region_record)."""
    default, per = split_region_spec(spec)
    txt = _per_sample_get(per, sample, default)
    return parse_region(_strip_record(txt))


def _strip_record(txt: str) -> str:
    """'WT_amplicon:160-180' → '160-180'. A bare '160:180' is a range, not a record."""
    m = re.match(r"^\s*([A-Za-z_][\w.|-]*)\s*:\s*(.+)$", txt or "")
    return m.group(2) if m and parse_region(m.group(2)) else (txt or "")


def region_record(spec: str, sample: str) -> str:
    """The record named in front of the region, '' if none."""
    default, per = split_region_spec(spec)
    txt = _per_sample_get(per, sample, default)
    m = re.match(r"^\s*([A-Za-z_][\w.|-]*)\s*:\s*(.+)$", txt or "")
    return m.group(1) if m and parse_region(m.group(2)) else ""


def region_problems(spec: str) -> list[str]:
    """What cannot be read in a region spec — said at the start of the run, not discovered as a
    missing section at the end."""
    default, per = split_region_spec(spec)
    bad = []
    if default and not parse_region(_strip_record(default)):
        bad.append(f"'{default}'" + (" — one region per sample; for several samples write "
                                     "S1=160-180; S2=200-220" if "," in default else ""))
    bad += [f"{k}='{v}'" for k, v in per.items() if not parse_region(_strip_record(v))]
    for txt in ([default] if default else []) + list(per.values()):
        r = parse_region(_strip_record(txt))
        if r and r[1] - r[0] + 1 > MAX_REGION:
            bad.append(f"'{txt}' is {r[1] - r[0] + 1} bp — longer than the {MAX_REGION} bp a region "
                       "may be (a typo on a large reference?)")
    return bad


def region_site(ref: str, lo: int, hi: int) -> dict | str:
    """What find_cut() gives for a guide, for a region: the window bounds, and a centre for the figures.
    A string when the region does not fit the wild-type sequence (said, not silently clipped)."""
    n = len(ref or "")
    if hi >= n:
        return (f"the region {lo + 1}-{hi + 1} runs past the end of the wild-type sequence "
                f"({n} bp) — check the positions against the reference")
    if hi - lo + 1 > MAX_REGION:
        return (f"the region {lo + 1}-{hi + 1} is {hi - lo + 1} bp, longer than the {MAX_REGION} bp a "
                "region may be — the editing analysis looks at a site, not a whole reference")
    return {"cut": (lo + hi + 1) // 2, "region": [lo + 1, hi + 1], "lo": lo, "hi": hi,
            "strand": "", "pam": "", "pam_ok": True, "hits": 1, "other_cuts": [], "mode": "region"}


def pam_matches(seq: str, pam: str) -> bool:
    if len(seq) < len(pam):
        return False
    return all(b in IUPAC.get(p, p) for p, b in zip(pam.upper(), seq.upper()))


def find_cuts(ref: str, guide: str, pam: str = "NGG", cut_offset: int = 3,
              pam_side: str = "3prime") -> list:
    """Every place the guide sits in the reference, hits with a PAM first.

    3prime (Cas9): 5'-[protospacer][PAM]-3', the blunt cut cut_offset bp 5' of the PAM.
    5prime (Cas12a): 5'-[PAM][protospacer]-3', the cut cut_offset bp into the protospacer from its
    PAM-proximal end (Cas12a cuts staggered ~18-23 nt away; the offset is a job field).
    cut = the reference index the cut falls before (0-based boundary)."""
    ref, guide = (ref or "").upper(), (guide or "").upper()
    if not guide or len(guide) < 12 or not ref:
        return []
    five = str(pam_side).startswith("5")
    out = []
    for strand, q in (("+", guide), ("-", rc(guide))):
        start = 0
        while True:
            i = ref.find(q, start)
            if i < 0:
                break
            start = i + 1
            j = i + len(q)
            # the cut is cut_offset bp from the protospacer's PAM-proximal end, away from the PAM
            if (strand == "+") != five:          # the PAM is on the right of the match in the reference
                pseq = ref[j:j + len(pam)]
                if strand == "-":
                    pseq = rc(pseq)
                cut = j - cut_offset
            else:                                 # the PAM is on the left of the match
                pseq = ref[max(0, i - len(pam)):i]
                if strand == "-":
                    pseq = rc(pseq)
                cut = i + cut_offset
            out.append({"cut": max(0, min(len(ref), cut)), "strand": strand, "guide_start": i,
                        "guide_end": j, "pam": pseq, "pam_ok": pam_matches(pseq, pam)})
    out.sort(key=lambda d: (not d["pam_ok"], d["cut"]))
    return out


def find_cut(ref: str, guide: str, pam: str = "NGG", cut_offset: int = 3,
             pam_side: str = "3prime") -> dict | None:
    """The best place for the guide (a hit with the PAM first), with 'hits' = how many were found."""
    out = find_cuts(ref, guide, pam, cut_offset, pam_side)
    if not out:
        return None
    best = dict(out[0])
    best["hits"] = len(out)
    best["other_cuts"] = [d["cut"] + 1 for d in out[1:]]
    return best


# ── per-read classification ──────────────────────────────────────────────────
class Profile:
    """Counts of one sample against the unedited reference. Per-position counts are kept for the
    region around the cut only (the window is always inside it), so a whole-genome reference costs
    no more than an amplicon."""

    def __init__(self, ref: str, cut: int, window: int, lo: int | None = None, hi: int | None = None):
        n = len(ref)
        self.ref, self.cut, self.window = ref, cut, window
        self.sub_min_q = 0        # short reads: a base under this quality is not evidence of a substitution
        self.sub_any = 0          # reads with a substitution when every base counts, whatever its quality
        if lo is not None and hi is not None:
            # a region given by its two ends (no guide): the window IS the region, not ±W around a cut
            self.lo, self.hi = max(0, lo), min(n - 1, hi)
            window = max(cut - self.lo, self.hi - cut + 1)
        else:
            self.lo = max(0, cut - window)
            self.hi = min(n - 1, cut + window - 1)     # inclusive
        span = max(MAXP, window + 5)
        self.r0 = max(0, cut - span)
        self.r1 = min(n, cut + span)
        m = max(0, self.r1 - self.r0)
        self.n = n
        self.total = 0            # primary alignments on this reference
        self.spanning = 0         # reads that cover the whole window (the denominator)
        self.partial = 0          # reads that reach into the window but do not cover it
        self.suppl = 0            # supplementary alignments (a read split by a large event)
        self.unmod = self.ins = self.dele = self.sub = self.indel = self.modified = 0
        self.only = Counter()     # one class per read: deletion > insertion > substitution > unmodified
        self.ins_bp = Counter()
        self.del_bp = Counter()
        self.net = Counter()
        self.pos_sub = [0] * m
        self.pos_ins = [0] * m
        self.pos_del = [0] * m
        self.pos_cov = [0] * m
        self.pos_low = [0] * m    # bases under sub_min_q
        self.base = [[0] * 5 for _ in range(m)]    # A C G T del
        self.alleles = Counter()

    # -- one read -------------------------------------------------------------
    def add(self, pos0: int, cigar: str, seq: str, qual: str = ""):
        """Walk the CIGAR once: collect what happens inside the window and inside the kept region,
        then commit only if the read spans the whole window (so numerator and denominator agree)."""
        ref, r0, r1 = self.ref, self.r0, self.r1
        r, q = pos0, 0
        subs, inss, dels = [], [], []
        low = self.sub_min_q if self.sub_min_q > 0 and len(qual) == len(seq) else 0
        weak, any_sub = {}, False                 # ref positions read by a base of low quality: read index -> ref base
        obs, dobs = [], []                        # (ref pos, base code) and deleted positions, in region
        for ln, op in CIG.findall(cigar):
            ln = int(ln)
            if op in "M=X":
                a0, a1 = max(r, r0), min(r + ln, r1)
                for rp in range(a0, a1):
                    qp = q + (rp - r)
                    if qp >= len(seq):
                        break
                    b = seq[qp]
                    differs = b != "N" and ref[rp] in "ACGT" and b != ref[rp]
                    any_sub = any_sub or (differs and self.lo <= rp <= self.hi)
                    if low and ord(qual[qp]) - 33 < low:
                        obs.append((rp, -2))
                        if differs or b == "N":
                            weak[qp] = ref[rp]
                        continue
                    obs.append((rp, "ACGT".find(b)))
                    if differs:
                        subs.append(rp)
                r += ln
                q += ln
            elif op == "I":
                inss.append((r, ln, q))
                q += ln
            elif op in "DN":
                dels.append((r, ln))
                for rp in range(max(r, r0), min(r + ln, r1)):
                    dobs.append(rp)
                r += ln
            elif op == "S":
                q += ln
            # H consumes neither the reference nor SEQ; P consumes neither
        self.total += 1
        end = r
        if not (pos0 <= self.lo and end >= self.hi + 1):
            if pos0 <= self.hi and end > self.lo:
                self.partial += 1                 # overlaps the window but does not cover it
            return
        self.spanning += 1
        for rp, c in obs:
            self.pos_cov[rp - r0] += 1
            if c >= 0:
                self.base[rp - r0][c] += 1
            elif c == -2:
                self.pos_low[rp - r0] += 1
        for rp in dobs:
            self.pos_cov[rp - r0] += 1
            self.pos_del[rp - r0] += 1
            self.base[rp - r0][4] += 1
        for rp in subs:
            if r0 <= rp < r1:
                self.pos_sub[rp - r0] += 1
        # events inside the window; an insertion at the very start or end of the alignment is an
        # alignment artefact, not an edit
        w_ins = [(p, L) for p, L, _qp in inss if self.lo <= p <= self.hi + 1 and pos0 < p < end]
        w_del = [(p, L) for p, L in dels if p <= self.hi and p + L - 1 >= self.lo]
        w_sub = [p for p in subs if self.lo <= p <= self.hi]
        for p, _L in w_ins:
            if r0 <= p < r1:
                self.pos_ins[p - r0] += 1
        ib = sum(L for _p, L in w_ins)
        db = sum(L for _p, L in w_del)             # the whole deletion, not only its part in the window
        if w_ins:
            self.ins += 1
            self.ins_bp[ib] += 1
        if w_del:
            self.dele += 1
            self.del_bp[db] += 1
        if w_sub:
            self.sub += 1
        if any_sub:
            self.sub_any += 1
        if w_ins or w_del:
            self.indel += 1
            self.net[ib - db] += 1
        if w_ins or w_del or w_sub:
            self.modified += 1
        else:
            self.unmod += 1
        self.only["deletion" if w_del else "insertion" if w_ins else
                   "substitution" if w_sub else "unmodified"] += 1
        if weak:                                  # shown as the wild-type base: one sequencing error is not an allele
            seq = "".join(weak.get(i, c) for i, c in enumerate(seq))
        self.alleles[self._allele(pos0, cigar, seq)] += 1

    def _allele(self, pos0: int, cigar: str, seq: str) -> str:
        """The window as this read reads it: '-' for a deleted base, inserted bases in lower case."""
        out, r, q = [], pos0, 0
        for ln, op in CIG.findall(cigar):
            ln = int(ln)
            if op in "M=X":
                for k in range(max(0, self.lo - r), min(ln, self.hi + 1 - r)):
                    if q + k < len(seq):
                        out.append(seq[q + k])
                r += ln
                q += ln
            elif op == "I":
                if self.lo <= r <= self.hi + 1 and pos0 < r:
                    out.append(seq[q:q + ln].lower())
                q += ln
            elif op in "DN":
                for k in range(max(0, self.lo - r), min(ln, self.hi + 1 - r)):
                    out.append("-")
                r += ln
            elif op == "S":
                q += ln
        a = "".join(out)
        return a if len(a) <= MAX_ALLELE else f"{a[:MAX_ALLELE]}…(+{len(a) - MAX_ALLELE} bp)"

    # -- result ---------------------------------------------------------------
    def pct(self, x: int) -> float:
        return round(100.0 * x / self.spanning, 2) if self.spanning else 0.0

    def _weak_share(self) -> float:
        """% of the bases in the window that are under sub_min_q: a read is not judged at those."""
        a, b = self.lo - self.r0, self.hi + 1 - self.r0
        return round(100.0 * sum(self.pos_low[a:b]) / max(1, sum(self.pos_cov[a:b])), 1)

    def allele_type(self, a: str, wt: str) -> str:
        if "-" in a:
            return "deletion"
        if any(c.islower() for c in a):
            return "insertion"
        if len(a) == len(wt) and all(x == y or x not in "ACGT" or y not in "ACGT" for x, y in zip(a, wt)):
            return "unmodified"
        return "substitution"

    def result(self, guide: dict | None, top_alleles: int = 12) -> dict:
        wt = self.ref[self.lo:self.hi + 1]
        al = [{"allele": a, "reads": n, "percent": self.pct(n), "type": self.allele_type(a, wt)}
              for a, n in self.alleles.most_common(top_alleles)]
        mode = (guide or {}).get("mode", "guide")
        return {
            "version": VERSION, "cut": self.cut, "window": self.window, "mode": mode,
            "window_start": self.lo + 1, "window_end": self.hi + 1, "wt_window": wt,
            "pos_start": self.r0, "guide": guide or {},
            "reads_aligned": self.total, "reads_spanning": self.spanning,
            "reads_partial": self.partial, "reads_supplementary": self.suppl,
            "unmodified": self.unmod, "modified": self.modified,
            "insertion": self.ins, "deletion": self.dele, "substitution": self.sub, "indel": self.indel,
            "pct_unmodified": self.pct(self.unmod), "pct_modified": self.pct(self.modified),
            "pct_insertion": self.pct(self.ins), "pct_deletion": self.pct(self.dele),
            "pct_substitution": self.pct(self.sub), "pct_indel": self.pct(self.indel),
            "pct_only_deletion": self.pct(self.only["deletion"]),
            "pct_only_insertion": self.pct(self.only["insertion"]),
            "pct_only_substitution": self.pct(self.only["substitution"]),
            "ins_size": sorted(self.ins_bp.items()), "del_size": sorted(self.del_bp.items()),
            "net_size": sorted(self.net.items()),
            "pos_sub": self.pos_sub, "pos_ins": self.pos_ins, "pos_del": self.pos_del,
            "pct_weak_bases": self._weak_share(), "sub_min_q": self.sub_min_q, "pct_substitution_any": self.pct(self.sub_any),
            "pos_cov": self.pos_cov, "pos_low": self.pos_low, "base": self.base, "alleles": al,
        }


def profile_reads(ref_fa: Path, ref_name: str, ref_seq: str, reads, cut: int, window: int,
                  threads: int, logf: Path, minimap2, preset: str = "map-ont",
                  min_mapq: int = 1, lo: int | None = None, hi: int | None = None, sub_min_q: int = 0) -> Profile | None:
    """minimap2 straight into the classifier (no SAM on disk). reads: path or list of paths (read 1 and
    read 2 of paired short reads with preset 'sr': minimap2 pairs them, and a fragment whose both mates
    span the window is counted once)."""
    qs = reads if isinstance(reads, (list, tuple)) else [reads]
    cmd = [str(minimap2.path), "-ax", preset, "-t", str(threads), "--secondary=no", str(ref_fa)] + \
          [str(q) for q in qs]
    P = Profile(ref_seq, cut, window, lo, hi)
    P.sub_min_q = max(0, int(sub_min_q or 0))
    counted = set()
    logf.parent.mkdir(parents=True, exist_ok=True)
    with open(logf, "a") as lf:
        lf.write(f"\n### {' '.join(cmd)}\n")
        lf.flush()
        env = minimap2.env() if hasattr(minimap2, "env") else None
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lf, env=env, text=True, bufsize=1 << 20)
        for line in p.stdout:
            if line.startswith("@"):
                continue
            f = line.split("\t", 11)
            if len(f) < 10 or f[2] != ref_name:
                continue
            flag = int(f[1])
            if flag & 2048:
                P.suppl += 1
                continue
            if flag & (4 | 256) or int(f[4]) < min_mapq:
                continue
            if flag & 1 and f[0] in counted:          # paired reads: one DNA fragment is counted once
                continue
            before = P.spanning
            P.add(int(f[3]) - 1, f[5], f[9].upper(), f[10] if len(f) > 10 else "")
            if flag & 1 and P.spanning > before:
                counted.add(f[0])
        rc_ = p.wait()
    return P if rc_ == 0 else None


# ── background (an unedited control sample) ──────────────────────────────────
PCT_KEYS = ("insertion", "deletion", "substitution", "indel", "modified",
            "only_deletion", "only_insertion", "only_substitution")


def is_control(name: str) -> bool:
    return bool(CONTROL_RX.search(name or ""))


def apply_control(rows: list, control_names: set) -> list:
    """rows: [{'set','sample','target', …result…}]. Adds corrected_* against the control of the same
    set + target (a control of the same set is used first, else any control of that target).
    Returns the names of the (set, target) pairs that had more than one control."""
    ctrl, dup = {}, []
    for r in rows:
        if r["sample"] in control_names:
            k = (r["set"], r["target"])
            if k in ctrl:
                dup.append(f"{r['set']}/{r['target']}: {ctrl[k]['sample']} + {r['sample']}")
                continue                      # the first control of a set + target wins, not the last
            ctrl[k] = r
            ctrl.setdefault((None, r["target"]), r)
    for r in rows:
        c = ctrl.get((r["set"], r["target"])) or ctrl.get((None, r["target"]))
        r["is_control"] = r["sample"] in control_names
        if not c or c is r:
            continue
        # A background measured over a different stretch of the wild type is not this sample's
        # background: with per-sample regions (or guides) the control's window can differ, and
        # subtracting it anyway gives a corrected value for a window nobody measured.
        if (c.get("window_start"), c.get("window_end")) != (r.get("window_start"), r.get("window_end")):
            r["note"] = "; ".join(x for x in (r.get("note"), (
                f"not corrected: the control {c['sample']} was measured over "
                f"{c.get('window_start')}-{c.get('window_end')}, this sample over "
                f"{r.get('window_start')}-{r.get('window_end')}")) if x)
            continue
        r["control_sample"] = c["sample"]
        for k in PCT_KEYS:
            r[f"corrected_pct_{k}"] = round(max(0.0, r[f"pct_{k}"] - c[f"pct_{k}"]), 2)
            r[f"background_pct_{k}"] = c[f"pct_{k}"]
    return dup


# ── figures ──────────────────────────────────────────────────────────────────
INK, MUT, GRID = "#1f2937", "#6b7280", "#e5e7eb"
COL = {"unmodified": "#9ca3af", "insertion": "#2e8b57", "deletion": "#c0392b", "substitution": "#2f6fb0"}


def _esc(s) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def _label(r: dict, many_sets: bool) -> str:
    return (f"{r.get('set')} · " if many_sets and r.get("set") else "") + str(r.get("sample", ""))


def _short_labels(names: list, width: int = 38) -> list:
    """Names that fit beside the bars: what all of them start with goes first, then the end."""
    long_ = [n for n in names if len(n) > width]
    if not long_:
        return names
    pre = os.path.commonprefix(long_) if len(set(long_)) > 1 else ""
    k = max(pre.rfind(c) for c in "_- ·") + 1
    out = [n if len(n) <= width else (n[k:] or n) for n in names]
    out = [n if len(n) <= width else n[:width - 1] + "…" for n in out]
    if len(set(out)) < len(set(names)):             # the end is what tells them apart
        out = [n if len(n) <= width else n[:10] + "…" + n[-(width - 11):] for n in names]
    return out


def svg_stacked(rows: list, w: int = 720, corrected: bool = False) -> str:
    """One bar per sample: each read in one class only (deletion > insertion > substitution >
    unmodified), so the bar is exactly 100 %."""
    if not rows:
        return ""
    pre = "corrected_pct_only_" if corrected else "pct_only_"
    many = len({r.get("set") for r in rows}) > 1
    lab = _short_labels([_label(r, many) for r in rows])
    lw = min(230, max(70, int(max(len(x) for x in lab) * 5.8) + 10))
    rh, pt, pr = 22, 34, 66
    h = pt + rh * len(rows) + 46
    W = w - lw - pr
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="9"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="16" text-anchor="middle" font-size="11" font-weight="bold" fill="{INK}">'
         + ("Editing per sample (control subtracted)" if corrected else "Editing per sample")
         + "</text>"]
    for g in range(0, 101, 20):
        x = lw + W * g / 100
        o.append(f'<line x1="{x:.1f}" y1="{pt - 6}" x2="{x:.1f}" y2="{pt + rh * len(rows)}" stroke="{GRID}"/>'
                 f'<text x="{x:.1f}" y="{pt - 9}" text-anchor="middle" fill="{MUT}" font-size="8">{g}%</text>')
    for i, r in enumerate(rows):
        y = pt + i * rh
        o.append(f'<text x="{lw - 6}" y="{y + rh * 0.68:.1f}" text-anchor="end" fill="{INK}">'
                 f'{_esc(lab[i])}</text>')
        if not r.get("reads_spanning"):
            o.append(f'<rect x="{lw}" y="{y + 3}" width="{W}" height="{rh - 7}" fill="#fff" '
                     f'stroke="{GRID}"/><text x="{lw + W / 2:.1f}" y="{y + rh * 0.68:.1f}" '
                     f'text-anchor="middle" fill="{MUT}" font-size="8.5">no read spans the window</text>')
            continue
        x = lw
        parts = [(k, max(0.0, r.get(pre + k, 0.0))) for k in ("deletion", "insertion", "substitution")]
        tot = min(100.0, sum(v for _k, v in parts))
        parts.append(("unmodified", max(0.0, 100.0 - tot)))
        for k, v in parts:
            bw = W * max(0.0, v) / 100
            if bw > 0.3:
                o.append(f'<rect x="{x:.1f}" y="{y + 3}" width="{bw:.1f}" height="{rh - 7}" fill="{COL[k]}"/>')
            x += bw
        o.append(f'<text x="{lw + W + 4}" y="{y + rh * 0.68:.1f}" fill="{INK}" font-size="8.5">'
                 f'{tot:.1f}% mod</text>')
    yb = pt + rh * len(rows) + 16
    for i, k in enumerate(("deletion", "insertion", "substitution", "unmodified")):
        x = lw + i * 120
        o.append(f'<rect x="{x}" y="{yb}" width="10" height="10" fill="{COL[k]}"/>'
                 f'<text x="{x + 14}" y="{yb + 9}" fill="{INK}" font-size="8.5">{k}</text>')
    o.append("</svg>")
    return "".join(o)


def svg_hist(res: dict, w: int = 460, h: int = 200) -> str:
    """Indel size distribution: net length change per read (negative = deletion). The 80 most
    frequent sizes are drawn, in size order."""
    data = [(k, v) for k, v in (res.get("net_size") or []) if k != 0]
    if not data:
        return ""
    data = sorted(sorted(data, key=lambda kv: -kv[1])[:80])
    pl, pr, pt, pb = 40, 10, 24, 34
    W, H = w - pl - pr, h - pt - pb
    mx = max(v for _k, v in data) or 1
    bw = W / len(data)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="8"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="14" text-anchor="middle" font-size="10" font-weight="bold" fill="{INK}">'
         "Indel size (bp) in the window</text>"]
    for i, (k, v) in enumerate(data):
        bh = H * v / mx
        x = pl + i * bw
        o.append(f'<rect x="{x + bw * .12:.1f}" y="{pt + H - bh:.1f}" width="{max(1.0, bw * .76):.1f}" '
                 f'height="{bh:.1f}" fill="{COL["deletion"] if k < 0 else COL["insertion"]}"/>')
        if len(data) <= 30 or i % max(1, len(data) // 20) == 0:
            o.append(f'<text x="{x + bw / 2:.1f}" y="{pt + H + 10}" text-anchor="middle" fill="{MUT}">{k:+d}</text>')
    o.append(f'<line x1="{pl}" y1="{pt + H}" x2="{pl + W}" y2="{pt + H}" stroke="{INK}"/>'
             f'<text x="{pl - 4}" y="{pt + 6}" text-anchor="end" fill="{MUT}">{mx}</text>'
             f'<text x="{pl + W / 2}" y="{h - 4}" text-anchor="middle" fill="{INK}">'
             "net length change per read (bp)</text></svg>")
    return "".join(o)


def svg_positions(res: dict, w: int = 720, h: int = 210) -> str:
    """Modification by position around the cut site: % of the spanning reads with a substitution,
    an insertion or a deletion at each reference position."""
    n = len(res.get("pos_sub") or [])
    sp = res.get("reads_spanning") or 0
    if not n or not sp:
        return ""
    off = res.get("pos_start", 0)
    cut = res["cut"]
    pl, pr, pt, pb = 42, 10, 26, 38
    W, H = w - pl - pr, h - pt - pb
    xs = W / max(1, n)
    low, cov = res.get("pos_low") or [0] * n, res.get("pos_cov") or [sp] * n
    subs = res["pos_sub"]
    if res.get("sub_min_q"):                        # of the bases that were judged, as in the per-position table
        subs = [v * sp / max(1, c - w_) for v, c, w_ in zip(subs, cov, low)]
    series = [("deletion", res["pos_del"]), ("insertion", res["pos_ins"]), ("substitution", subs)]
    mx = max([100.0 * v / sp for _k, arr in series for v in arr] + [1.0])
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="8"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="15" text-anchor="middle" font-size="10" font-weight="bold" fill="{INK}">'
         "Modification by position (% of reads)</text>"]
    wl, wh = res["window_start"] - 1 - off, res["window_end"] - off
    x0, x1 = pl + max(0, wl) * xs, pl + min(n, wh) * xs
    o.append(f'<rect x="{x0:.1f}" y="{pt}" width="{max(1, x1 - x0):.1f}" height="{H}" fill="#fef3c7"/>')
    for k, arr in series:
        pts = " ".join(f"{pl + i * xs:.1f},{pt + H - H * (100.0 * v / sp) / mx:.1f}"
                       for i, v in enumerate(arr))
        o.append(f'<polyline points="{pts}" fill="none" stroke="{COL[k]}" stroke-width="1.1"/>')
    if res.get("mode") != "region":                 # a region has no cut site to mark
        xc = pl + (cut - off) * xs
        o.append(f'<line x1="{xc:.1f}" y1="{pt}" x2="{xc:.1f}" y2="{pt + H}" stroke="#111" stroke-dasharray="3,2"/>'
                 f'<text x="{xc:.1f}" y="{pt - 4}" text-anchor="middle" fill="{INK}" font-size="8">cut</text>')
    else:
        o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{pt - 4}" text-anchor="middle" fill="{INK}" '
                 f'font-size="8">region {res["window_start"]}-{res["window_end"]}</text>')
    for g in (0, 0.5, 1.0):
        y = pt + H - H * g
        o.append(f'<line x1="{pl}" y1="{y:.1f}" x2="{pl + W}" y2="{y:.1f}" stroke="{GRID}"/>'
                 f'<text x="{pl - 4}" y="{y + 3:.1f}" text-anchor="end" fill="{MUT}">{mx * g:.1f}%</text>')
    for i, (k, _a) in enumerate(series):
        x = pl + i * 110
        o.append(f'<rect x="{x}" y="{h - 14}" width="9" height="9" fill="{COL[k]}"/>'
                 f'<text x="{x + 13}" y="{h - 6}" fill="{INK}" font-size="8.5">{k}</text>')
    o.append(f'<text x="{pl + W}" y="{h - 6}" text-anchor="end" fill="{MUT}">reference position '
             f'{off + 1}-{off + n}</text></svg>')
    return "".join(o)


def svg_nucleotides(res: dict, w: int = 720, h: int = 190, span: int = 20) -> str:
    """A / C / G / T / deletion per position inside and around the window (stacked %)."""
    base = res.get("base") or []
    if not base:
        return ""
    off = res.get("pos_start", 0)
    cut, n = res["cut"], len(base)
    region = res.get("mode") == "region"
    if region:
        # the whole region and 5 bases either side, not ±20 around its middle
        lo = max(0, res["window_start"] - 1 - 5 - off)
        hi = min(n, res["window_end"] + 5 - off)
    else:
        lo, hi = max(0, cut - span - off), min(n, cut + span - off)
    if hi <= lo:
        return ""
    pl, pr, pt, pb = 34, 10, 26, 40
    W, H = w - pl - pr, h - pt - pb
    bw = W / max(1, hi - lo)
    cols = {"A": "#2e8b57", "C": "#2f6fb0", "G": "#e0a21b", "T": "#c0392b", "-": "#9ca3af"}
    ref = res.get("ref") or ""
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
         f'font-family="DejaVu Sans" font-size="8"><rect width="{w}" height="{h}" fill="#fff"/>',
         f'<text x="{w / 2}" y="15" text-anchor="middle" font-size="10" font-weight="bold" fill="{INK}">'
         + ("Nucleotide per position in and around the region" if res.get("mode") == "region"
            else "Nucleotide per position around the cut site") + "</text>"]
    for i in range(lo, hi):
        tot = sum(base[i]) or 1
        y = pt
        x = pl + (i - lo) * bw
        for k, c in enumerate("ACGT-"):
            bh = H * base[i][k] / tot
            if bh > 0.2:
                o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(.8, bw - .6):.1f}" height="{bh:.1f}" '
                         f'fill="{cols[c]}"/>')
            y += bh
        if bw >= 7:
            o.append(f'<text x="{x + bw / 2:.1f}" y="{pt + H + 9}" text-anchor="middle" fill="{INK}" '
                     f'font-size="7.5">{_esc(ref[off + i:off + i + 1])}</text>')
    if region:                              # shade the region; there is no cut to mark
        xa = pl + (res["window_start"] - 1 - off - lo) * bw
        xb = pl + (res["window_end"] - off - lo) * bw
        o.insert(2, f'<rect x="{xa:.1f}" y="{pt - 3}" width="{max(1, xb - xa):.1f}" height="{H + 6}" '
                    f'fill="#fef3c7"/>')
    else:
        xc = pl + (cut - off - lo) * bw
        o.append(f'<line x1="{xc:.1f}" y1="{pt - 3}" x2="{xc:.1f}" y2="{pt + H + 3}" stroke="#111" '
                 f'stroke-dasharray="3,2"/><text x="{xc:.1f}" y="{pt - 5}" text-anchor="middle" '
                 f'font-size="8" fill="{INK}">cut</text>')
    for i, c in enumerate("ACGT-"):
        x = pl + i * 70
        o.append(f'<rect x="{x}" y="{h - 14}" width="9" height="9" fill="{cols[c]}"/>'
                 f'<text x="{x + 13}" y="{h - 6}" fill="{INK}" font-size="8.5">'
                 f'{"deletion" if c == "-" else c}</text>')
    o.append(f'<text x="{pl + W}" y="{h - 6}" text-anchor="end" fill="{MUT}">positions '
             f'{off + lo + 1}-{off + hi}</text></svg>')
    return "".join(o)


# ── tables ───────────────────────────────────────────────────────────────────
SUMMARY_COLS = ["Set", "Sample", "Wild_type", "Guide", "PAM", "Cut_position", "Window",
                "Reads_aligned", "Reads_spanning", "Percent_modified", "Percent_insertion",
                "Percent_deletion", "Percent_substitution", "Percent_indel", "Percent_unmodified",
                "Reads_insertion", "Reads_deletion", "Reads_substitution", "Reads_unmodified",
                "Control_sample", "Background_percent_indel", "Corrected_percent_indel",
                "Background_percent_substitution", "Corrected_percent_substitution",
                "Corrected_percent_modified", "Note"]


def note_of(r: dict) -> str:
    out = []
    if not r.get("reads_spanning"):
        out.append("no read spans the window — the percentages are not meaningful")
    elif r["reads_spanning"] < 100:
        out.append(f"only {r['reads_spanning']} read(s) span the window — the percentages are indicative")
    if r.get("reads_partial"):
        out.append(f"{r['reads_partial']} read(s) reach into the window but do not cover it (not counted)")
    if r.get("reads_supplementary"):
        out.append(f"{r['reads_supplementary']} supplementary alignment(s): reads split by a large "
                   "deletion or rearrangement are not classified")
    if r.get("sub_min_q"):
        out.append(f"substitutions counted at bases of quality ≥ Q{r['sub_min_q']} "
                   f"({r.get('pct_substitution_any', 0):.2f}% with every base, where sequencing errors count too)")
        if r.get("pct_weak_bases", 0) >= WEAK_WARN:
            out.append(f"{r['pct_weak_bases']:g}% of the bases in the window are under Q{r['sub_min_q']} and were not judged: a real "
                       "substitution is underestimated here — a lower quality limit counts more of them")
    g = r.get("guide") or {}
    if g.get("hits", 1) > 1:
        out.append(f"the guide is in the wild type {g['hits']} times (also before position(s) "
                   + ", ".join(str(x) for x in g.get("other_cuts", [])) + ") — the first was used")
    if not g.get("pam_ok", True):
        out.append("no PAM beside the protospacer")
    return "; ".join(out + ([r["note"]] if r.get("note") else []))


def window_label(r: dict) -> str:
    """'±10 bp' around a guide's cut; '160-180' for a region given without a guide."""
    if r.get("mode") == "region":
        return f"{r.get('window_start')}-{r.get('window_end')}"
    return f"±{r.get('window', '')} bp"


def summary_row(r: dict) -> list:
    g = r.get("guide") or {}
    region = r.get("mode") == "region"
    return [r.get("set", ""), r.get("sample", ""), r.get("reference", r.get("target", "")),
            "(region, no guide)" if region else g.get("guide", ""), "" if region else g.get("pam", ""),
            "" if (r.get("cut") is None or region) else r["cut"] + 1, window_label(r),
            r.get("reads_aligned", 0), r.get("reads_spanning", 0),
            r.get("pct_modified", 0), r.get("pct_insertion", 0), r.get("pct_deletion", 0),
            r.get("pct_substitution", 0), r.get("pct_indel", 0), r.get("pct_unmodified", 0),
            r.get("insertion", 0), r.get("deletion", 0), r.get("substitution", 0), r.get("unmodified", 0),
            r.get("control_sample", ""), r.get("background_pct_indel", ""), r.get("corrected_pct_indel", ""),
            r.get("background_pct_substitution", ""), r.get("corrected_pct_substitution", ""),
            r.get("corrected_pct_modified", ""), note_of(r)]


def position_rows(r: dict) -> list:
    """A/C/G/T/deletion counts and the modification rate per reference position, around the cut.
    The percentages are of the reads that cover that position."""
    out = [["Position", "Reference_base", "Reads", "A", "C", "G", "T", "Deletion", "Insertion_before",
            "Percent_substitution", "Percent_deletion", "Percent_insertion"]]
    low = (r.get("pos_low") or []) if r.get("sub_min_q") else []
    if low:
        out[0].append(f"Bases_under_Q{r['sub_min_q']}")
    off = r.get("pos_start", 0)
    ref = r.get("ref") or ""
    for i, b in enumerate(r.get("base") or []):
        cov = r["pos_cov"][i]
        if not cov:
            continue
        out.append([off + i + 1, ref[off + i:off + i + 1], cov, b[0], b[1], b[2], b[3], b[4],
                    r["pos_ins"][i],
                    round(100.0 * r["pos_sub"][i] / max(1, cov - (low[i] if low else 0)), 3),
                    round(100.0 * r["pos_del"][i] / cov, 3),
                    round(100.0 * r["pos_ins"][i] / cov, 3)] + ([low[i]] if low else []))
    return out


def allele_rows(r: dict) -> list:
    out = [["Allele_in_window", "Type", "Reads", "Percent_of_spanning_reads"]]
    for a in r.get("alleles") or []:
        out.append([a["allele"], a["type"], a["reads"], a["percent"]])
    return out


def defs(cut_offset: int = 3, pam_side: str = "3prime", short: bool = False, sub_min_q: int = 0) -> list:
    side = "5\u2032 of the PAM" if str(pam_side).startswith("3") else "into the protospacer from the PAM"
    return [
        ["Term", "Meaning"],
        ["Quantification window", "±W bp around the predicted cut site; only events inside it are counted."],
        ["Region (no guide)", "When no guide was used, the window is the reference region given (e.g. "
         "160-180, 1-based, both ends included) and there is no cut site; everything else is the same. "
         "An insertion right at either edge (between 159 and 160, or 180 and 181) is counted, as it "
         "is at the edges of a guide's window."],
        ["Reads spanning", "Reads whose alignment covers the whole window — the denominator of every %."],
        ["% insertion / deletion / substitution",
         "Share of the spanning reads with at least one event of that kind inside the window. A read "
         "with an insertion and a substitution is counted in both, so these can add up to more than "
         "100 %."],
        ["% indel", "Share of the spanning reads with an insertion or a deletion — the usual NHEJ "
                    "editing readout."],
        ["% modified", "Share with any event (indel or substitution)."],
        ["% unmodified", "Share identical to the wild-type sequence inside the window."],
        ["The figures", "One class per read (deletion before insertion before substitution before "
                        "unmodified), so a bar is exactly 100 %."],
        ["Corrected %", "The control (unedited) sample's value subtracted; never below 0."],
        ["Cut position", f"Reference position the cut falls before: {cut_offset} bp {side}."],
        ["Per position", "Counts at each reference position around the cut; the percentages there are "
                         "of the reads covering that position"
                         + (" (substitutions: of the bases of enough quality)." if sub_min_q else ".")],
        ["Allele", "The window as the read reads it: '-' = deleted base, lower case = inserted bases."],
        ["Note", ("Short reads carry a base error now and then, mostly at bases of low quality: over a window of 20 "
                  "bases that alone gives a few per cent of reads with a 'substitution'. "
                  + (f"Substitutions are therefore counted at bases of quality ≥ Q{sub_min_q} only; a mismatch under it is "
                     "taken as the wild-type base. The Note column gives the value with every base. " if sub_min_q else "")
                  + "What is left can still be error; the indel numbers are far more robust.") if short else
                 "Nanopore reads carry 1-5 % base error, so a raw % substitution of a few per cent is "
                 "sequencing error, not editing; read the control-corrected value, and the indel "
                 "numbers, which are far more robust."],
    ]


DEFS = defs()
