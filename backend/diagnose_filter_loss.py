#!/usr/bin/env python3
"""diagnose_filter_loss.py — why did these samples lose their reads at filterAndTrim?

A DADA2 run can keep 35 % of the reads in some samples and 0.05 % in others with the same
settings. The report says "retained less than half … deserves a look at the raw read quality",
which is true and does not say what to do. This answers it: for the best and the worst samples it
reads cutadapt's own report (was the primer found? how long are the reads after trimming?) and
replays filterAndTrim's rules on the trimmed reads themselves — truncLen, truncQ = 2, maxN = 0,
maxEE — so the column that is near 100 % for a failed sample IS the reason.

  python3 ~/r16s-app/backend/diagnose_filter_loss.py <job id or results folder> [sample …]

With no samples named, the three best and the five worst (by reads kept) are compared.
Reads nothing outside the job's results folder; writes nothing.
"""
from __future__ import annotations

import csv
import glob
import gzip
import json
import os
import sys
from pathlib import Path


def results_dir(arg: str) -> Path:
    p = Path(arg).expanduser()
    if p.is_dir():
        return p
    return Path.home() / "r16s-app" / "backend" / "results" / arg


def trunc_lens(res: Path) -> tuple[int, int, float, float]:
    """truncLen F/R and maxEE F/R the run used. maxEE_R matters on its own: the app advises raising
    it for a poor reverse read, and judging R2 by maxEE_F called a healthy sample a maxEE failure."""
    try:
        p = json.loads((res / "run_params.json").read_text())
    except Exception:
        p = {}
    ee_f = float(p.get("maxEE_F") or p.get("maxEE") or 2.0)
    return (int(p.get("truncLen_F") or 0), int(p.get("truncLen_R") or 0),
            ee_f, float(p.get("maxEE_R") or ee_f))


def _num(x) -> int:
    """R writes NA for a sample missing from the final table (a control removed by decontam)."""
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def tracking(res: Path) -> list[tuple[str, int, int]]:
    """(sample, input, kept) from read_tracking.csv, best first."""
    rows = []
    try:
        with open(res / "read_tracking.csv") as f:
            for r in csv.DictReader(f):
                name = r.get("") or r.get("sample") or next(iter(r.values()))
                kept = r.get("after_qc") if r.get("after_qc") not in (None, "", "NA") else r.get("nonchim")
                rows.append((name, _num(r.get("input")), _num(kept)))
    except OSError:
        pass
    return sorted(rows, key=lambda x: -(x[2] / x[1] if x[1] else 0))


def reads(path: str, n: int = 20000) -> list[tuple[str, str]]:
    out = []
    with gzip.open(path, "rt") as f:
        while len(out) < n:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip()
            f.readline()
            q = f.readline().strip()
            out.append((s, q))
    return out


def replay(rs: list, trunc: int, max_ee: float) -> dict:
    """filterAndTrim's order: truncQ=2 cuts at the first Q<=2 base, then a read shorter than
    truncLen is dropped, then a read with an N, then one over maxEE."""
    c = {"pass": 0, "too_short": 0, "has_N": 0, "max_EE": 0, "lowQ_base": 0, "n": len(rs)}
    for s, q in rs:
        cut = next((i for i, ch in enumerate(q) if ord(ch) - 33 <= 2), len(q))
        if cut < len(q):
            c["lowQ_base"] += 1
        if trunc and min(cut, len(s)) < trunc:
            c["too_short"] += 1
            continue
        s2, q2 = (s[:trunc], q[:trunc]) if trunc else (s[:cut], q[:cut])
        if "N" in s2:
            c["has_N"] += 1
            continue
        if sum(10 ** (-(ord(ch) - 33) / 10) for ch in q2) > max_ee:
            c["max_EE"] += 1
            continue
        c["pass"] += 1
    return c


def pct(x, n):
    return f"{100 * x / n:5.1f}%" if n else "    —"


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print(__doc__)
        return 1
    res = results_dir(argv[0])
    cut = res / "cutadapt"
    if not cut.is_dir():
        print(f"no cutadapt folder in {res} — is this a DADA2 amplicon job?")
        return 1
    tf, tr, ee, ee_r = trunc_lens(res)
    track = tracking(res)
    # A sample that kept no reads at all is dropped before the tracking table is written, so it is
    # not in read_tracking.csv — and those are the samples this tool is for. Any sample with a
    # cutadapt report and no tracking row is one of them.
    tracked = {x[0] for x in track}
    dead = sorted(Path(j).name[:-len(".cutadapt.json")] for j in glob.glob(str(cut / "*.cutadapt.json"))
                  if Path(j).name[:-len(".cutadapt.json")] not in tracked)
    want = argv[1:] or [x[0] for x in track[:3]] + dead[:5] + [x[0] for x in track[-5:]]
    want = list(dict.fromkeys(want))         # a small run: the best and the worst overlap
    kept = {x[0]: x for x in track}
    print(f"{res.name} · truncLen {tf or '—'}/{tr or '—'} · maxEE {ee:g}/{ee_r:g}"
          + (f" · {len(dead)} sample(s) kept no reads at all and are not in read_tracking.csv" if dead else "")
          + "\n")
    print(f"{'sample':16s} {'kept':>7s} {'primer F/R':>12s} {'raw':>4s} {'trimmed F/R':>12s} │ "
          f"{'pass':>6s} {'short':>6s} {'has N':>6s} {'maxEE':>6s}   (filterAndTrim replayed, worse read of the pair)")
    verdicts = []
    for w in want:
        # the exact file: a prefix glob picked BS-2's report for sample BS ('-' sorts before '.')
        exact = cut / f"{w}.cutadapt.json"
        js = [str(exact)] if exact.exists() else []
        if not js:
            print(f"{w:16s} (no cutadapt report)")
            continue
        j = json.load(open(js[0]))
        rc, bp = j["read_counts"], j["basepair_counts"]
        n, o = rc["input"] or 1, rc["output"] or 1
        k = kept.get(w)
        kp = f"{100 * k[2] / k[1]:5.1f}%" if k and k[1] else ("  0.0%" if w in dead else "    —")
        p1, p2 = 100 * (rc.get("read1_with_adapter") or 0) / n, 100 * (rc.get("read2_with_adapter") or 0) / n
        raw, t1, t2 = bp["input_read1"] / n, bp["output_read1"] / o, (bp.get("output_read2") or 0) / o
        base = js[0][:-len(".cutadapt.json")]
        F, R = base + "_F_cut.fastq.gz", base + "_R_cut.fastq.gz"
        if not os.path.exists(F) and os.path.exists(base + "_cut.fastq.gz"):
            F = R = base + "_cut.fastq.gz"          # single-end: one file, judged once
        if os.path.exists(F) and os.path.exists(R):
            a = replay(reads(F), tf, ee)
            b = a if R == F else replay(reads(R), tr, ee_r)
            worst = lambda key: max(a[key] / max(a["n"], 1), b[key] / max(b["n"], 1))
            line = (f"{100 * min(a['pass'] / max(a['n'], 1), b['pass'] / max(b['n'], 1)):5.1f}% "
                    f"{100 * worst('too_short'):5.1f}% {100 * worst('has_N'):5.1f}% {100 * worst('max_EE'):5.1f}%")
            if worst("too_short") > 0.5:
                verdicts.append((w, f"most reads are shorter than truncLen after the primers are cut "
                                    f"(trimmed {t1:.0f}/{t2:.0f} bp vs {tf}/{tr})"))
            elif worst("max_EE") > 0.5:
                verdicts.append((w, "most reads fail maxEE — the quality is poor, not the length"))
            elif worst("has_N") > 0.5:
                verdicts.append((w, "most reads carry an N"))
        else:
            line = "the trimmed reads were cleaned up after the run"
        print(f"{w:16s} {kp:>7s} {p1:5.1f}%/{p2:5.1f}% {raw:4.0f} {t1:5.0f} / {t2:4.0f} │ {line}")
    if verdicts:
        print("\nWhat it means:")
        for w, v in verdicts:
            print(f"  {w}: {v}")
        if any("shorter than truncLen" in v for _w, v in verdicts):
            print("\n  A trimmed length far below the amplicon's own (about 400 bp for V3-V4) means the\n"
                  "  library is mostly short fragments — primer dimers or a failed PCR — and no truncLen\n"
                  "  brings those back. A trimmed length a few bases short of the others means the reads\n"
                  "  are fine — usually phased (spacer) primers, which leave every sample its own exact\n"
                  "  length. Run the whole job again with truncLen at or below the shortest sample's\n"
                  "  trimmed length (and F + R - 12 still above the longest amplicon) and they are kept;\n"
                  "  one setting for every sample keeps them comparable.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
