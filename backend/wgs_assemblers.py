"""WGS v2.58 — Unicycler as a second assembler and QUAST on every sample.

Pure pieces (argument builders, output parsers, the rule that picks the better assembly) are kept here so they
can be tested without the tools; ont_wgs_pipeline.py runs the commands.
"""
from __future__ import annotations

import re
from pathlib import Path

UNICYCLER_NA = "Unicycler ไม่ใช้กับข้อมูลชนิดนี้ — ใช้วิธีเดิม"
COMPLETENESS_STEP = 1.0          # percentage points of CheckM2 completeness that count as "better"


def _read_fasta(fa: Path):
    name, seq = None, []
    with open(fa) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = ln[1:], []
            elif ln:
                seq.append(ln.strip())
    if name is not None:
        yield name, "".join(seq)


def parse_unicycler_fasta(fa: Path, min_len: int):
    """Unicycler's assembly.fasta: '>1 length=4641652 depth=1.00x circular=true'."""
    recs, info = [], {}
    for header, seq in _read_fasta(fa):
        if len(seq) < min_len:
            continue
        nm = header.split()[0]
        m = re.search(r"depth=([\d.]+)x?", header)
        # Unicycler's depth is relative (the chromosome ≈ 1.00x), not read depth: kept apart so the
        # contig table and the mean-depth figure do not show "1x" next to Flye / SPAdes read depth
        info[nm] = {"cov": "", "rel_depth": float(m.group(1)) if m else None,
                    "circular": bool(re.search(r"circular=true", header, re.I)), "repeat": False}
        recs.append((nm, seq))
    recs.sort(key=lambda r: -len(r[1]))
    return recs, info


def unicycler_args(sr: dict, long_reads, out: Path, threads: int, min_len: int) -> list:
    a = ["-1", sr["r1"], "-2", sr["r2"]] if sr.get("paired") else ["-s", sr["r1"]]
    if long_reads:
        a += ["-l", long_reads]
    return a + ["-o", out, "-t", threads, "--min_fasta_length", min_len, "--keep", 0]


def quast_args(asms: list, out: Path, threads: int, min_contig: int, ref) -> list:
    a = ["-o", out, "-t", threads, "--min-contig", min_contig]
    if ref:
        a += ["-r", ref]
    return a + ["--labels", ",".join(lab for _p, lab in asms)] + [p for p, _lab in asms]


def _num(v: str):
    v = v.strip()
    for f in (int, float):
        try:
            return f(v)
        except ValueError:
            pass
    return v


def parse_quast_report(tsv: Path):
    """QUAST report.tsv (metric \\t value per assembly) → labels, rows in QUAST's order, values by label."""
    try:
        lines = [ln.rstrip("\n").split("\t") for ln in Path(tsv).read_text().splitlines() if ln.strip()]
    except OSError:
        return None
    if not lines or lines[0][0] != "Assembly":
        return None
    labels = lines[0][1:]
    rows, by = [], {lab: {} for lab in labels}
    for r in lines[1:]:
        vals = [_num(x) for x in r[1:]] + [""] * (len(labels) - len(r) + 1)
        rows.append([r[0]] + vals[:len(labels)])
        for lab, v in zip(labels, vals):
            by[lab][r[0]] = v
    return {"labels": labels, "rows": rows, "by": by}


def choose_assembly(cur: dict, uni: dict) -> dict:
    """The rule Boss chose: circular chromosome → CheckM2 completeness (≥ 1 point) → fewer contigs →
    tie = the current method. Each input: {label, circular_chromosome, completeness, contigs}."""
    vals = {"current": cur, "unicycler": uni}

    def out(pick, step, reason, reason_en):
        return {"picked": pick, "label": (uni if pick == "unicycler" else cur)["label"], "step": step,
                "reason": reason, "reason_en": reason_en, "values": vals}

    a, b = cur["label"], uni["label"]
    if bool(cur.get("circular_chromosome")) != bool(uni.get("circular_chromosome")):
        w, l_ = (uni, cur) if uni.get("circular_chromosome") else (cur, uni)
        return out("unicycler" if w is uni else "current", "circular",
                   f"เลือก {w['label']}: chromosome ปิดเป็นวง ({l_['label']}: ไม่ปิด)",
                   f"{w['label']} was used: its chromosome closed into a circular contig ({l_['label']}: not closed)")
    ca, cb = cur.get("completeness"), uni.get("completeness")
    if ca is not None and cb is not None and abs(cb - ca) >= COMPLETENESS_STEP:
        w, l_, wv, lv = (uni, cur, cb, ca) if cb > ca else (cur, uni, ca, cb)
        return out("unicycler" if w is uni else "current", "completeness",
                   f"เลือก {w['label']}: CheckM2 completeness {wv:.1f}% ({l_['label']}: {lv:.1f}%)",
                   f"{w['label']} was used: CheckM2 completeness {wv:.1f}% ({l_['label']}: {lv:.1f}%)")
    na, nb = int(cur.get("contigs") or 0), int(uni.get("contigs") or 0)
    if na != nb:
        w, l_, wv, lv = (uni, cur, nb, na) if nb < na else (cur, uni, na, nb)
        return out("unicycler" if w is uni else "current", "contigs",
                   f"เลือก {w['label']}: contig น้อยกว่า ({wv} เทียบกับ {lv} ของ {l_['label']})",
                   f"{w['label']} was used: fewer contigs ({wv} vs {lv} for {l_['label']})")
    return out("current", "tie", f"เลือก {a}: ผลเท่ากันทุกข้อกับ {b} — ใช้วิธีเดิม",
               f"{a} was used: the two assemblies tied on every criterion (default: the current method)")
