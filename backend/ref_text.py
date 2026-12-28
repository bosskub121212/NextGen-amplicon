#!/usr/bin/env python3
"""ref_text.py — what is typed or pasted in the Reference box of an ONT Long-PCR job (v2.85.8).

The box took NCBI accessions only. A wild-type sequence pasted into it was looked up at NCBI as if it were an
accession, came back as nothing, and the run finished with "references: none" and no CRISPR analysis (U2BI-198).

  split_references(text) -> (records [(name, seq)], pins {sample: name}, names [accession / record name], problems [str])

Read as a sequence: plain bases over any number of lines (spaces, line numbers, 5'- / -3', lower case and U are fine), FASTA
with one or more records, and per sample 'S1=ACGT…; S2=ACGT…'. Anything else must look like an accession or the name of a
record. Standard library only: main.py asks it before the run, longpcr_pipeline.py during it.
"""
from __future__ import annotations

import re

MIN_SEQ = 40                # fewer bases than this is a primer or a guide, not an amplicon
MAX_TEXT = 100_000          # the text travels as one command-line argument (Linux takes 128 KB)
FASTA_NAME = re.compile(r"ref|wild|wt", re.I)       # a FASTA in the upload counts as a reference by its file name
FASTA_EXTS = (".fasta", ".fa", ".fna", ".fas", ".fasta.gz", ".fa.gz")
_IUPAC = re.compile(r"[ACGTUNRYSWKMBDHV]+", re.I)
_ID = re.compile(r"[A-Za-z0-9_][\w.|:/+#()-]{0,79}")


def _bases(line: str) -> str:
    """The bases of a line that is nothing but sequence, '' when it is something else."""
    t = re.sub(r"[\u200b\ufeff*]", "", line).strip()
    t = re.sub(r"^\s*[53]\s*['′’`´]\s*[-–—]?|[-–—]?\s*[53]\s*['′’`´]\s*$", "", t)
    t = re.sub(r"^\d+\s+|\s+\d+$", "", t.strip())           # GenBank / Word line numbers
    t = re.sub(r"[\s\-–—]", "", t)
    if not t or not _IUPAC.fullmatch(t):
        return ""
    return t.upper().replace("U", "T")


def _real(seq: str) -> bool:
    """Bases, not a word that happens to be spelt with IUPAC letters."""
    return bool(seq) and sum(seq.count(c) for c in "ACGTN") >= 0.9 * len(seq)


def split_references(text: str) -> tuple:
    text = str(text or "").replace("\r", "\n")
    recs: list = []
    pins: dict = {}
    names: list = []
    bad: list = []
    if len(text) > MAX_TEXT:
        return [], {}, [], [f"the text is {len(text):,} characters long; put a sequence this long in a FASTA file with "
                            "'ref' or 'wt' in its name, next to the reads"]

    def add(name, seq, sample=""):
        if len(seq) < MIN_SEQ:
            bad.append(f"the sequence{' of ' + (sample or name) if sample or name else ''} is only {len(seq)} bases long: the "
                       "reference is the whole unedited PCR product, not a primer or a guide")
            return
        name = re.sub(r"[^\w.|-]+", "_", name or (f"{sample}_WT" if sample else "WT")).strip("_") or "WT"
        base, k = name, 2
        while any(n == name for n, _s in recs):
            name, k = f"{base}_{k}", k + 1
        recs.append((name, seq))
        if sample:
            pins[sample] = name

    def ident(tok, sample=""):
        if _ID.fullmatch(tok) and not (len(tok) >= 25 and re.fullmatch(r"[A-Za-z]+", tok)):
            names.append(tok)
            if sample:
                pins[sample] = tok
        else:
            bad.append(f"'{tok[:40]}{'…' if len(tok) > 40 else ''}' is neither a sequence (bases only) nor an NCBI accession")

    head, fasta = (text, "") if ">" not in text else (text[:text.index(">")], text[text.index(">"):])
    # FASTA records
    name, buf = None, []
    for line in fasta.split("\n") + [">"]:
        s = line.strip()
        if s.startswith(">"):
            if name is not None:
                add(name, "".join(buf))
            w = s[1:].split()
            name, buf = (w[0] if w else ""), []
        elif s:
            b = _bases(s)
            if b:
                buf.append(b)
            else:
                bad.append(f"'{s[:40]}{'…' if len(s) > 40 else ''}' in the FASTA of {name or 'the first record'} is not sequence")
    # accessions, plain sequence, 'sample=…'
    for chunk in re.split(r"[;,]", head):
        sample, buf, title = "", "", ""

        def flush():
            nonlocal buf, title
            if buf:
                add("", buf, sample)
            elif title:
                ident(title, sample)
            buf = title = ""
        for line in chunk.split("\n"):
            s = line.strip()
            if not s:
                continue
            if "=" in s:
                flush()
                sample, s = (x.strip() for x in s.split("=", 1))
                if not s:
                    continue
            b = _bases(s)
            if b and (buf or (len(b) >= 10 and _real(b))):
                buf += b
                title = ""                      # a line of words above a sequence is its title
            else:
                if buf or title:
                    flush()
                title = s
        flush()
    return recs, pins, names, bad


def problem(text: str, files: list, needed: str = "") -> str:
    """'' when the run can start; else what is wrong with the reference, for the user.
    files: names in the upload; needed: what asks for a reference ('' when nothing does)."""
    recs, _pins, names, bad = split_references(text)
    if bad:
        return ("The Reference box could not be read: " + "; ".join(bad[:3]) + ". Paste the wild-type sequence (bases only, or "
                "FASTA), or give an NCBI accession.")
    have = recs or names or any(str(f).lower().endswith(FASTA_EXTS) and FASTA_NAME.search(str(f)) for f in files)
    if needed and not have:
        return (f"{needed} needs the unedited (wild-type) sequence, and the job has none. Paste it in the Reference box, or add "
                "a FASTA file with 'ref' or 'wt' in its name to the reads.")
    return ""
