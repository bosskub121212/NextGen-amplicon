#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NextGen-Amplicon — ONT whole-genome pipeline for bacterial ISOLATES (ONT-WGS)

    python ont_wgs_pipeline.py --input <upload_dir> --output <results_dir>
                               --work_dir <scratch_dir> [--threads 8] [...]

What a lab hands over for an isolate run is a MinKNOW output folder: one folder per
sample (or per barcode), each holding dozens of chunk files that MinKNOW rotates
every hour. Nothing downstream can use chunks, so the first job here is the one a
person otherwise does by hand — put every chunk of a sample back into one file,
under the sample name the customer knows, and keep a record of which files went
where so a result can always be traced back to what was delivered.

Steps, per sample (each one resumes: a re-run skips whatever already finished
with the same settings, so a failure at hour four does not cost four hours):

   1  merge chunks             → <work>/<sample>/reads.fastq.gz  + sample_map.csv
   2  read QC + filter          seqkit  (length / mean-Q filter, GC per read)
   3  de novo assembly          Flye  (--nano-hq for R10 / SUP, --nano-raw for R9)
   4  polishing                 Medaka  (bacterial methylation model when it applies)
   5  assembly QC               contig table, circularity, depth, CheckM2
   6  species identification    sourmash gather vs GTDB  →  skani ANI vs the
                                closest reference genome (NCBI, when reachable)
   7  16S rRNA                  barrnap: every full-length copy → vsearch vs NCBI
                                RefSeq 16S (type material), else the amplicon 16S DB
  7b  type strains              wgs_taxonomy.py: NCBI type-material genomes → skani
                                screen → ANIb / ANIm / TETRA (JSpecies) → verdict;
                                genome tree (FastME) + 16S tree (MAFFT + IQ-TREE)
  7c  reference mapping         minimap2 reads + assembly vs the closest genome, or the
                                genome chosen with --map_ref (wgs_remap.py; v2.70)
   8  MLST                      mlst (PubMLST schemes)
   9  AMR / stress / virulence  AMRFinderPlus (--plus, organism-aware point mutations)
  10  virulence factors         abricate + VFDB
  11  plasmids                  MOB-suite (mob_recon / mob_typer) + PlasmidFinder
  12  annotation                Bakta
  14  extras (wgs_extras.py)    CARD (abricate), 7-gene MLST tree, autoMLST-style
                                core-gene tree (BUSCO markers + IQ-TREE), CGView map
  13  report                    wgs_report.py → wgs_report.html (+ PDF from the app)

An assembly (.fasta / .fa / .fna, optionally .gz — one genome per file) can be given
instead of reads (--input_type assembly, or auto when the upload holds no FASTQ):
steps 1-4 and read-based taxonomy are then skipped, and the mapping aligns the
assembly alone to the reference (coverage = share of the reference the contigs cover).

Every tool after Flye is optional: when it is not installed, or its database is
missing, the step is skipped with a warning that also lands in the report, and the
rest of the run carries on. Flye is the only hard requirement.

Tools are looked up in conda environments first (ngamp-wgs, wgs, medaka, bakta, mobsuite,
checkm2 — see setup_wgs.sh), then on PATH. Each command runs with its own
environment's bin directory first on PATH, which is what activation would do,
so Perl/Python helpers inside a tool resolve to the right interpreter.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile
import zlib
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wgs_taxonomy as WT  # noqa: E402
import wgs_extras as WX  # noqa: E402
import wgs_fungi as WF  # noqa: E402
import wgs_qc_extra as WQ  # noqa: E402
import wgs_assemblers as WA  # noqa: E402
import wgs_remap as WR  # noqa: E402
WF.bind(sys.modules[__name__])
WQ.bind(sys.modules[__name__])          # wgs_fungi uses this module's find_tool / run / warn

__version__ = "1.3.0"

# ══════════════════════════════════════════════════════════════════════════════
#  Logging / progress (same wire format as the other pipelines: main.py parses
#  "PROGRESS:<pct>|<label>" lines into the job's step list)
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
#  Grouping chunk files into samples
# ══════════════════════════════════════════════════════════════════════════════
FASTQ_RE = re.compile(r"\.(fastq|fq)(\.gz)?$", re.I)
BARCODE_RE = re.compile(r"(?<![A-Za-z0-9])(barcode\d+|unclassified)(?![0-9])", re.I)
CHUNK_RE = re.compile(r"[_.-]\d+$")
FASTA_RE = re.compile(r"\.(fasta|fa|fna|fas|fsa|contigs)(\.gz)?$", re.I)
# trailing words of an assembler's file name that are not part of the sample name
ASM_SUFFIX_RE = re.compile(r"([_.-](assembly|contigs|scaffolds|genomic|consensus|polished|final|medaka|flye|unicycler|spades))+$", re.I)
FAIL_RE = re.compile(r"(^|[_\-.])fail([_\-.]|$)", re.I)
# MinKNOW chunk names: <flowcell>_<pass|fail>_[barcodeNN_]<run id>_..._<n>.fastq.gz
MINKNOW_RE = re.compile(r"^[A-Z]{3}\d{4,6}_(pass|fail|skip)_", re.I)
# Guppy / older MinKNOW chunk names: fastq_runid_<run id>_<n>[_<m>].fastq.gz
RUNID_RE = re.compile(r"^(fastq_runid_[0-9a-f-]+)(?:_\d+)+$", re.I)
# Folder names that say nothing about the sample — never used as a sample name.
GENERIC_DIR_RE = re.compile(
    r"^(fastq(_pass|_fail)?|pass|fail|merged|data|reads|raw|raw_data|barcod(e|ing)\d*|"
    r"unclassified|output|outputs|results?|upload|uploads|\.|)$", re.I)


def natural_key(s: str):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def _clean_name(s: str) -> str:
    s = re.sub(r"^(samples?)[_\- ]+", "", s.strip(), flags=re.I) or s.strip()
    s = re.sub(r"[\\/:*?\"<>|\s]+", "_", s).strip("._")
    return s or "sample"


def group_fastqs(files: list[str], folders: dict | None = None,
                 overrides: dict | None = None) -> list[dict]:
    """Group FASTQ chunk files into samples.

    files     : file names as stored in the job's upload dir
    folders   : {file name: folder it came from} — from a ZIP or a folder import.
                A lab's folder ("Sample_OP-SCN5") is the name the customer knows,
                so it wins over the barcode whenever the folder holds one sample.
    overrides : {group key: sample name} chosen in the UI

    The grouping key is (folder, barcode) — or (folder, file stem without the
    chunk counter) when there is no barcode in the name. Keying on the folder too
    means two runs that both used barcode09 for different samples stay apart.
    Reads from MinKNOW's fail folders are left out: they are below the run's own
    quality threshold and would only lower the assembly.
    """
    folders = folders or {}
    overrides = overrides or {}
    raw: "OrderedDict[str, dict]" = OrderedDict()
    skipped_fail = 0
    for f in sorted(files, key=natural_key):
        base = Path(f).name
        if not FASTQ_RE.search(base):
            continue
        folder = folders.get(f, "") or ""
        if FAIL_RE.search(FASTQ_RE.sub("", base)) or any(
                FAIL_RE.search(p) for p in Path(folder).parts):
            skipped_fail += 1
            continue
        stem = FASTQ_RE.sub("", base)
        m = BARCODE_RE.search(stem)
        # Only MinKNOW's own chunk names carry a counter to strip; on any other
        # file "_1"/"_2" may well be a replicate and must not be merged away.
        rid = RUNID_RE.match(stem)
        minknow = bool(MINKNOW_RE.match(base)) or bool(rid)
        unit = (m.group(1).lower() if m else rid.group(1) if rid
                else CHUNK_RE.sub("", stem) if minknow else stem)
        key = f"{folder}|{unit}"
        g = raw.setdefault(key, {"key": key, "folder": folder,
                                 "barcode": m.group(1).lower() if m else "",
                                 "unit": unit, "files": [], "minknow": minknow,
                                 "stem": stem})
        g["files"].append(f)

    per_folder = Counter(g["folder"] for g in raw.values())
    groups, used = [], set()
    for g in raw.values():
        dname = Path(g["folder"]).name if g["folder"] else ""
        if dname and per_folder[g["folder"]] == 1 and not GENERIC_DIR_RE.match(dname):
            name = _clean_name(dname)                  # Sample_OP-SCN5 → OP-SCN5
        elif not g["minknow"] and len(g["files"]) == 1:
            name = _clean_name(g["stem"])              # OP-SCN5_barcode09.fastq.gz
        else:
            name = _clean_name(g["unit"])              # barcode09
        if g["key"] in overrides and str(overrides[g["key"]]).strip():
            name = _clean_name(str(overrides[g["key"]]))
        base, i = name, 2
        while name in used:          # same barcode in two runs: tell them apart by run folder
            top = Path(g["folder"]).parts[0] if g["folder"] else ""
            name = f"{base}_{_clean_name(top)}" if top and i == 2 else f"{base}_{i}"
            i += 1
        used.add(name)
        g["sample"] = name
        groups.append(g)
    if skipped_fail:
        for g in groups:
            g["skipped_fail"] = skipped_fail
    return groups


def group_assemblies(files: list[str], folders: dict | None = None,
                     overrides: dict | None = None) -> list[dict]:
    """One sample per assembly FASTA; the name is the file name without the
    assembler's suffixes (OP-SCN5_assembly.fasta → OP-SCN5), or the folder name
    when the files all have the same generic name (assembly.fasta per folder)."""
    folders = folders or {}
    overrides = overrides or {}
    stems = Counter(ASM_SUFFIX_RE.sub("", FASTA_RE.sub("", Path(f).name)) or "sample"
                    for f in files)
    groups, used = [], set()
    for f in sorted(files, key=natural_key):
        base = Path(f).name
        stem = ASM_SUFFIX_RE.sub("", FASTA_RE.sub("", base)) or "sample"
        folder = folders.get(f, "") or ""
        dname = Path(folder).name if folder else ""
        if stems[stem] > 1 and dname and not GENERIC_DIR_RE.match(dname):
            name = _clean_name(dname)
        else:
            name = _clean_name(stem)
        key = f"asm|{folder}|{base}"
        if key in overrides and str(overrides[key]).strip():
            name = _clean_name(str(overrides[key]))
        b, i = name, 2
        while name in used:
            name = f"{b}_{i}"
            i += 1
        used.add(name)
        groups.append({"key": key, "folder": folder, "barcode": "", "unit": stem,
                       "files": [f], "assembly": True, "sample": name})
    return groups


# ══════════════════════════════════════════════════════════════════════════════
#  Read technology: Oxford Nanopore, PacBio (HiFi / CLR), Illumina — and hybrids
# ══════════════════════════════════════════════════════════════════════════════
# PacBio read names: m64011_190830_220126/1/ccs (HiFi), m54006_…/22/0_9361 (CLR subread),
# m84xxx_…_s1/123/ccs/fwd (Revio)
PACBIO_RE = re.compile(r"^m\d{5,6}[A-Za-z]?_\d{6}_\d{6}(?:_s\d)?/\d+/(ccs|\d+_\d+)", re.I)
# Illumina read names: <instrument>:<run>:<flowcell>:<lane>:<tile>:<x>:<y>
ILLUMINA_HDR_RE = re.compile(r"^[\w-]+:\d+:[\w-]+:\d+:\d+:\d+:\d+")
# mate in an Illumina file name: BV_S1_L001_R1_001, BV_R2, BV_1 (lane and S-number dropped)
MATE_RE = re.compile(r"^(.*?)(?:[_.-]S\d{1,3})?(?:[_.-]L\d{3})?[_.-](R?)([12])(?:[_.-]\d{3})?$", re.I)
SHORT_MAX_MEAN = 600          # mean read length below this = short reads
KIND_LABEL = {"ont": "Oxford Nanopore", "pacbio-hifi": "PacBio HiFi", "pacbio-clr": "PacBio CLR",
              "short": "Illumina"}


def sniff_fastq(path: Path, n: int = 2000) -> dict:
    """First n records of a FASTQ: mean / max length, mean Q, first read name."""
    lens, qs, name = [], [], ""
    try:
        op = gzip.open if str(path).lower().endswith(".gz") else open
        with op(path, "rt", errors="replace") as fh:
            while len(lens) < n:
                h = fh.readline()
                if not h:
                    break
                seq = fh.readline().strip()
                fh.readline()
                q = fh.readline().strip()
                if not h.startswith("@"):
                    break
                if not name:
                    name = h[1:].strip()
                lens.append(len(seq))
                if q:
                    qs.append(sum(ord(c) - 33 for c in q[:2000]) / min(len(q), 2000))
    except (OSError, EOFError, ValueError):
        pass
    if not lens:
        return {}
    return {"n": len(lens), "mean_len": sum(lens) / len(lens), "max_len": max(lens),
            "mean_q": round(sum(qs) / len(qs), 1) if qs else 0.0, "name": name}


def read_kind(path: Path, info: dict | None = None) -> str:
    """'short' (Illumina / other short reads), 'pacbio-hifi', 'pacbio-clr' or 'ont'."""
    info = info if info is not None else sniff_fastq(path)
    nm = info.get("name", "").split()[0] if info.get("name") else ""
    if not info:                                   # unreadable: go by the file name
        return "short" if re.search(r"[_.-]R[12](?:[_.-]\d{3})?\.f(ast)?q", Path(path).name, re.I) \
            else "ont"
    m = PACBIO_RE.match(nm)
    if m:
        return "pacbio-hifi" if m.group(1).lower() == "ccs" or info.get("mean_q", 0) >= 20 \
            else "pacbio-clr"
    if info["mean_len"] < SHORT_MAX_MEAN and info["max_len"] <= 1000:
        return "short"
    if ILLUMINA_HDR_RE.match(nm) and info["max_len"] <= 1000:
        return "short"
    if "/ccs" in nm:
        return "pacbio-hifi"
    return "ont"


def sniff_kinds(input_dir: Path, files: list[str]) -> dict:
    return {f: read_kind(Path(input_dir) / f) for f in files}


def group_short(files: list[str], folders: dict | None = None,
                overrides: dict | None = None) -> list[dict]:
    """Short-read files → samples: R1 / R2 mates (and lanes L001, L002…) of one library
    together. The name is the sample folder when it holds one library, else the file name
    without the Illumina suffixes (BV_S1_L001_R1_001.fastq.gz → BV)."""
    folders = folders or {}
    overrides = overrides or {}
    raw: "OrderedDict[str, dict]" = OrderedDict()
    for f in sorted(files, key=natural_key):
        stem = FASTQ_RE.sub("", Path(f).name)
        folder = folders.get(f, "") or ""
        m = MATE_RE.match(stem)
        unit, mate = (m.group(1) or stem, m.group(3)) if m else (stem, "0")
        key = f"sr|{folder}|{unit}"
        g = raw.setdefault(key, {"key": key, "folder": folder, "barcode": "", "unit": unit,
                                 "files": [], "short": {"r1": [], "r2": [], "se": []}})
        g["short"]["r1" if mate == "1" else "r2" if mate == "2" else "se"].append(f)
    per_folder = Counter(g["folder"] for g in raw.values())
    out, used = [], set()
    for g in raw.values():
        sh = g["short"]
        if len(sh["r1"]) != len(sh["r2"]):            # unmatched mates: use every file unpaired
            sh["se"] = sh["r1"] + sh["r2"] + sh["se"]
            sh["r1"], sh["r2"] = [], []
        dname = Path(g["folder"]).name if g["folder"] else ""
        if dname and per_folder[g["folder"]] == 1 and not GENERIC_DIR_RE.match(dname):
            name = _clean_name(dname)
        else:
            name = _clean_name(g["unit"])
        if g["key"] in overrides and str(overrides[g["key"]]).strip():
            name = _clean_name(str(overrides[g["key"]]))
        b, i = name, 2
        while name in used:
            name = f"{b}_{i}"
            i += 1
        used.add(name)
        g["sample"] = name
        g["mode"] = "short"
        out.append(g)
    return out


def _sr_files(sh: dict) -> list[str]:
    return list(sh.get("r1", [])) + list(sh.get("r2", [])) + list(sh.get("se", []))


def group_reads(files: list[str], folders: dict | None = None, overrides: dict | None = None,
                kinds: dict | None = None) -> list[dict]:
    """FASTQ files of any technology → samples. Long reads (ONT, PacBio) are grouped as
    MinKNOW deliveries are; short reads by library. A long-read sample and a short-read
    library with the same name — folder, file name, or a name typed in the UI for either
    row — become one hybrid sample."""
    kinds = kinds or {}
    overrides = overrides or {}
    short = [f for f in files if kinds.get(f) == "short"]
    longf = [f for f in files if kinds.get(f) != "short"]
    lg = group_fastqs(longf, folders) if longf else []
    for g in lg:
        c = Counter(kinds.get(f, "ont") for f in g["files"])
        g["long_kind"] = c.most_common(1)[0][0] if c else "ont"
        g["mode"] = "long"
        g["keys"] = [g["key"]]
    sg = group_short(short, folders) if short else []
    for g in sg:
        g["keys"] = [g["key"]]

    def join(groups):
        out, by = [], {}
        for g in groups:
            o = by.get(g["sample"])
            if o is not None and ((o["mode"] == "long" and g["mode"] == "short")
                                  or (o["mode"] == "short" and g["mode"] == "long")):
                L, S_ = (o, g) if o["mode"] == "long" else (g, o)
                L["short"], L["mode"] = S_["short"], "hybrid"
                L["keys"] = L["keys"] + S_["keys"]
                if L is not o:                       # keep the long-read group in o's place
                    out[out.index(o)] = L
                by[g["sample"]] = L
                continue
            by.setdefault(g["sample"], g)
            out.append(g)
        return out

    groups = join(lg + sg)                         # pair by the names the files give
    for g in groups:                               # then the names typed in the UI
        for k in g["keys"]:
            if k in overrides and str(overrides[k]).strip():
                g["sample"] = _clean_name(str(overrides[k]))
                break
    groups = join(groups)                          # renaming two rows alike pairs them
    used = set()
    for g in groups:
        b, i = g["sample"], 2
        while g["sample"] in used:
            g["sample"] = f"{b}_{i}"
            i += 1
        used.add(g["sample"])
    return groups


def group_summary(g: dict) -> str:
    """'ONT', 'Illumina PE', 'ONT + Illumina PE (hybrid)', 'assembly' — for logs and the UI."""
    if g.get("assembly"):
        return "assembly"
    sh = g.get("short") or {}
    sr = ("Illumina PE" if sh.get("r1") else "Illumina SE") if sh else ""
    lk = KIND_LABEL.get(g.get("long_kind", ""), "") if g.get("mode") != "short" else ""
    lk = {"Oxford Nanopore": "ONT"}.get(lk, lk)
    if lk and sr:
        return f"{lk} + {sr} (hybrid)"
    return lk or sr


def load_groups(input_dir: Path, overrides: dict, input_type: str = "auto") -> list[dict]:
    allf = sorted([p.name for p in input_dir.iterdir()
                   if p.is_file() or p.is_symlink()], key=natural_key)
    files = [f for f in allf if FASTQ_RE.search(f)]
    fastas = [f for f in allf if FASTA_RE.search(f)]
    use_asm = input_type == "assembly" or (input_type == "auto" and not files and fastas)
    if input_type == "auto" and files and fastas:
        warn(f"{len(fastas)} FASTA file(s) in the upload ignored — the run uses the reads "
             "(choose 'Assembly' as input to annotate FASTA files instead)")

    # Manual sample↔file table from the UI wins over everything else.
    man = input_dir / "sample_manifest.json"
    if man.exists():
        try:
            rows = json.loads(man.read_text())
            by: "OrderedDict[str, dict]" = OrderedDict()
            for r in rows:
                s, f1 = str(r.get("sample", "")).strip(), str(r.get("file1", "")).strip()
                f2 = str(r.get("file2", "") or "").strip()
                if s and f1 and (input_dir / f1).exists():
                    is_asm = bool(FASTA_RE.search(f1))
                    if is_asm != use_asm:
                        continue
                    g = by.setdefault(s, {"key": f"manifest|{s}", "folder": "",
                                          "barcode": "", "unit": s, "mode": "long",
                                          "sample": _clean_name(s), "files": []})
                    if is_asm:
                        g["assembly"] = True
                        g["files"] = [f1]           # one genome per sample
                        continue
                    k = read_kind(input_dir / f1)
                    if k == "short":
                        sh = g.setdefault("short", {"r1": [], "r2": [], "se": []})
                        if f2 and (input_dir / f2).exists():
                            sh["r1"].append(f1)
                            sh["r2"].append(f2)
                        else:
                            sh["se"].append(f1)
                        continue
                    g["long_kind"] = k
                    g["files"].append(f1)
                    m = BARCODE_RE.search(f1)
                    if m and not g["barcode"]:
                        g["barcode"] = m.group(1).lower()
                for g in by.values():
                    if not g.get("assembly"):
                        g["mode"] = ("hybrid" if g["files"] and g.get("short") else
                                     "short" if g.get("short") else "long")
            if by:
                log(f"  Using sample_manifest.json ({len(by)} sample(s))")
                return list(by.values())
        except Exception as e:
            warn(f"sample_manifest.json unreadable ({e}) — grouping by file names")

    folders = {}
    fmap = input_dir / "upload_folders.json"
    if fmap.exists():
        try:
            folders = json.loads(fmap.read_text())
        except Exception:
            folders = {}
    if use_asm:
        return group_assemblies(fastas, folders, overrides)
    return group_reads(files, folders, overrides, sniff_kinds(input_dir, files))


def merge_files(input_dir: Path, files: list[str], dest: Path) -> None:
    merge_group(input_dir, {"files": files}, dest)


def merge_group(input_dir: Path, g: dict, dest: Path) -> None:
    """Concatenate a sample's chunks into one gzip file.

    Concatenated gzip members are a valid gzip stream, so .gz chunks are copied
    byte for byte (no decompression); plain FASTQ chunks are compressed on the
    way in. A single .gz chunk is linked rather than copied.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    srcs = [input_dir / f for f in g["files"]]
    if len(srcs) == 1 and srcs[0].name.lower().endswith(".gz"):
        if dest.exists() or dest.is_symlink():
            dest.unlink()
        try:
            dest.symlink_to(srcs[0].resolve())
            return
        except OSError:
            pass
    with open(tmp, "wb") as out:
        for s in srcs:
            if s.name.lower().endswith(".gz"):
                with open(s, "rb") as fh:
                    shutil.copyfileobj(fh, out, 8 << 20)
            else:
                with open(s, "rb") as fh, gzip.GzipFile(fileobj=out, mode="wb",
                                                        compresslevel=1) as gz:
                    shutil.copyfileobj(fh, gz, 8 << 20)
    tmp.replace(dest)


# ══════════════════════════════════════════════════════════════════════════════
#  Tool discovery
# ══════════════════════════════════════════════════════════════════════════════
TOOL_ENVS = {
    "flye": ["ngamp-wgs", "wgs", "flye"],
    "medaka_consensus": ["medaka"],
    "medaka": ["medaka"],
    "bakta": ["bakta"],
    "prokka": ["ngamp-prokka", "prokka"],
    "mob_recon": ["mobsuite", "mob_suite"],
    "checkm2": ["checkm2"],
    # type-strain / phylogeny / mapping tools (setup_wgs.sh: ngamp-phylo)
    **{t: ["ngamp-phylo", "phylo"] for t in (
        "blastn", "makeblastdb", "nucmer", "delta-filter", "mafft", "iqtree", "iqtree2",
        "iqtree3", "fastme")},
    # read-based taxonomy (setup_wgs.sh --readtax: ngamp-readtax; ngamp-meta = the env of the shotgun
    # pipeline removed in v2.46.0, still looked in on machines that have it)
    "kraken2": ["ngamp-readtax", "ngamp-meta"],
    "bracken": ["ngamp-readtax", "ngamp-meta"],
    **{t: ["ngamp-readtax"] for t in ("centrifuger", "centrifuger-quant", "centrifuge", "gottcha2")},
    # core-gene tree / genome maps (setup_wgs.sh: ngamp-typing)
    **{t: ["ngamp-typing", "ngamp-phylo", "phylo"] for t in ("prodigal", "hmmsearch", "cgview",
                                                           "COGclassifier")},
    # short reads + hybrid polishing (setup_wgs.sh: ngamp-short)
    **{t: ["ngamp-short"] for t in ("fastp", "spades.py", "bwa", "polypolish", "pypolca")},
    # second assembler + assembly QC (setup_wgs.sh: ngamp-unicycler, ngamp-quast) — v2.58
    "unicycler": ["ngamp-unicycler"],
    **{t: ["ngamp-quast"] for t in ("quast.py", "quast")},
    # Salmonella serovar (setup_wgs.sh --sero) — v2.81. Two environments: SeqSero2's recipe
    # pins biopython 1.73, which cannot sit beside a current sistr_cmd.
    "sistr": ["ngamp-sero", "ngamp-typing"],
    **{t: ["ngamp-seqsero", "ngamp-sero"] for t in ("SeqSero2_package.py", "SeqSero2_package")},
    # PROVEAN scores for the colistin substitutions (setup_wgs.sh --provean) — v2.82
    **{t: ["ngamp-provean"] for t in ("provean", "psiblast", "cd-hit")},
    "sift4g": ["ngamp-provean", "ngamp-sift"],
    **{t: ["ngamp-isescan"] for t in ("isescan.py", "isescan")},
    # fungal isolates (setup_wgs.sh: ngamp-fungi)
    **{t: ["ngamp-fungi"] for t in ("compleasm", "augustus", "miniprot")},
    "minimap2": ["ngamp-phylo", "phylo", "ngamp-wgs", "wgs", "medaka"],
    "samtools": ["ngamp-phylo", "phylo", "ngamp-wgs", "wgs", "medaka"],
}
DEFAULT_ENVS = ["ngamp-wgs", "wgs"]   # setup_wgs.sh builds ngamp-wgs; "wgs" = hand-made


def conda_base() -> Path | None:
    cands = []
    if os.environ.get("NGAMP_CONDA_BASE"):
        cands.append(Path(os.environ["NGAMP_CONDA_BASE"]))
    if os.environ.get("CONDA_EXE"):
        cands.append(Path(os.environ["CONDA_EXE"]).resolve().parent.parent)
    if os.environ.get("MAMBA_ROOT_PREFIX"):
        cands.append(Path(os.environ["MAMBA_ROOT_PREFIX"]))
    home = Path.home()
    cands += [home / d for d in ("miniconda3", "anaconda3", "miniforge3", "mambaforge",
                                 "micromamba")]
    cands += [Path("/opt/conda"), Path("/opt/miniconda3")]
    for c in cands:
        if (c / "envs").is_dir():
            return c
    return None


_BASE = conda_base()


class Tool:
    def __init__(self, name: str, path: Path, bindir: Path):
        self.name, self.path, self.bindir = name, path, bindir

    def env(self) -> dict:
        e = os.environ.copy()
        e["PATH"] = f"{self.bindir}{os.pathsep}{e.get('PATH', '')}"
        prefix = self.bindir.parent
        if (prefix / "conda-meta").is_dir():
            e["CONDA_PREFIX"] = str(prefix)
        # Several tools (medaka/pytorch, sourmash) otherwise grab every core.
        e.setdefault("OMP_NUM_THREADS", "4")
        return e


_TOOL_CACHE: dict[str, Tool | None] = {}


def find_tool(name: str) -> Tool | None:
    if name in _TOOL_CACHE:
        return _TOOL_CACHE[name]
    found = None
    if _BASE:
        for env in TOOL_ENVS.get(name, []) + DEFAULT_ENVS:
            p = _BASE / "envs" / env / "bin" / name
            if p.exists() and os.access(p, os.X_OK):
                found = Tool(name, p, p.parent)
                break
    if not found:
        w = shutil.which(name)
        if w:
            found = Tool(name, Path(w), Path(w).parent)
    _TOOL_CACHE[name] = found
    return found


class StepFailed(RuntimeError):
    pass


def run(tool: Tool, args: list, logfile: Path, cwd: Path | None = None,
        timeout: int | None = None, stdout_to: Path | None = None,
        quiet_ok: bool = False) -> int:
    """Run a tool with its environment, output to its own log file.

    The pipeline log only gets the command and, on failure, the tail of the
    tool's own output — Flye and Medaka print thousands of progress lines that
    would otherwise bury everything else in the job log.
    """
    cmd = [str(tool.path)] + [str(a) for a in args]
    log(f"    $ {tool.name} {' '.join(str(a) for a in args)}"[:600])
    logfile.parent.mkdir(parents=True, exist_ok=True)
    with open(logfile, "a") as lf:
        lf.write(f"\n### {datetime.now().isoformat(timespec='seconds')}  {' '.join(cmd)}\n")
        lf.flush()
        out = open(stdout_to, "w") if stdout_to else lf
        try:
            p = subprocess.run(cmd, stdout=out, stderr=lf, cwd=cwd, env=tool.env(),
                               timeout=timeout)
            rc = p.returncode
        except subprocess.TimeoutExpired:
            rc = -9
            lf.write(f"\n### TIMEOUT after {timeout}s\n")
        finally:
            if stdout_to:
                out.close()
    if rc != 0 and not quiet_ok:
        try:
            tail = logfile.read_text(errors="replace").strip().splitlines()[-12:]
        except Exception:
            tail = []
        log(f"    ✗ {tool.name} exited {rc} — last lines of {logfile.name}:")
        for t in tail:
            log(f"      | {t[:300]}")
    return rc


def tool_version(name: str) -> str:
    t = find_tool(name)
    if not t:
        return ""
    flags = {"medaka_consensus": None, "seqkit": ["version"], "blastn": ["-version"],
             "nucmer": ["-version"], "prodigal": ["-v"], "hmmsearch": ["-h"], "cgview": None,
             "COGclassifier": ["-v"], "bwa": []}
    f = flags.get(name, ["--version"])
    if f is None:
        return _conda_version(t, name)
    try:
        p = subprocess.run([str(t.path)] + f, capture_output=True, text=True,
                           timeout=60, env=t.env())
        lines = [ln.replace(str(t.path), "") for ln in
                 ((p.stderr or "") + "\n" + (p.stdout or "")).splitlines()]
        stem = name.split("_")[0].lower()
        for line in lines:                       # a bare "1.1.0" line wins outright
            m = re.fullmatch(r"\s*v?(\d{1,3}\.\d+(?:\.\d+){0,2})\s*", line)
            if m:
                return m.group(1)
        # lines naming the tool first: vsearch prints a citation with a DOI
        # ("10.7717/…") on stdout before its version on stderr
        for line in sorted(lines, key=lambda ln: stem not in ln.lower()):
            m = re.search(r"(?<![\w./])v?(\d{1,3}\.\d+(?:\.\d+){0,2}(?:-b\d+)?)(?![\d./])", line)
            if m:
                return m.group(1)
        return _conda_version(t, name)
    except Exception:
        return _conda_version(t, name)


_CONDA_PKG = {"hmmsearch": "hmmer", "iqtree3": "iqtree", "iqtree2": "iqtree", "mob_recon": "mob_suite",
              "amrfinder": "ncbi-amrfinderplus", "medaka_consensus": "medaka", "blastn": "blast",
              "nucmer": "mummer4", "makeblastdb": "blast", "COGclassifier": "cogclassifier",
              "spades.py": "spades"}


def _conda_version(t: "Tool", name: str) -> str:
    """The version conda installed, read off conda-meta — for tools that print none
    (CGView) or print it in a form the parser above does not recognise."""
    meta = t.bindir.parent / "conda-meta"
    pkg = _CONDA_PKG.get(name, name)
    if not meta.is_dir():
        return ""
    for f in sorted(meta.glob(f"{pkg}-*.json")):
        m = re.match(rf"^{re.escape(pkg)}-(\d[^-]*)-[^-]+\.json$", f.name)
        if m:
            return m.group(1)
    return ""


# ══════════════════════════════════════════════════════════════════════════════
#  Small helpers
# ══════════════════════════════════════════════════════════════════════════════
def read_fasta(path: Path):
    name, seq = None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def write_fasta(path: Path, records, width: int = 80):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def gc_pct(seq: str) -> float:
    s = seq.upper()
    acgt = sum(s.count(b) for b in "ACGT")
    return 100.0 * (s.count("G") + s.count("C")) / acgt if acgt else 0.0


def n50(lengths) -> int:
    ls = sorted(lengths, reverse=True)
    half, acc = sum(ls) / 2, 0
    for L in ls:
        acc += L
        if acc >= half:
            return L
    return 0


def read_tsv(path: Path, comment_header: bool = False) -> list[dict]:
    if not path or not path.exists() or path.stat().st_size == 0:
        return []
    with open(path, newline="", errors="replace") as fh:
        lines = fh.read().splitlines()
    if not lines:
        return []
    head = lines[0]
    if comment_header and head.startswith("#"):
        head = head[1:]
    cols = head.split("\t")
    out = []
    for line in lines[1:]:
        if not line.strip() or line.startswith("#"):
            continue
        vals = line.split("\t")
        out.append({c: (vals[i] if i < len(vals) else "") for i, c in enumerate(cols)})
    return out


def write_csv(path: Path, rows: list[dict], cols: list[str] | None = None):
    if cols is None:
        cols = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def pick(row: dict, *names, default=""):
    """First present column among several spellings (tools rename columns)."""
    for n in names:
        if n in row and row[n] not in (None, ""):
            return row[n]
    return default


def fnum(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def human_bp(n) -> str:
    n = float(n or 0)
    for unit, div in (("Gb", 1e9), ("Mb", 1e6), ("kb", 1e3)):
        if n >= div:
            return f"{n / div:.2f} {unit}"
    return f"{int(n)} bp"


def parse_size(s: str) -> int:
    m = re.match(r"^\s*([\d.]+)\s*([kmg]?)b?\s*$", str(s), re.I)
    if not m:
        return 0
    return int(float(m.group(1)) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9}[m.group(2).lower()])


# ── step bookkeeping: lets a re-run skip finished work ───────────────────────
def _sig(obj) -> str:
    return hashlib.sha1(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:12]


def is_done(sdir: Path, step: str, sig: str) -> bool:
    p = sdir / f".done_{step}"
    return p.exists() and p.read_text().strip() == sig


def mark_done(sdir: Path, step: str, sig: str):
    (sdir / f".done_{step}").write_text(sig)


def clear_done(sdir: Path, *steps):
    for s in steps:
        p = sdir / f".done_{s}"
        if p.exists():
            p.unlink()


# ── result cache for slow steps that only depend on the assembly ─────────────
# A Re-analyse rewrites the assembly byte for byte, so sourmash (≈ 8 min: the
# 3.6 GB GTDB index is read single-threaded), CheckM2 and Bakta would only
# recompute what they produced last time. Their outputs are kept in the work
# folder under a key of (assembly checksum, database, options) and copied back.
def file_md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cache_restore(cache: Path | None, name: str, key: str, dest: Path) -> bool:
    if cache is None:
        return False
    c = cache / name
    if not (c / ".key").exists() or (c / ".key").read_text() != key:
        return False
    for item in c.iterdir():
        if item.name == ".key":
            continue
        tgt = dest / item.name
        if tgt.is_dir():
            shutil.rmtree(tgt, ignore_errors=True)
        if item.is_dir():
            shutil.copytree(item, tgt)
        else:
            shutil.copy2(item, tgt)
    log(f"    (reusing {name} results — same assembly and settings as the last run)")
    return True


def cache_store(cache: Path | None, name: str, key: str, items: list[Path]):
    if cache is None:
        return
    c = cache / name
    shutil.rmtree(c, ignore_errors=True)
    c.mkdir(parents=True, exist_ok=True)
    try:
        for it in items:
            if it.is_dir():
                shutil.copytree(it, c / it.name)
            elif it.exists():
                shutil.copy2(it, c / it.name)
        (c / ".key").write_text(key)
    except Exception as e:                      # a cache must never fail a run
        log(f"    (could not cache {name}: {e})")
        shutil.rmtree(c, ignore_errors=True)


# ══════════════════════════════════════════════════════════════════════════════
#  Read header → run metadata (dorado SAM-style tags or MinKNOW key=value)
# ══════════════════════════════════════════════════════════════════════════════
def read_run_info(fq: Path) -> dict:
    info = {}
    try:
        with gzip.open(fq, "rt", errors="replace") if str(fq).endswith(".gz") \
                else open(fq, errors="replace") as fh:
            header = fh.readline().strip()
    except Exception:
        return info
    for tok in re.split(r"[\t ]+", header[1:]):
        if "=" in tok:
            k, v = tok.split("=", 1)
            info[k] = v
        elif re.match(r"^[A-Za-z]{2}:[A-Za-z]:", tok):
            k, _, v = tok.split(":", 2)
            info[k] = v
    model = info.get("basecall_model_version_id", "")
    if not model and "RG" in info:
        m = re.search(r"(dna_r[\d.]+_e[\d.]+_\d+bps_\w+@v[\d.]+)", info["RG"])
        model = m.group(1) if m else ""
    out = {
        "basecall_model": model,
        "flow_cell_id": info.get("flow_cell_id") or info.get("PU", ""),
        "run_start": info.get("DT") or info.get("start_time", ""),
        "barcode_tag": info.get("barcode") or info.get("SM") or info.get("al", ""),
        "protocol_group_id": info.get("protocol_group_id", ""),
    }
    mm = re.search(r"r(\d+)\.(\d+)", model)
    out["chemistry"] = f"R{mm.group(1)}.{mm.group(2)}" if mm else ""
    out["accuracy"] = next((a for a in ("sup", "hac", "fast") if f"_{a}" in model), "")
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  Step 2 — read QC
# ══════════════════════════════════════════════════════════════════════════════
LEN_BINS = [0, 500, 1000, 2000, 3000, 5000, 7500, 10000, 15000, 20000, 30000, 50000,
            75000, 100000, 10 ** 9]


def read_profile(seqkit: Tool, fq: Path, tsv: Path, threads: int, logf: Path) -> dict:
    """Per-read length / GC / mean-Q in one seqkit pass, summarised here.

    The GC histogram is the quickest isolate check there is: one organism gives
    one peak; a mixed culture gives two or more, long before an assembly says so.
    """
    if not (tsv.exists() and tsv.stat().st_size > 0):
        rc = run(seqkit, ["fx2tab", "-n", "-i", "-l", "-g", "-q", "-H", "-j", threads,
                          fq], logf, stdout_to=tsv)
        if rc != 0:
            raise StepFailed("seqkit fx2tab failed")
    lens, gcs, qs = [], [], []
    with open(tsv) as fh:
        head = fh.readline().lstrip("#").rstrip("\n").split("\t")
        il = head.index("length") if "length" in head else 1
        ig = head.index("GC") if "GC" in head else 2
        iq = head.index("AvgQual") if "AvgQual" in head else 3
        for line in fh:
            v = line.rstrip("\n").split("\t")
            try:
                lens.append(int(v[il]))
                gcs.append(float(v[ig]))
                qs.append(float(v[iq]))
            except (ValueError, IndexError):
                continue
    if not lens:
        raise StepFailed(f"no reads in {fq.name}")
    total = sum(lens)
    srt = sorted(lens)
    len_hist = [0] * (len(LEN_BINS) - 1)
    len_hist_bp = [0] * (len(LEN_BINS) - 1)
    for L in lens:
        for i in range(len(LEN_BINS) - 1):
            if LEN_BINS[i] <= L < LEN_BINS[i + 1]:
                len_hist[i] += 1
                len_hist_bp[i] += L
                break
    gc_hist = [0.0] * 101                 # base-weighted, 1 % bins
    for L, g in zip(lens, gcs):
        gc_hist[min(100, max(0, int(round(g))))] += L
    q_hist = [0] * 51
    for q in qs:
        q_hist[min(50, max(0, int(q)))] += 1
    peaks = gc_peaks(gc_hist)
    return {
        "reads": len(lens), "bases": total,
        "mean_len": round(total / len(lens), 1), "median_len": srt[len(srt) // 2],
        "n50": n50(lens), "max_len": srt[-1],
        "mean_q": round(sum(qs) / len(qs), 2),
        "pct_q10": round(100 * sum(1 for q in qs if q >= 10) / len(qs), 2),
        "pct_q20": round(100 * sum(1 for q in qs if q >= 20) / len(qs), 2),
        "gc": round(sum(L * g for L, g in zip(lens, gcs)) / total, 2),
        "len_bins": LEN_BINS[:-1], "len_hist": len_hist, "len_hist_bp": len_hist_bp,
        "gc_hist": [round(x) for x in gc_hist], "q_hist": q_hist,
        "gc_peaks": peaks,
    }


def gc_peaks(hist: list[float]) -> list[dict]:
    """Peaks of a base-weighted GC histogram, smoothed over ±2 %.

    A secondary peak only counts when it holds ≥5 % of all bases and sits ≥5 GC
    points from the main one — read-level GC has a few points of scatter even in
    a pure culture, so anything tighter is noise, not a second organism.
    """
    sm = []
    for i in range(len(hist)):
        w = hist[max(0, i - 2): i + 3]
        sm.append(sum(w) / len(w))
    tot = sum(hist) or 1
    peaks = []
    for i in range(1, len(sm) - 1):
        if sm[i] >= sm[i - 1] and sm[i] > sm[i + 1]:
            mass = sum(hist[max(0, i - 4): i + 5]) / tot
            peaks.append({"gc": i, "mass": round(mass, 3)})
    peaks.sort(key=lambda p: -p["mass"])
    keep = []
    for p in peaks:
        if p["mass"] < 0.05:
            continue
        if all(abs(p["gc"] - k["gc"]) >= 5 for k in keep):
            keep.append(p)
    return keep[:4]


# ══════════════════════════════════════════════════════════════════════════════
#  Steps 3-4 — assembly + polishing
# ══════════════════════════════════════════════════════════════════════════════
def parse_flye_info(path: Path) -> dict:
    info = {}
    for r in read_tsv(path, comment_header=True):
        name = pick(r, "seq_name")
        if name:
            info[name] = {"cov": fnum(pick(r, "cov."), 0),
                          "circular": pick(r, "circ.") == "Y",
                          "repeat": pick(r, "repeat") == "Y",
                          "mult": pick(r, "mult.")}
    return info


def run_medaka(reads: Path, draft: Path, outdir: Path, threads: int, model: str,
               bacterial: bool, logf: Path) -> tuple[Path | None, str]:
    """Medaka with the bacterial methylation model when it applies.

    `--bacteria` exists from medaka 2.0 and is refused when the reads were called
    with a model it has no bacterial counterpart for, so on failure this falls
    back to the plain model, and then to no polishing at all — an unpolished Flye
    assembly is still a usable genome, a failed run is not.
    """
    med = find_tool("medaka_consensus")
    if not med:
        warn("medaka not installed — assembly NOT polished (Flye consensus only). "
             "Run setup_wgs.sh to add it.")
        return None, "not installed"
    attempts = []
    base = ["-i", reads, "-d", draft, "-o", outdir, "-t", min(threads, 8), "-f"]
    if model and model != "auto":
        base += ["-m", model]
    if bacterial:
        attempts.append(("bacterial methylation model", base + ["--bacteria"]))
    attempts.append(("default model" if not model or model == "auto" else model, base))
    for label, args in attempts:
        if outdir.exists():
            shutil.rmtree(outdir, ignore_errors=True)
        rc = run(med, args, logf, timeout=6 * 3600)
        cons = outdir / "consensus.fasta"
        if rc == 0 and cons.exists() and cons.stat().st_size > 0:
            return cons, label
        log(f"    medaka ({label}) did not finish — trying next option")
    warn("medaka failed with every model — assembly NOT polished (Flye consensus only)")
    return None, "failed"


# ── short reads: fastp, SPAdes, Polypolish + Pypolca ─────────────────────────
def _mem_gb() -> int:
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable:"):
                return max(4, int(int(line.split()[1]) / 1048576 * 0.85))
    except OSError:
        pass
    return 16


def parse_fastp(js: Path) -> dict:
    try:
        d = json.loads(js.read_text())
    except (OSError, ValueError):
        return {}
    s = d.get("summary", {})
    b, a = s.get("before_filtering", {}), s.get("after_filtering", {})

    def side(x):
        n = x.get("total_reads") or 0
        return {"reads": n, "bases": x.get("total_bases") or 0,
                "mean_len": round(((x.get("read1_mean_length") or 0) + (x.get("read2_mean_length")
                                    or x.get("read1_mean_length") or 0)) / 2, 1),
                "q30": round(100 * (x.get("q30_rate") or 0), 2),
                "q20": round(100 * (x.get("q20_rate") or 0), 2),
                "gc": round(100 * (x.get("gc_content") or 0), 2)}
    fr = d.get("filtering_result", {})
    return {"before": side(b), "after": side(a),
            "duplication": round(100 * (d.get("duplication", {}).get("rate") or 0), 2),
            "insert_peak": (d.get("insert_size") or {}).get("peak"),
            "adapter_trimmed_reads": (d.get("adapter_cutting") or {}).get("adapter_trimmed_reads"),
            "low_quality_reads": fr.get("low_quality_reads"), "too_short_reads": fr.get("too_short_reads"),
            "too_many_N_reads": fr.get("too_many_N_reads")}


def prepare_short(g: dict, input_dir: Path, wdir: Path, sdir: Path, args, logs: Path, P) -> dict:
    """Merge the library's files per mate (lanes), trim / filter with fastp.
    Returns {"r1", "r2" (None when unpaired), "qc": fastp summary, "sig"}."""
    sh = g["short"]
    fastp = find_tool("fastp")
    if not fastp:
        raise StepFailed("fastp is required for short reads — run setup_wgs.sh (ngamp-short)")
    paired = bool(sh.get("r1"))
    d = wdir / "short"
    d.mkdir(parents=True, exist_ok=True)
    msig = _sig([sorted(sh.get("r1", [])), sorted(sh.get("r2", [])), sorted(sh.get("se", []))])
    r1, r2 = d / "R1.fastq.gz", d / "R2.fastq.gz"
    if not is_done(wdir, "sr_merge", msig) or not (r1.exists() or r1.is_symlink()):
        clear_done(wdir, "fastp")
        P(0.01, "Merging short-read files")
        if paired:
            merge_files(input_dir, sorted(sh["r1"], key=natural_key), r1)
            merge_files(input_dir, sorted(sh["r2"], key=natural_key), r2)
        else:
            merge_files(input_dir, sorted(sh["se"], key=natural_key), r1)
        mark_done(wdir, "sr_merge", msig)
    t1, t2 = d / "R1.trim.fastq.gz", d / "R2.trim.fastq.gz"
    js, ht = d / "fastp.json", d / "fastp.html"
    fsig = _sig([msig, args.short_min_len, args.short_min_q])
    if not is_done(wdir, "fastp", fsig) or not t1.exists():
        clear_done(wdir, "spades", "srpolish", "post")
        P(0.03, "Short-read QC and trimming (fastp)")
        a = ["-i", r1, "-o", t1, "-w", min(16, max(1, int(args.threads))), "-j", js, "-h", ht,
             "-l", args.short_min_len, "-q", 15, "--cut_tail",
             "--cut_tail_mean_quality", args.short_min_q]
        # v2.72: --cut_tail trims the low-quality 3' end only; --cut_right cut a read at its FIRST 4-base window
        # under Q20 and dropped 18 % of a 2×150 NovaSeq run as too short (EDGE kept 98 %)
        if paired:
            a += ["-I", r2, "-O", t2, "--detect_adapter_for_pe"]
        if run(fastp, a, logs / "fastp.log", timeout=6 * 3600) != 0 or not t1.exists():
            raise StepFailed("fastp failed — see logs/fastp.log")
        mark_done(wdir, "fastp", fsig)
    qcd = sdir / "short_read_qc"
    qcd.mkdir(parents=True, exist_ok=True)
    for f in (js, ht):
        if f.exists():
            shutil.copy(f, qcd / f.name)
    return {"r1": t1, "r2": t2 if paired else None, "qc": parse_fastp(js), "sig": fsig,
            "paired": paired}


def run_spades(sr: dict, wdir: Path, args, logs: Path, P) -> tuple[Path, dict, str]:
    """SPAdes --isolate on the trimmed short reads. Contigs < min_contig bp or with
    k-mer coverage < 2 are dropped (as Shovill does); the k-mer coverage in the names is
    turned into read depth (kcov · L / (L − k + 1))."""
    sp = find_tool("spades.py")
    if not sp:
        raise StepFailed("SPAdes is required for short-read assembly — run setup_wgs.sh (ngamp-short)")
    od = wdir / "spades"
    sig = _sig([sr["sig"], args.min_contig, "isolate"])
    if not is_done(wdir, "spades", sig) or not (od / "contigs.fasta").exists():
        clear_done(wdir, "post")
        P(0.10, "Assembling with SPAdes (--isolate)")
        if od.exists():
            shutil.rmtree(od, ignore_errors=True)
        a = ["--isolate", "-o", od, "-t", args.threads, "-m", _mem_gb()]
        a += (["-1", sr["r1"], "-2", sr["r2"]] if sr["paired"] else ["-s", sr["r1"]])
        if run(sp, a, logs / "spades.log", timeout=24 * 3600) != 0 or not (od / "contigs.fasta").exists():
            raise StepFailed("SPAdes assembly failed — see logs/spades.log in the work folder")
        mark_done(wdir, "spades", sig)
    ks = sorted(int(m.group(1)) for x in od.glob("K*") if (m := re.match(r"K(\d+)$", x.name)))
    k = ks[-1] if ks else 77
    L = (sr["qc"].get("after") or {}).get("mean_len") or 150
    fac = L / max(1.0, L - k + 1)
    keep, info = [], {}
    for name, seq in read_fasta(od / "contigs.fasta"):
        m = re.search(r"_cov_([\d.]+)", name)
        kc = float(m.group(1)) if m else 0.0
        if len(seq) < args.min_contig or (m and kc < 2):
            continue
        nm = name.split()[0]
        keep.append((nm, seq))
        info[nm] = {"cov": round(kc * fac, 1), "circular": False, "repeat": False}
    if not keep:
        raise StepFailed(f"SPAdes made no contig ≥ {args.min_contig} bp")
    draft = od / "contigs.filtered.fasta"
    write_fasta(draft, keep)
    return draft, info, sig


def short_polish(draft: Path, sr: dict, wdir: Path, args, logs: Path, P) -> tuple[Path | None, str]:
    """Hybrid polishing after Wick et al. 2024: Polypolish (every short-read alignment of
    each mate, repeat-aware) then Pypolca --careful. Returns (polished, label)."""
    bwa, pp = find_tool("bwa"), find_tool("polypolish")
    if not bwa or not pp:
        warn("bwa / Polypolish not installed (setup_wgs.sh: ngamp-short) — short-read polishing skipped")
        return None, ""
    d = wdir / "srpolish"
    if d.exists():
        shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    ref = d / "draft.fasta"
    shutil.copy(draft, ref)
    t = max(1, int(args.threads))
    P(0.60, "Polishing with short reads (Polypolish)")
    if run(bwa, ["index", ref], logs / "polypolish.log") != 0:
        return None, ""
    sams = []
    for i, rd in enumerate([sr["r1"]] + ([sr["r2"]] if sr["r2"] else []), 1):
        sam = d / f"aln_{i}.sam"
        if run(bwa, ["mem", "-t", t, "-a", ref, rd], logs / "polypolish.log", stdout_to=sam) != 0:
            return None, ""
        sams.append(sam)
    if len(sams) == 2:
        f1, f2 = d / "filt_1.sam", d / "filt_2.sam"
        if run(pp, ["filter", "--in1", sams[0], "--in2", sams[1], "--out1", f1, "--out2", f2],
               logs / "polypolish.log") == 0:
            sams = [f1, f2]
    out1 = d / "polypolish.fasta"
    if run(pp, ["polish", ref] + sams, logs / "polypolish.log", stdout_to=out1) != 0 \
            or not out1.exists() or out1.stat().st_size == 0:
        warn("Polypolish failed — see logs/polypolish.log; the long-read assembly is kept")
        return None, ""
    for f in d.glob("*.sam"):
        f.unlink()
    label, final = "Polypolish", out1
    pc = find_tool("pypolca")
    if pc:
        P(0.65, "Polishing with short reads (Pypolca)")
        po = d / "pypolca"
        a = ["run", "-a", out1, "-1", sr["r1"], "-t", t, "-o", po, "--careful", "-f"]
        if sr["r2"]:
            a += ["-2", sr["r2"]]
        if run(pc, a, logs / "pypolca.log", timeout=6 * 3600) == 0:
            cand = next(iter(sorted(po.glob("*corrected.fasta"))), None)
            if cand and cand.stat().st_size > 0:
                final, label = cand, "Polypolish + Pypolca"
        if final == out1:
            warn("Pypolca failed — see logs/pypolca.log; Polypolish result kept")
    else:
        warn("Pypolca not installed (setup_wgs.sh: ngamp-short) — Polypolish only")
    return final, label


def classify_contigs(contigs: list[dict]) -> None:
    """chromosome / plasmid / contig labels before MOB-suite has a say.

    A closed bacterial chromosome is the largest replicon and well over 1 Mb;
    a circular sequence below that is a plasmid (or phage) candidate.
    """
    if not contigs:
        return
    big = max(contigs, key=lambda c: c["length"])
    tot = sum(c["length"] for c in contigs) or 1
    for c in contigs:
        # the largest replicon, ≥ 1 Mb, and either closed or holding most of the genome — in a
        # fragmented draft the largest piece is just a piece
        if c is big and c["length"] >= 1_000_000 and (c["circular"] or c["length"] >= 0.5 * tot):
            c["type"] = "chromosome"
        elif c["circular"] and c["length"] < 1_000_000:
            c["type"] = "plasmid?"
        else:
            c["type"] = "contig"


# ══════════════════════════════════════════════════════════════════════════════
#  Step 6 — species identification
# ══════════════════════════════════════════════════════════════════════════════
def _strip_rank(s: str) -> str:
    return re.sub(r"^[a-z]__", "", (s or "").strip())


def load_lineages(path: Path, idents: set[str]) -> dict:
    """GTDB lineage rows for just the accessions we need (file is ~100 MB)."""
    out = {}
    if not path or not path.exists() or not idents:
        return out
    want = {i.split(".")[0]: i for i in idents}
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            ident = (r.get("ident") or r.get("accession") or "").strip()
            core = re.sub(r"^(RS_|GB_)", "", ident).split(".")[0]
            if core in want:
                out[want[core]] = {k: _strip_rank(v) for k, v in r.items()
                                   if k in ("superkingdom", "domain", "phylum", "class",
                                            "order", "family", "genus", "species")}
                if len(out) == len(want):
                    break
    return out


def species_call(ani: float | None) -> str:
    if ani is None:
        return "unresolved"
    if ani >= 95.0:
        return "species"
    if ani >= 90.0:
        return "genus (ANI 90–95 %: possible novel species)"
    return "unresolved (ANI < 90 %)"


SOURMASH_NOTE: dict = {}          # v2.72: why the last run_sourmash gave nothing (shown in the reports)
_ZIP_CHECKED: dict = {}


def zip_damage(path: Path, sample: int = 0) -> str:
    """"" when the archive's index and content agree, else what is wrong. The index (central directory) of a
    partly re-downloaded or truncated-in-the-middle file still lists every entry, so sourmash's own reader hits a
    wrong local header and panics; checking the 4-byte header of each entry finds it in a second (v2.72.1)."""
    try:
        st = path.stat()
    except OSError as e:
        return f"unreadable ({e})"
    key = (str(path), st.st_size, int(st.st_mtime))
    if key in _ZIP_CHECKED:
        return _ZIP_CHECKED[key]
    import zipfile as _zf
    out = ""
    try:
        with _zf.ZipFile(path) as z:
            info = z.infolist()
        if len(info) < 2:
            out = "the archive is empty"
        else:
            bad = 0
            with open(path, "rb") as fh:
                for i in info:
                    fh.seek(i.header_offset)
                    if fh.read(4) != b"PK\x03\x04":
                        bad += 1
            if bad:
                out = (f"{bad:,} of {len(info):,} entries do not start where the archive's index says "
                       "(the file is damaged — its content and index do not match)")
    except (_zf.BadZipFile, OSError, EOFError, ValueError) as e:
        out = f"{type(e).__name__}: {e}"
    _ZIP_CHECKED[key] = out
    return out


def gz_damage(path: Path) -> str:
    """"" when a .gz / plain table reads, else what is wrong (v2.73.1). A download that answered with an
    error page instead of the file leaves HTML on disk under the right name: gzip then stops the whole
    sample with "Not a gzipped file (b'\\n<')"."""
    try:
        st = path.stat()
    except OSError as e:
        return f"unreadable ({e})"
    key = ("gz", str(path), st.st_size, int(st.st_mtime))
    if key in _ZIP_CHECKED:
        return _ZIP_CHECKED[key]
    out = ""
    try:
        with open(path, "rb") as fh:
            head = fh.read(4)
        if str(path).endswith(".gz") and head[:2] != b"\x1f\x8b":
            out = ("the file is not gzip — it looks like " + ("a web page (an error page was saved "
                   "instead of the database)" if head.lstrip()[:1] == b"<" else f"it starts with {head!r}"))
        elif st.st_size < 64:
            out = f"the file is only {st.st_size:,} bytes"
        elif str(path).endswith(".gz"):
            with gzip.open(path, "rb") as fh:
                fh.read(65536)
    except (OSError, EOFError, gzip.BadGzipFile, zlib.error) as e:
        out = f"{type(e).__name__}: {e}"
    _ZIP_CHECKED[key] = out
    return out


def _log_tail(logf: Path, n: int = 4) -> str:
    try:
        lines = [x.strip() for x in logf.read_text(errors="replace").splitlines() if x.strip()]
        return " | ".join(lines[-n:])[:400]
    except OSError:
        return ""


def run_sourmash(asm: Path, sdir: Path, db: str, lineages: str, threads: int,
                 logf: Path, cache: Path | None = None) -> list[dict]:
    SOURMASH_NOTE.clear()
    sm = find_tool("sourmash")
    if not sm:
        warn("sourmash not installed — genome-based species ID skipped")
        SOURMASH_NOTE["note"] = "sourmash is not installed (setup_wgs.sh)"
        return []
    if not db or not Path(db).exists():
        warn("GTDB sourmash database not configured (db_paths.json key 'gtdb_sourmash') "
             "— genome-based species ID skipped; run setup_wgs.sh --dbs-only")
        SOURMASH_NOTE["note"] = "the GTDB sourmash database is not installed (setup_wgs.sh --dbs-only)"
        return []
    if Path(db).suffix == ".zip":
        why = zip_damage(Path(db))
        if why:
            warn(f"GTDB sourmash database {Path(db).name}: {why} — download it again with setup_wgs.sh --dbs-only "
                 "(or copy the file from another machine); genome-based species ID skipped")
            SOURMASH_NOTE["note"] = (f"the GTDB database file {Path(db).name} cannot be read: {why} — download it "
                                     "again (setup_wgs.sh --dbs-only) or copy it from another machine")
            return []
    sig = sdir / "assembly.sig.zip"
    gather = sdir / "sourmash_gather.csv"
    dbs = Path(db).stat()
    key = _sig([file_md5(asm), str(db), dbs.st_size, int(dbs.st_mtime), "k31-t50000"])
    if not cache_restore(cache, "sourmash", key, sdir):
        if run(sm, ["sketch", "dna", "-p", "k=31,scaled=1000,abund", "--name", "query",
                    "-o", sig, asm], logf) != 0:
            SOURMASH_NOTE["note"] = "sourmash sketch failed: " + _log_tail(logf)
            return []
        if run(sm, ["gather", sig, db, "-k", "31", "--threshold-bp", "50000",
                    "-o", gather, "--save-prefetch-csv", sdir / "sourmash_prefetch.csv"],
               logf, timeout=3 * 3600) != 0 or not gather.exists():
            warn("sourmash gather failed — genome-based species ID skipped (logs/sourmash.log)")
            tail = _log_tail(logf)
            if "panic" in tail.lower() and Path(db).suffix == ".zip":
                _ZIP_CHECKED.clear()             # the file may have changed since the check at the start
                why = zip_damage(Path(db)) or ("the archive's index and content agree, so this build of sourmash "
                                               "cannot read this database file (update sourmash, or use another "
                                               "copy of the database)")
                SOURMASH_NOTE["note"] = f"sourmash could not read the GTDB database {Path(db).name}: {why}"
            else:
                SOURMASH_NOTE["note"] = ("sourmash gather against GTDB failed — " + (tail or "see logs/sourmash.log"))
            return []
        cache_store(cache, "sourmash", key, [sig, gather, sdir / "sourmash_prefetch.csv"])
    with open(gather, newline="") as fh:
        rows = list(csv.DictReader(fh))
    idents = set()
    for r in rows:
        acc = (r.get("name") or "").split(" ")[0]
        r["_acc"] = re.sub(r"^(RS_|GB_)", "", acc)
        idents.add(r["_acc"])
    lin = {}
    if lineages:
        why = gz_damage(Path(lineages))          # v2.73.1: a damaged lineage file must not fail the sample
        if why:
            warn(f"GTDB lineage file {Path(lineages).name} cannot be read ({why}) — the GTDB species names are "
                 "missing from this run; download it again (setup_wgs.sh --dbs-only) or copy it from another "
                 "machine")
            SOURMASH_NOTE["lineage"] = f"the GTDB lineage file {Path(lineages).name} cannot be read: {why}"
        else:
            try:
                lin = load_lineages(Path(lineages), idents)
            except Exception as e:
                warn(f"GTDB lineage file {Path(lineages).name} could not be read ({type(e).__name__}: {e}) — "
                     "the GTDB species names are missing from this run")
                SOURMASH_NOTE["lineage"] = f"the GTDB lineage file could not be read: {type(e).__name__}: {e}"
    hits = []
    for rank, r in enumerate(rows, 1):
        ani = fnum(pick(r, "match_containment_ani", "average_containment_ani"))
        ani = ani * 100 if ani is not None and ani <= 1.0 else ani
        L = lin.get(r["_acc"], {})
        nm = (r.get("name") or "")
        ncbi_name = nm.split(" ", 1)[1] if " " in nm else ""
        hits.append({
            "rank": rank,
            "accession": r["_acc"],
            "gtdb_species": L.get("species", ""),
            "gtdb_genus": L.get("genus", ""),
            "gtdb_family": L.get("family", ""),
            "gtdb_lineage": ";".join(L.get(k, "") for k in
                                     ("domain" if "domain" in L else "superkingdom",
                                      "phylum", "class", "order", "family", "genus",
                                      "species")) if L else "",
            "reference_name": ncbi_name,
            "ani": round(ani, 2) if ani is not None else "",
            "f_query": round(fnum(pick(r, "f_unique_weighted", "f_unique_to_query"), 0)
                             * 100, 2),
            "f_match": round(fnum(pick(r, "f_match"), 0) * 100, 2),
            "intersect_bp": int(fnum(pick(r, "intersect_bp"), 0)),
        })
    return hits


MAX_GENOME_ZIP = 300_000_000      # NCBI Datasets zip; bacterial / fungal genomes are far below


def fetch_ncbi_genome(acc: str, cache: Path, timeout: int = 180) -> Path | None:
    """Reference genome FASTA from NCBI Datasets, cached across runs."""
    acc = re.sub(r"^(RS_|GB_)", "", acc)
    if not re.match(r"^GC[AF]_\d+\.\d+$", acc):
        return None
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"{acc}.fna.gz"
    if out.exists() and out.stat().st_size > 1000:
        return out
    url = (f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
           f"?include_annotation_type=GENOME_FASTA")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "NextGen-Amplicon"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read(MAX_GENOME_ZIP + 1)
        if len(data) > MAX_GENOME_ZIP:          # a plant / animal genome typed as the reference
            log(f"    reference {acc} is larger than {MAX_GENOME_ZIP // 1_000_000} MB — not downloaded")
            return None
        with zipfile.ZipFile(io.BytesIO(data)) as zf:
            fna = [n for n in zf.namelist() if n.endswith((".fna", ".fasta", ".fa"))]
            if not fna:
                return None
            tmp = out.with_name(out.name + f".{os.getpid()}.tmp")   # never a half-written file in the cache
            with zf.open(fna[0]) as src, gzip.open(tmp, "wb") as dst:
                shutil.copyfileobj(src, dst)
            tmp.replace(out)
        return out
    except Exception as e:
        log(f"    reference download failed for {acc}: {e}")
        return None


def genus_hint(S: str, asm: Path, res: dict, seqs_by_contig: dict, args, dbp: dict, db_root: Path,
               sdir: Path, wdir: Path, logs: Path) -> dict:
    """{"genus", "source", "species": [names]} when neither GTDB nor a full-length 16S named the genus:
    (1) the assembly's Centrifuger composition (≥ 50 % of the classified fragments in one genus),
    (2) partial 16S genes (≥ 400 bp, ≥ 97 % to a type strain), (3) the MLST scheme that typed the assembly.
    Only picks which type strains to compare; the species still comes from ANI."""
    ct = res.get("contig_tax") or {}
    gen = (ct.get("ranks") or {}).get("genus") or []
    cl = ct.get("classified", 0) / max(1, ct.get("fragments", 1))
    # the genus must hold half of the classified pieces AND a quarter of all pieces (a novel organism with
    # 3 % of its pieces classified gives no hint)
    if gen and cl > 0 and gen[0][1] >= max(25.0, 50 * cl):
        sp = [n for n, _ in (ct.get("ranks") or {}).get("species", [])[:5]]
        g = gen[0][0].split()
        return {"genus": " ".join(g[:2]) if g[0] == "Candidatus" and len(g) > 1 else g[0],
                "source": "contig-based taxonomy (Centrifuger)", "species": sp}
    db16 = WT.ensure_16s_db(dbp, db_root)
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    part = []
    for f in res.get("rrna_features") or []:
        if not f.get("name", "").startswith("16S"):
            continue
        seq = seqs_by_contig.get(f["contig"], "")[f["start"] - 1: f["end"]]
        if f["strand"] == "-":
            seq = seq.translate(comp)[::-1]
        if len(seq) >= 400:
            part.append((f"{S}_16Sp_{len(part) + 1}", seq))
    if part and db16:
        tw = wdir / "typestrain"
        tw.mkdir(parents=True, exist_ok=True)
        sp16 = WT.species_16s(WT.search_16s(part, db16, tw, args.threads, logs / "typestrain.log"))
        if sp16 and (sp16[0].get("identity") or 0) >= 97:
            return {"genus": sp16[0]["species"].split()[0], "source": f"partial 16S ({len(part)} fragment(s))",
                    "species": [r["species"] for r in sp16[:5]]}
    ml = res.get("mlst") or run_mlst(asm, sdir, args.threads, logs / "mlst.log")
    if ml:
        res["mlst"] = ml
    sp = WT.species_of_scheme(ml.get("scheme", ""), db16) if ml else ""
    if sp:
        return {"genus": sp.split()[0], "source": f"MLST scheme {ml['scheme']}", "species": [sp]}
    return {}


def run_skani(asm: Path, ref: Path, logf: Path, outf: Path) -> dict:
    sk = find_tool("skani")
    if not sk or not ref:
        return {}
    if run(sk, ["dist", "-q", asm, "-r", ref, "-o", outf], logf) != 0:
        return {}
    rows = read_tsv(outf)
    if not rows:
        return {}
    r = rows[0]
    return {"ani": fnum(pick(r, "ANI")), "af_query": fnum(pick(r, "Align_fraction_query")),
            "af_ref": fnum(pick(r, "Align_fraction_ref"))}


# ══════════════════════════════════════════════════════════════════════════════
#  Step 7 — 16S rRNA
# ══════════════════════════════════════════════════════════════════════════════
def resolve_16s_db(choice: str, dbp: dict) -> tuple[Path | None, Path | None, str]:
    """(fasta, taxonomy dir or None, label). Accepts an Emu database directory
    (species_taxid.fasta or sequences.fasta + taxonomy.tsv) or a SILVA DADA2
    trainset FASTA whose headers ARE the lineage."""
    cands = [choice] if choice else []
    # NCBI RefSeq 16S = type material only: the reference set TYGS / EzBioCloud use,
    # without the mislabelled entries of mixed 16S databases
    auto16 = Path(__file__).resolve().parent / "databases" / "wgs" / "ncbi_16s" / \
        "bacteria.16SrRNA.fna"
    cands += [dbp.get("ncbi_16s_type", ""), str(auto16) if auto16.exists() else ""]
    cands += [dbp.get(k, "") for k in ("wgs_16s_db", "emu_db_mar2026", "emu_silva",
                                       "SILVA_16S_sp", "SILVA_16S")]
    for c in cands:
        if not c:
            continue
        p = Path(c)
        if p.is_file() and (p.parent / "taxonomy.tsv").exists():
            p = p.parent
        if p.is_dir() and (p / "taxonomy.tsv").exists():
            for fa in ("species_taxid.fasta", "sequences.fasta"):
                if (p / fa).exists():
                    return p / fa, p, p.name
        elif p.is_file():
            return p, None, p.name
    return None, None, ""


def classify_16s(seqs: list[tuple[str, str]], db_fa: Path, tax_dir: Path | None,
                 threads: int, work: Path, logf: Path) -> list[dict]:
    vs = find_tool("vsearch")
    if not vs or not seqs:
        if not vs:
            warn("vsearch not installed — 16S copies extracted but not classified")
        return []
    q = work / "16S_query.fasta"
    write_fasta(q, seqs)
    hits = work / "16S_hits.b6"
    rc = run(vs, ["--usearch_global", q, "--db", db_fa, "--id", "0.80",
                  "--maxaccepts", "64", "--maxrejects", "512", "--strand", "both",
                  "--query_cov", "0.80", "--threads", threads, "--blast6out", hits,
                  "--output_no_hits", "--notrunclabels"], logf, timeout=3 * 3600)
    if rc != 0 or not hits.exists():
        warn("vsearch 16S search failed")
        return []
    rows = []
    with open(hits) as fh:
        for line in fh:
            v = line.rstrip("\n").split("\t")
            if len(v) >= 3 and v[1] != "*":
                rows.append((v[0].split()[0], v[1], float(v[2])))
    # target label → lineage
    seq2tax, taxmap = {}, {}
    if tax_dir:
        s2t = tax_dir / "seq2taxid.tsv"
        rows = [(q, t.split()[0], i) for q, t, i in rows]
        targets = {t for _, t, _ in rows}
        if s2t.exists():
            with open(s2t) as fh:
                for line in fh:
                    v = line.rstrip("\n").split("\t")
                    if len(v) >= 2 and v[0] in targets:
                        seq2tax[v[0]] = v[1]
        for t in targets:
            seq2tax.setdefault(t, t.split(":")[0])
        need = set(seq2tax.values())
        with open(tax_dir / "taxonomy.tsv", newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for r in rd:
                tid = str(r.get("tax_id", "")).strip()
                if tid in need:
                    taxmap[tid] = r

    def lineage(target: str) -> tuple[str, str]:
        if tax_dir:
            r = taxmap.get(seq2tax.get(target, ""), {})
            sp = (r.get("species") or "").strip()
            ge = (r.get("genus") or "").strip()
            return sp, ge
        if ";" in target:                      # SILVA trainset: header = lineage
            parts = [p.strip() for p in target.strip(";").split(";") if p.strip()]
            if len(parts) >= 7:
                sp = parts[6].replace("_", " ")
                return (sp if sp.startswith(parts[5]) else f"{parts[5]} {sp}"), parts[5]
            return "", parts[5] if len(parts) >= 6 else (parts[-1] if parts else "")
        words = target.split()                 # "ACC Genus species ..." (assignSpecies)
        if len(words) >= 3:
            return f"{words[1]} {words[2]}", words[1]
        return "", words[1] if len(words) == 2 else ""

    by_q = defaultdict(list)
    for qn, t, ident in rows:
        by_q[qn].append((ident, t))
    out = []
    for qn, _ in seqs:
        hs = sorted(by_q.get(qn.split()[0], []), reverse=True)
        if not hs:
            out.append({"copy": qn.split()[0], "best_identity": "", "best_species": "",
                        "best_genus": "", "tied_species": "", "n_tied": 0})
            continue
        best = hs[0][0]
        tied = OrderedDict()
        genera = Counter()
        first_genus = ""
        for ident, t in hs:
            if ident < best - 0.2:
                break
            sp, ge = lineage(t)
            ge = (sp.split()[0] if sp else ge) or ""
            first_genus = first_genus or ge
            if sp:
                # "[Bacillus] caldolyticus": brackets mark a genus name known to be
                # wrong — such names neither vote nor count as a foreign genus
                if sp not in tied and not sp.startswith("["):
                    genera[ge] += 1
                tied[sp] = max(tied.get(sp, 0), ident)
        # Genus by majority of the tied reference names, not the single top hit:
        # 16S databases carry mislabelled entries (e.g. an "Klebsiella pneumoniae"
        # record that is really Acinetobacter), and one of them can sit at 100 %.
        if genera:
            top = genera.most_common()
            genus = top[0][0]
            if len(top) > 1 and top[1][1] == top[0][1]:
                genus = first_genus
        else:
            genus = first_genus
        sps = list(tied)
        main = [x for x in sps if x.split()[0] == genus] or sps
        odd = [x for x in sps if x.split()[0] != genus and not x.startswith("[")]
        out.append({"copy": qn.split()[0], "best_identity": round(best, 2),
                    "best_species": main[0] if main else "", "best_genus": genus,
                    "tied_species": "; ".join(main[:8]), "n_tied": len(main),
                    "tied_all": main, "off_genus": "; ".join(odd[:4])})
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  Steps 8-12 — typing, AMR, virulence, plasmids, annotation
# ══════════════════════════════════════════════════════════════════════════════
def run_mlst(asm: Path, sdir: Path, threads: int, logf: Path) -> dict:
    t = find_tool("mlst")
    if not t:
        warn("mlst not installed — MLST skipped")
        return {}
    outp = sdir / "mlst.tsv"
    if run(t, ["--threads", threads, "--label", sdir.name, asm], logf,
           stdout_to=outp) != 0:
        return {}
    line = outp.read_text().strip().splitlines()
    if not line:
        return {}
    v = line[0].split("\t")
    return {"scheme": v[1] if len(v) > 1 else "", "st": v[2] if len(v) > 2 else "",
            "alleles": " ".join(v[3:])}


_AMR_ORGS: list[str] | None = None


def amr_organism(genus: str, species: str) -> str:
    global _AMR_ORGS
    t = find_tool("amrfinder")
    if not t:
        return ""
    if _AMR_ORGS is None:
        try:
            p = subprocess.run([str(t.path), "--list_organisms"], capture_output=True,
                               text=True, timeout=120, env=t.env())
            txt = (p.stdout or "") + (p.stderr or "")
            m = re.search(r"Available --organism options:\s*(.+)", txt)
            _AMR_ORGS = [o.strip() for o in m.group(1).split(",")] if m else []
        except Exception:
            _AMR_ORGS = []
    g = re.sub(r"_[A-Z]$", "", genus or "")
    sp = re.sub(r"_[A-Z]$", "", (species or "").split(" ")[-1]) if species else ""
    for cand in (f"{g}_{sp}", g, "Escherichia" if g in ("Shigella",) else ""):
        if cand and cand in _AMR_ORGS:
            return cand
    return ""


def run_amrfinder(asm: Path, sdir: Path, organism: str, threads: int, db: str,
                  logf: Path) -> list[dict]:
    t = find_tool("amrfinder")
    if not t:
        warn("AMRFinderPlus not installed — AMR / stress / virulence genes skipped")
        return []
    outp = sdir / "amrfinder.tsv"
    args = ["-n", asm, "--plus", "--threads", threads, "-o", outp, "--name", sdir.name]
    if organism:
        args += ["--organism", organism]
    if db:
        args += ["--database", db]
    if run(t, args, logf, timeout=2 * 3600) != 0:
        warn("AMRFinderPlus failed (database missing? run: amrfinder -u)")
        return []
    out = []
    for r in read_tsv(outp):
        out.append({
            "gene": pick(r, "Element symbol", "Gene symbol"),
            "name": pick(r, "Element name", "Sequence name"),
            "scope": pick(r, "Scope"),
            "type": pick(r, "Type", "Element type"),
            "subtype": pick(r, "Subtype", "Element subtype"),
            "class": pick(r, "Class"),
            "subclass": pick(r, "Subclass"),
            "method": pick(r, "Method"),
            "contig": pick(r, "Contig id"),
            "start": pick(r, "Start"), "stop": pick(r, "Stop"),
            "strand": pick(r, "Strand"),
            "coverage": pick(r, "% Coverage of reference", "% Coverage of reference sequence"),
            "identity": pick(r, "% Identity to reference", "% Identity to reference sequence"),
            "accession": pick(r, "Closest reference accession", "Accession of closest sequence"),
        })
    return out


def run_abricate(asm: Path, sdir: Path, db: str, threads: int, logf: Path,
                 minid=80, mincov=80) -> list[dict] | None:
    t = find_tool("abricate")
    if not t:
        return None
    outp = sdir / f"abricate_{db}.tsv"
    if run(t, ["--db", db, "--threads", threads, "--minid", minid, "--mincov", mincov,
               "--nopath", asm], logf, stdout_to=outp) != 0:
        return None
    out = []
    for r in read_tsv(outp, comment_header=True):
        out.append({"gene": pick(r, "GENE"), "contig": pick(r, "SEQUENCE"),
                    "start": pick(r, "START"), "end": pick(r, "END"),
                    "strand": pick(r, "STRAND"),
                    "coverage": pick(r, "%COVERAGE"), "identity": pick(r, "%IDENTITY"),
                    "product": pick(r, "PRODUCT"), "accession": pick(r, "ACCESSION"),
                    "resistance": pick(r, "RESISTANCE"), "database": db})
    return out


def run_mobsuite(asm: Path, sdir: Path, threads: int, logf: Path) -> dict:
    t = find_tool("mob_recon")
    if not t:
        warn("MOB-suite not installed — plasmid reconstruction skipped "
             "(PlasmidFinder replicons still reported)")
        return {}
    od = sdir / "mob_recon"
    if run(t, ["--infile", asm, "--outdir", od, "--num_threads", threads, "--force"],
           logf, timeout=3 * 3600) != 0:
        warn("MOB-suite failed (database not initialised? run: mob_init)")
        return {}
    contigs = {}
    for r in read_tsv(od / "contig_report.txt"):
        cid = pick(r, "contig_id").split(" ")[0]
        contigs[cid] = {"molecule": pick(r, "molecule_type"),
                        "cluster": pick(r, "primary_cluster_id")}
    types = []
    for r in read_tsv(od / "mobtyper_results.txt"):
        types.append({
            "plasmid": pick(r, "sample_id"),
            "size": pick(r, "size"),
            "gc": pick(r, "gc"),
            "rep_types": pick(r, "rep_type(s)"),
            "relaxase": pick(r, "relaxase_type(s)"),
            "mpf": pick(r, "mpf_type"),
            "orit": pick(r, "orit_type(s)"),
            "mobility": pick(r, "predicted_mobility"),
            "cluster": pick(r, "primary_cluster_id"),
            "host_range": pick(r, "predicted_host_range_overall_name"),
            "host_rank": pick(r, "predicted_host_range_overall_rank"),
        })
    return {"contigs": contigs, "plasmids": types}


def run_checkm2(asm: Path, sdir: Path, db: str, threads: int, logf: Path,
                cache: Path | None = None) -> dict:
    t = find_tool("checkm2")
    if not t:
        warn("CheckM2 not installed — genome completeness / contamination skipped")
        return {}
    if not db or not Path(db).exists():
        warn("CheckM2 database not configured (db_paths.json key 'checkm2_db') — skipped")
        return {}
    od = sdir / "checkm2"
    key = _sig([file_md5(asm), str(db)])
    if not cache_restore(cache, "checkm2", key, sdir):
        inp = sdir / "checkm2_in"
        inp.mkdir(exist_ok=True)
        tgt = inp / "assembly.fasta"
        if not tgt.exists():
            shutil.copy(asm, tgt)
        if run(t, ["predict", "--input", inp, "--output-directory", od, "--threads",
                   threads, "--database_path", db, "-x", "fasta", "--force"],
               logf, timeout=3 * 3600) != 0:
            warn("CheckM2 failed")
            return {}
        shutil.rmtree(inp, ignore_errors=True)
        cache_store(cache, "checkm2", key, [od])
    rows = read_tsv(od / "quality_report.tsv")
    if not rows:
        return {}
    r = rows[0]
    return {"completeness": fnum(pick(r, "Completeness")),
            "contamination": fnum(pick(r, "Contamination")),
            "model": pick(r, "Completeness_Model_Used"),
            "coding_density": fnum(pick(r, "Coding_Density"))}


def run_bakta(asm: Path, sdir: Path, sample: str, db: str, genus: str, species: str,
              complete: bool, threads: int, logf: Path, cache: Path | None = None) -> dict:
    t = find_tool("bakta")
    if not t:
        warn("Bakta not installed — genome annotation skipped")
        return {}
    if not db or not Path(db).exists():
        warn("Bakta database not configured (db_paths.json key 'bakta_db') — annotation skipped")
        return {}
    od = sdir / "bakta"
    args = ["--db", db, "--output", od, "--prefix", sample, "--threads", threads,
            "--force", "--keep-contig-headers"]
    g = re.sub(r"_[A-Z]$", "", genus or "")
    sp = re.sub(r"_[A-Z]$", "", (species or "").split(" ")[-1]) if species else ""
    if g:
        args += ["--genus", g]
    if g and sp and sp.lower() != g.lower():
        args += ["--species", sp]
    if complete:
        args += ["--complete"]
    key = _sig([file_md5(asm), str(db), [str(a) for a in args if a not in (threads, od)]])
    if not cache_restore(cache, "bakta", key, sdir):
        if run(t, args + [asm], logf, timeout=4 * 3600) != 0:
            warn("Bakta failed")
            return {}
        cache_store(cache, "bakta", key, [od])
    summ = {}
    txt = od / f"{sample}.txt"
    if txt.exists():
        for line in txt.read_text(errors="replace").splitlines():
            m = re.match(r"^\s*([A-Za-z][A-Za-z ()/'-]+):\s*([\d.,]+)\s*$", line)
            if m:
                summ[m.group(1).strip()] = m.group(2).replace(",", "")
    files = {k: str(od / f"{sample}.{k}") for k in ("gbff", "gff3", "tsv", "faa", "ffn",
                                                     "png", "svg", "json", "embl")
             if (od / f"{sample}.{k}").exists()}
    return {"summary": summ, "files": files}


PROKKA_KEYS = {"CDS": "CDSs", "rRNA": "rRNAs", "tRNA": "tRNAs", "tmRNA": "tmRNAs",
               "misc_RNA": "ncRNAs", "repeat_region": "CRISPR arrays", "gene": "genes",
               "contigs": "contigs", "bases": "bases"}


def run_prokka(asm: Path, sdir: Path, sample: str, genus: str, species: str, threads: int,
               logf: Path, cache: Path | None = None) -> dict:
    """Prokka annotation (v2.73: what EDGE uses). Same shape as run_bakta so every report,
    genome map and COG step reads it the same way."""
    t = find_tool("prokka")
    if not t:
        warn("Prokka not installed — Prokka annotation skipped (setup_wgs.sh --prokka)")
        return {}
    od = sdir / "prokka"
    g = re.sub(r"_[A-Z]$", "", genus or "")
    sp = re.sub(r"_[A-Z]$", "", (species or "").split(" ")[-1]) if species else ""
    args = ["--outdir", od, "--prefix", sample, "--cpus", min(16, max(1, int(threads))),
            "--kingdom", "Bacteria", "--gcode", "11", "--force", "--locustag", _locustag(sample)]
    if g:
        args += ["--genus", g, "--usegenus"]
    if g and sp and sp.lower() != g.lower():
        args += ["--species", sp]
    key = _sig([file_md5(asm), [str(a) for a in args if a not in (threads, od)], "prokka-1"])
    if not cache_restore(cache, "prokka", key, sdir):
        shutil.rmtree(od, ignore_errors=True)
        if run(t, args + [asm], logf, timeout=4 * 3600) != 0 or not (od / f"{sample}.gff").exists():
            warn("Prokka failed — see logs/prokka.log")
            return {}
        cache_store(cache, "prokka", key, [od])
    summ = {}
    txt = od / f"{sample}.txt"
    if txt.exists():
        for line in txt.read_text(errors="replace").splitlines():
            m = re.match(r"^\s*([A-Za-z_]+):\s*([\d.,]+)\s*$", line)
            if m:
                summ[PROKKA_KEYS.get(m.group(1), m.group(1))] = m.group(2).replace(",", "")
    tsv = od / f"{sample}.tsv"
    if tsv.exists():
        try:
            hyp = sum(1 for r in read_tsv(tsv) if (r.get("product") or "").strip().lower()
                      == "hypothetical protein")
            summ["hypotheticals"] = str(hyp)
        except Exception:
            pass
    files = {k: str(od / f"{sample}.{ext}") for k, ext in (("gff3", "gff"), ("gbff", "gbk"),
                                                            ("tsv", "tsv"), ("faa", "faa"), ("ffn", "ffn"),
                                                            ("fna", "fna"), ("txt", "txt"))
             if (od / f"{sample}.{ext}").exists()}
    return {"summary": summ, "files": files, "tool": "Prokka", "dir": "prokka"}


def _locustag(sample: str) -> str:
    """Prokka takes letters and digits only (and wants it short)."""
    t = re.sub(r"[^A-Za-z0-9]", "", sample).upper()[:12]
    return t or "LOCUS"


# ══════════════════════════════════════════════════════════════════════════════
#  Genome windows for the map figure (GC content / skew)
# ══════════════════════════════════════════════════════════════════════════════
def gc_windows(seq: str, n: int = 360) -> dict:
    L = len(seq)
    if L == 0:
        return {"gc": [], "skew": []}
    w = max(1000, L // n)
    s = seq.upper()
    gcs, skews = [], []
    for i in range(0, L, w):
        win = s[i:i + w]
        g, c = win.count("G"), win.count("C")
        acgt = g + c + win.count("A") + win.count("T")
        gcs.append(round(100 * (g + c) / acgt, 2) if acgt else 0)
        skews.append(round((g - c) / (g + c), 4) if g + c else 0)
    return {"window": w, "gc": gcs, "skew": skews}


# ══════════════════════════════════════════════════════════════════════════════
#  Assembly supplied instead of reads
# ══════════════════════════════════════════════════════════════════════════════
MIN_INPUT_CONTIG = 200


def header_info(h: str) -> dict:
    """Depth and topology from the header conventions of the common assemblers:
    Flye/this pipeline (depth=45x topology=circular), Unicycler (depth=1.02x
    circular=true), SPAdes (NODE_1_length_5000_cov_45.2), NCBI (complete genome)."""
    low = h.lower()
    d = re.search(r"(?:depth|cov|coverage)[=_:]([\d.]+)x?", low)
    circ = bool(re.search(r"topology=circular|circular=(true|yes|y)\b|\[topology=circular\]",
                          low)) or ("complete genome" in low or "complete sequence" in low)
    return {"cov": float(d.group(1)) if d else "", "circular": circ, "repeat": False}


def supplied_assembly(g: dict, input_dir: Path, wdir: Path, res: dict, P):
    """The customer's assembly as the draft: contigs < 200 bp dropped, sequence
    upper-cased; depth / circularity taken from the headers where they say so."""
    src = input_dir / g["files"][0]
    P(0.0, f"Reading the supplied assembly ({src.name})")
    st = src.stat()
    sig = _sig([g["files"], st.st_size, int(st.st_mtime)])
    draft = wdir / "input_assembly.fasta"
    infof = wdir / "input_assembly_info.json"
    stale = True
    try:                    # made by an older version (no N count): read the input again
        stale = "n_pct" not in json.loads(infof.read_text())
    except Exception:
        pass
    if not is_done(wdir, "asm_in", sig) or not draft.exists() or stale:
        clear_done(wdir, "post")
        recs, info, short = [], {}, 0
        for i, (name, seq) in enumerate(read_fasta(src), 1):
            seq = re.sub(r"[^A-Za-z]", "", seq).upper()
            if len(seq) < MIN_INPUT_CONTIG:
                short += 1
                continue
            nm = re.sub(r"[^\w.|-]", "_", name.split()[0]) or f"contig{i}"
            info[nm] = header_info(name)
            recs.append((nm, seq))
        if not recs:
            raise StepFailed(f"{src.name}: no sequence of ≥ {MIN_INPUT_CONTIG} bp — "
                             "not a nucleotide FASTA assembly?")
        write_fasta(draft, recs)
        nn = sum(s_.count("N") for _, s_ in recs)
        tot = sum(len(s_) for _, s_ in recs) or 1
        gaps = sum(len(re.findall(r"N{10,}", s_)) for _, s_ in recs)
        infof.write_text(json.dumps({"contigs": info, "dropped_short": short,
                                     "n_pct": round(100 * nn / tot, 2), "n_gaps": gaps}))
        mark_done(wdir, "asm_in", sig)
    meta = json.loads(infof.read_text())
    if meta.get("dropped_short"):
        warn(f"[{g['sample']}] {meta['dropped_short']} contig(s) shorter than "
             f"{MIN_INPUT_CONTIG} bp left out of the supplied assembly")
    total = sum(len(s_) for _, s_ in read_fasta(draft))
    n = len(meta["contigs"])
    if (meta.get("n_pct") or 0) >= 1:
        warn(f"[{g['sample']}] {meta['n_pct']:.1f} % of the supplied assembly is N ({meta.get('n_gaps', 0):,} "
             "gaps) — unresolved stretches, typical of a reference-mapping consensus: genes there are "
             "missing, so 16S, the aligned share in ANI, completeness and AMR / virulence calls can be "
             "incomplete")
    res["input_n_pct"] = meta.get("n_pct")
    res["input_n_gaps"] = meta.get("n_gaps")
    if n > 500:
        warn(f"[{g['sample']}] the supplied assembly has {n} contigs — a short-read or "
             "fragmented assembly; gene content is fine, plasmid / chromosome calls are not")
    log(f"  [{g['sample']}] supplied assembly {src.name}: {n} contig(s), {human_bp(total)}")
    res.update({"input_type": "assembly", "input_file": g["files"][0], "run_info": {},
                "reads_raw": {}, "reads_filtered": {}, "flye_mode": "",
                "polish": "supplied assembly (not re-polished)", "n_files": 1})
    return draft, meta["contigs"], sig


# ══════════════════════════════════════════════════════════════════════════════
#  Per-sample driver
# ══════════════════════════════════════════════════════════════════════════════
def _wgs_db_root(args) -> Path:
    return (Path(args.db_paths).resolve().parent if args.db_paths
            else Path(__file__).resolve().parent / "databases") / "wgs"


def fungal_identification(S, asm, seqs_by_contig, res, args, dbp, sdir, wdir, logs, P):
    """Fungi: ITS from the rDNA → BLAST → genus; skani against that genus's type-material genomes
    (no ANIb: 30-60 Mb genomes). The share of bacterial k-mers (GTDB) flags contamination."""
    ident = {"method": "", "species": "", "genus": "", "ani": None, "af": None,
             "reference": "", "accession": "", "call": "unresolved", "gtdb_species": ""}
    if dbp.get("gtdb_sourmash") and Path(dbp["gtdb_sourmash"]).exists():
        P(0.72, "Bacterial contamination check (sourmash / GTDB)")
        sm = run_sourmash(asm, sdir, dbp.get("gtdb_sourmash", ""), dbp.get("gtdb_lineages", ""),
                          args.threads, logs / "sourmash.log", cache=wdir / ".cache")
        res["sourmash"] = sm[:10]
        res["bacterial_kmers_pct"] = WF.bacterial_share(sm)
        if res["bacterial_kmers_pct"] >= 1:
            warn(f"[{S}] {res['bacterial_kmers_pct']:.1f}% of the assembly's k-mers match bacterial genomes "
                 f"({', '.join(h['gtdb_species'] for h in sm[:3])}) — bacterial contamination")
    P(0.74, "rDNA genes and ITS (barrnap, eukaryote mode)")
    feats = WF.rdna_features(asm, sdir / "barrnap.gff", args.threads, logs / "barrnap.log")
    res["rrna_features"] = feats
    cnt = Counter(f["name"].split("_rRNA")[0] for f in feats)
    its = WF.extract_its(feats, seqs_by_contig, S)
    res["rrna"] = {"kingdom": "euk", "n18S": cnt.get("18S", 0), "n58S": cnt.get("5_8S", 0) + cnt.get("5.8S", 0),
                   "n28S": cnt.get("28S", 0), "n5S": cnt.get("5S", 0), "its_copies": len(its), "copies": 0, "hits": []}
    itsr = {}
    if its:
        write_fasta(sdir / f"{S}_ITS.fasta", its)
        P(0.75, "Identifying the ITS (BLAST)")
        itsr = WF.classify_its(its, dbp, _wgs_db_root(args), wdir / "its", args.threads)
    else:
        warn(f"[{S}] no ITS region found in the assembly (rDNA not assembled) — species from the genome "
             "comparison only")
    res["its"] = {k: v for k, v in itsr.items() if k != "best"}
    # D1/D2 of the 28S: the second fungal barcode (v2.67)
    d1d2 = WF.extract_d1d2(feats, seqs_by_contig, S)
    if d1d2:
        write_fasta(sdir / f"{S}_D1D2.fasta", d1d2)
        P(0.76, "Identifying the D1/D2 (28S) rDNA (BLAST)")
        lsu = WF.classify_lsu(d1d2, dbp, _wgs_db_root(args), wdir / "lsu", args.threads)
        res["lsu"] = {k: v for k, v in lsu.items() if k != "best"}
        lb = (lsu.get("best") or {})
        if lb.get("top"):
            res["lsu"]["call"] = (lb.get("identification") or {}).get("call", "")
            res["lsu"]["level"] = (lb.get("identification") or {}).get("level", "")
            res["lsu"]["top"] = {k: lb["top"].get(k) for k in ("accession", "species", "strain", "pident",
                                                                "query_coverage", "type_material", "title")}
    else:
        res["lsu"] = {}
    best = itsr.get("best") or {}
    top, idn = best.get("top") or {}, best.get("identification") or {}
    if top:
        lvl = idn.get("level", "")
        ident.update({"method": f"ITS BLAST ({itsr.get('db', '')})",
                      "species": idn.get("call") if lvl == "species" else
                      (f"{idn.get('genus')} sp." if idn.get("genus") else top.get("species", "")),
                      "genus": idn.get("genus", ""), "its_identity": top.get("pident"),
                      "its_coverage": top.get("query_coverage"), "its_level": lvl,
                      "its_tied": idn.get("tied_species", []),
                      "reference": top.get("title", "")[:120], "accession": top.get("accession", ""),
                      "call": "ITS: " + lvl if lvl else "unresolved"})
    ts_res = {}
    if not args.skip_typestrain and ident.get("genus"):
        try:
            import copy
            targs = copy.copy(args)
            targs.skip_anib = True            # ANIb on 30-60 Mb genomes takes hours; skani ANI only
            targs.ts_max = int(args.ts_max)                  # the 10 closest, as for bacteria
            targs.ts_download_max = min(max(int(args.ts_max) + 2, 12), 15)   # 12-60 Mb each
            targs.kingdom = "fungi"
            ts_res = WT.typestrain_analysis(
                S, asm, [], {"genus": ident["genus"], "species": ident["species"] if idn.get("level") == "species" else "",
                             "accession": "", "ncbi_name": "", "path": ""},
                [], targs, dbp, _wgs_db_root(args), sdir, wdir, logs, P)
        except Exception as e:
            import traceback
            (logs / "typestrain_error.log").write_text(traceback.format_exc())
            warn(f"[{S}] type-material comparison failed: {e} (see logs/typestrain_error.log)")
            ts_res = {}
    return ident, ts_res, None


class UnicyclerFailed(Exception):
    pass


def _wanted_assembler(mode: str, fungi: bool, requested: str) -> str:
    """Unicycler only for bacterial Illumina-only and hybrid samples; everything else uses the current method."""
    if requested in ("unicycler", "both") and mode in ("short", "hybrid") and not fungi:
        return requested
    return "default"


def _unicycler_step(S: str, sr: dict, long_reads, lsig: str, wdir: Path, args, logs: Path, P,
                    mode: str) -> tuple[Path, dict, str]:
    """Unicycler (Illumina-only, or hybrid with the filtered long reads); hybrid assemblies get the same
    Polypolish + Pypolca as the current method when the run polishes. Raises UnicyclerFailed."""
    uc = find_tool("unicycler")
    if not uc:
        raise UnicyclerFailed("Unicycler is not installed (bash ~/r16s-app/setup_wgs.sh --tools-only)")
    od = wdir / "unicycler"
    sig = _sig([sr["sig"], lsig if long_reads else "", args.min_contig, "unicycler"])
    if not is_done(wdir, "unicycler", sig) or not (od / "assembly.fasta").exists():
        clear_done(wdir, "unicycler_polish", "post")
        P(0.20, "Assembling with Unicycler" + (" (hybrid)" if long_reads else ""))
        if od.exists():
            shutil.rmtree(od, ignore_errors=True)
        rc = run(uc, WA.unicycler_args(sr, long_reads, od, args.threads, args.min_contig), logs / "unicycler.log",
                 timeout=12 * 3600)
        if rc != 0 or not (od / "assembly.fasta").exists():
            raise UnicyclerFailed(f"exit {rc} — see logs/unicycler.log in the work folder")
        mark_done(wdir, "unicycler", sig)
    recs, info = WA.parse_unicycler_fasta(od / "assembly.fasta", args.min_contig)
    if not recs:
        raise UnicyclerFailed(f"no contig ≥ {args.min_contig} bp")
    draft = od / "contigs.filtered.fasta"
    write_fasta(draft, recs)
    lab = ""
    if mode == "hybrid" and not args.skip_short_polish:
        pw = wdir / "unicycler_polish"
        pw.mkdir(exist_ok=True)
        psig = _sig([sig, sr["sig"], "polypolish+pypolca"])
        hp = pw / "final.fasta"
        if is_done(wdir, "unicycler_polish", psig) and hp.exists():
            lab = (pw / ".label").read_text() if (pw / ".label").exists() else ""
            draft = hp
        else:
            pol, lab = short_polish(draft, sr, pw, args, logs, P)
            if pol:
                shutil.copy(pol, hp)
                (pw / ".label").write_text(lab)
                mark_done(wdir, "unicycler_polish", psig)
                draft = hp
    return draft, info, lab


def _contig_rows(draft: Path, info: dict, fungi: bool) -> list[dict]:
    """The step-5 contig dicts of a draft (length, depth, circular → chromosome / plasmid labels)."""
    rows = []
    for name, seq in sorted(read_fasta(draft), key=lambda r: -len(r[1])):
        fi = info.get(name.split()[0], {})
        rows.append({"contig": name.split()[0], "length": len(seq), "gc": round(gc_pct(seq), 2),
                     "depth": fi.get("cov", ""), "circular": bool(fi.get("circular")),
                     "repeat": bool(fi.get("repeat"))})
    (WF.classify_contigs_fungi if fungi else classify_contigs)(rows)
    return rows


def _circular_chromosome(rows: list[dict]) -> bool:
    return any(c.get("type") == "chromosome" and c.get("circular") for c in rows)


def _compare_assemblies(S: str, cur_label: str, cur: tuple, uni: tuple, fungi: bool, wdir: Path, sdir: Path,
                        args, dbp: dict, logs: Path, P) -> dict:
    """"both": CheckM2 on the two drafts, the written rule picks one, the other is kept for the customer.
    cur / uni: (draft FASTA, contig info). Returns {sel, pick_uni, other}."""
    rows = {}
    ck = {}
    for lab, (draft, info) in ((cur_label, cur), ("Unicycler", uni)):
        rows[lab] = [c for c in _contig_rows(draft, info, fungi) if c["length"] >= args.min_contig]
        ck[lab] = {}
        if not args.skip_checkm2:
            cdir = wdir / "compare" / lab
            cdir.mkdir(parents=True, exist_ok=True)
            shutil.rmtree(cdir / "checkm2_in", ignore_errors=True)     # never score a previous draft
            P(0.40, f"Comparing assemblies (CheckM2 · {lab})")
            ck[lab] = run_checkm2(draft, cdir, dbp.get("checkm2_db", ""), args.threads,
                                  logs / "checkm2_compare.log", cache=wdir / ".cache_compare" / lab) or {}
    sel = WA.choose_assembly(
        {"label": cur_label, "circular_chromosome": _circular_chromosome(rows[cur_label]),
         "completeness": ck[cur_label].get("completeness"), "contigs": len(rows[cur_label])},
        {"label": "Unicycler", "circular_chromosome": _circular_chromosome(rows["Unicycler"]),
         "completeness": ck["Unicycler"].get("completeness"), "contigs": len(rows["Unicycler"])})
    log(f"  [{S}] {sel['reason']}")
    pick_uni = sel["picked"] == "unicycler"
    o_path, o_label = (cur[0], cur_label) if pick_uni else (uni[0], "Unicycler")
    odir = sdir / "other_assembler"
    odir.mkdir(parents=True, exist_ok=True)
    o_fa = odir / f"{S}_{o_label.lower()}_assembly.fasta"
    shutil.copy(o_path, o_fa)
    if o_label == "Unicycler" and (wdir / "unicycler" / "assembly.gfa").exists():
        shutil.copy(wdir / "unicycler" / "assembly.gfa", odir / f"{S}_unicycler_assembly.gfa")
    return {"sel": sel, "pick_uni": pick_uni, "other": {"label": o_label, "fasta": f"other_assembler/{o_fa.name}"}}


def _apply_unicycler(res: dict, mode: str, u_lab: str) -> None:
    """The sample's assembly is Unicycler's: assembler / polish fields describe it, not Flye's / SPAdes'."""
    res["assembler"] = "Unicycler"
    res["polish"] = (f"{u_lab} (short reads)" if u_lab else
                     "none (Unicycler: SPAdes graph" + (" bridged with the long reads)" if mode == "hybrid" else ")"))
    if u_lab:
        res["short_polish"] = u_lab
    else:
        res.pop("short_polish", None)


def _quast_step(S: str, asms: list, ref, ref_info, wdir: Path, sdir: Path, args, logs: Path):
    """QUAST on the sample's assembly (and the other assembler's in a comparison), against the closest
    reference when there is one. Missing / failing QUAST → None (reports keep the app's own statistics)."""
    q = find_tool("quast.py") or find_tool("quast")
    if not q:
        warn(f"[{S}] QUAST not installed — assembly statistics computed by the app (setup_wgs.sh --tools-only)")
        return None
    od = sdir / "quast"
    sig = _sig([[file_md5(p) for p, _l in asms], [l_ for _p, l_ in asms],
                (ref_info or {}).get("accession", ""), (ref_info or {}).get("fp", ""), args.min_contig])
    if not is_done(wdir, "quast", sig) or not (od / "report.tsv").exists():
        if od.exists():
            shutil.rmtree(od, ignore_errors=True)
        rc = run(q, WA.quast_args(asms, od, args.threads, args.min_contig, ref), logs / "quast.log", timeout=2 * 3600)
        if rc != 0 or not (od / "report.tsv").exists():
            warn(f"[{S}] QUAST failed (exit {rc}) — see logs/quast.log; the app's own statistics are used")
            return None
        mark_done(wdir, "quast", sig)
    rep = WA.parse_quast_report(od / "report.tsv")
    if not rep:
        return None
    rep.update({"reference": ({"accession": (ref_info or {}).get("accession", ""),
                               "organism": (ref_info or {}).get("organism", "")} if ref else None),
                "dir": "quast", "version": tool_version("quast.py") or tool_version("quast")})
    return rep


def process_sample(g: dict, args, dbp: dict, work_root: Path, out_root: Path,
                   pct0: float, pct1: float, input_dir: Path) -> dict:
    S = g["sample"]
    span = pct1 - pct0

    def P(frac, label):
        progress(pct0 + span * frac, f"[{S}] {label}")

    wdir = work_root / S
    wdir.mkdir(parents=True, exist_ok=True)
    sdir = out_root / "samples" / S
    sdir.mkdir(parents=True, exist_ok=True)
    logs = wdir / "logs"
    logs.mkdir(exist_ok=True)
    res: dict = {"sample": S, "barcode": g.get("barcode", ""), "folder": g.get("folder", ""),
                 "n_files": len(g["files"]) + len(_sr_files(g.get("short") or {})),
                 "status": "ok", "warnings": []}
    w0 = len(WARNINGS)

    asm_input = bool(g.get("assembly"))
    fungi = getattr(args, "kingdom", "bacteria") == "fungi"
    res["kingdom"] = "fungi" if fungi else "bacteria"
    mode = "assembly" if asm_input else (g.get("mode") or "long")
    long_kind = g.get("long_kind") or "ont"
    res["seq_mode"] = mode
    if mode in ("long", "hybrid"):
        res["long_kind"] = long_kind
    res["seq_label"] = group_summary(g)
    want = _wanted_assembler(mode, fungi, getattr(args, "assembler", "default"))
    sr = None
    filt = None
    if mode in ("short", "hybrid"):
        sr = prepare_short(g, input_dir, wdir, sdir, args, logs, P)
        res["short_qc"] = sr["qc"]
        res["short_paired"] = sr["paired"]
        res["short_files"] = _sr_files(g["short"])
    if asm_input:
        draft_final, flye_info, sig = supplied_assembly(g, input_dir, wdir, res, P)
        qsig = msig = sig
        flye_dir, med_dir = wdir / "flye", wdir / "medaka"
    elif mode == "short" and want == "unicycler":       # Unicycler alone: SPAdes runs only if it fails
        draft_final, flye_info = None, {}
        qsig = msig = sr["sig"]
        flye_dir, med_dir = wdir / "spades", wdir / "medaka"
    elif mode == "short":
        draft_final, flye_info, sig = run_spades(sr, wdir, args, logs, P)
        qsig = msig = sig
        flye_dir, med_dir = wdir / "spades", wdir / "medaka"
        res["assembler"] = "SPAdes"
        res["polish"] = "none (SPAdes consensus of the short reads)"
    else:
        seqkit = find_tool("seqkit")
        flye = find_tool("flye")
        if not seqkit or not flye:
            raise StepFailed("seqkit and flye are required — run setup_wgs.sh")

        # ── 1. merge ─────────────────────────────────────────────────────────────
        P(0.00, "Merging chunk files")
        reads = wdir / "reads.fastq.gz"
        sig = _sig(sorted(g["files"]))
        if not is_done(wdir, "merge", sig) or not (reads.exists() or reads.is_symlink()):
            clear_done(wdir, "qc", "flye", "medaka", "post")
            merge_group(input_dir, g, reads)
            mark_done(wdir, "merge", sig)
        log(f"  [{S}] {len(g['files'])} file(s) → {reads.name}")
        res["run_info"] = read_run_info(reads)

        # ── 2. read QC + filter ──────────────────────────────────────────────────
        P(0.03, "Read QC")
        raw_prof = read_profile(seqkit, reads, wdir / "reads_profile.tsv", args.threads,
                                logs / "seqkit.log")
        res["reads_raw"] = raw_prof
        filt = wdir / "reads.filtered.fastq.gz"
        min_q = args.min_read_q if raw_prof["mean_q"] >= 3 else 0   # PacBio CLR: Q all '!'
        if min_q != args.min_read_q:
            log(f"  [{S}] reads carry no base qualities — length filter only")
        qsig = _sig([sig, args.min_read_len, min_q])
        if not is_done(wdir, "qc", qsig) or not filt.exists():
            clear_done(wdir, "flye", "medaka", "post")
            P(0.05, f"Filtering reads (≥{args.min_read_len} bp, ≥Q{min_q})")
            rc = run(seqkit, ["seq", "-m", args.min_read_len, "-Q", min_q,
                              "-j", args.threads, reads, "-o", filt], logs / "seqkit.log")
            if rc != 0:
                raise StepFailed("read filtering failed")
            mark_done(wdir, "qc", qsig)
            ftsv = wdir / "filtered_profile.tsv"
            if ftsv.exists():
                ftsv.unlink()
        filt_prof = read_profile(seqkit, filt, wdir / "filtered_profile.tsv", args.threads,
                                 logs / "seqkit.log")
        res["reads_filtered"] = {k: v for k, v in filt_prof.items()
                                 if k in ("reads", "bases", "mean_len", "median_len", "n50",
                                          "max_len", "mean_q", "pct_q20", "gc")}
        if len(raw_prof["gc_peaks"]) > 1:
            pk = ", ".join(f"{p['gc']}% ({p['mass']*100:.0f}% of bases)"
                           for p in raw_prof["gc_peaks"])
            warn(f"[{S}] read GC has more than one peak ({pk}) — the culture may be mixed "
                 "or contaminated; check species ID and CheckM2 contamination")

        def _current_long():
            """Flye → Medaka (→ Polypolish + Pypolca for hybrids): the current long-read method."""
            # ── 3. Flye ──────────────────────────────────────────────────────────────
            gsize_txt = args.genome_size if args.genome_size != "auto" else "5m"
            gsize = parse_size(gsize_txt) or 5_000_000
            cov_est = filt_prof["bases"] / gsize
            if cov_est < (10 if long_kind == "pacbio-hifi" else 20):
                warn(f"[{S}] only ~{cov_est:.0f}x coverage of a {human_bp(gsize)} genome after "
                     "filtering — expect a fragmented assembly")
            ri = res["run_info"]
            read_type = args.read_type
            if long_kind.startswith("pacbio"):
                want = "pacbio-hifi" if long_kind == "pacbio-hifi" else "pacbio-raw"
                if not read_type.startswith("pacbio"):
                    read_type = want
            elif read_type.startswith("pacbio"):
                read_type = "auto"                      # a PacBio setting does not fit ONT reads
            if read_type == "auto":
                hq = ri.get("chemistry", "").startswith("R10") or ri.get("accuracy") == "sup" \
                    or raw_prof["mean_q"] >= 15
                read_type = "nano-hq" if hq else "nano-raw"
            flye_dir = wdir / "flye"
            fsig = _sig([qsig, read_type, gsize_txt, args.asm_coverage, args.flye_meta])
            res["flye_mode"] = read_type
            if not is_done(wdir, "flye", fsig) or not (flye_dir / "assembly.fasta").exists():
                clear_done(wdir, "medaka", "post")
                P(0.08, f"Assembling with Flye (--{read_type}, ~{cov_est:.0f}x)")
                if flye_dir.exists():
                    shutil.rmtree(flye_dir, ignore_errors=True)
                fargs = [f"--{read_type}", filt, "--out-dir", flye_dir, "--threads", args.threads]
                if args.asm_coverage > 0 and cov_est > args.asm_coverage * 1.5:
                    fargs += ["--genome-size", gsize_txt, "--asm-coverage", args.asm_coverage]
                if args.flye_meta:
                    fargs += ["--meta"]
                rc = run(flye, fargs, logs / "flye.log", timeout=12 * 3600)
                if rc != 0 or not (flye_dir / "assembly.fasta").exists():
                    raise StepFailed("Flye assembly failed — see logs/flye.log in the work folder")
                mark_done(wdir, "flye", fsig)
            flye_info = parse_flye_info(flye_dir / "assembly_info.txt")

            # ── 4. Medaka ────────────────────────────────────────────────────────────
            med_dir = wdir / "medaka"
            msig = _sig([fsig, args.medaka_model, args.medaka_bacteria, args.skip_medaka,
                         args.medaka_max_cov])
            polished = med_dir / "consensus.fasta"
            if long_kind != "ont":
                res["polish"] = ("none — Flye consensus (HiFi reads are accurate enough)"
                                 if long_kind == "pacbio-hifi" else
                                 "none — Flye consensus (no polisher for PacBio CLR here; add Illumina "
                                 "reads for hybrid polishing)")
                draft_final = flye_dir / "assembly.fasta"
            elif args.skip_medaka:
                res["polish"] = "skipped (by setting)"
                draft_final = flye_dir / "assembly.fasta"
            elif is_done(wdir, "medaka", msig) and polished.exists():
                res["polish"] = (wdir / ".medaka_label").read_text() if \
                    (wdir / ".medaka_label").exists() else "medaka"
                draft_final = polished
            else:
                clear_done(wdir, "post")
                draft_len = sum(len(s) for _, s in read_fasta(flye_dir / "assembly.fasta"))
                med_reads = filt
                cov = filt_prof["bases"] / max(1, draft_len)
                fl = find_tool("filtlong")
                if fl and args.medaka_max_cov > 0 and cov > args.medaka_max_cov * 1.2:
                    P(0.45, f"Sub-sampling reads to {args.medaka_max_cov}x for polishing")
                    med_reads = wdir / "reads.medaka.fastq.gz"
                    tmpfq = wdir / "reads.medaka.fastq"
                    rc = run(fl, ["--target_bases", int(draft_len * args.medaka_max_cov),
                                  "--min_length", args.min_read_len, filt], logs / "filtlong.log",
                             stdout_to=tmpfq)
                    if rc == 0 and tmpfq.exists() and tmpfq.stat().st_size > 0:
                        with open(tmpfq, "rb") as src, gzip.open(med_reads, "wb", 1) as dst:
                            shutil.copyfileobj(src, dst, 8 << 20)
                        tmpfq.unlink()
                    else:
                        med_reads = filt
                P(0.48, "Polishing with Medaka")
                cons, label = run_medaka(med_reads, flye_dir / "assembly.fasta", med_dir,
                                         args.threads, args.medaka_model, args.medaka_bacteria and not fungi,
                                         logs / "medaka.log")
                if med_reads != filt and med_reads.exists():
                    med_reads.unlink()
                if cons:
                    res["polish"] = f"medaka ({label})"
                    draft_final = cons
                    (wdir / ".medaka_label").write_text(res["polish"])
                    mark_done(wdir, "medaka", msig)
                else:
                    res["polish"] = f"none — medaka {label}"
                    draft_final = flye_dir / "assembly.fasta"

            # ── 4b. hybrid: short-read polishing (Polypolish + Pypolca) ─────────
            if mode == "hybrid" and not args.skip_short_polish:
                hsig = _sig([msig, sr["sig"], "polypolish+pypolca"])
                hp = wdir / "srpolish" / "final.fasta"
                if is_done(wdir, "srpolish", hsig) and hp.exists():
                    lab = (wdir / ".srpolish_label").read_text() if (wdir / ".srpolish_label").exists() else ""
                    draft_final = hp
                else:
                    clear_done(wdir, "post")
                    pol, lab = short_polish(draft_final, sr, wdir, args, logs, P)
                    if pol:
                        shutil.copy(pol, hp)
                        draft_final = hp
                        (wdir / ".srpolish_label").write_text(lab)
                        mark_done(wdir, "srpolish", hsig)
                if lab:
                    old = res.get("polish", "")
                    res["polish"] = (f"{lab} (short reads)" + (f"; long-read polishing: {old}" if old else "")
                                     if not old or old.startswith(("none", "skipped")) else
                                     f"{old} + {lab} (short reads)")
                    res["short_polish"] = lab
                msig = _sig([msig, hsig, bool(lab)])
            return draft_final, flye_info, flye_dir, med_dir, msig

        if want == "unicycler":                   # Unicycler alone: Flye runs only if it fails
            draft_final, flye_info, flye_dir, med_dir, msig = None, {}, wdir / "flye", wdir / "medaka", qsig
        else:
            draft_final, flye_info, flye_dir, med_dir, msig = _current_long()

    # ── 4c. Unicycler (alone, or compared with the current method) — v2.58 ─────
    asm_graph = None
    choice = {"requested": getattr(args, "assembler", "default"), "applied": want, "used": "", "compared": False,
              "note": "", "selection": None, "other": None}
    if choice["requested"] != "default" and want == "default":
        choice["note"] = WA.UNICYCLER_NA
        log(f"  [{S}] {WA.UNICYCLER_NA}")
    if want in ("unicycler", "both"):
        try:
            u_draft, u_info, u_lab = _unicycler_step(S, sr, filt if mode == "hybrid" else None, qsig, wdir,
                                                     args, logs, P, mode)
        except UnicyclerFailed as e:
            u_draft = None
            if want == "unicycler":
                choice["note"] = f"Unicycler ล้มเหลว — ใช้ Flye/SPAdes แทน: {e}"
                warn(f"[{S}] {choice['note']}")
                if mode == "short":
                    draft_final, flye_info, sig = run_spades(sr, wdir, args, logs, P)
                    qsig = msig = sig
                    res["assembler"] = "SPAdes"
                    res["polish"] = "none (SPAdes consensus of the short reads)"
                else:
                    draft_final, flye_info, flye_dir, med_dir, msig = _current_long()
            else:
                choice["note"] = f"ไม่มีการเปรียบเทียบ (Unicycler ล้มเหลว: {e})"
                warn(f"[{S}] {choice['note']}")
        if u_draft is not None:
            choice["uni_polish"] = u_lab
            pick_uni = want == "unicycler"
            if want == "both":
                cur_label = res.get("assembler") or ("SPAdes" if mode == "short" else "Flye")
                cmp_ = _compare_assemblies(S, cur_label, (draft_final, flye_info), (u_draft, u_info), fungi, wdir,
                                           sdir, args, dbp, logs, P)
                pick_uni = cmp_["pick_uni"]
                choice.update({"compared": True, "selection": cmp_["sel"], "other": cmp_["other"]})
            if pick_uni:
                draft_final, flye_info = u_draft, u_info
                _apply_unicycler(res, mode, u_lab)
                asm_graph = wdir / "unicycler" / "assembly.gfa"
    if args.assembler != "default" and draft_final is not None:
        # Run again re-uses later steps only when the same assembly was picked
        msig = _sig([msig, "assembler", args.assembler, file_md5(draft_final)])
    choice["used"] = res.get("assembler") or ("supplied" if asm_input else "SPAdes" if mode == "short" else "Flye")
    res["assembler_choice"] = choice

    # ── 5. final assembly + contig table ─────────────────────────────────────
    P(0.70, "Assembly QC")
    contigs = []
    recs = sorted(read_fasta(draft_final), key=lambda r: -len(r[1]))
    final_recs = []
    for i, (name, seq) in enumerate(recs, 1):
        fname = name.split()[0]
        fi = flye_info.get(fname, {})
        new = f"{S}_c{i}"
        c = {"contig": new, "flye_name": fname, "length": len(seq),
             "gc": round(gc_pct(seq), 2), "depth": fi.get("cov", ""),
             "circular": bool(fi.get("circular")), "repeat": bool(fi.get("repeat"))}
        contigs.append(c)
        topo = "circular" if c["circular"] else "linear"
        final_recs.append((f"{new} len={len(seq)} depth={c['depth']}x topology={topo}", seq))
    (WF.classify_contigs_fungi if fungi else classify_contigs)(contigs)
    asm = sdir / f"{S}_assembly.fasta"
    write_fasta(asm, final_recs)
    if (flye_dir / "assembly_info.txt").exists() and not asm_input:
        shutil.copy(flye_dir / "assembly_info.txt", sdir / "flye_assembly_info.txt")
    if (flye_dir / "assembly_graph.gfa").exists() and not asm_input:
        shutil.copy(flye_dir / "assembly_graph.gfa", sdir / f"{S}_assembly_graph.gfa")
    if mode == "short" and (flye_dir / "assembly_graph_with_scaffolds.gfa").exists() and asm_graph is None:
        shutil.copy(flye_dir / "assembly_graph_with_scaffolds.gfa", sdir / f"{S}_assembly_graph.gfa")
    if asm_graph is not None:                     # Unicycler picked: its graph, not Flye's / SPAdes'
        for stale in (sdir / "flye_assembly_info.txt", sdir / f"{S}_assembly_graph.gfa"):
            if stale.exists():
                stale.unlink()
        if asm_graph.exists():
            shutil.copy(asm_graph, sdir / f"{S}_assembly_graph.gfa")
    lens = [c["length"] for c in contigs]
    chrom = next((c for c in contigs if c["type"] == "chromosome"), None)
    tot = sum(lens) or 1
    res["assembly"] = {
        "contigs": len(contigs), "total_length": sum(lens), "n50": n50(lens),
        "largest": max(lens) if lens else 0,
        "gc": round(sum(c["gc"] * c["length"] for c in contigs) / tot, 2),
        "circular": sum(1 for c in contigs if c["circular"]),
        "chromosome_closed": bool(chrom and chrom["circular"]),
        "mean_depth": round(sum((fnum(c["depth"], 0) or 0) * c["length"] for c in contigs)
                            / tot, 1) if any(fnum(c["depth"]) for c in contigs) else None,
        "polish": res.get("polish", ""),
    }
    if res.get("input_n_pct") is not None:
        res["assembly"]["n_pct"] = res["input_n_pct"]
        res["assembly"]["n_gaps"] = res.get("input_n_gaps")
    res["contigs"] = contigs
    seqs_by_contig = {f"{S}_c{i}": s for i, (_, s) in enumerate(recs, 1)}
    res["gc_windows"] = {c["contig"]: gc_windows(seqs_by_contig[c["contig"]])
                         for c in contigs if c["length"] >= 20000}

    post_sig = _sig([msig, __version__, args.skip_annotation, args.skip_checkm2,
                     args.skip_mobsuite, args.skip_amr, args.skip_vf,
                     dbp.get("gtdb_sourmash", ""), dbp.get("bakta_db", "")])
    # (post steps are cheap relative to Flye/Medaka and always rewrite their own
    #  outputs; the signature only decides whether the cleanup below may run)

    if fungi:
        ident, ts_res, gtdb_ref = fungal_identification(S, asm, seqs_by_contig, res, args, dbp, sdir, wdir,
                                                        logs, P)
    else:
        # ── 6. species ID ────────────────────────────────────────────────────────
        P(0.72, "Species identification (sourmash / GTDB)")
        try:
            sm_hits = run_sourmash(asm, sdir, dbp.get("gtdb_sourmash", ""),
                                   dbp.get("gtdb_lineages", ""), args.threads, logs / "sourmash.log",
                                   cache=wdir / ".cache")
        except Exception as e:                   # v2.73.1: a broken database never fails the sample
            import traceback as _tb
            (logs / "sourmash_error.log").write_text(_tb.format_exc())
            warn(f"[{S}] genome-based species ID failed: {type(e).__name__}: {e} "
                 "(see logs/sourmash_error.log) — the run continues without GTDB")
            SOURMASH_NOTE["note"] = f"sourmash step failed: {type(e).__name__}: {e}"
            sm_hits = []
        res["sourmash"] = sm_hits[:10]
        shutil.rmtree(sdir / "contig_taxonomy", ignore_errors=True)       # never a profile of an earlier run
        if not sm_hits:
            res["sourmash_note"] = SOURMASH_NOTE.get("note") or "no GTDB genome shares enough k-mers with the assembly"
        elif SOURMASH_NOTE.get("lineage"):       # hits, but without GTDB names
            res["sourmash_note"] = SOURMASH_NOTE["lineage"]
            # v2.72: the assembly's composition from the read-taxonomy Centrifuger database instead
            try:
                import readtax as _RT
                P(0.735, "Contig-based taxonomy (Centrifuger on assembly fragments)")
                ct = _RT.contig_profile(asm, sdir / "contig_taxonomy", dbp, args.threads)
                if ct:
                    res["contig_tax"] = ct
            except Exception as e:
                warn(f"[{S}] contig-based taxonomy (Centrifuger) failed: {e}")
        top = sm_hits[0] if sm_hits else {}
        ident = {"method": "", "species": "", "genus": "", "ani": None, "af": None,
                 "reference": "", "accession": "", "call": "unresolved"}
        gtdb_ref = None
        if top:
            ident.update({"method": "sourmash gather (GTDB)", "species": top["gtdb_species"]
                          or top["reference_name"], "genus": top["gtdb_genus"],
                          "ani": fnum(top["ani"]), "reference": top["reference_name"],
                          "accession": top["accession"], "lineage": top["gtdb_lineage"]})
            # gather hands the k-mers the top genome does not explain to the next
            # best genome — for a pure isolate that is usually a sister species of
            # the same genus soaking up strain-specific and error k-mers. Only a
            # different GENUS holding a real share of the assembly is evidence of a
            # second organism; CheckM2 contamination is the authoritative check.
            others = [h for h in sm_hits[1:] if h["gtdb_genus"] and top["gtdb_genus"]
                      and h["gtdb_genus"] != top["gtdb_genus"] and h["f_query"] >= 5]
            if others:
                warn(f"[{S}] {len(others)} other genus/genera carry ≥5 % of the assembly "
                     f"({', '.join(h['gtdb_species'] for h in others[:3])}) — possible "
                     "mixed culture")
            if args.verify_ani and top["accession"]:
                P(0.74, f"Verifying ANI against {top['accession']}")
                ref = fetch_ncbi_genome(top["accession"], Path(args.ref_cache))
                gtdb_ref = ref
                sk = run_skani(asm, ref, logs / "skani.log", sdir / "skani.tsv") if ref else {}
                if sk.get("ani") is not None:
                    ident.update({"method": "skani ANI vs closest GTDB reference",
                                  "ani": sk["ani"], "af": sk.get("af_query"),
                                  "af_ref": sk.get("af_ref")})
                elif not ref:
                    log("    (closest reference genome not downloadable — keeping the "
                        "sourmash ANI estimate)")
        ident["call"] = species_call(ident["ani"])

        # ── 7. 16S ───────────────────────────────────────────────────────────────
        P(0.76, "Extracting 16S rRNA genes")
        rrna = {"copies": 0, "partial": 0, "operons_23S": 0, "operons_5S": 0, "hits": []}
        s16: list = []
        br = find_tool("barrnap")
        if br:
            gff = sdir / "barrnap.gff"
            # Sequences are cut from the assembly here rather than taken from
            # barrnap --outseq: barrnap 0.9 names them "16S_rRNA::contig:a-b(+)",
            # 1.x only "contig:a-b(+)", so the name no longer says which gene it is.
            if run(br, ["--kingdom", "bac", "--threads", args.threads, asm],
                   logs / "barrnap.log", stdout_to=gff) == 0:
                feats = []
                for line in gff.read_text().splitlines():
                    if line.startswith("#"):
                        continue
                    v = line.split("\t")
                    if len(v) >= 9:
                        nm = re.search(r"Name=([^;]+)", v[8])
                        feats.append({"contig": v[0], "start": int(v[3]), "end": int(v[4]),
                                      "strand": v[6], "name": nm.group(1) if nm else "",
                                      "partial": "partial" in v[8].lower()})
                res["rrna_features"] = feats
                rrna["operons_23S"] = sum(1 for f in feats if f["name"].startswith("23S"))
                rrna["operons_5S"] = sum(1 for f in feats if f["name"].startswith("5S"))
                comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
                s16 = []
                for f in sorted((f for f in feats if f["name"].startswith("16S")),
                                key=lambda f: (natural_key(f["contig"]), f["start"])):
                    cs = seqs_by_contig.get(f["contig"], "")
                    seq = cs[f["start"] - 1: f["end"]]
                    if f["strand"] == "-":
                        seq = seq.translate(comp)[::-1]
                    loc = f"{f['contig']}:{f['start']}-{f['end']}({f['strand']})"
                    if len(seq) >= 1200 and not f["partial"]:
                        s16.append((f"{S}_16S_{len(s16) + 1} {loc} len={len(seq)}", seq))
                    else:
                        rrna["partial"] += 1
                rrna["copies"] = len(s16)
                if s16:
                    write_fasta(sdir / f"{S}_16S.fasta", s16)
                    uniq = len({s for _, s in s16})
                    rrna["distinct_sequences"] = uniq
                    db_fa, tax_dir, db_label = resolve_16s_db(args.db_16s, dbp)
                    if db_fa:
                        P(0.77, f"Classifying 16S copies ({db_label})")
                        rrna["db"] = db_label
                        rrna["hits"] = classify_16s(s16, db_fa, tax_dir, args.threads, wdir,
                                                    logs / "vsearch.log")
                    else:
                        warn(f"[{S}] no 16S database found — 16S copies extracted but not "
                             "classified")
                else:
                    warn(f"[{S}] no full-length 16S gene found in the assembly")
        else:
            warn("barrnap not installed — 16S extraction skipped")
        res["rrna"] = rrna
        if rrna["hits"]:
            # What 16S can honestly say: the species every copy agrees on, or — when
            # copies tie between close species (Cronobacter sakazakii/malonaticus,
            # B. cereus group…) — the genus with the tied names, never one of them
            # picked by a 0.1 % identity difference.
            genus16 = Counter(h["best_genus"] for h in rrna["hits"] if h["best_genus"])
            g16 = genus16.most_common(1)[0][0] if genus16 else ""
            # full tie lists (the CSV column is truncated to 8 names), same genus only
            sets = [set(x for x in (h.get("tied_all") or h["tied_species"].split("; "))
                        if x and (not g16 or x.split()[0] == g16))
                    for h in rrna["hits"] if h["tied_species"]]
            sets = [x for x in sets if x]
            common = set.intersection(*sets) if sets else set()
            odd = sorted({x for h in rrna["hits"] for x in h.get("off_genus", "").split("; ") if x})
            if odd:
                res["rrna"]["off_genus"] = odd
                warn(f"[{S}] 16S copies also match {', '.join(odd[:3])} at the same identity — "
                     f"a minority of reference names outside {g16}; most likely mislabelled "
                     "database entries, ignored for the genus call")
            if len(common) == 1:
                res["rrna"]["consensus_species"] = next(iter(common))
                res["rrna"]["resolved"] = True
            else:
                names = sorted(common or set.union(*sets) if sets else set())
                res["rrna"]["consensus_species"] = (f"{g16} sp." if g16 else "") + (
                    f" (16S ties: {', '.join(names[:4])})" if names else "")
                res["rrna"]["resolved"] = False
            res["rrna"]["consensus_genus"] = g16
            res["rrna"]["max_tied"] = max(h["n_tied"] for h in rrna["hits"])
        if not ident["species"] and rrna.get("consensus_species"):
            ident.update({"method": "16S rRNA (genus-level reliability)",
                          "species": rrna["consensus_species"],
                          "genus": rrna.get("consensus_genus", ""), "call": "16S only"})
        # ── 7a. genus hint when GTDB and full-length 16S gave none (v2.72) ──────
        db_root_wgs = (Path(args.db_paths).resolve().parent / "wgs" if args.db_paths else
                       Path(__file__).resolve().parent / "databases" / "wgs")
        hint = {}
        if not ident.get("genus") and not args.skip_typestrain:
            try:
                hint = genus_hint(S, asm, res, seqs_by_contig, args, dbp, db_root_wgs, sdir, wdir, logs)
            except Exception as e:
                warn(f"[{S}] genus hint failed: {e}")
            if hint:
                res["genus_hint"] = hint
                log(f"  [{S}] no GTDB / full-length 16S call — genus {hint['genus']} from {hint['source']} "
                    "used to pick the type strains")
        # ── 7b. type strains (TYGS / JSpecies style) ─────────────────────────────
        ident["gtdb_species"] = ident.get("species", "") if ident.get("method", "").startswith(
            ("sourmash", "skani")) else ""
        ts_res = {}
        if not args.skip_typestrain:
            try:
                neigh = list(hint.get("species", []))
                pf = sdir / "sourmash_prefetch.csv"
                if pf.exists():
                    with open(pf, newline="") as fh:
                        prow = sorted(csv.DictReader(fh), key=lambda r: -(fnum(pick(
                            r, "max_containment_ani", "average_containment_ani"), 0) or 0))
                    neigh += [" ".join((r.get("match_name") or r.get("name") or "").split()[1:3])
                              for r in prow[:25]]
                ts_res = WT.typestrain_analysis(
                    S, asm, s16,
                    {"genus": ident.get("genus", "") or hint.get("genus", ""), "species": ident.get("gtdb_species", ""),
                     "accession": ident.get("accession", ""), "ncbi_name": ident.get("reference", ""),
                     "path": str(gtdb_ref) if gtdb_ref else ""},
                    neigh, args, dbp, db_root_wgs, sdir, wdir, logs, P)
            except Exception as e:
                import traceback
                (logs / "typestrain_error.log").write_text(traceback.format_exc())
                warn(f"[{S}] type-strain comparison failed: {e} (see logs/typestrain_error.log)")
                ts_res = {}
    map_ref = ts_res.pop("_mapping_ref", None) if ts_res else None
    v = ts_res.get("verdict", {}) if ts_res else {}
    if v.get("level") in ("known", "borderline") and ts_res.get("type_strains"):
        b = ts_res["type_strains"][0]
        ani_b = b.get("anib") if b.get("anib") is not None else b.get("skani_ani")
        ident.update({"species": v["species"], "genus": v["species"].split(" ")[0],
                      "method": ("ANIb" if b.get("anib") is not None else "skani ANI") +
                      " vs type strain (NCBI type material)",
                      "ani": round(ani_b, 2) if ani_b is not None else None,
                      "af": b.get("anib_cov_q") or b.get("skani_af_query"),
                      "reference": f"{b['organism']} {b.get('strain') or ''}".strip() + " (T)",
                      "accession": b["accession"],
                      "call": "species" if v["level"] == "known" else
                      "species (borderline 95–96 %)"})
    elif v.get("level") == "novel" and ts_res.get("type_strains"):
        b = ts_res["type_strains"][0]
        ani_b = b.get("anib") if b.get("anib") is not None else b.get("skani_ani")
        ident.update({"species": v["species"], "call": "potential novel species",
                      "method": "ANIb vs type strain (NCBI type material)",
                      "ani": round(ani_b, 2) if ani_b is not None else None,
                      "reference": f"{b['organism']} {b.get('strain') or ''}".strip() + " (T)",
                      "accession": b["accession"]})
    res["typestrain"] = ts_res
    if not fungi and ident.get("call") in ("", "unresolved") and not ident.get("species") \
            and res.get("genus_hint"):                                       # v2.72: no ANI verdict either
        h = res["genus_hint"]
        ident.update({"genus": h["genus"], "species": f"{h['genus']} sp.", "call": "genus only",
                      "method": f"{h['source']} (no genome comparison with type strains)"})

    # ── 7c. mapping to the closest reference genome ──────────────────────────
    if asm_input and not args.skip_mapping:      # v2.70: the contigs alone are aligned to the reference
        log(f"  [{S}] assembly supplied without reads — the assembly alone is aligned to the reference")
    if asm_input:
        map_reads, map_reads2, preset = None, None, "asm20"
    elif mode == "short":                     # hybrid: the long reads span repeats better
        map_reads, map_reads2, preset = (sr["r1"], sr["r2"], "sr")
    else:
        map_reads, map_reads2 = filt, None
        preset = {"pacbio-hifi": "map-hifi", "pacbio-clr": "map-pb"}.get(long_kind, "map-ont")
    if not map_ref and gtdb_ref:
        map_ref = {"accession": ident.get("accession", ""), "organism":
                   ident.get("gtdb_species") or ident.get("reference", ""),
                   "path": str(gtdb_ref), "type_strain": False}
    if map_ref and map_ref.get("accession"):     # "back to auto" on the genome report maps to this one
        res["mapping_auto_ref"] = {k: map_ref.get(k, "") for k in ("accession", "organism", "strain", "type_strain")}
    user_ref = WR.spec_for(getattr(args, "map_ref", ""), S)
    if user_ref and not args.skip_mapping:      # v2.70: the reference the user chose
        uref, uerr = WR.resolve_reference(user_ref, Path(args.ref_cache), fetch_ncbi_genome)
        if uref:
            map_ref = uref
            log(f"  [{S}] reference for mapping chosen by the user: {uref['accession']} {uref['organism']}")
        else:
            warn(f"[{S}] reference '{user_ref}' could not be used ({uerr}) — the closest genome is used instead")
    if not args.skip_mapping:
        if map_ref and map_ref.get("path"):
            msig2 = _sig([qsig, msig, map_ref["accession"], map_ref.get("path", ""), map_ref.get("fp", ""),
                          map_ref.get("chosen_by", "auto"), args.keep_bam, WT.MAP_VERSION, preset])
            msig2 = _sig([msig2, file_md5(asm)])
            cached = wdir / "mapping_result.json"
            mres = None
            # the results folder is wiped by Re-analyse; the work folder is not
            if cached.exists() and cache_restore(wdir / ".cache", "mapping", msig2, sdir):
                try:
                    mres = json.loads(cached.read_text())
                except Exception:
                    mres = None
            if mres is None:
                P(0.795, f"Mapping {'the assembly' if asm_input else 'reads'} to {map_ref['accession']} "
                         f"({map_ref.get('organism', '')})")
                try:
                    mres = WT.reference_mapping(map_reads, asm, map_ref, sdir / "mapping",
                                                wdir / "mapping_tmp", args.threads,
                                                logs / "mapping.log", args.keep_bam,
                                                preset=preset, reads2=map_reads2)
                except Exception as e:     # a broken reference file must not fail the whole sample
                    warn(f"[{S}] mapping to {map_ref['accession']} failed: {type(e).__name__}: {e} — "
                         "see logs/mapping.log")
                    shutil.rmtree(sdir / "mapping", ignore_errors=True)
                    mres = {}
                if mres:
                    cached.write_text(json.dumps(mres, default=str))
                    cache_store(wdir / ".cache", "mapping", msig2, [sdir / "mapping"])
            res["mapping"] = mres or {}
        else:
            log(f"  [{S}] no reference genome available — mapping skipped")
    res["identification"] = ident

    genus = ident.get("genus") or (ident.get("species") or "").split(" ")[0]
    species = ident.get("species") if ident.get("call") == "species" else ""

    if fungi:                   # MLST, AMR, virulence and plasmid tools describe bacteria
        res.update({"mlst": {}, "amrfinder": [], "vfdb": [], "plasmidfinder": [], "mobsuite": {}})
    else:
        # ── 8. MLST ──────────────────────────────────────────────────────────────
        P(0.79, "MLST")
        res["mlst"] = res.get("mlst") or run_mlst(asm, sdir, args.threads, logs / "mlst.log")

        # ── 9. AMRFinderPlus ─────────────────────────────────────────────────────
        if not args.skip_amr:
            org = amr_organism(genus, species)
            P(0.81, f"AMR genes (AMRFinderPlus{', ' + org if org else ''})")
            res["amr_organism"] = org
            res["amrfinder"] = run_amrfinder(asm, sdir, org, args.threads,
                                             dbp.get("amrfinder_db", ""), logs / "amrfinder.log")
        else:
            res["amrfinder"] = []

        # ── 10. VFDB / PlasmidFinder via abricate ───────────────────────────────
        if not args.skip_vf:
            P(0.84, "Virulence factors (VFDB)")
            vf = run_abricate(asm, sdir, "vfdb", args.threads, logs / "abricate.log")
            if vf is None:
                warn("abricate not installed — VFDB virulence screen skipped")
            res["vfdb"] = vf or []
        else:
            res["vfdb"] = []
        P(0.85, "Plasmid replicons (PlasmidFinder)")
        res["plasmidfinder"] = run_abricate(asm, sdir, "plasmidfinder", args.threads,
                                            logs / "abricate.log", minid=80, mincov=60) or []

        # ── 11. MOB-suite ────────────────────────────────────────────────────────
        if not args.skip_mobsuite:
            P(0.86, "Plasmid reconstruction (MOB-suite)")
            mob = run_mobsuite(asm, sdir, args.threads, logs / "mobsuite.log")
            res["mobsuite"] = mob
            for c in contigs:
                m = mob.get("contigs", {}).get(c["contig"])
                if m:
                    c["mob_molecule"] = m["molecule"]
                    c["mob_cluster"] = m["cluster"]
                    if m["molecule"] == "plasmid":
                        c["type"] = "plasmid"
                    # MOB-suite's reference set is mostly Enterobacterales: a circular
                    # sub-Mb replicon it calls "chromosome" (typical for Bacillus /
                    # Priestia megaplasmids) stays a putative plasmid, not a contig.
    for c in contigs:
        reps = sorted({h["gene"] for h in res["plasmidfinder"] if h["contig"] == c["contig"]})
        c["replicons"] = ", ".join(reps)
        if reps and c["type"] == "plasmid?":
            c["type"] = "plasmid"
        if c["type"] == "plasmid?":
            c["type"] = "plasmid (putative)"
    res["assembly"]["plasmids"] = sum(1 for c in contigs if c["type"] == "plasmid")
    res["assembly"]["putative_plasmids"] = sum(1 for c in contigs
                                               if c["type"] == "plasmid (putative)")

    # ── 7d. QUAST (every sample; both assemblies in a comparison) — v2.58 ─────
    P(0.87, "Assembly QC (QUAST)")
    q_ref = Path(map_ref["path"]) if map_ref and map_ref.get("path") and Path(map_ref["path"]).exists() else None
    q_asms = [(asm, f"{S}_{res['assembler_choice'].get('used') or 'assembly'}")]
    oth = res["assembler_choice"].get("other")
    if oth and (sdir / oth["fasta"]).exists():
        q_asms.append((sdir / oth["fasta"], f"{S}_{oth['label']}"))
    res["quast"] = _quast_step(S, q_asms, q_ref, map_ref if q_ref else None, wdir, sdir, args, logs)

    # ── 7e. reads back to the own assembly: mapping rate, insert size (v2.67) ──
    if not asm_input and not args.skip_mapping:
        ssig = _sig(["selfmap-2", qsig, file_md5(asm), str(map_reads), str(map_reads2), preset])
        cached = wdir / "self_mapping.json"
        smr = None
        if cached.exists():
            try:
                c0 = json.loads(cached.read_text())
                smr = c0.get("res") if c0.get("sig") == ssig else None
            except Exception:
                smr = None
        if smr is None:
            P(0.875, "Mapping the reads back to the assembly (mapping rate, insert size)")
            smr = WQ.self_mapping(map_reads, map_reads2, asm, preset, sdir / "self_mapping",
                                  wdir / "selfmap_tmp", args.threads, logs / "self_mapping.log")
            if smr.get("mapped_pct") is not None:              # a failed count is tried again next run
                cached.write_text(json.dumps({"sig": ssig, "res": smr}))
        elif (wdir / "selfmap_tmp").is_dir():
            (sdir / "self_mapping").mkdir(parents=True, exist_ok=True)
            for f in (wdir / "selfmap_tmp").glob("*.txt"):
                shutil.copy(f, sdir / "self_mapping" / f"reads_vs_assembly_{f.stem}.txt")
        smr = res["self_mapping"] = smr or {}
        if smr.get("mapped_pct") is not None and smr["mapped_pct"] < 90:
            warn(f"[{S}] only {smr['mapped_pct']:.1f}% of the reads map back to the assembly — reads the assembly "
                 "does not explain (contamination, organelle or unassembled repeats)")
    # fungi: the mitochondrial genome apart, and the reads' G+C explained (v2.67)
    if fungi:
        rgc = ((res.get("short_qc") or {}).get("before") or {}).get("gc") or (res.get("reads_raw") or {}).get("gc")
        org = WQ.organelle(contigs, rgc)
        res["organelle"] = org
        if org["contigs"]:
            ids = set(org["contigs"])
            for c in contigs:
                if c["contig"] in ids:
                    c["type"] = "mitochondrial (putative)"
            write_fasta(sdir / f"{S}_mitochondrion.fasta",
                        [(n, sq) for n, sq in read_fasta(asm) if n.split()[0] in ids])
            log(f"  [{S}] mitochondrial genome (putative): {len(ids)} contig(s), {org['length']:,} bp, "
                f"G+C {org['gc']} %, {org['read_share_pct']} % of the read bases")

    # ── 5b. CheckM2 (bacteria) / BUSCO with compleasm (fungi) ─────────────────
    if fungi and not args.skip_checkm2:
        P(0.88, f"Completeness (BUSCO {args.busco_lineage}, compleasm)")
        res["checkm2"] = {}
        res["busco"] = WF.run_compleasm(asm, sdir / "busco", args.busco_lineage, args.threads,
                                        _wgs_db_root(args) / "busco_lineages", logs / "compleasm.log")
        bu = res["busco"]
        if bu:
            bu["mode"] = "genome"
        # the phylum's own BUSCO set too (e.g. basidiomycota for a Vanrija), v2.67
        res["busco_sets"] = [bu] if bu else []
        plin = WF.phylum_lineage(genus) if genus else ""
        if plin and plin != re.sub(r"_odb\d+$", "", args.busco_lineage or ""):
            P(0.885, f"Completeness (BUSCO {plin}, compleasm)")
            b2 = WF.run_compleasm(asm, sdir / f"busco_{plin}", plin, args.threads,
                                  _wgs_db_root(args) / "busco_lineages", logs / "compleasm.log")
            if b2:
                b2["mode"] = "genome"
                res["busco_sets"].append(b2)
        if bu.get("complete") is not None and bu["complete"] < 90:
            warn(f"[{S}] BUSCO completeness {bu['complete']:.1f}% (<90 %) — the assembly misses part of the genome")
        if bu.get("duplicated") is not None and bu["duplicated"] > 10:
            warn(f"[{S}] {bu['duplicated']:.1f}% of BUSCO genes are duplicated (>10 %) — a mixed culture, a "
                 "diploid / hybrid genome assembled as two haplotypes, or a recent genome duplication")
    elif fungi:
        res["checkm2"], res["busco"] = {}, {}
    elif not args.skip_checkm2:
        P(0.88, "Completeness / contamination (CheckM2)")
        res["checkm2"] = run_checkm2(asm, sdir, dbp.get("checkm2_db", ""), args.threads,
                                     logs / "checkm2.log", cache=wdir / ".cache")
        ck = res["checkm2"]
        if ck.get("contamination") is not None and ck["contamination"] > 5:
            warn(f"[{S}] CheckM2 contamination {ck['contamination']:.1f}% (>5 %) — "
                 "the isolate may not be pure")
        if ck.get("completeness") is not None and ck["completeness"] < 90:
            warn(f"[{S}] CheckM2 completeness {ck['completeness']:.1f}% (<90 %)")
    else:
        res["checkm2"] = {}

    # ── 12. Bakta (bacteria) / AUGUSTUS (fungi) ───────────────────────────────
    if fungi and not args.skip_annotation:
        model, why = WF.pick_model(genus, WF.augustus_models(), args.augustus_species)
        P(0.90, f"Gene prediction (AUGUSTUS, {model})")
        res["bakta"] = {}
        res["genes"] = WF.run_augustus(asm, sdir / "genes", model, args.threads, logs / "augustus.log", S)
        if res["genes"]:
            res["genes"]["model_reason"] = why
            # the proteome's completeness on the same BUSCO sets (compleasm protein), v2.67
            faa = Path((res["genes"].get("files") or {}).get("faa", ""))
            for b in list(res.get("busco_sets") or []):
                lin = re.sub(r"_odb\d+$", "", b.get("lineage", "")) or "fungi"
                P(0.93, f"Proteome completeness (BUSCO {lin}, compleasm protein)")
                bp = WF.run_compleasm_protein(faa, sdir / f"busco_proteins_{lin}", lin, args.threads,
                                              _wgs_db_root(args) / "busco_lineages", logs / "compleasm_protein.log")
                if bp:
                    res["busco_sets"].append(bp)
            # v2.67.1: say so when the prediction looks wrong for this genome (model, failed parts)
            gw = WF.gene_warning(res["genes"], int((res.get("assembly") or {}).get("total_length") or 0),
                                 res.get("busco_sets"))
            if gw:
                res["genes"]["warning"] = gw
                warn(f"[{S}] {gw}")
    elif fungi:
        res["bakta"], res["genes"] = {}, {}
    elif not args.skip_annotation:
        ann = getattr(args, "annotator", "bakta") or "bakta"
        complete = bool(contigs) and all(c["circular"] for c in contigs)
        bk, pk = {}, {}
        if ann in ("bakta", "both"):
            P(0.90, "Genome annotation (Bakta)")
            bk = run_bakta(asm, sdir, S, dbp.get("bakta_db", ""), genus, species,
                           complete, args.threads, logs / "bakta.log", cache=wdir / ".cache")
            if bk:
                bk.update({"tool": "Bakta", "dir": "bakta"})
        if ann in ("prokka", "both"):
            P(0.91 if ann == "both" else 0.90, "Genome annotation (Prokka)")
            pk = run_prokka(asm, sdir, S, genus, species, args.threads, logs / "prokka.log",
                            cache=wdir / ".cache")
        if ann == "prokka" and not pk and dbp.get("bakta_db"):      # Prokka missing: Bakta rather than nothing
            warn(f"[{S}] Prokka did not run — Bakta used instead")
            bk = run_bakta(asm, sdir, S, dbp.get("bakta_db", ""), genus, species,
                           complete, args.threads, logs / "bakta.log", cache=wdir / ".cache")
            if bk:
                bk.update({"tool": "Bakta", "dir": "bakta"})
        res["prokka"] = pk
        # what the reports, genome map and COG step read: the chosen annotation
        res["bakta"] = (pk or bk) if ann == "prokka" else (bk or pk)
        res["annotation_tool"] = (res["bakta"] or {}).get("tool", "")
        if ann == "both" and pk and bk:
            res["annotation_second"] = {"tool": "Prokka", "summary": pk.get("summary", {})}
    else:
        res["bakta"], res["prokka"] = {}, {}

    # ── 13. read-based taxonomy (Kraken2+Bracken / Centrifuger / GOTTCHA2) ──
    if not args.skip_readtax and not asm_input:
        P(0.95, "Read-based taxonomy")
        try:
            import readtax
            if mode == "short":
                readtax.run_sample(sr["r1"], sdir / "readtax", dbp, args.threads,
                                   float((sr["qc"].get("after") or {}).get("mean_len") or 150),
                                   log=log, short=True)
            else:
                readtax.run_sample(filt, sdir / "readtax", dbp, args.threads,
                                   float(res["reads_filtered"].get("mean_len") or 5000), log=log)
        except Exception as e:                      # never lose the assembly over this step
            warn(f"[{S}] read-based taxonomy failed: {e}")

    # ── cleanup: keep merged reads + final products, drop the bulky middle ──
    if not args.keep_intermediate:
        for p in (flye_dir / "00-assembly", flye_dir / "10-consensus",
                  flye_dir / "20-repeat", flye_dir / "30-contigger",
                  flye_dir / "40-polishing"):
            shutil.rmtree(p, ignore_errors=True)
        for p in med_dir.glob("*.bam*") if med_dir.exists() else []:
            p.unlink()
        for p in med_dir.glob("*.hdf") if med_dir.exists() else []:
            p.unlink()
        if mode == "short":                       # SPAdes: keep contigs, scaffolds, graph, log
            for p in list(flye_dir.glob("K*")) + [flye_dir / x for x in (
                    "corrected", "misc", "tmp", "pipeline_state", "split_input")]:
                shutil.rmtree(p, ignore_errors=True)
        if (wdir / "srpolish").is_dir():
            for p in (wdir / "srpolish").glob("draft.fasta*"):
                p.unlink()
            shutil.rmtree(wdir / "srpolish" / "pypolca" / "logs", ignore_errors=True)
    for f in logs.glob("*.log"):
        shutil.copy(f, sdir / f"log_{f.name}")
    mark_done(wdir, "post", post_sig)
    res["warnings"] = WARNINGS[w0:]
    (sdir / "result.json").write_text(json.dumps(res, indent=1, default=str))
    P(1.0, "Done")
    return res


# ══════════════════════════════════════════════════════════════════════════════
#  Tables across samples
# ══════════════════════════════════════════════════════════════════════════════
def write_tables(results: list[dict], out: Path):
    summ, readqc, contig_rows, sp_rows, r16, mlst, amr, vf, pls, ann = ([] for _ in range(10))
    tsrows, maprows, its_rows = [], [], []
    for r in results:
        S = r["sample"]
        if r.get("status") != "ok":
            summ.append({"sample": S, "barcode": r.get("barcode", ""),
                         "status": r.get("status"), "error": r.get("error", "")})
            continue
        a, ident = r.get("assembly", {}), r.get("identification", {})
        ck, ml = r.get("checkm2", {}), r.get("mlst", {})
        amr_core = [x for x in r.get("amrfinder", []) if x.get("type") == "AMR"]
        vir = [x for x in r.get("amrfinder", []) if x.get("type") == "VIRULENCE"]
        rq, fq = r.get("reads_raw", {}), r.get("reads_filtered", {})
        summ.append({
            "sample": S, "barcode": r.get("barcode", ""), "status": "ok",
            "species": ident.get("species", ""), "ani": ident.get("ani") or "",
            "identification": ident.get("call", ""), "id_method": ident.get("method", ""),
            "closest_reference": ident.get("reference", ""),
            "reference_accession": ident.get("accession", ""),
            "16S_species": r.get("rrna", {}).get("consensus_species", ""),
            "16S_copies": r.get("rrna", {}).get("copies", 0),
            "genome_size": a.get("total_length", ""), "contigs": a.get("contigs", ""),
            "circular": a.get("circular", ""),
            "chromosome_closed": a.get("chromosome_closed", ""),
            "plasmids": a.get("plasmids", ""),
            "putative_plasmids": a.get("putative_plasmids", ""), "n50": a.get("n50", ""),
            "gc": a.get("gc", ""), "depth": a.get("mean_depth", ""),
            "completeness": ck.get("completeness", ""),
            "contamination": ck.get("contamination", ""),
            "mlst_scheme": ml.get("scheme", ""), "st": ml.get("st", ""),
            "amr_genes": len(amr_core), "virulence_genes_amrfinder": len(vir),
            "vfdb_hits": len(r.get("vfdb", [])),
            "cds": r.get("bakta", {}).get("summary", {}).get("CDSs", ""),
            "polish": a.get("polish", ""), "flye_mode": r.get("flye_mode", ""),
            "reads": rq.get("reads", ""), "bases": rq.get("bases", ""),
            "read_n50": rq.get("n50", ""),
            "type_strain_verdict": r.get("typestrain", {}).get("verdict", {}).get("call", ""),
            "gtdb_species": ident.get("gtdb_species", ""),
            "snps_vs_reference": r.get("mapping", {}).get("snps", ""),
            "warnings": " | ".join(r.get("warnings", [])),
        })
        if r.get("kingdom") == "fungi":
            bu, gn, its = r.get("busco") or {}, r.get("genes") or {}, ident
            summ[-1].update({"kingdom": "fungi", "completeness": bu.get("complete", ""),
                             "contamination": "", "busco_complete": bu.get("complete", ""),
                             "busco_duplicated": bu.get("duplicated", ""), "busco_lineage": bu.get("lineage", ""),
                             "genes": gn.get("genes", ""), "its_identity": its.get("its_identity", ""),
                             "its_level": its.get("its_level", ""),
                             "bacterial_kmers_pct": r.get("bacterial_kmers_pct", "")})
            for c in (r.get("its") or {}).get("copies", []):
                for k, h in enumerate(c.get("hits", [])[:10], 1):
                    its_rows.append({"sample": S, "its_copy": c["id"], "rank": k, **{x: h.get(x, "") for x in (
                        "accession", "species", "strain", "pident", "query_coverage", "alignment_length",
                        "evalue", "bitscore", "type_material", "title")}})
        for i, t in enumerate(r.get("typestrain", {}).get("type_strains", []), 1):
            tsrows.append({"sample": S, "rank": i, **{k: t.get(k, "") for k in (
                "organism", "strain", "accession", "level", "anib", "anib_qr", "anib_rq",
                "anib_cov_q", "anib_cov_r", "anim", "anim_cov_q", "anim_cov_r", "tetra",
                "skani_ani", "skani_af_query", "skani_af_ref", "rrna_identity")}})
        m = r.get("mapping", {})
        if m:
            maprows.append({"sample": S, **{k: m.get(k, "") for k in (
                "reference", "strain", "accession", "type_strain", "chosen_by", "mode", "ref_length",
                "reads_mapped_pct", "mean_depth", "breadth_1x", "breadth_10x",
                "absent_regions", "absent_bp", "asm_ref_aligned_pct", "asm_query_aligned_pct",
                "alignment_identity", "snps", "snps_per_100kb", "indels", "indel_bp",
                "isolate_unique_regions", "isolate_unique_bp")}})
        readqc.append({"sample": S, "stage": "raw", **{k: rq.get(k, "") for k in
                       ("reads", "bases", "mean_len", "median_len", "n50", "max_len",
                        "mean_q", "pct_q10", "pct_q20", "gc")}})
        readqc.append({"sample": S, "stage": "filtered", **{k: fq.get(k, "") for k in
                       ("reads", "bases", "mean_len", "median_len", "n50", "max_len",
                        "mean_q", "pct_q20", "gc")}})
        for c in r.get("contigs", []):
            contig_rows.append({"sample": S, **{k: c.get(k, "") for k in
                                ("contig", "type", "length", "gc", "depth", "circular",
                                 "replicons", "mob_cluster", "flye_name")}})
        for h in r.get("sourmash", []):
            sp_rows.append({"sample": S, **h})
        for h in r.get("rrna", {}).get("hits", []):
            r16.append({"sample": S, **{k: v for k, v in h.items() if k != "tied_all"}})
        if ml:
            mlst.append({"sample": S, **ml})
        for x in r.get("amrfinder", []):
            amr.append({"sample": S, **x})
        for x in r.get("vfdb", []):
            vf.append({"sample": S, **x})
        for p in r.get("mobsuite", {}).get("plasmids", []):
            pls.append({"sample": S, **p})
        for k, v in r.get("bakta", {}).get("summary", {}).items():
            ann.append({"sample": S, "feature": k, "count": v})
    write_csv(out / "wgs_summary.csv", summ)
    write_csv(out / "read_qc.csv", readqc)
    write_csv(out / "assembly_contigs.csv", contig_rows)
    write_csv(out / "species_id_gtdb.csv", sp_rows)
    write_csv(out / "rrna_16S_hits.csv", r16)
    if its_rows:
        write_csv(out / "its_blast_hits.csv", its_rows)
    write_csv(out / "mlst.csv", mlst)
    write_csv(out / "amr_stress_virulence_amrfinder.csv", amr)
    write_csv(out / "virulence_vfdb.csv", vf)
    write_csv(out / "plasmids_mobsuite.csv", pls)
    write_csv(out / "annotation_summary.csv", ann)
    if tsrows:
        write_csv(out / "type_strain_comparison.csv", tsrows)
    if maprows:
        write_csv(out / "reference_mapping.csv", maprows)


# ══════════════════════════════════════════════════════════════════════════════
#  main
# ══════════════════════════════════════════════════════════════════════════════
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="ONT whole-genome isolate pipeline")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work_dir", default="")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--job_name", default="")
    p.add_argument("--db_paths", default="")
    p.add_argument("--sample_names", default="", help="JSON {group key: sample name}")
    p.add_argument("--min_read_len", type=int, default=1000)
    p.add_argument("--min_read_q", type=float, default=10)
    p.add_argument("--genome_size", default="auto")
    p.add_argument("--asm_coverage", type=int, default=100)
    p.add_argument("--read_type", default="auto",
                   choices=["auto", "nano-hq", "nano-raw", "nano-corr", "pacbio-hifi", "pacbio-raw"],
                   help="Flye read mode; auto = from the reads (ONT chemistry / PacBio read names)")
    # short reads (Illumina): alone (SPAdes) or with long reads (hybrid polishing)
    p.add_argument("--short_min_len", type=int, default=50, help="fastp: shortest read kept")
    p.add_argument("--short_min_q", type=int, default=20,
                   help="fastp: 3' tail trimming (--cut_tail) mean quality; bases < Q15 count as low")
    p.add_argument("--min_contig", type=int, default=500, help="SPAdes: shortest contig kept")
    p.add_argument("--assembler", choices=["default", "unicycler", "both"], default="default",
                   help="bacteria, Illumina-only / hybrid samples: the current method (SPAdes / Flye), Unicycler, "
                        "or both compared (QUAST, CheckM2) with the better one used")
    p.add_argument("--kingdom", default="bacteria", choices=["bacteria", "fungi"],
                   help="fungi: ITS + type-material genomes for the species, BUSCO (compleasm) for "
                        "completeness, AUGUSTUS genes; the bacterial typing / AMR / plasmid steps are left out")
    p.add_argument("--busco_lineage", default="fungi",
                   help="compleasm / BUSCO lineage for fungi: fungi, ascomycota, basidiomycota, "
                        "saccharomycetes, eurotiomycetes, sordariomycetes …")
    p.add_argument("--augustus_species", default="auto", help="AUGUSTUS model; auto = from the genus")
    p.add_argument("--skip_short_polish", action="store_true",
                   help="hybrid samples: no Polypolish / Pypolca on the long-read assembly")
    p.add_argument("--flye_meta", action="store_true")
    p.add_argument("--medaka_model", default="auto")
    p.add_argument("--medaka_bacteria", type=lambda s: str(s).lower() in
                   ("1", "true", "yes"), default=True)
    p.add_argument("--medaka_max_cov", type=int, default=150)
    p.add_argument("--skip_medaka", action="store_true")
    p.add_argument("--db_16s", default="")
    p.add_argument("--verify_ani", type=lambda s: str(s).lower() in
                   ("1", "true", "yes"), default=True)
    p.add_argument("--ref_cache", default=str(Path.home() / ".ngamp_wgs_refs"))
    p.add_argument("--skip_amr", action="store_true")
    p.add_argument("--skip_vf", action="store_true")
    p.add_argument("--skip_mobsuite", action="store_true")
    p.add_argument("--skip_checkm2", action="store_true")
    p.add_argument("--skip_annotation", action="store_true")
    p.add_argument("--annotator", default="bakta", choices=["bakta", "prokka", "both"],
                   help="genome annotation: bakta (default) | prokka (what EDGE uses) | both "
                        "(Bakta in the report, Prokka files beside it)")
    p.add_argument("--keep_intermediate", action="store_true")
    # type strains (TYGS / JSpecies style), trees, reference mapping
    p.add_argument("--skip_typestrain", action="store_true")
    p.add_argument("--skip_anib", action="store_true",
                   help="skani only — no ANIb / ANIm / TETRA")
    p.add_argument("--skip_tree", action="store_true")
    p.add_argument("--skip_mapping", action="store_true")
    p.add_argument("--map_ref", default="auto",
                   help="reference genome for the mapping: auto (closest type strain / GTDB genome), a "
                        "GCF_/GCA_ or nucleotide accession, a FASTA file, or per sample S1=ACC;S2=ACC")
    p.add_argument("--skip_readtax", action="store_true")
    p.add_argument("--ts_max", type=int, default=10,
                   help="closest type strains compared in detail / shown in trees")
    p.add_argument("--ts_download_max", type=int, default=30,
                   help="type-strain genomes downloaded per sample for the ANI screen")
    p.add_argument("--core_max", type=int, default=20,
                   help="genomes in the core-gene tree (isolates + type strains + GTDB representatives "
                        "+ other strains of the species), autoMLST-style 15-20")
    p.add_argument("--cgview_modes", default="cog,genes",
                   help="CGView maps: cog (genes coloured by COG category), genes (the annotation); both by default")
    p.add_argument("--keep_bam", action="store_true")
    p.add_argument("--input_type", default="auto", choices=["auto", "reads", "assembly"],
                   help="assembly = one genome FASTA per sample (.fasta/.fa/.fna[.gz]); "
                        "auto = assemblies only when the upload holds no FASTQ")
    # assembly-only extras (wgs_extras.py) — also addable to a finished run
    p.add_argument("--skip_card", action="store_true")
    p.add_argument("--skip_mlst_tree", action="store_true")
    p.add_argument("--skip_core_tree", action="store_true")
    p.add_argument("--tree_scope", default="sample", choices=["sample", "together"],
                   help="MLST / core-gene tree: one per sample (default), or every sample of a scheme / genus "
                        "together")
    p.add_argument("--skip_cog", action="store_true")
    p.add_argument("--skip_cgview", action="store_true")
    p.add_argument("--skip_serovar", action="store_true",
                   help="Salmonella isolates: no SISTR / SeqSero2 serovar call")
    p.add_argument("--skip_colistin", action="store_true",
                   help="no colistin-resistance genes (mgrB, phoP, phoQ, pmrA, pmrB)")
    p.add_argument("--colistin_refs", default="",
                   help="reference strain(s) for the colistin genes; blank = K. pneumoniae MGH "
                        "78578 and ATCC 700603, or the closest type strain of another species")
    p.add_argument("--provean_db", default="",
                   help="BLAST protein database for PROVEAN scores (setup_wgs.sh --provean)")
    p.add_argument("--map_genes", default="card", choices=["card", "amr", "vf", "all"],
                   help="the gene source marked on the circular map: card (default) | amr | vf | "
                        "all (the three rings of v2.80 and earlier)")
    p.add_argument("--ref_genomes", default="",
                   help="the customer's own reference genomes for the MLST and core-gene trees: "
                        "NCBI accessions or FASTA paths, comma-separated, each optionally "
                        "labelled Name=value")
    p.add_argument("--app_version", default="")
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    t0 = time.time()
    WT.bind(find_tool=find_tool, run=run, log=log, warn=warn, fetch_genome=fetch_ncbi_genome,
            read_fasta=read_fasta, write_fasta=write_fasta)
    WX.bind(find_tool=find_tool, run=run, log=log, warn=warn, read_fasta=read_fasta,
            write_fasta=write_fasta, fetch_genome=fetch_ncbi_genome, run_abricate=run_abricate,
            keep_intermediate=args.keep_intermediate)
    inp, out = Path(args.input), Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(args.work_dir) if args.work_dir else inp / "_wgs_work"
    work.mkdir(parents=True, exist_ok=True)
    dbp = {}
    if args.db_paths and Path(args.db_paths).exists():
        try:
            dbp = json.loads(Path(args.db_paths).read_text())
        except Exception as e:
            warn(f"db_paths.json unreadable: {e}")
    # Databases downloaded by hand (wget) but never registered by setup_wgs.sh:
    # pick them up from the standard folder instead of silently skipping steps.
    wgs_db = (Path(args.db_paths).resolve().parent if args.db_paths
              else Path(__file__).resolve().parent / "databases") / "wgs"
    found = {}
    if wgs_db.is_dir():
        if not (dbp.get("gtdb_sourmash") and Path(dbp["gtdb_sourmash"]).exists()):
            sigs = sorted(wgs_db.glob("gtdb-*reps.k31*.sig.zip"),
                          key=lambda x: ("sc10k" in x.name, -x.stat().st_size))
            sigs = [x for x in sigs if zipfile.is_zipfile(x)]
            if sigs:
                found["gtdb_sourmash"] = str(sigs[0])
        if not (dbp.get("gtdb_lineages") and Path(dbp["gtdb_lineages"]).exists()):
            lin = sorted(wgs_db.glob("gtdb-*reps.lineages.csv*"))
            if lin:
                found["gtdb_lineages"] = str(lin[0])
        if not (dbp.get("checkm2_db") and Path(dbp["checkm2_db"]).exists()):
            dm = sorted(wgs_db.rglob("uniref100.KO.1.dmnd"))
            if dm:
                found["checkm2_db"] = str(dm[0])
        if not (dbp.get("bakta_db") and Path(dbp["bakta_db"]).exists()):
            vj = [x for x in wgs_db.rglob("version.json") if "bakta" in str(x)]
            if vj:
                found["bakta_db"] = str(vj[0].parent)
        if not (dbp.get("ncbi_16s_type") and Path(dbp["ncbi_16s_type"]).exists()):
            f16 = wgs_db / "ncbi_16s" / "bacteria.16SrRNA.fna"
            if f16.exists():
                found["ncbi_16s_type"] = str(f16)
    for k, v in found.items():
        dbp[k] = v
        log(f"  database {k} found unregistered at {v} — using it "
            "(run setup_wgs.sh --dbs-only to register)")
    if not (dbp.get("ncbi_16s_type") and Path(dbp["ncbi_16s_type"]).exists()):
        f16 = WT.ensure_16s_db(dbp, wgs_db)     # 8 MB, downloaded once
        if f16:
            dbp["ncbi_16s_type"] = str(f16)
    overrides = {}
    if args.sample_names:
        try:
            overrides = json.loads(args.sample_names)
        except Exception:
            p = Path(args.sample_names)
            if p.exists():
                overrides = json.loads(p.read_text())

    log("=" * 70)
    log(f"  NextGen-Amplicon ONT-WGS isolate pipeline v{__version__}")
    log(f"  conda base: {_BASE or '(none — using PATH)'}")
    log("=" * 70)
    progress(1, "Grouping chunk files into samples")
    groups = load_groups(inp, overrides, args.input_type)
    if not groups:
        log("ERROR: no " + ("assembly FASTA" if args.input_type == "assembly" else
                            "FASTQ" if args.input_type == "reads" else
                            "FASTQ or assembly FASTA") + " files found in the upload")
        return 2
    asm_mode = all(g.get("assembly") for g in groups)
    if asm_mode:
        log(f"  input: {len(groups)} assembly FASTA file(s) — assembly steps skipped")
    if groups[0].get("skipped_fail"):
        warn(f"{groups[0]['skipped_fail']} file(s) from MinKNOW 'fail' folders were left "
             "out (below the run's quality threshold)")
    map_rows = []
    for g in groups:
        sf = _sr_files(g.get("short") or {})
        log(f"  {g['sample']:<24} {g.get('barcode') or '-':<14} {len(g['files']) + len(sf):>4} file(s)"
            f"  {group_summary(g)}{'   from ' + g['folder'] if g.get('folder') else ''}")
        for f in g["files"]:
            map_rows.append({"sample": g["sample"], "barcode": g.get("barcode", ""),
                             "source_folder": g.get("folder", ""), "file": f,
                             "reads": "assembly" if g.get("assembly") else
                             KIND_LABEL.get(g.get("long_kind", "ont"), "")})
        sh = g.get("short") or {}
        for k, lab in (("r1", "Illumina R1"), ("r2", "Illumina R2"), ("se", "Illumina (unpaired)")):
            for f in sh.get(k, []):
                map_rows.append({"sample": g["sample"], "barcode": "", "source_folder": g.get("folder", ""),
                                 "file": f, "reads": lab})
    write_csv(out / "sample_map.csv", map_rows)
    (out / "sample_groups.json").write_text(json.dumps(
        [{k: g[k] for k in ("key", "sample", "barcode", "folder")}
         | {"n_files": len(g["files"]) + len(_sr_files(g.get("short") or {})),
            "mode": g.get("mode", "assembly" if g.get("assembly") else "long"),
            "reads": group_summary(g), "keys": g.get("keys", [g["key"]])}
         for g in groups], indent=1))

    versions = {}
    for t in ("seqkit", "flye", "medaka", "sourmash", "skani", "barrnap", "vsearch", "mlst",
              "amrfinder", "abricate", "mob_recon", "checkm2", "bakta", "prokka", "filtlong",
              "blastn", "nucmer", "mafft", "iqtree3", "iqtree2", "iqtree", "fastme",
              "minimap2", "samtools", "prodigal", "hmmsearch", "cgview", "COGclassifier",
              "fastp", "spades.py", "bwa", "polypolish", "pypolca", "compleasm", "augustus",
              "unicycler", "quast.py", "sistr", "SeqSero2_package.py", "provean", "sift4g",
              "isescan.py"):
        v = tool_version(t)
        if v:
            versions[t] = v
    log("  tools: " + ", ".join(f"{k} {v}" for k, v in versions.items()))
    if "flye" not in versions and any(g.get("mode") in ("long", "hybrid") for g in groups):
        log("ERROR: Flye not found — run setup_wgs.sh to install the WGS tools")
        return 3
    if any(g.get("mode") in ("short", "hybrid") for g in groups) and "fastp" not in versions:
        log("ERROR: fastp not found — run setup_wgs.sh to add the short-read tools (ngamp-short)")
        return 3
    if getattr(args, "assembler", "default") != "default" and getattr(args, "kingdom", "bacteria") != "fungi" \
            and any(g.get("mode") in ("short", "hybrid") for g in groups) and "unicycler" not in versions:
        log("ERROR: Unicycler not found — ติดตั้ง Unicycler ก่อน: bash ~/r16s-app/setup_wgs.sh --tools-only")
        return 3
    if any(g.get("mode") == "short" for g in groups) and "spades.py" not in versions:
        log("ERROR: SPAdes not found — run setup_wgs.sh to add the short-read tools (ngamp-short)")
        return 3

    results = []
    n = len(groups)
    for i, g in enumerate(groups):
        a, b = 3 + 90 * i / n, 3 + 90 * (i + 1) / n
        log("")
        log(f"── Sample {i + 1}/{n}: {g['sample']} " + "─" * 40)
        try:
            results.append(process_sample(g, args, dbp, work, out, a, b, inp))
        except StepFailed as e:
            warn(f"[{g['sample']}] FAILED: {e}")
            results.append({"sample": g["sample"], "barcode": g.get("barcode", ""),
                            "status": "failed", "error": str(e)})
        except Exception as e:
            import traceback
            traceback.print_exc()
            warn(f"[{g['sample']}] FAILED: {type(e).__name__}: {e}")
            results.append({"sample": g["sample"], "barcode": g.get("barcode", ""),
                            "status": "failed", "error": f"{type(e).__name__}: {e}"})

    extras = [] if args.kingdom == "fungi" else [t for t, skip in (("card", args.skip_card), ("serovar", args.skip_serovar),
                                ("colistin", args.skip_colistin),
                                ("mlst_tree", args.skip_mlst_tree),
                                ("core_tree", args.skip_core_tree), ("cog", args.skip_cog),
                                ("cgview", args.skip_cgview))
              if not skip]
    if extras and any(r.get("status") == "ok" for r in results):
        progress(93, "CARD, typing trees, COG and genome maps")
        log("")
        log("── Run-level extras: " + ", ".join(extras) + " " + "─" * 30)
        _urefs = WX.parse_refs(args.ref_genomes)
        if _urefs:
            log("  reference genomes given for the trees: "
                + ", ".join(f"{lab} ({val})" for lab, val in _urefs))
        try:
            WX.run_extras(results, out, extras, args.threads, Path(args.ref_cache), wgs_db,
                          work / "logs_extras.log", ts_max=args.ts_max,
                          progress=lambda _p, lab: progress(93, lab), core_max=args.core_max,
                          cgview_modes=tuple(x.strip() for x in args.cgview_modes.split(",") if x.strip()),
                          tree_scope=args.tree_scope, map_genes=args.map_genes,
                          user_refs=_urefs, colistin_refs=args.colistin_refs,
                          provean_db=args.provean_db)
        except Exception as e:                       # never lose the run over these
            import traceback
            traceback.print_exc()
            warn(f"extras (CARD / trees / CGView) failed: {e}")
        for r in results:
            sp = out / "samples" / r["sample"] / "result.json"
            if r.get("status") == "ok" and sp.parent.is_dir():
                sp.write_text(json.dumps(r, indent=1, default=str))

    _mcr = {}
    if not args.skip_amr and args.kingdom != "fungi":
        try:                                  # never let this end a run that has finished its work
            _mcr = WX.mcr_catalogue(dbp.get("amrfinder_db", ""))
        except Exception as e:
            warn(f"the mcr catalogue could not be read: {e}")
    progress(94, "Writing tables")
    write_tables(results, out)
    WX.write_extra_tables(results, out, write_csv)
    ok = [r for r in results if r.get("status") == "ok"]
    summary = {
        "job_name": args.job_name or out.name, "marker": "ONT-WGS", "platform": "ONT",
        "pipeline": "ont-wgs", "pipeline_version": __version__,
        "app_version": args.app_version,
        "n_samples": len(results), "n_ok": len(ok),
        "samples": [r["sample"] for r in results],
        "settings": {k: getattr(args, k) for k in (
            "min_read_len", "min_read_q", "genome_size", "asm_coverage", "read_type",
            "medaka_model", "medaka_bacteria", "medaka_max_cov", "skip_medaka",
            "verify_ani", "skip_amr", "skip_vf", "skip_mobsuite", "skip_checkm2",
            "skip_annotation", "annotator", "skip_typestrain", "skip_anib", "skip_tree", "skip_mapping", "map_ref",
            "ts_max", "ts_download_max", "core_max", "cgview_modes", "keep_bam", "input_type", "skip_card",
            "skip_mlst_tree", "skip_core_tree", "tree_scope", "skip_cog", "skip_cgview",
            "short_min_len", "short_min_q", "min_contig", "skip_short_polish", "kingdom",
            "busco_lineage", "augustus_species", "skip_serovar", "map_genes", "ref_genomes",
            "skip_colistin", "colistin_refs", "provean_db")},
        "input": "assembly" if asm_mode else "reads",
        "kingdom": args.kingdom,
        "seq_modes": dict(Counter(r.get("seq_mode", "") for r in results if r.get("seq_mode"))),
        "extras": extras,
        "databases": {k: dbp.get(k, "") for k in ("gtdb_sourmash", "gtdb_lineages",
                                                  "ncbi_16s_type", "bakta_db", "checkm2_db",
                                                  "amrfinder_db")},
        "mcr_screen": _mcr,
        "tool_versions": versions, "warnings": list(dict.fromkeys(WARNINGS)),
        "runtime_min": round((time.time() - t0) / 60, 1),
        "timestamp": datetime.now().isoformat(timespec="seconds"),
        "has_taxonomy": False,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2, default=str))
    (out / "wgs_results.json").write_text(json.dumps(results, indent=1, default=str))
    try:                                      # the isolate summary table (metadata + this run)
        import wgs_isolate_table as WIT
        WIT.write_csv(out, WIT.build(out, results))
    except Exception as e:
        warn(f"isolate_table.csv not written: {e}")

    progress(96, "Building report")
    try:
        sys.path.insert(0, str(Path(__file__).parent))
        import wgs_report
        html = wgs_report.build_html(out)
        (out / "wgs_report.html").write_text(html, encoding="utf-8")
        log("  Saved: wgs_report.html")
    except Exception as e:
        import traceback
        traceback.print_exc()
        warn(f"report not built: {e}")

    log("")
    log(f"  {len(ok)}/{len(results)} sample(s) {'analysed' if asm_mode else 'assembled'} in "
        f"{summary['runtime_min']} min")
    for r in results:
        if r.get("status") == "ok":
            idn = r["identification"]
            a = r["assembly"]
            ani = f"ANI {idn['ani']:.2f}%" if isinstance(idn.get("ani"), (int, float)) else ""
            log(f"  {r['sample']:<20} {idn.get('species') or '?':<32} {ani:<12} "
                f"{human_bp(a['total_length']):>9}  {a['contigs']} contig(s)  "
                f"ST {r.get('mlst', {}).get('st') or '-'}")
        else:
            log(f"  {r['sample']:<20} FAILED — {r.get('error', '')}")
    progress(100, "Complete")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
