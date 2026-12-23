#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
wgs_extras.py — analyses of an ONT-WGS isolate that need only the assembly, so they
can be added to a finished run without assembling again:

    card       CARD resistance genes                     abricate --db card
    mlst_tree  7-gene MLST tree (MLSA)                    isolate alleles + the closest STs
                                                          of the PubMLST profile table,
                                                          MAFFT per locus, IQ-TREE
    core_tree  autoMLST-style core-gene tree              ~120 single-copy housekeeping
                                                          proteins (BUSCO bacteria_odb10
                                                          HMMs) of the isolate, its closest
                                                          type strains and the GTDB
                                                          reference: prodigal + hmmsearch,
                                                          MAFFT per gene, IQ-TREE
    cog        COG functional categories                  COGclassifier (RPS-BLAST against the
                                                          COG profiles of NCBI CDD) on the Bakta
                                                          proteins, else on prodigal's
    cgview     circular genome map                        CGView (Stothard lab) from the
                                                          Bakta annotation, CARD / AMR /
                                                          virulence hits, GC content, skew

ont_wgs_pipeline.py runs them at the end of every run. On a finished run:

    python wgs_extras.py --results RESULTS_DIR [--work_dir UPLOAD/_wgs_work]
                         [--tools card,mlst_tree,core_tree,cgview] [--samples A,B]
                         [--db_paths db_paths.json] [--threads 8]

which updates wgs_results.json, the per-sample result.json, the CSV tables and
wgs_report.html in place. Every step is skipped with a warning when its tool is
missing; none of them can fail the run.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import urllib.parse
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))

ALL_TOOLS = ("card", "serovar", "colistin", "mlst_tree", "core_tree", "cog", "cgview")  # cog before cgview: the map uses it

# v2.81: which gene source the circular map marks. Three rings on top of each other made the
# picture unreadable, so one source is drawn (CARD by default) — the AMRFinderPlus and VFDB
# tables of the report are unchanged whatever is picked here.
GENE_RING_SETS = {"card": ("card",), "amr": ("amr",), "vf": ("vf",),
                  "all": ("card", "amr", "vf")}
RING_LABEL = {"card": "CARD", "amr": "AMRFinderPlus", "vf": "VFDB virulence"}
QRDR_GENES = ("gyrA", "gyrB", "parC", "parE")       # quinolone resistance-determining regions
MCR_GENES = tuple(f"mcr-{i}" for i in range(1, 14))  # mcr-1 … mcr-13 (colistin, plasmid-borne)
H = SimpleNamespace()     # find_tool, run, log, warn, progress, read_fasta, write_fasta,
#                           fetch_genome, run_abricate, tool_version  (bound by the caller)

BUSCO_SET = "bacteria_odb10"
BUSCO_BASE = "https://busco-data.ezlab.org/v5/data"
BUSCO_FALLBACK = "bacteria_odb10.2024-01-08.tar.gz"
EXTRAS_VERSION = 2
CORE_MAX = 20                # genomes in the core-gene tree (isolates + references), as autoMLST
CORE_MIN_REFS = 14           # … but never fewer references than this


def bind(**kw):
    for k, v in kw.items():
        setattr(H, k, v)


def _iqtree():
    return H.find_tool("iqtree3") or H.find_tool("iqtree2") or H.find_tool("iqtree")


def _plain(src: Path, dest: Path) -> Path:
    """An uncompressed copy (prodigal and CGView read plain FASTA only)."""
    if not str(src).endswith(".gz"):
        return src
    if not dest.exists() or dest.stat().st_size == 0:
        dest.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(src, "rb") as a, open(dest, "wb") as b:
            shutil.copyfileobj(a, b, 8 << 20)
    return dest


_COMP = str.maketrans("ACGTNacgtnRYKMrykmSWsw", "TGCANtgcanYRMKyrmkSWsw")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


# ══════════════════════════════════════════════════════════════════════════════
#  Reference genomes given by the customer (v2.81) — an NCBI assembly accession
#  or a FASTA file on this computer, optionally labelled "Name=value".
# ══════════════════════════════════════════════════════════════════════════════
_ACC_RE = re.compile(r"^(GC[AF]_\d+\.?\d*|[A-Z]{1,2}_?\d{5,}(\.\d+)?)$")


def local_genome(x: str) -> Path | None:
    """The reference as a file on this computer, or None when it names an NCBI accession."""
    x = (x or "").strip()
    if not x or _ACC_RE.match(x):
        return None
    p = Path(x).expanduser()
    return p if p.is_file() else None


def parse_refs(spec) -> list[tuple[str, str]]:
    """'GCF_000005845.2, K-12=/data/k12.fasta' → [(label, accession-or-path)]. A reference
    without a label of its own is named after its accession or its file name."""
    if not spec:
        return []
    items = spec if isinstance(spec, (list, tuple)) else re.split(r"[,;\n]+", str(spec))
    out, seen = [], set()
    for it in items:
        it = (it or "").strip()
        if not it:
            continue
        lab, _, val = it.partition("=") if "=" in it and not Path(it).exists() else ("", "", it)
        val = val.strip()
        lab = lab.strip() or (Path(val).stem if local_genome(val) else val)
        if val and val not in seen:
            seen.add(val)
            out.append((lab, val))
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  CARD
# ══════════════════════════════════════════════════════════════════════════════
def card_screen(asm: Path, sdir: Path, threads: int, logf: Path) -> list[dict] | None:
    """CARD nucleotide homolog models through abricate (≥ 80 % identity / coverage).
    Variant (point-mutation) models need RGI; AMRFinderPlus covers those for the
    species it knows."""
    hits = H.run_abricate(asm, sdir, "card", threads, logf, minid=80, mincov=80)
    if hits is None:
        return None
    for h in hits:
        # RESISTANCE holds "drug_class;drug_class"; CARD names species-specific
        # alleles "Escherichia_coli_acrA" → acrA (E. coli)
        h["drug_class"] = (h.get("resistance") or "").replace("_", " ").replace(";", "; ")
        h["card_name"] = h.get("gene", "")
        m = re.match(r"^([A-Z][a-z]+)_([a-z]+)_(.+)$", h["card_name"])
        if m:
            h["gene"] = f"{m.group(3)} ({m.group(1)[0]}. {m.group(2)})"
    return hits


# ══════════════════════════════════════════════════════════════════════════════
#  Salmonella serovar — SISTR (primary) and SeqSero2 (the cross-check), v2.81
# ══════════════════════════════════════════════════════════════════════════════
def _norm_serovar(x: str) -> str:
    """'Salmonella enterica subsp. enterica serovar Typhimurium' and 'Typhimurium' are one name."""
    x = (x or "").strip()
    x = re.sub(r"^.*\bserovar\b\s*", "", x, flags=re.I)
    x = re.sub(r"^salmonella\s+(enterica\s+)?(subsp\.?\s+\w+\s+)?", "", x, flags=re.I)
    x = re.sub(r"\s*\(.*?\)\s*", " ", x)
    x = re.sub(r"[^a-z0-9]+", "", x.lower())
    # the ways the two tools say "I could not call one" are all the same empty answer
    return "" if x in ("", "na", "nd", "none", "unknown", "notapplicable", "notdetermined",
                       "notfound", "untypeable", "untypable") else x


def is_salmonella(species: str) -> bool:
    return bool(re.match(r"\s*salmonella\b", species or "", re.I))


def _read_tsv(p: Path) -> list[dict]:
    try:
        with open(p, newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    except Exception:
        return []


def sistr_call(S: str, asm: Path, sdir: Path, threads: int, logf: Path) -> dict:
    """SISTR: cgMLST-based serovar plus the antigenic formula and its own QC."""
    t = H.find_tool("sistr")
    if not t:
        return {"status": "SISTR not installed"}
    od = sdir / "serovar"
    od.mkdir(parents=True, exist_ok=True)
    jf = od / "sistr.json"
    plain = _plain(asm, od / "assembly_plain.fasta")
    if H.run(t, ["-i", plain, S, "-f", "json", "-o", od / "sistr", "--qc",
                 "-t", threads, "-T", od / "_tmp"], logf, timeout=3600) != 0 or not jf.exists():
        return {"status": "SISTR failed — see logs_extras.log"}
    try:
        rows = json.loads(jf.read_text())
    except Exception as e:
        return {"status": f"SISTR output unreadable: {e}"}
    r = (rows or [{}])[0]
    return {"status": "ok", "serovar": r.get("serovar") or "",
            "serovar_antigen": r.get("serovar_antigen") or "",
            "serovar_cgmlst": r.get("serovar_cgmlst") or "",
            "serogroup": r.get("serogroup") or "",
            "h1": r.get("h1") or "", "h2": r.get("h2") or "",
            "cgmlst_st": str(r.get("cgmlst_ST") or ""),
            "cgmlst_matching_alleles": r.get("cgmlst_matching_alleles"),
            "qc_status": r.get("qc_status") or "", "qc_messages": r.get("qc_messages") or "",
            "file": str(jf)}


def seqsero2_call(S: str, asm: Path, sdir: Path, threads: int, logf: Path) -> dict:
    """SeqSero2 on the assembly (-m k -t 4): the k-mer workflow, independent of SISTR."""
    t = H.find_tool("SeqSero2_package.py") or H.find_tool("SeqSero2_package")
    if not t:
        return {"status": "SeqSero2 not installed"}
    od = sdir / "serovar" / "seqsero2"
    od.parent.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(od, ignore_errors=True)
    plain = _plain(asm, sdir / "serovar" / "assembly_plain.fasta")
    if H.run(t, ["-m", "k", "-t", "4", "-i", plain, "-d", od, "-n", S, "-p", threads],
             logf, timeout=3600) != 0:
        return {"status": "SeqSero2 failed — see logs_extras.log"}
    tsv = od / "SeqSero_result.tsv"
    rows = _read_tsv(tsv) if tsv.exists() else []
    if not rows:
        return {"status": "SeqSero2 wrote no result"}
    r = rows[0]

    def g(*keys):
        for k in keys:
            for kk in r:
                if kk.strip().lower() == k.lower():
                    return (r[kk] or "").strip()
        return ""
    return {"status": "ok", "serovar": g("Predicted serotype"),
            "antigenic_profile": g("Predicted antigenic profile"),
            "contamination": g("Potential inter-serotype contamination"),
            "note": g("Note"), "file": str(tsv)}


def serovar(S: str, asm: Path, sdir: Path, threads: int, logf: Path,
            species: str = "") -> dict:
    """The serovar of a Salmonella isolate from two tools. SISTR is the primary (cgMLST, it also
    gives the antigenic formula); SeqSero2 is the check. Neither is chosen over the other when
    they differ — the report says so and marks the row."""
    if not is_salmonella(species):
        return {"status": "not Salmonella — serovar not applicable", "species": species}
    si = sistr_call(S, asm, sdir, threads, logf)
    ss = seqsero2_call(S, asm, sdir, threads, logf)
    a, b = _norm_serovar(si.get("serovar", "")), _norm_serovar(ss.get("serovar", ""))
    both = si.get("status") == "ok" and ss.get("status") == "ok"
    agree = bool(both and a and b and a == b)
    neither = bool(both and not a and not b)       # both ran, neither assigned a serovar
    out = {"status": "ok" if (si.get("status") == "ok" or ss.get("status") == "ok") else
           si.get("status") or ss.get("status"),
           "species": species, "sistr": si, "seqsero2": ss,
           "serovar": si.get("serovar") or ss.get("serovar") or "",
           "both_run": both, "agree": agree, "no_call": neither}
    if neither:
        out["note"] = "neither tool assigned a serovar to this genome"
    elif both and not agree:
        out["disagreement"] = (f"SISTR says {si.get('serovar') or '-'}, SeqSero2 says "
                               f"{ss.get('serovar') or '-'} — neither is reported as the serovar "
                               "without confirmation")
        H.warn(f"[{S}] serovar: SISTR {si.get('serovar') or '-'} vs SeqSero2 "
               f"{ss.get('serovar') or '-'} — the two tools disagree")
    elif not both:
        out["note"] = "; ".join(x.get("status", "") for x in (si, ss) if x.get("status") != "ok")
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  QRDR point mutations and the mcr catalogue (v2.81)
# ══════════════════════════════════════════════════════════════════════════════
def qrdr_rows(r: dict) -> list[dict]:
    """The quinolone-resistance point mutations AMRFinderPlus already found: its POINTX / POINTN
    rows in gyrA, gyrB, parC and parE. Nothing is screened twice — these are the rows of the AMR
    result, split into gene and substitution (gyrA_S83L → gyrA, S83L)."""
    out = []
    for x in r.get("amrfinder") or []:
        meth = (x.get("method") or "").upper()
        sub = (x.get("subtype") or "").upper()
        if "POINT" not in meth and "POINT" not in sub:
            continue
        sym = (x.get("gene") or "").strip()
        gene, _, mut = sym.partition("_")
        if gene not in QRDR_GENES:
            continue
        out.append({"gene": gene, "mutation": mut, "symbol": sym,
                    "class": x.get("class", ""), "subclass": x.get("subclass", ""),
                    "method": x.get("method", ""), "identity": x.get("identity", ""),
                    "coverage": x.get("coverage", ""), "contig": x.get("contig", ""),
                    "name": x.get("name", "")})
    return sorted(out, key=lambda z: (QRDR_GENES.index(z["gene"]), z["mutation"]))


def mcr_catalogue(db: str = "") -> dict:
    """Which of mcr-1 … mcr-13 the AMRFinderPlus database on this computer can find. Read from
    its own ReferenceGeneCatalog.txt, so the answer is this machine's, not a claim of ours."""
    cands = []
    if db:
        d = Path(db)
        cands += [d / "ReferenceGeneCatalog.txt", *sorted(d.glob("*/ReferenceGeneCatalog.txt"))]
    t = H.find_tool("amrfinder")
    if t:
        share = Path(t.bindir).parent / "share"
        found = sorted(share.glob("amrfinderplus/data/*/ReferenceGeneCatalog.txt"))
        # amrfinder reads the 'latest' link; otherwise the newest version, never the oldest
        cands += [c for c in found if c.parent.name == "latest"] + \
                 sorted((c for c in found if c.parent.name != "latest"),
                        key=lambda c: c.parent.name, reverse=True)
    cat = next((c for c in cands if c.is_file()), None)
    if not cat:
        return {"status": "the AMRFinderPlus gene catalogue was not found on this computer",
                "screened": [], "missing": list(MCR_GENES)}
    try:
        txt = cat.read_text(errors="replace")
    except Exception as e:
        return {"status": f"gene catalogue unreadable: {e}", "screened": [],
                "missing": list(MCR_GENES)}
    have = {f"mcr-{m.group(1)}" for m in re.finditer(r"\bmcr-(\d+)(?:\.\d+)?\b", txt, re.I)}
    screened = [g for g in MCR_GENES if g in have]
    return {"status": "ok", "catalogue": str(cat), "screened": screened,
            "missing": [g for g in MCR_GENES if g not in have]}


# ══════════════════════════════════════════════════════════════════════════════
#  7-gene MLST tree
# ══════════════════════════════════════════════════════════════════════════════
def mlst_datadir() -> Path | None:
    t = H.find_tool("mlst")
    if not t:
        return None
    d = t.bindir.parent / "db" / "pubmlst"
    if d.is_dir():
        return d
    try:
        p = subprocess.run([str(t.path), "--help"], capture_output=True, text=True,
                           timeout=60, env=t.env())
        m = re.search(r"--datadir.*?default '([^']+)'", (p.stdout or "") + (p.stderr or ""))
        if m and Path(m.group(1)).is_dir():
            return Path(m.group(1))
    except Exception:
        pass
    return None


def read_profiles(scheme_dir: Path) -> tuple[list[str], list[dict]]:
    f = scheme_dir / f"{scheme_dir.name}.txt"
    if not f.exists():
        return [], []
    with open(f, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        return [], []
    head = rows[0]
    genes = [h for h in head[1:] if h and h.lower() not in ("clonal_complex", "cc", "lineage",
                                                             "species", "mlst_clade")]
    gi = [head.index(g) for g in genes]
    cci = next((i for i, h in enumerate(head) if h.lower() in ("clonal_complex", "cc")), None)
    out = []
    for r in rows[1:]:
        if not r or not r[0].strip().isdigit():
            continue
        al = []
        for i in gi:
            v = r[i].strip() if i < len(r) else ""
            al.append(int(v) if v.isdigit() else None)
        out.append({"st": int(r[0]), "alleles": al,
                    "cc": (r[cci].strip() if cci is not None and cci < len(r) else "")})
    return genes, out


def read_alleles(tfa: Path, want: set[int]) -> dict[int, str]:
    out = {}
    if not tfa.exists():
        return out
    for name, seq in H.read_fasta(tfa):
        m = re.search(r"[_-](\d+)$", name.split()[0])
        if m and int(m.group(1)) in want:
            out[int(m.group(1))] = seq.upper()
    return out


def parse_mlst_alleles(txt: str) -> dict[str, str]:
    """'adk(10) fumC(~11) gyrB(4?) icd(-)' → {gene: token}."""
    return {m.group(1): m.group(2) for m in re.finditer(r"(\S+?)\(([^)]*)\)", txt or "")}


def allele_number(tok: str) -> int | None:
    m = re.match(r"^[~]?(\d+)\??", (tok or "").strip())
    return int(m.group(1)) if m else None


def extract_locus(asm: Path, query: str, work: Path, logf: Path, tag: str) -> str:
    """The isolate's own copy of a locus: blastn of the closest known allele against
    the assembly, the hit stretched to the allele's full length."""
    bn = H.find_tool("blastn")
    if not bn or not query:
        return ""
    work.mkdir(parents=True, exist_ok=True)
    q = work / f"{tag}.fa"
    H.write_fasta(q, [(tag, query)])
    outp = work / f"{tag}.tsv"
    if H.run(bn, ["-query", q, "-subject", asm, "-outfmt",
                  "6 sseqid sstart send qstart qend qlen bitscore", "-max_hsps", "1",
                  "-evalue", "1e-20"], logf, stdout_to=outp, quiet_ok=True) != 0:
        return ""
    best = None
    for line in outp.read_text().splitlines():
        v = line.split("\t")
        if len(v) >= 7 and (best is None or float(v[6]) > float(best[6])):
            best = v
    if not best:
        return ""
    sid, ss, se, qs, qe, ql = best[0], int(best[1]), int(best[2]), int(best[3]), \
        int(best[4]), int(best[5])
    seq = next((s for n, s in H.read_fasta(asm) if n.split()[0] == sid), "")
    if not seq:
        return ""
    if ss <= se:
        a, b = ss - (qs - 1), se + (ql - qe)
        return seq[max(0, a - 1): b].upper()
    a, b = se - (ql - qe), ss + (qs - 1)
    return revcomp(seq[max(0, a - 1): b]).upper()


def closest_sts(iso: list[int | None], profiles: list[dict], n: int) -> list[dict]:
    """Closest STs by shared alleles, spread over levels (identical, single-locus
    variants, double …) so the tree shows the neighbourhood, not a star of SLVs."""
    by = defaultdict(list)
    for p in profiles:
        sh = sum(1 for a, b in zip(iso, p["alleles"]) if a is not None and a == b)
        if sh:
            by[sh].append(dict(p, shared=sh))
    cap = max(4, n // 3)
    out = []
    for lvl in sorted(by, reverse=True):
        take = sorted(by[lvl], key=lambda p: p["st"])
        out += take[: (n - len(out)) if lvl == len(iso) else min(cap, n - len(out))]
        if len(out) >= n:
            break
    return out


def _mafft_concat(blocks: dict[str, dict[str, str]], order: list[str], names: list[str],
                  work: Path, threads: int, logf: Path, amino: bool = False,
                  min_frac: float = 0.5) -> tuple[list[tuple[str, str]], list[dict]]:
    """Align each locus with MAFFT, drop gappy columns, concatenate (missing = gaps)."""
    mafft = H.find_tool("mafft")
    cat = {nm: [] for nm in names}
    parts = []
    work.mkdir(parents=True, exist_ok=True)
    for li, locus in enumerate(order):
        recs = [(nm, blocks[locus][nm]) for nm in names if blocks[locus].get(nm)]
        if len(recs) < 3:
            continue
        ids = {f"t{i}": nm for i, (nm, _) in enumerate(recs)}
        fa = work / f"l{li}.fa"
        H.write_fasta(fa, [(f"t{i}", s) for i, (_, s) in enumerate(recs)])
        aln = work / f"l{li}.aln"
        if mafft:
            args = ["--auto", "--thread", max(1, int(threads)), "--quiet"]
            if amino:
                args += ["--amino"]
            if H.run(mafft, args + [fa], logf, stdout_to=aln, quiet_ok=True) != 0:
                continue
            al = {ids[n]: s.upper() for n, s in H.read_fasta(aln)}
        else:                                            # equal-length loci only
            if len({len(s) for _, s in recs}) != 1:
                continue
            al = dict(recs)
        if not al:
            continue
        L = len(next(iter(al.values())))
        keep = [j for j in range(L) if sum(1 for s in al.values() if s[j] not in "-X?")
                >= min_frac * len(al)]
        if not keep:
            continue
        for nm in names:
            s = al.get(nm)
            cat[nm].append("".join(s[j] for j in keep) if s else "-" * len(keep))
        parts.append({"locus": locus, "length": len(keep), "taxa": len(al)})
    return [(nm, "".join(cat[nm])) for nm in names], parts


def _iqtree_run(aln: Path, pre: Path, model: list, threads: int, logf: Path,
                timeout: int = 4 * 3600) -> tuple[str, str]:
    iq = _iqtree()
    if not iq:
        return "", ""
    import os
    nt = max(1, min(8, int(threads), os.cpu_count() or 1))
    if H.run(iq, ["-s", aln] + model + ["-B", "1000", "-T", nt,
                                        "--prefix", pre, "-redo", "-quiet", "--seed", "12345"],
             logf, timeout=timeout, quiet_ok=True) != 0:
        return "", ""
    tf = Path(str(pre) + ".treefile")
    if not tf.exists():
        return "", ""
    best = ""
    iqf = Path(str(pre) + ".iqtree")
    if iqf.exists():
        m = re.search(r"Best-fit model according to BIC:\s*(\S+)", iqf.read_text())
        if not m:
            m = re.search(r"Model of substitution:\s*(\S+)", iqf.read_text())
        best = m.group(1) if m else ""
    return tf.read_text().strip(), best


def _root_and_name(nwk: str, ids: dict[str, str]) -> str:
    import wgs_taxonomy as WT
    t = WT.midpoint_root(WT.parse_newick(nwk))
    for lf in WT.leaves(t):
        lf.name = ids.get(lf.name, lf.name)
    return WT.to_newick(t)


def mlst_tree(samples: list[dict], out_dir: Path, threads: int, logf: Path,
              n_sts: int = 30, refs: list[tuple[str, str]] | None = None) -> dict[str, dict]:
    """samples: [{"sample", "asm", "mlst"}]. One tree per scheme with every isolate
    of the run typed by it. refs: the customer's own genomes (label, FASTA on this computer),
    typed by extracting the scheme's loci from them (v2.81). Returns {sample: result dict}."""
    res: dict[str, dict] = {}
    ddir = mlst_datadir()
    if not ddir:
        H.warn("mlst (or its PubMLST data folder) not found — MLST tree skipped")
        return res
    if not (H.find_tool("mafft") and _iqtree()):
        H.warn("MAFFT / IQ-TREE not installed (setup_wgs.sh: ngamp-phylo) — MLST tree skipped")
        return res
    by_scheme = defaultdict(list)
    for s in samples:
        sc = (s.get("mlst") or {}).get("scheme", "")
        if sc and sc != "-":
            by_scheme[sc].append(s)
        else:
            res[s["sample"]] = {"status": "no MLST scheme matched this genome"}
    for scheme, group in by_scheme.items():
        sdir = ddir / scheme
        genes, profiles = read_profiles(sdir)
        if not genes:
            for s in group:
                res[s["sample"]] = {"status": f"scheme {scheme}: profile table not found"}
            continue
        H.log(f"  MLST tree — scheme {scheme}: {len(group)} isolate(s), "
              f"{len(profiles)} STs in the profile table")
        tw = out_dir / "_work" / scheme
        blocks = {g: {} for g in genes}
        names, ids, isolates = [], {}, []
        picked: dict[int, dict] = {}
        for s in group:
            toks = parse_mlst_alleles(s["mlst"].get("alleles", ""))
            nums = [allele_number(toks.get(g, "")) for g in genes]
            exact = [bool(re.fullmatch(r"\d+", toks.get(g, "").strip())) for g in genes]
            st = str(s["mlst"].get("st") or "-")
            lab = f"{s['sample']} (ST{st})" if st not in ("-", "") else f"{s['sample']} (new ST)"
            tid = f"i{len(isolates)}"
            names.append(tid)
            ids[tid] = lab
            isolates.append(lab)
            for gi, g in enumerate(genes):
                ref_n = nums[gi] if nums[gi] is not None else 1
                al = read_alleles(sdir / f"{g}.tfa", {ref_n})
                seq = al.get(ref_n, "")
                if not exact[gi]:                    # novel / partial / missing allele
                    seq = extract_locus(Path(s["asm"]), seq, tw / "loci", logf,
                                        f"{s['sample']}_{g}") or ""
                blocks[g][tid] = seq
            for p in closest_sts([n if e else None for n, e in zip(nums, exact)], profiles,
                                 n_sts if len(group) == 1 else max(10, n_sts // len(group))):
                picked.setdefault(p["st"], p)
        ref_labels = []
        for ri, (lab, rpath) in enumerate(refs or []):
            rp = Path(rpath)
            if not rp.is_file():
                H.warn(f"reference genome {rpath} could not be read — left out of the MLST tree")
                continue
            rp = _plain(rp, tw / "refs" / rp.name.replace(".gz", ""))   # blastn cannot read .gz
            tid = f"u{ri}"
            got = {}
            for g in genes:
                seed = read_alleles(sdir / f"{g}.tfa", {1}).get(1, "")
                got[g] = (extract_locus(rp, seed, tw / "loci", logf,
                                        f"ref{ri}_{g}") or "") if seed else ""
            if not any(got.values()):
                H.warn(f"none of the {scheme} loci were found in the reference genome {lab} "
                       "— left out of the MLST tree (a genome of another species?)")
                continue
            names.append(tid)
            ids[tid] = f"{lab} (reference)"
            ref_labels.append(ids[tid])
            for g in genes:
                blocks[g][tid] = got[g]
        picked_l = sorted(picked.values(), key=lambda p: (-p["shared"], p["st"]))[:max(n_sts, 40)]
        want = defaultdict(set)
        for p in picked_l:
            for g, a in zip(genes, p["alleles"]):
                if a is not None:
                    want[g].add(a)
        seqs = {g: read_alleles(sdir / f"{g}.tfa", want[g]) for g in genes}
        st_rows = []
        for p in picked_l:
            tid = f"st{p['st']}"
            names.append(tid)
            ids[tid] = f"ST{p['st']}" + (f" ({p['cc']})" if p.get("cc") else "")
            for g, a in zip(genes, p["alleles"]):
                blocks[g][tid] = seqs[g].get(a, "") if a is not None else ""
            st_rows.append({"st": p["st"], "clonal_complex": p.get("cc", ""),
                            "shared_alleles": p["shared"], "profile": " ".join(
                                f"{g}({a if a is not None else '-'})"
                                for g, a in zip(genes, p["alleles"]))})
        if len(names) < 4:
            for s in group:
                res[s["sample"]] = {"status": "fewer than 4 sequences — no tree"}
            continue
        cat, parts = _mafft_concat(blocks, genes, names, tw / "aln", threads, logf, min_frac=0.0)
        odir = out_dir / scheme
        odir.mkdir(parents=True, exist_ok=True)
        aln = odir / f"mlst_{scheme}_concatenated.fasta"
        H.write_fasta(aln, cat)
        nwk, model = _iqtree_run(aln, tw / "iq", ["-m", "MFP"], threads, logf, timeout=3600)
        if not nwk:
            for s in group:
                res[s["sample"]] = {"status": "IQ-TREE failed — see the log"}
            continue
        nwk = _root_and_name(nwk, ids)
        (odir / f"mlst_{scheme}_tree.nwk").write_text(nwk + "\n")
        H.write_fasta(aln, [(ids[n], s) for n, s in cat])
        with open(odir / f"mlst_{scheme}_sts_in_tree.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["st", "clonal_complex", "shared_alleles", "profile"])
            w.writeheader()
            w.writerows(st_rows)
        shutil.rmtree(tw, ignore_errors=True)
        meth = (f"{len(genes)} housekeeping loci of the PubMLST {scheme} scheme "
                f"({sum(p['length'] for p in parts)} bp concatenated), MAFFT per locus, "
                f"IQ-TREE ML ({model or 'ModelFinder'}; 1000 ultrafast bootstraps), "
                "midpoint-rooted")
        for s in group:
            res[s["sample"]] = {"status": "ok", "scheme": scheme, "genes": genes,
                                "newick": nwk, "method": meth, "isolates": isolates,
                                "references": ref_labels,
                                "n_sts": len(picked_l),
                                "closest": st_rows[:8],
                                "files": {"tree": str(odir / f"mlst_{scheme}_tree.nwk"),
                                          "alignment": str(aln)}}
    return res


# ══════════════════════════════════════════════════════════════════════════════
#  autoMLST-style core-gene tree
# ══════════════════════════════════════════════════════════════════════════════
def ensure_busco(db_root: Path) -> Path | None:
    """BUSCO bacteria_odb10 (124 single-copy markers, 6 MB), downloaded once."""
    d = db_root / "busco" / BUSCO_SET
    hmm = d / f"{BUSCO_SET}.hmm"
    if hmm.exists() and (d / "scores_cutoff").exists():
        return d
    name = BUSCO_FALLBACK
    try:
        with urllib.request.urlopen(f"{BUSCO_BASE}/file_versions.tsv", timeout=60) as r:
            for line in r.read().decode().splitlines():
                v = line.split("\t")
                if v and v[0] == BUSCO_SET and len(v) > 1:
                    name = f"{BUSCO_SET}.{v[1]}.tar.gz"
    except Exception:
        pass
    try:
        (db_root / "busco").mkdir(parents=True, exist_ok=True)
        tgz = db_root / "busco" / name
        H.log(f"  downloading BUSCO {BUSCO_SET} marker HMMs ({name})")
        req = urllib.request.Request(f"{BUSCO_BASE}/lineages/{name}",
                                     headers={"User-Agent": "NextGen-Amplicon"})
        with urllib.request.urlopen(req, timeout=600) as r, open(tgz, "wb") as fh:
            shutil.copyfileobj(r, fh)
        with tarfile.open(tgz) as tf:
            for m in tf.getmembers():
                if m.name.startswith(BUSCO_SET + "/") and (m.isfile() or m.isdir()) and \
                        ".." not in m.name and not m.name.startswith("/"):
                    tf.extract(m, db_root / "busco")
        tgz.unlink()
    except Exception as e:
        H.warn(f"BUSCO {BUSCO_SET} markers could not be downloaded ({e}) — core-gene tree skipped")
        return None
    return build_busco_hmm(d)


def build_busco_hmm(d: Path) -> Path | None:
    hmm = d / f"{BUSCO_SET}.hmm"
    files = sorted((d / "hmms").glob("*.hmm"))
    if not files:
        return None
    with open(hmm, "w") as out:
        for f in files:
            out.write(f.read_text())
    return d


def busco_info(d: Path) -> tuple[dict[str, float], dict[str, str]]:
    cut, desc = {}, {}
    for line in (d / "scores_cutoff").read_text().splitlines():
        v = line.split()
        if len(v) >= 2:
            cut[v[0]] = float(v[1])
    lf = d / "links_to_ODB10.txt"
    if lf.exists():
        for line in lf.read_text().splitlines():
            v = line.split("\t")
            if len(v) >= 2:
                desc[v[0]] = v[1]
    return cut, desc


def proteins(genome: Path, cache_faa: Path, tmp: Path, logf: Path) -> Path | None:
    if cache_faa.exists() and cache_faa.stat().st_size > 1000:
        return cache_faa
    pr = H.find_tool("prodigal")
    if not pr:
        return None
    cache_faa.parent.mkdir(parents=True, exist_ok=True)
    fa = _plain(genome, tmp / (genome.name.replace(".gz", "")))
    total = sum(len(s) for _, s in H.read_fasta(fa))
    part = cache_faa.with_suffix(".part")
    args = ["-i", fa, "-a", part, "-o", tmp / "prodigal.gff", "-f", "gff", "-q"]
    if total < 200_000:                          # too short to train: anonymous mode
        args += ["-p", "meta"]
    rc = H.run(pr, args, logf, timeout=3600, quiet_ok=True)
    if fa != genome:
        fa.unlink(missing_ok=True)
    if rc != 0 or not part.exists():
        return None
    part.replace(cache_faa)
    return cache_faa


def marker_hits(faa: Path, busco: Path, cut: dict[str, float], threads: int, logf: Path,
                cache_tbl: Path) -> dict[str, str]:
    """{marker: protein id} for markers found once above the BUSCO score cut-off;
    markers found more than once (paralogues) are left out for this genome."""
    hs = H.find_tool("hmmsearch")
    if not hs:
        return {}
    if not (cache_tbl.exists() and cache_tbl.stat().st_mtime >= faa.stat().st_mtime):
        cache_tbl.parent.mkdir(parents=True, exist_ok=True)
        part = cache_tbl.with_suffix(".part")
        if H.run(hs, ["--cpu", max(1, min(8, int(threads))), "--noali", "-E", "1e-10",
                      "--tblout", part, busco / f"{BUSCO_SET}.hmm", faa], logf,
                 stdout_to=cache_tbl.with_suffix(".out"), quiet_ok=True) != 0:
            return {}
        part.replace(cache_tbl)
        cache_tbl.with_suffix(".out").unlink(missing_ok=True)
    hits = defaultdict(list)
    for line in cache_tbl.read_text().splitlines():
        if line.startswith("#"):
            continue
        v = line.split()
        if len(v) < 6:
            continue
        prot, marker, score = v[0], v[2], float(v[5])
        if score >= cut.get(marker, 0) * 0.9:
            hits[marker].append((score, prot))
    out = {}
    for m, h in hits.items():
        h.sort(reverse=True)
        # a second copy scoring within 90 % of the best = a real paralogue
        if len(h) > 1 and h[1][0] >= 0.9 * h[0][0]:
            continue
        out[m] = h[0][1]
    return out


def core_tree(groups: list[dict], out_dir: Path, cache: Path, db_root: Path, threads: int,
              logf: Path, min_presence: float = 0.8) -> dict[str, dict]:
    """groups: [{"name", "isolates": [(sample, asm)], "refs": [(label, accession)]}].
    Returns {sample: result dict}."""
    res: dict[str, dict] = {}
    need = [t for t in ("prodigal", "hmmsearch", "mafft") if not H.find_tool(t)]
    if need or not _iqtree():
        H.warn(f"{', '.join(need + ([] if _iqtree() else ['iqtree']))} not installed "
               "(setup_wgs.sh: ngamp-phylo) — core-gene tree skipped")
        return res
    busco = ensure_busco(db_root)
    if not busco:
        return res
    cut, desc = busco_info(busco)
    for gr in groups:
        gname = re.sub(r"[^\w.-]+", "_", gr["name"]) or "group"
        tw = out_dir / "_work" / gname
        tw.mkdir(parents=True, exist_ok=True)
        genomes = []                                   # (tid, label, faa, kind)
        for S, asm in gr["isolates"]:
            faa = proteins(Path(asm), tw / f"{S}.faa", tw, logf)
            if faa:
                genomes.append((f"g{len(genomes)}", f"{S} (this isolate)", faa, "isolate", S))
        for lab, acc in gr["refs"]:
            gp = local_genome(acc) or H.fetch_genome(acc, cache)
            if not gp:
                H.warn(f"reference genome {acc} could not be read — left out of the tree")
                continue
            stamp = ""
            if local_genome(acc):          # a file the customer may replace: key on its state
                try:
                    st_ = Path(gp).stat()
                    stamp = f"_{st_.st_size}_{int(st_.st_mtime)}"
                except OSError:
                    pass
            faa = proteins(Path(gp), cache / "proteins" / f"{_safe(str(acc))}{stamp}.faa", tw, logf)
            if faa:
                genomes.append((f"g{len(genomes)}", lab, faa, "reference", acc))
        iso_ids = [g for g in genomes if g[3] == "isolate"]
        if not iso_ids or len(genomes) < 4:
            for S, _ in gr["isolates"]:
                res[S] = {"status": "fewer than 4 genomes with predicted proteins — no tree"}
            continue
        H.log(f"  Core-gene tree — {gr['name']}: {len(genomes)} genomes, "
              f"{len(cut)} BUSCO markers")
        found = {}
        for tid, lab, faa, kind, key in genomes:
            ctbl = (tw / f"{_safe(str(key))}.tbl") if kind == "isolate" else \
                (cache / "proteins" / f"{_safe(str(key))}.{BUSCO_SET}.tbl")
            found[tid] = marker_hits(faa, busco, cut, threads, logf, ctbl)
        n = len(genomes)
        cnt = Counter(m for f in found.values() for m in f)
        markers = sorted(m for m, c in cnt.items() if c >= min_presence * n
                         and all(m in found[g[0]] for g in iso_ids))
        if len(markers) < 20:
            for S, _ in gr["isolates"]:
                res[S] = {"status": f"only {len(markers)} shared single-copy markers — no tree"}
            continue
        seqs = {}
        for tid, lab, faa, kind, key in genomes:
            want = {found[tid][m]: m for m in markers if m in found[tid]}
            for name, s in H.read_fasta(faa):
                pid = name.split()[0]
                if pid in want:
                    seqs.setdefault(want[pid], {})[tid] = s.rstrip("*").upper()
        names = [g[0] for g in genomes]
        cat, parts = _mafft_concat({m: seqs.get(m, {}) for m in markers}, markers, names,
                                   tw / "aln", threads, logf, amino=True, min_frac=0.5)
        if len(parts) < 20:
            for S, _ in gr["isolates"]:
                res[S] = {"status": "too few markers aligned — no tree"}
            continue
        ids = {g[0]: g[1] for g in genomes}
        odir = out_dir / gname
        odir.mkdir(parents=True, exist_ok=True)
        aln = tw / "core_concatenated.faa"
        H.write_fasta(aln, cat)
        nwk, model = _iqtree_run(aln, tw / "iq", ["-m", "LG+F+G4"], threads, logf)
        if not nwk:
            for S, _ in gr["isolates"]:
                res[S] = {"status": "IQ-TREE failed — see the log"}
            continue
        nwk = _root_and_name(nwk, ids)
        (odir / f"core_genes_{gname}_tree.nwk").write_text(nwk + "\n")
        H.write_fasta(odir / f"core_genes_{gname}_concatenated.faa",
                      [(ids[n_], s) for n_, s in cat])
        with open(odir / f"core_genes_{gname}_markers.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["busco_id", "protein", "aligned_columns", "genomes"])
            for p in parts:
                w.writerow([p["locus"], desc.get(p["locus"], ""), p["length"], p["taxa"]])
        with open(odir / f"core_genes_{gname}_genomes.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["genome", "kind", "accession_or_sample", "markers_found"])
            for tid, lab, faa, kind, key in genomes:
                w.writerow([lab, kind, key, sum(1 for m in markers if m in found[tid])])
        if not getattr(H, "keep_intermediate", False):
            shutil.rmtree(tw, ignore_errors=True)
        L = sum(p["length"] for p in parts)
        meth = (f"{len(parts)} single-copy housekeeping proteins (BUSCO {BUSCO_SET}; "
                f"{L:,} aligned amino acids) from {n} genomes — prodigal, hmmsearch "
                f"above the BUSCO score cut-offs, MAFFT per protein, columns with ≥ 50 % "
                f"residues kept, IQ-TREE ML ({model or 'LG+F+G4'}; 1000 ultrafast "
                "bootstraps), midpoint-rooted")
        isolates = [g[1] for g in iso_ids]
        for S, _ in gr["isolates"]:
            res[S] = {"status": "ok", "group": gr["name"], "newick": nwk, "method": meth,
                      "isolates": isolates, "n_genomes": n, "n_markers": len(parts),
                      "aligned_aa": L, "markers": [desc.get(p["locus"], p["locus"])
                                                  for p in parts],
                      "files": {"tree": str(odir / f"core_genes_{gname}_tree.nwk")}}
    return res


# ══════════════════════════════════════════════════════════════════════════════
#  CGView circular map
# ══════════════════════════════════════════════════════════════════════════════
COG_COLORS = {"J": "rgb(128,0,0)", "K": "rgb(0,0,128)", "L": "rgb(128,0,128)",
              "D": "rgb(185,148,101)", "O": "rgb(0,170,170)", "M": "rgb(0,128,128)",
              "N": "rgb(0,0,255)", "P": "rgb(234,165,42)", "T": "rgb(190,152,253)",
              "C": "rgb(128,128,0)", "G": "rgb(0,200,0)", "E": "rgb(0,128,0)",
              "F": "rgb(255,0,255)", "H": "rgb(241,199,200)", "I": "rgb(255,0,0)",
              "Q": "rgb(205,205,0)", "R": "rgb(128,128,128)", "S": "rgb(192,192,192)",
              "V": "rgb(230,100,60)", "U": "rgb(100,60,30)", "W": "rgb(60,140,200)",
              "X": "rgb(255,140,0)", "A": "rgb(255,105,180)", "B": "rgb(160,82,45)",
              "Y": "rgb(70,130,180)", "Z": "rgb(47,79,79)"}
COG_NAMES = {"J": "translation", "K": "transcription", "L": "replication, repair",
             "D": "cell cycle", "O": "chaperones, PTM", "M": "cell wall / membrane",
             "N": "motility", "P": "inorganic ion transport", "T": "signal transduction",
             "C": "energy production", "G": "carbohydrates", "E": "amino acids",
             "F": "nucleotides", "H": "coenzymes", "I": "lipids", "Q": "secondary metabolites",
             "R": "general function", "S": "function unknown", "V": "defence",
             "U": "secretion", "W": "extracellular structures", "X": "mobilome",
             "A": "RNA processing", "B": "chromatin", "Y": "nuclear structure", "Z": "cytoskeleton"}
CDS_FWD, CDS_REV = "rgb(40,90,170)", "rgb(90,150,210)"
HYPO = "rgb(190,190,190)"          # hypothetical protein on the 'annotated genes' map
GENE_LABELS = 90                   # named genes labelled on that map
TRNA, RRNA = "rgb(153,0,0)", "rgb(153,0,153)"
CARD_COL, AMR_COL, VF_COL = "rgb(210,30,30)", "rgb(140,0,60)", "rgb(230,140,0)"
CONTIG_COLS = ("rgb(110,110,110)", "rgb(185,185,185)")
GC_POS, GC_NEG = "rgb(0,0,0)", "rgb(0,0,0)"
SK_POS, SK_NEG = "rgb(0,153,0)", "rgb(153,0,153)"


def _x(s) -> str:
    # CGView reads ISO-8859-1: keep the text ASCII
    s = (str(s).replace("—", "-").replace("–", "-").replace("−", "-").replace("·", "|")
         .replace("≥", ">=").replace("’", "'"))
    s = s.encode("ascii", "replace").decode()
    return (str(s).replace("&", "&amp;").replace('"', "&quot;").replace("<", "&lt;")
            .replace(">", "&gt;"))


def read_gff_features(gff: Path) -> list[dict]:
    out = []
    if not gff or not gff.exists():
        return out
    for line in gff.read_text(errors="replace").splitlines():
        if line.startswith("##FASTA"):
            break
        if line.startswith("#"):
            continue
        v = line.split("\t")
        if len(v) < 9 or v[2] not in ("CDS", "tRNA", "rRNA", "tmRNA"):
            continue
        attrs = dict(kv.split("=", 1) for kv in v[8].split(";") if "=" in kv)
        cog = ""
        for x in attrs.get("Dbxref", "").split(","):
            if re.fullmatch(r"COG:[A-Z]+", x):            # COG:J (functional category)
                cog = x[4]
        out.append({"contig": v[0], "start": int(v[3]), "end": int(v[4]), "strand": v[6],
                    "type": v[2], "gene": urllib.parse.unquote(attrs.get("gene", "")), "cog": cog,
                    "product": urllib.parse.unquote(attrs.get("product", "")),
                    "id": attrs.get("locus_tag") or attrs.get("ID", "")})
    return out


def _find_cog(d) -> str:
    """The COG functional category (a letter) anywhere in a Bakta feature: Bakta keeps it in the
    JSON (psc / pscc → cog_category), not in the GFF, which carries only the COG id."""
    if isinstance(d, dict):
        for k, v in d.items():
            if "cog" in k.lower() and "categor" in k.lower():
                if isinstance(v, list):
                    v = "".join(str(x) for x in v)
                v = str(v or "").strip()
                if v and v[0].isalpha() and v[0].isupper():
                    return v[0]
        for v in d.values():
            if isinstance(v, (dict, list)):
                c = _find_cog(v)
                if c:
                    return c
    elif isinstance(d, list):
        for v in d:
            c = _find_cog(v)
            if c:
                return c
    return ""


def add_bakta_cogs(feats: list[dict], bakta_json: Path) -> int:
    """Fill feats[i]["cog"] from Bakta's JSON (matched by contig, start, stop). Returns how many."""
    if not feats or not bakta_json or not Path(bakta_json).exists():
        return 0
    try:
        data = json.loads(Path(bakta_json).read_text())
    except Exception:
        return 0
    by = {}
    for f in data.get("features", []) if isinstance(data, dict) else []:
        if not isinstance(f, dict):
            continue
        c = _find_cog(f)
        if c:
            by[(str(f.get("contig") or f.get("sequence") or ""), int(f.get("start") or 0),
                int(f.get("stop") or f.get("end") or 0))] = c
    n = 0
    for f in feats:
        c = by.get((f["contig"], f["start"], f["end"]))
        if c and not f["cog"]:
            f["cog"] = c
            n += 1
    return n


# ══════════════════════════════════════════════════════════════════════════════
#  COG functional categories (COGclassifier)
# ══════════════════════════════════════════════════════════════════════════════
def _bakta_faa(r: dict, sdir: Path) -> Path | None:
    p = (r.get("bakta") or {}).get("files", {}).get("faa")
    if p and Path(p).exists():
        return Path(p)
    if (sdir / "bakta").is_dir():
        return next(iter(sorted(f for f in (sdir / "bakta").glob("*.faa")
                                if "hypothetical" not in f.name)), None)
    return None


def prodigal_feats(faa: Path) -> list[dict]:
    """CDS features from prodigal's protein headers (>contig_7 # start # end # strand # ID=…)."""
    out = []
    for name, _ in H.read_fasta(faa):
        v = [x.strip() for x in name.split("#")]
        if len(v) >= 4:
            pid = v[0].split()[0]
            out.append({"contig": pid.rsplit("_", 1)[0], "start": int(v[1]), "end": int(v[2]),
                        "strand": "+" if v[3] == "1" else "-", "type": "CDS", "gene": "",
                        "cog": "", "id": pid})
    return out


def read_cog_letters(sdir: Path) -> dict[str, str]:
    f = sdir / "cog" / "cog_classify.tsv"
    out = {}
    if f.exists():
        with open(f, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q, l = (row.get("QUERY_ID") or "").split()[0] if row.get("QUERY_ID") else "", \
                    (row.get("COG_LETTER") or "").strip()
                if q and l:
                    out[q] = l[0]
    return out


def _stop_key(f: dict) -> tuple:
    return (f["contig"], f["end"] if f["strand"] == "+" else f["start"], f["strand"])


def apply_cog_letters(feats: list[dict], sdir: Path) -> int:
    """COGclassifier letters onto the map's CDS: by protein id (Bakta locus tag); when the
    proteins came from prodigal, by contig + stop codon + strand (Bakta and prodigal call the
    same stop for nearly every gene, the start can differ)."""
    cl = read_cog_letters(sdir)
    if not cl:
        return 0
    pf = sdir / "cog" / "proteins_prodigal.faa"
    by_stop = {}
    if pf.exists():
        by_stop = {_stop_key(g): cl[g["id"]] for g in prodigal_feats(pf) if g["id"] in cl}
    n = 0
    for f in feats:
        if f["type"] != "CDS":
            continue
        l = cl.get(f.get("id")) or by_stop.get(_stop_key(f))
        if l:
            f["cog"], n = l, n + 1
    return n


def cog_classify(S: str, r: dict, sdir: Path, threads: int, logf: Path, db_dir: Path) -> dict:
    """Every protein of the genome against the COG profiles (COGclassifier: RPS-BLAST vs NCBI CDD,
    best hit, COG → functional category). Proteins: Bakta's .faa (ids = locus tags, matched to the
    map), else prodigal on the assembly. The COG resources (~600 MB) are downloaded once into db_dir."""
    t = H.find_tool("COGclassifier")
    if not t:
        H.warn("COGclassifier not installed (setup_wgs.sh: ngamp-typing) — COG categories skipped")
        return {"status": "COGclassifier not installed"}
    od = sdir / "cog"
    od.mkdir(parents=True, exist_ok=True)
    faa, source = _bakta_faa(r, sdir), "Bakta proteins"
    if faa is None:
        asm = sdir / f"{S}_assembly.fasta"
        pr = H.find_tool("prodigal")
        if not pr or not asm.exists():
            return {"status": "no proteins (neither Bakta nor prodigal)"}
        faa, source = od / "proteins_prodigal.faa", "prodigal"
        if not faa.exists():
            if H.run(pr, ["-i", asm, "-a", faa, "-o", od / "prodigal.gff", "-f", "gff", "-q"]
                     + (["-p", "meta"] if asm.stat().st_size < 200_000 else []), logf,
                     timeout=3600, quiet_ok=True) != 0 or not faa.exists():
                return {"status": "prodigal failed"}
    import hashlib
    key = hashlib.md5(faa.read_bytes()).hexdigest()
    stamp = od / ".input_md5"
    if not ((od / "cog_classify.tsv").exists() and stamp.exists() and stamp.read_text() == key):
        db_dir.mkdir(parents=True, exist_ok=True)
        if H.run(t, ["-i", faa, "-o", od, "-d", db_dir, "-t", max(1, int(threads)), "-q"], logf,
                 timeout=3 * 3600, quiet_ok=True) != 0 or not (od / "cog_classify.tsv").exists():
            H.warn(f"[{S}] COGclassifier failed — see logs_extras.log (first run downloads ~600 MB "
                   "of COG / CDD resources)")
            return {"status": "COGclassifier failed"}
        stamp.write_text(key)
    counts = []
    cf = od / "cog_count.tsv"
    if cf.exists():
        with open(cf, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                try:
                    n = int(row.get("COUNT") or 0)
                except ValueError:
                    n = 0
                counts.append({"letter": row.get("LETTER", ""), "count": n,
                               "group": row.get("GROUP", ""), "description": row.get("DESCRIPTION", ""),
                               "color": row.get("COLOR", "")})
    n_prot = sum(1 for _ in H.read_fasta(faa))
    n_cls = len(read_cog_letters(sdir))
    return {"status": "ok", "source": source, "n_proteins": n_prot, "n_classified": n_cls,
            "counts": counts, "files": {k: str(od / k) for k in (
                "cog_classify.tsv", "cog_count.tsv", "cog_count_barchart.png", "cog_count_piechart.png")
                if (od / k).exists()}}


def _hypothetical(f: dict) -> bool:
    p = (f.get("product") or "").lower()
    return not p or "hypothetical" in p or "uncharacteri" in p or p.startswith("duf")


def _gene_labels(feats: list[dict], off: dict, L: int, n: int = GENE_LABELS) -> set:
    """ids of the named genes to label on the 'annotated genes' map: at most n, spread evenly
    round the genome (a label on every named gene would cover the map)."""
    named = sorted((off[f["contig"]] + f["start"], f["id"]) for f in feats
                   if f["type"] == "CDS" and f.get("gene") and f["contig"] in off and not _hypothetical(f))
    if len(named) <= n:
        return {i for _, i in named}
    pick, nxt = set(), 0.0
    step = L / n
    for pos, i in named:
        if pos >= nxt:
            pick.add(i)
            nxt = pos + step
    return pick


def cgview_xml(S: str, contigs: list[tuple[str, str]], feats: list[dict],
               marks: list[tuple[str, str, int, int, str, str]], title: str,
               size: int = 3000, mode: str = "cog",
               gene_rings=("card", "amr", "vf")) -> tuple[str, dict]:
    """CGView XML. contigs: [(name, seq)] drawn end to end; feats: Bakta GFF features;
    marks: [(ring, contig, start, end, strand, label)] for CARD / AMR / VF hits.
    mode 'cog': CDS coloured by COG functional category (COGclassifier / Bakta);
    mode 'genes': the annotation — CDS of known function (dark / light blue by strand) and
    hypothetical proteins (grey), named genes labelled, rRNA / tRNA genes labelled by kind.
    gene_rings: the marked-gene ring(s) drawn — the others are left off the picture (v2.81)."""
    rings = tuple(g for g in ("card", "amr", "vf") if g in (gene_rings or ()))
    marks = [m for m in marks if m[0] in rings]
    off, pos = {}, 0
    for n, s in contigs:
        off[n] = pos
        pos += len(s)
    L = pos
    R = int(size * 0.31)
    head = (f'<?xml version="1.0" encoding="ISO-8859-1"?>\n<cgview backboneRadius="{R}" '
            f'backboneColor="rgb(102,102,102)" backboneThickness="8" featureSlotSpacing="4" '
            f'labelLineLength="120" labelPlacementQuality="better" labelLineThickness="3" '
            f'rulerPadding="30" tickThickness="4" arrowheadLength="5" '
            f'rulerFont="SansSerif, plain, 26" rulerFontColor="rgb(0,0,0)" '
            f'labelFont="SansSerif, bold, 26" isLinear="false" minimumFeatureLength="0.5" '
            f'sequenceLength="{L}" height="{size}" width="{size}" globalLabel="true" '
            f'moveInnerLabelsToOuter="true" featureThickness="34" tickLength="16" '
            f'useInnerLabels="false" shortTickColor="rgb(0,51,0)" longTickColor="rgb(0,51,0)" '
            f'zeroTickColor="rgb(0,51,0)" showBorder="false" backgroundColor="white" '
            f'tickDensity="0.5">\n')
    o = [head]

    def slot(strand, items, thick=None):
        if not items:
            return
        o.append(f'<featureSlot strand="{strand}" showShading="false"'
                 + (f' featureThickness="{thick}"' if thick else "") + ">\n")
        o.extend(items)
        o.append("</featureSlot>\n")

    def feat(color, a, b, deco, label=""):
        lab = f' label="{_x(label)}" showLabel="true"' if label else ""
        return (f'<feature color="{color}" decoration="{deco}"{lab}>'
                f'<featureRange start="{max(1, a)}" stop="{max(1, min(L, b))}"/></feature>\n')

    # outer: marked genes (CARD / AMR / VF) with labels
    for ring, col in (("card", CARD_COL), ("amr", AMR_COL), ("vf", VF_COL)):
        items = []
        for r, c, a, b, st, lab in marks:
            if r == ring and c in off:
                items.append(feat(col, off[c] + a, off[c] + b,
                                  "clockwise-arrow" if st == "+" else
                                  "counterclockwise-arrow" if st == "-" else "arc", lab))
        slot("direct", items)
    # CDS forward / reverse: coloured by COG category (mode cog) or by annotation (mode genes)
    cats = Counter()
    labelled = _gene_labels(feats, off, L) if mode == "genes" else set()
    annotated = any(f.get("product") for f in feats if f["type"] == "CDS")   # Bakta; prodigal has no products
    n_hyp = 0
    for strand, sgn, base in (("direct", "+", CDS_FWD), ("reverse", "-", CDS_REV)):
        items = []
        for f in feats:
            if f["type"] != "CDS" or f["strand"] != sgn or f["contig"] not in off:
                continue
            lab = ""
            if mode == "genes":
                hyp = annotated and _hypothetical(f)
                n_hyp += hyp
                col = HYPO if hyp else base
                lab = f["gene"] if f["id"] in labelled else ""
            else:
                col = COG_COLORS.get(f["cog"], base)
                if f["cog"] in COG_COLORS:
                    cats[f["cog"]] += 1
            items.append(feat(col, off[f["contig"]] + f["start"], off[f["contig"]] + f["end"],
                              "clockwise-arrow" if sgn == "+" else "counterclockwise-arrow", lab))
        slot(strand, items)
    # RNA genes (the 'genes' map names the rRNA genes: 16S / 23S / 5S)
    def rlab(f):
        if mode != "genes" or f["type"] != "rRNA":
            return ""
        m = re.search(r"\b(5|16|23)S\b", (f.get("product") or "") + " " + (f.get("gene") or ""))
        return f"{m.group(1)}S rRNA" if m else "rRNA"
    items = [feat(TRNA if f["type"] in ("tRNA", "tmRNA") else RRNA, off[f["contig"]] + f["start"],
                  off[f["contig"]] + f["end"], "arc", rlab(f)) for f in feats
             if f["type"] != "CDS" and f["contig"] in off]
    slot("reverse", items)
    # contigs
    if len(contigs) > 1:
        items = [feat(CONTIG_COLS[i % 2], off[n] + 1, off[n] + len(s), "arc",
                      n if len(s) >= L * 0.03 else "") for i, (n, s) in enumerate(contigs)]
        slot("reverse", items, thick=14)
    # GC content and GC skew (deviation from the genome average, CGView style)
    seq = "".join(s for _, s in contigs).upper()
    win = 10000 if L > 1_000_000 else 1000 if L > 100_000 else 200
    step = max(1, win // 4) if L < 1_000_000 else max(1, L // 2000)
    vals_gc, vals_sk = [], []
    for i in range(0, L, step):
        w = seq[max(0, i - win // 2): i + win // 2]
        g, c = w.count("G"), w.count("C")
        at = w.count("A") + w.count("T")
        vals_gc.append((i, (g + c) / (g + c + at) if g + c + at else 0))
        vals_sk.append((i, (g - c) / (g + c) if g + c else 0))
    for vals, pos_c, neg_c in ((vals_gc, GC_POS, GC_NEG), (vals_sk, SK_POS, SK_NEG)):
        if not vals:
            continue
        avg = sum(v for _, v in vals) / len(vals)
        dev = max(1e-9, max(abs(v - avg) for _, v in vals))
        rng = []
        for i, v in vals:
            h = abs(v - avg) * 0.5 / dev
            up = v >= avg
            rng.append(f'<featureRange start="{i + 1}" stop="{min(L, i + step)}" '
                       f'color="{pos_c if up else neg_c}" proportionOfThickness="{max(h, .02):.4f}" '
                       f'radiusAdjustment="{(0.5 + h / 2) if up else (0.5 - h / 2):.4f}"/>\n')
        o.append('<featureSlot strand="reverse" showShading="false" featureThickness="70">\n'
                 '<feature decoration="arc" opacity="1.0">\n' + "".join(rng) +
                 "</feature>\n</featureSlot>\n")
    # legends
    o.append(f'<legend position="lower-center" backgroundOpacity="0.8"><legendItem '
             f'textAlignment="center" font="SansSerif, bold, 56" text="{_x(title)}"/></legend>\n')
    li = []
    seen = {r for r, *_ in marks}
    for key, col, txt in (("card", CARD_COL, "CARD resistance gene"),
                          ("amr", AMR_COL, "AMRFinderPlus AMR gene"),
                          ("vf", VF_COL, "Virulence factor (VFDB)")):
        if key in seen:
            li.append((col, txt))
    if mode == "genes" and annotated:
        li += [(CDS_FWD, "CDS forward, known function"), (CDS_REV, "CDS reverse, known function")]
        if n_hyp:
            li.append((HYPO, "hypothetical protein"))
        if labelled:
            li.append((CDS_FWD, f"{len(labelled)} named genes labelled (evenly spaced)"))
    elif cats:
        li += [(COG_COLORS[k], f"COG {k}: {COG_NAMES.get(k, '')}") for k in sorted(cats)]
        li.append((CDS_FWD, "CDS, no COG category"))
    else:
        li += [(CDS_FWD, "CDS forward"), (CDS_REV, "CDS reverse")]
    li += [(TRNA, "tRNA / tmRNA"), (RRNA, "rRNA"), (GC_POS, "GC content"),
           (SK_POS, "GC skew +"), (SK_NEG, "GC skew -")]
    if len(contigs) > 1:
        li.append((CONTIG_COLS[0], "contigs (alternating)"))
    o.append('<legend position="upper-right" textAlignment="left" backgroundOpacity="0.8" '
             'font="SansSerif, plain, 30">\n' + "".join(
                 f'<legendItem text="{_x(t)}" drawSwatch="true" swatchColor="{c}"/>\n'
                 for c, t in li) + "</legend>\n")
    o.append(f'<legend position="upper-left" backgroundOpacity="0.8" font="SansSerif, plain, 32">'
             f'<legendItem text="{_x(S)}"/><legendItem text="{L:,} bp, {len(contigs)} '
             f'contig(s)"/><legendItem text="{len([f for f in feats if f["type"] == "CDS"]):,} '
             f'CDS"/></legend>\n')
    o.append("</cgview>\n")
    return "".join(o), ({"length": L, "cog_categories": dict(cats)} if mode == "cog" else
                        {"length": L, "labelled_genes": len(labelled), "hypothetical": n_hyp})


def cgview_map(S: str, asm: Path, r: dict, sdir: Path, logf: Path,
               modes=("cog", "genes"), gene_rings=("card",)) -> dict:
    """The CGView map(s): mode 'cog' → <S>_cgview.png/.svg (genes coloured by COG category),
    mode 'genes' → <S>_cgview_genes.png/.svg (the annotation: known function / hypothetical,
    named genes labelled). Returns the cog map's entry with the genes map under 'genes'.
    gene_rings: which gene source is marked on the map (v2.81; CARD by default)."""
    rings = tuple(g for g in ("card", "amr", "vf") if g in (gene_rings or ())) or ("card",)
    cg = H.find_tool("cgview")
    if not cg:
        H.warn("CGView not installed (setup_wgs.sh: ngamp-phylo cgview) — the report keeps "
               "its built-in genome map")
        return {"status": "CGView not installed"}
    contigs = [(n.split()[0], s) for n, s in H.read_fasta(asm)]
    if not contigs:
        return {"status": "empty assembly"}
    gff = None
    for k in ("gff3",):
        p = (r.get("bakta") or {}).get("files", {}).get(k)
        if p and Path(p).exists():
            gff = Path(p)
    if gff is None and (sdir / "bakta").is_dir():
        gff = next(iter(sorted((sdir / "bakta").glob("*.gff3"))), None)
    feats = read_gff_features(gff) if gff else []
    if not feats and (sdir / "cog" / "proteins_prodigal.faa").exists():
        feats = prodigal_feats(sdir / "cog" / "proteins_prodigal.faa")
    apply_cog_letters(feats, sdir)
    if feats and not any(f["cog"] for f in feats):
        bj = (r.get("bakta") or {}).get("files", {}).get("json")
        if not (bj and Path(bj).exists()) and (sdir / "bakta").is_dir():
            bj = next(iter(sorted((sdir / "bakta").glob("*.json"))), None)
        if bj:
            add_bakta_cogs(feats, Path(bj))
    marks = []
    for h in r.get("card") or []:
        marks.append(("card", h.get("contig", ""), int(float(h.get("start") or 0)),
                      int(float(h.get("end") or 0)), h.get("strand", ""), h.get("gene", "")))
    for h in r.get("amrfinder") or []:
        if h.get("type") == "AMR":
            marks.append(("amr", h.get("contig", ""), int(float(h.get("start") or 0)),
                          int(float(h.get("stop") or 0)), h.get("strand", ""), h.get("gene", "")))
    for h in r.get("vfdb") or []:
        marks.append(("vf", h.get("contig", ""), int(float(h.get("start") or 0)),
                      int(float(h.get("end") or 0)), h.get("strand", ""), ""))
    marks = [m for m in marks if m[0] in rings]
    sp = (r.get("identification") or {}).get("species", "")
    title = f"{S}" + (f" - {sp}" if sp else "")
    od = sdir / "cgview"
    od.mkdir(parents=True, exist_ok=True)

    def draw(mode: str) -> dict:
        sfx = "" if mode == "cog" else "_genes"
        xml, info = cgview_xml(S, contigs, feats, marks, title, mode=mode, gene_rings=rings)
        xf = od / f"{S}_cgview{sfx}.xml"
        xf.write_text(xml, encoding="latin-1", errors="replace")
        o = {"status": "ok", "mode": mode, "files": {"xml": str(xf)},
             "n_cds": sum(1 for f in feats if f["type"] == "CDS"),
             "annotated": bool(feats), "marks": Counter(m[0] for m in marks),
             "gene_rings": list(rings), **info}
        for fmt_ in ("png", "svg"):
            f = od / f"{S}_cgview{sfx}.{fmt_}"
            if H.run(cg, ["-i", xf, "-o", f, "-f", fmt_], logf, timeout=1800, quiet_ok=True) == 0 \
                    and f.exists() and f.stat().st_size > 1000:
                o["files"][fmt_] = str(f)
        if "png" not in o["files"]:
            o["status"] = "CGView did not draw the map — see the log"
        png = o["files"].get("png")
        if png:                      # small copy for the report (the full PNG is 3000 px)
            try:
                from PIL import Image
                im = Image.open(png)
                im.thumbnail((1400, 1400))
                im.save(od / f"{S}_cgview{sfx}_small.png", optimize=True)
                o["files"]["png_small"] = str(od / f"{S}_cgview{sfx}_small.png")
            except Exception:
                pass
        return o
    modes = [m for m in modes if m in ("cog", "genes")] or ["cog"]
    out = draw("cog") if "cog" in modes else {"status": "not drawn", "files": {}}
    if "genes" in modes:
        out["genes"] = draw("genes")
        if out["status"] != "ok" and out["genes"]["status"] == "ok":
            out["status"] = "ok"
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  Driver — used by the pipeline and the command line
# ══════════════════════════════════════════════════════════════════════════════
TREE_SCOPES = ("sample", "together")


def _safe(name: str) -> str:
    return re.sub(r"[^\w.-]+", "_", name or "") or "sample"


def run_extras(results: list[dict], out: Path, tools: list[str], threads: int, cache: Path,
               db_root: Path, logf: Path, ts_max: int = 10, progress=None, core_max: int = CORE_MAX,
               cgview_modes=("cog", "genes"), tree_scope: str = "together",
               map_genes: str = "card", user_refs=None, colistin_refs: str = "",
               provean_db: str = "") -> dict:
    """Adds res["card"], res["mlst_tree"], res["core_tree"], res["cgview"] to every
    sample that assembled. Returns {tool: n samples done}.
    tree_scope (v2.68): "sample" = one MLST / core-gene tree per sample (the isolate and its own
    references); "together" = the samples given share one tree per MLST scheme / genus (pass a
    subset of the run to put only those samples together).
    map_genes (v2.81): which gene source the circular map marks — card | amr | vf | all.
    user_refs (v2.81): the customer's own reference genomes, [(label, accession or FASTA path)]
    or the setting as typed; they join both trees ahead of the automatic references."""
    tree_scope = tree_scope if tree_scope in TREE_SCOPES else "together"
    rings = GENE_RING_SETS.get(str(map_genes or "card").lower(), GENE_RING_SETS["card"])
    urefs = user_refs if isinstance(user_refs, (list, tuple)) else parse_refs(user_refs)
    if any(not isinstance(x, (list, tuple)) or len(x) != 2 for x in urefs):
        urefs = parse_refs([str(x) for x in urefs])      # a plain list of accessions / paths
    urefs = [(lab, val) for lab, val in urefs if lab or val]
    P = progress or (lambda pct, lab: None)
    ok = [r for r in results if r.get("status") == "ok"]
    done = Counter()

    def asm_of(r):
        p = out / "samples" / r["sample"] / f"{r['sample']}_assembly.fasta"
        return p if p.exists() else None

    if "card" in tools:
        for i, r in enumerate(ok):
            a = asm_of(r)
            if not a:
                continue
            P(0, f"[{r['sample']}] CARD resistance genes")
            hits = card_screen(a, out / "samples" / r["sample"], threads, logf)
            if hits is None:
                H.warn("abricate (or its CARD database) not available — CARD screen skipped")
                break
            r["card"] = hits
            done["card"] += 1
    if "serovar" in tools:
        for r in ok:
            a = asm_of(r)
            sp = (r.get("identification") or {}).get("species", "")
            if not a or not is_salmonella(sp):
                continue
            P(0, f"[{r['sample']}] Salmonella serovar (SISTR + SeqSero2)")
            try:
                r["serovar"] = serovar(r["sample"], a, out / "samples" / r["sample"], threads,
                                       logf, species=sp)
            except Exception as e:
                H.warn(f"[{r['sample']}] serovar failed: {e}")
                r["serovar"] = {"status": f"failed: {e}"}
            done["serovar"] += r["serovar"].get("status") == "ok"
    if "colistin" in tools:
        try:
            import wgs_colistin as WC
            WC.bind(find_tool=H.find_tool, run=H.run, log=H.log, warn=H.warn,
                    read_fasta=H.read_fasta, write_fasta=H.write_fasta,
                    fetch_genome=H.fetch_genome)
            done["colistin"] += WC.run_colistin(ok, out, cache, out / "_colistin_work", logf,
                                                threads, colistin_refs, provean_db, progress=P)
        except Exception as e:
            H.warn(f"the colistin genes could not be read: {e}")
    if "mlst_tree" in tools:
        P(0, "MLST tree")
        sm = [{"sample": r["sample"], "asm": str(asm_of(r)), "mlst": r.get("mlst") or {}}
              for r in ok if asm_of(r)]
        # per sample: each isolate alone among its closest STs; together: every isolate of a scheme in one tree
        runs = ([([s], out / "mlst_tree" / "per_sample" / _safe(s["sample"])) for s in sm]
                if tree_scope == "sample" else [(sm, out / "mlst_tree")])
        mref = []
        for lab, val in urefs:
            gp = local_genome(val) or H.fetch_genome(val, cache)
            if gp:
                mref.append((lab, str(gp)))
            else:
                H.warn(f"reference genome {val} could not be read — left out of the MLST tree")
        mt = {}
        for part, odir in runs:
            if tree_scope == "sample":
                P(0, f"[{part[0]['sample']}] MLST tree")
            try:
                mt.update(mlst_tree(part, odir, threads, logf, refs=mref))
            except Exception as e:
                import traceback
                logf.parent.mkdir(parents=True, exist_ok=True)
                with open(logf, "a") as fh:
                    fh.write(traceback.format_exc())
                H.warn(f"MLST tree failed: {e}")
        for r in ok:
            if r["sample"] in mt:
                r["mlst_tree"] = dict(mt[r["sample"]], scope=tree_scope)
                done["mlst_tree"] += mt[r["sample"]].get("status") == "ok"
    if "core_tree" in tools:
        P(0, "Core-gene tree")
        by_genus = defaultdict(list)
        for r in ok:
            idn = r.get("identification") or {}
            g = (idn.get("genus") or (idn.get("species") or "").split(" ")[0] or "unknown")
            g = re.sub(r"_[A-Z]+$", "", g)
            # per sample: a group of one, named by the sample (its own references only)
            by_genus[r["sample"] if tree_scope == "sample" else g].append(r)
        groups = []
        for g, rs in by_genus.items():
            refs, seen = [], set()
            for lab, val in urefs:                       # the customer's own genomes come first
                if val not in seen:
                    seen.add(val)
                    refs.append((f"{lab} (reference)", val))
            import wgs_taxonomy as WT
            for r in rs:
                for t in (r.get("typestrain") or {}).get("type_strains", [])[:max(3, ts_max)]:
                    acc = t.get("accession", "")
                    if acc and acc not in seen:
                        seen.add(acc)
                        refs.append((WT.ts_label(t.get("organism", ""), t.get("strain", ""), acc),
                                     acc))
                # the GTDB species representatives sourmash found (the closest one and its neighbours)
                for sm in (r.get("sourmash") or [])[:4]:
                    acc = re.sub(r"^(RS_|GB_)", "", sm.get("accession", "") or "")
                    if acc and acc not in seen and acc.split(".")[0][4:] not in \
                            {a.split(".")[0][4:] for a in seen}:
                        seen.add(acc)
                        refs.append((f"{sm.get('gtdb_species') or sm.get('reference_name', '')} "
                                     f"{acc}".strip(), acc))
            # 15-20 genomes as in autoMLST: fill up with other strains (RefSeq complete genomes) of the
            # species the isolates were identified as
            isolates = [(r["sample"], str(asm_of(r))) for r in rs if asm_of(r)]
            cap = max(CORE_MIN_REFS, int(core_max) - len(isolates))
            species = list(dict.fromkeys(
                re.sub(r"_[A-Z]+\b", "", (r.get("identification") or {}).get("species") or "")
                for r in rs))
            for sp in [x for x in species if x]:
                if len(refs) >= cap:
                    break
                for t in WT.species_genomes(sp, cache, n=cap):
                    if len(refs) >= cap:
                        break
                    acc = t["accession"]
                    if acc.split(".")[0][4:] in {a.split(".")[0][4:] for a in seen}:
                        continue
                    seen.add(acc)
                    refs.append((" ".join(x for x in (t["organism"], t.get("strain", ""), acc) if x), acc))
            groups.append({"name": g, "isolates": isolates, "refs": refs[:cap]})
        try:
            ct = core_tree(groups, out / "core_gene_tree" / ("per_sample" if tree_scope == "sample" else ""),
                           cache, db_root, threads, logf)
        except Exception as e:
            import traceback
            with open(logf, "a") as fh:
                fh.write(traceback.format_exc())
            H.warn(f"core-gene tree failed: {e}")
            ct = {}
        for r in ok:
            if r["sample"] in ct:
                r["core_tree"] = dict(ct[r["sample"]], scope=tree_scope)
                done["core_tree"] += ct[r["sample"]].get("status") == "ok"
    if "cog" in tools:
        for r in ok:
            if not asm_of(r):
                continue
            P(0, f"[{r['sample']}] COG functional categories (COGclassifier)")
            try:
                r["cog"] = cog_classify(r["sample"], r, out / "samples" / r["sample"], threads, logf,
                                        db_root / "cog")
            except Exception as e:
                H.warn(f"[{r['sample']}] COG classification failed: {e}")
                r["cog"] = {"status": f"failed: {e}"}
            done["cog"] += r["cog"].get("status") == "ok"
            if r["cog"].get("status") == "COGclassifier not installed":
                break
    if "cgview" in tools:
        for r in ok:
            a = asm_of(r)
            if not a:
                continue
            P(0, f"[{r['sample']}] CGView genome map")
            try:
                r["cgview"] = cgview_map(r["sample"], a, r, out / "samples" / r["sample"], logf,
                                         modes=cgview_modes, gene_rings=rings)
            except Exception as e:
                H.warn(f"[{r['sample']}] CGView map failed: {e}")
                r["cgview"] = {"status": f"failed: {e}"}
            done["cgview"] += r["cgview"].get("status") == "ok"
    for r in ok:
        (r.setdefault("extras", {}))["version"] = EXTRAS_VERSION
        for t in tools:
            r["extras"][t] = True
    return dict(done)


def write_extra_tables(results: list[dict], out: Path, write_csv) -> None:
    qrdr, sero = [], []
    for r in results:
        for q in qrdr_rows(r):
            qrdr.append({"sample": r["sample"], **q})
        sv = r.get("serovar") or {}
        if sv.get("status") == "ok":
            si, ss = sv.get("sistr") or {}, sv.get("seqsero2") or {}
            sero.append({"sample": r["sample"],
                         "serovar": "" if (sv.get("both_run") and not sv.get("agree"))
                                    else sv.get("serovar", ""),
                         "tools_agree": "yes" if sv.get("agree") else
                                        ("no" if sv.get("both_run") else ""),
                         "sistr_serovar": si.get("serovar", ""),
                         "sistr_antigenic_formula": si.get("serovar_antigen", ""),
                         "sistr_serogroup": si.get("serogroup", ""),
                         "sistr_h1": si.get("h1", ""), "sistr_h2": si.get("h2", ""),
                         "sistr_cgmlst_st": si.get("cgmlst_st", ""),
                         "sistr_qc": si.get("qc_status", ""),
                         "seqsero2_serovar": ss.get("serovar", ""),
                         "seqsero2_antigenic_profile": ss.get("antigenic_profile", ""),
                         "seqsero2_note": ss.get("note", "")})
    try:                                        # v2.82: mgrB, phoP, phoQ, pmrA, pmrB
        import wgs_colistin as WC
        WC.write_tables(results, out, write_csv)
    except Exception:
        pass
    if qrdr:
        write_csv(out / "qrdr_mutations.csv", qrdr,
                  ["sample", "gene", "mutation", "symbol", "class", "subclass", "method",
                   "identity", "coverage", "contig", "name"])
    if sero:
        write_csv(out / "serovar.csv", sero)
    card = []
    for r in results:
        for h in r.get("card") or []:
            card.append({"sample": r["sample"], **h})
    cog = []
    for r in results:
        c = r.get("cog") or {}
        tot = c.get("n_classified") or 0
        for x in c.get("counts") or []:
            if x.get("count"):
                cog.append({"sample": r["sample"], "letter": x["letter"], "category": x["description"],
                            "group": x["group"], "genes": x["count"],
                            "pct_of_classified": round(100 * x["count"] / tot, 2) if tot else ""})
    if cog:
        write_csv(out / "cog_categories.csv", cog)
    if card or any("card" in r for r in results):
        write_csv(out / "amr_card.csv", card, ["sample", "gene", "card_name", "drug_class", "product",
                                               "identity", "coverage", "contig", "start",
                                               "end", "strand", "accession"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Add assembly-only analyses to a finished ONT-WGS run")
    ap.add_argument("--results", required=True)
    ap.add_argument("--work_dir", default="")
    ap.add_argument("--db_paths", default="")
    ap.add_argument("--tools", default=",".join(ALL_TOOLS))
    ap.add_argument("--samples", default="", help="comma-separated; default: every sample")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--ref_cache", default=str(Path.home() / ".ngamp_wgs_refs"))
    ap.add_argument("--ts_max", type=int, default=10, help="type strains per core-gene tree")
    ap.add_argument("--core_max", type=int, default=CORE_MAX,
                    help="genomes in the core-gene tree (isolates + references; autoMLST-style 15-20)")
    ap.add_argument("--cgview_modes", default="cog,genes",
                    help="genome maps: cog (genes coloured by COG category), genes (the annotation)")
    ap.add_argument("--map_genes", default="card", choices=list(GENE_RING_SETS),
                    help="which gene source the map marks: card (default) | amr | vf | all")
    ap.add_argument("--ref_genomes", default="",
                    help="the customer's own reference genomes for the trees: accessions or FASTA "
                         "paths, comma-separated, each optionally labelled Name=value")
    ap.add_argument("--colistin_refs", default="",
                    help="reference strains for the colistin genes; blank = the two K. pneumoniae "
                         "strains, or the closest type strain of another species")
    ap.add_argument("--provean_db", default="",
                    help="BLAST protein database for PROVEAN scores (setup_wgs.sh --provean)")
    ap.add_argument("--tree_scope", default="sample", choices=list(TREE_SCOPES),
                    help="MLST / core-gene tree: sample = one tree per sample; together = the --samples "
                         "(default every sample) in one tree per scheme / genus")
    a = ap.parse_args(argv)
    import ont_wgs_pipeline as OW
    import wgs_taxonomy as WT
    WT.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
            fetch_genome=OW.fetch_ncbi_genome, read_fasta=OW.read_fasta,
            write_fasta=OW.write_fasta)
    bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
         read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
         fetch_genome=OW.fetch_ncbi_genome, run_abricate=OW.run_abricate)
    out = Path(a.results)
    rj = out / "wgs_results.json"
    if not rj.exists():
        OW.log("ERROR: not a finished ONT-WGS result folder (wgs_results.json missing)")
        return 2
    results = json.loads(rj.read_text())
    tools = [t.strip() for t in a.tools.split(",") if t.strip() in ALL_TOOLS]
    if not tools:
        OW.log(f"ERROR: --tools must name one or more of {', '.join(ALL_TOOLS)}")
        return 2
    want = {s.strip() for s in a.samples.split(",") if s.strip()}
    sel = [r for r in results if not want or r["sample"] in want]
    db_root = (Path(a.db_paths).resolve().parent if a.db_paths else
               Path(__file__).resolve().parent / "databases") / "wgs"
    logf = out / "logs_extras.log"
    OW.log(f"  Adding {', '.join(tools)} to {len(sel)} sample(s) of {out.name}")

    def prog(_p, lab):
        OW.progress(50, lab)
    OW.progress(2, "Starting")
    done = run_extras(sel, out, tools, a.threads, Path(a.ref_cache), db_root, logf,
                      ts_max=a.ts_max, progress=prog, core_max=a.core_max,
                      cgview_modes=tuple(x.strip() for x in a.cgview_modes.split(",") if x.strip()),
                      tree_scope=a.tree_scope, map_genes=a.map_genes,
                      user_refs=parse_refs(a.ref_genomes), colistin_refs=a.colistin_refs,
                      provean_db=a.provean_db)
    for r in sel:
        sp = out / "samples" / r["sample"] / "result.json"
        if sp.parent.is_dir():
            sp.write_text(json.dumps(r, indent=1, default=str))
    rj.write_text(json.dumps(results, indent=1, default=str))
    OW.progress(92, "Writing tables")
    OW.write_tables(results, out)
    write_extra_tables(results, out, OW.write_csv)
    try:
        import wgs_isolate_table as WIT
        WIT.write_csv(out)
    except Exception as e:
        OW.warn(f"isolate_table.csv not written: {e}")
    try:
        summ = json.loads((out / "summary.json").read_text())
        tv = summ.setdefault("tool_versions", {})
        for t in ("abricate", "mlst", "mafft", "iqtree3", "iqtree2", "iqtree", "prodigal",
                  "hmmsearch", "cgview", "COGclassifier", "sistr", "SeqSero2_package.py"):
            v = OW.tool_version(t)
            if v:
                tv[t] = v
        summ.setdefault("extras", [])
        summ["extras"] = sorted(set(summ["extras"]) | set(tools))
        summ.setdefault("settings", {})["map_genes"] = a.map_genes
        if a.ref_genomes:
            summ["settings"]["ref_genomes"] = a.ref_genomes
        if not summ.get("mcr_screen"):
            summ["mcr_screen"] = mcr_catalogue(
                (summ.get("databases") or {}).get("amrfinder_db", ""))
        summ["warnings"] = list(dict.fromkeys(summ.get("warnings", []) + OW.WARNINGS))
        (out / "summary.json").write_text(json.dumps(summ, indent=2, default=str))
    except Exception as e:
        OW.warn(f"summary.json not updated: {e}")
    OW.progress(96, "Rebuilding the report")
    try:
        import wgs_report
        (out / "wgs_report.html").write_text(wgs_report.build_html(out), encoding="utf-8")
    except Exception as e:
        OW.warn(f"report not rebuilt: {e}")
    OW.log("  done: " + (", ".join(f"{k} {v}" for k, v in done.items()) or "nothing"))
    OW.progress(100, "Complete")
    return 0 if done else 1


if __name__ == "__main__":
    sys.exit(main())
