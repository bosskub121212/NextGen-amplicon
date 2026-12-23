#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
wgs_colistin.py — the chromosomal colistin-resistance genes of a bacterial isolate (v2.82).

The LPS-modification pathway the BI reads by hand in Geneious: mgrB, phoP, phoQ, pmrA (basR) and
pmrB (basS). For every isolate each gene is taken from the assembly, translated, and compared with
the same gene of a reference strain; what comes out is

  * a verdict per gene — intact, substitutions only, truncated, frameshift, interrupted by an
    insertion, or absent — because a disrupted mgrB matters more than any substitution,
  * every amino-acid substitution in the reference's numbering (PhoQ D150G),
  * for an interrupted gene, how long the insertion is and what the isolate's own annotation calls
    what sits inside it (Bakta names the transposase),
  * evidence beside each substitution: whether the second reference carries it too, how many
    isolates of this run carry it, and the AMRFinderPlus point-mutation row when there is one,
  * a PROVEAN score when PROVEAN is installed (setup_wgs.sh --provean), with the BI's −2.5 cutoff.

Nothing here claims resistance. Genotype is not phenotype: the tables say what differs from the
reference and on what evidence, and the person with the MIC decides.

    python wgs_colistin.py --results RESULTS_DIR [--samples A,B] [--refs NC_009648.1,CP014696.2]
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))

H = SimpleNamespace()        # find_tool, run, log, warn, read_fasta, write_fasta, fetch_genome

# The five genes the BI's method names, with every name an annotator may use for them.
GENES = {
    "mgrB": {"aka": ("mgrb",), "product": "PhoP/PhoQ regulator MgrB"},
    "phoP": {"aka": ("phop",), "product": "response regulator PhoP"},
    "phoQ": {"aka": ("phoq",), "product": "sensor kinase PhoQ"},
    "pmrA": {"aka": ("pmra", "basr"), "product": "response regulator PmrA (BasR)"},
    "pmrB": {"aka": ("pmrb", "bass"), "product": "sensor kinase PmrB (BasS)"},
}
# K. pneumoniae MGH 78578 is the primary reference (a complete RefSeq genome with a stable
# annotation); ATCC 700603 is the second opinion. Both are the strains the BI's methods name.
KP_REFS = ["NC_009648.1", "CP014696.2"]
KP_RE = re.compile(r"klebsiella\s+pneumoniae", re.I)
PROVEAN_CUTOFF = -2.5        # the BI's cutoff: below it PROVEAN calls a substitution deleterious
SIFT_CUTOFF = 0.05           # SIFT's own published cutoff: below it, "affects protein function"
MIN_INSERTION = 150          # bp: below this an insertion is an indel, not a mobile element
MAX_INSERTION = 20_000       # bp: farther apart than this, two hits are two copies of the gene


# ══════════════════════════════════════════════════════════════════════════════
#  sequence helpers
# ══════════════════════════════════════════════════════════════════════════════
def _codon_tables():
    import wgs_variants as WV
    return WV.CODON, WV.STARTS


def translate(nt: str, table: int = 11) -> str:
    """Protein of a CDS, stopping at the first stop codon. The first codon is read as M when it
    is a bacterial start codon, the way the annotation does. table 4 reads TGA as tryptophan."""
    import wgs_variants as WV
    CODON, STARTS = (WV.CODON4 if table == 4 else WV.CODON), WV.STARTS
    nt = (nt or "").upper().replace("U", "T")
    out = []
    for i in range(0, len(nt) - 2, 3):
        c = nt[i:i + 3]
        a = CODON.get(c, "X")
        if i == 0 and c in STARTS:
            a = "M"
        if a == "*":
            break
        out.append(a)
    return "".join(out)


def _revcomp(s: str) -> str:
    import wgs_variants as WV
    return WV.rc(s)


def _nw(a: str, b: str, gap_open: float = 11.0, gap_ext: float = 1.0) -> tuple[str, str]:
    """Global protein alignment (Gotoh, affine gaps, BLOSUM-free scoring: +2 identical,
    −1 different). Short proteins only — mgrB is 47 residues, phoQ under 500."""
    n, m = len(a), len(b)
    if not n or not m:
        return a + "-" * m, "-" * n + b
    NEG = float("-inf")
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]     # gap in b (deletion)
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]     # gap in a (insertion)
    P = [[0] * (m + 1) for _ in range(n + 1)]       # traceback: 0=M 1=X 2=Y
    M[0][0] = 0.0
    for i in range(1, n + 1):
        X[i][0] = -gap_open - gap_ext * (i - 1)
    for j in range(1, m + 1):
        Y[0][j] = -gap_open - gap_ext * (j - 1)
    for i in range(1, n + 1):
        ai = a[i - 1]
        Mi, Mi1, Xi, Xi1, Yi, Yi1 = M[i], M[i - 1], X[i], X[i - 1], Y[i], Y[i - 1]
        for j in range(1, m + 1):
            s = 2.0 if ai == b[j - 1] else -1.0
            best = max(Mi1[j - 1], Xi1[j - 1], Yi1[j - 1])
            Mi[j] = best + s
            Xi[j] = max(Mi1[j] - gap_open, Xi1[j] - gap_ext)
            Yi[j] = max(Mi[j - 1] - gap_open, Yi[j - 1] - gap_ext)
    i, j = n, m
    state = max(((M[n][m], 0), (X[n][m], 1), (Y[n][m], 2)))[1]
    ra, rb = [], []
    while i > 0 or j > 0:
        if i == 0:
            state = 2
        elif j == 0:
            state = 1
        if state == 0:
            ra.append(a[i - 1])
            rb.append(b[j - 1])
            prev = max(((M[i - 1][j - 1], 0), (X[i - 1][j - 1], 1), (Y[i - 1][j - 1], 2)))[1]
            i, j, state = i - 1, j - 1, prev
        elif state == 1:
            ra.append(a[i - 1])
            rb.append("-")
            nxt = 1 if (i > 1 and X[i][j] == X[i - 1][j] - gap_ext) else 0
            i, state = i - 1, nxt
        else:
            ra.append("-")
            rb.append(b[j - 1])
            nxt = 2 if (j > 1 and Y[i][j] == Y[i][j - 1] - gap_ext) else 0
            j, state = j - 1, nxt
    return "".join(reversed(ra)), "".join(reversed(rb))


def differences(ref_prot: str, iso_prot: str) -> list[dict]:
    """Every amino-acid difference in the reference's numbering. A run of missing or extra
    residues is one entry (A13_Q33del), not one per residue — a truncated protein must read as
    one finding, not as twenty."""
    ra, rb = _nw(ref_prot, iso_prot)
    raw, pos = [], 0
    for x, y in zip(ra, rb):
        if x != "-":
            pos += 1
        if x == y:
            continue
        kind = "insertion" if x == "-" else "deletion" if y == "-" else "substitution"
        raw.append({"pos": pos, "ref": x if x != "-" else "", "alt": y if y != "-" else "",
                    "kind": kind})
    out: list[dict] = []
    for d in raw:
        last = out[-1] if out else None
        if (last and last["kind"] == d["kind"] != "substitution"
                and last["_end"] == d["pos"] - (1 if d["kind"] == "deletion" else 0)):
            last["_end"] = d["pos"]
            last["ref"] += d["ref"]
            last["alt"] += d["alt"]
            continue
        out.append({**d, "_end": d["pos"]})
    for d in out:
        end = d.pop("_end")
        if d["kind"] == "substitution":
            d["label"] = f"{d['ref']}{d['pos']}{d['alt']}"
        elif d["kind"] == "deletion":
            d["label"] = (f"{d['ref'][0]}{d['pos']}del" if end == d["pos"]
                          else f"{d['ref'][0]}{d['pos']}_{d['ref'][-1]}{end}del")
            d["length"] = len(d["ref"])
        else:
            d["label"] = f"{d['pos']}ins{d['alt']}" if len(d["alt"]) <= 4 else \
                f"{d['pos']}ins{len(d['alt'])}aa"
            d["length"] = len(d["alt"])
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  the reference genes
# ══════════════════════════════════════════════════════════════════════════════
def _gene_key(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", (name or "").lower())


def reference_genes(spec: str, cache: Path) -> tuple[dict, dict, str]:
    """(genes, reference record, error). genes: {gene: {nt, protein, locus_tag, product}} read
    from the reference's own annotation — nothing is guessed from a name."""
    try:
        import ont_wgs_pipeline as OW
        import wgs_remap as WR
        import wgs_variants as WV
    except Exception as e:                                  # pragma: no cover - import guard
        return {}, {}, f"the reference could not be read: {e}"
    ref, err = WR.resolve_reference(spec, cache, fetch=OW.fetch_ncbi_genome)
    if err or not ref:
        return {}, {}, err or f"{spec}: not a usable reference"
    gff = WV.fetch_gff(ref)
    if not gff:
        return {}, ref, f"{ref['accession']}: no annotation (GFF) could be read for it"
    feats = WV.load_features(gff)
    seqs = WV.read_fasta(Path(ref["path"]))
    want = {k: g for k, g in GENES.items()}
    out: dict = {}
    seen_copies: dict = {}
    for contig, fl in feats.items():
        for f in fl:
            if f["type"] != "CDS" or f.get("pseudo"):
                continue
            key = _gene_key(f.get("gene", ""))
            for g, meta in want.items():
                if g in out or not key:
                    continue
                if key == g.lower() or key in meta["aka"]:
                    s = seqs.get(contig, "")
                    nt = "".join(s[a - 1:b] for a, b in f["segs"])
                    if f["strand"] == "-":
                        nt = _revcomp(nt)
                    nt = nt[f.get("phase", 0):]      # a CDS cut by a contig end starts mid-codon
                    prot = translate(nt, f.get("table", 11))
                    if len(prot) < 30 and g != "mgrB":
                        continue
                    seen_copies[g] = seen_copies.get(g, 0) + 1
                    out[g] = {"nt": nt, "protein": prot, "locus_tag": f.get("locus_tag", ""),
                              "product": f.get("product", ""), "contig": contig,
                              "start": f["start"], "end": f["end"], "strand": f["strand"]}
    for g, n in seen_copies.items():              # never resolve two copies silently
        if n > 1:
            H.warn(f"{ref['accession']}: {g} is annotated {n} times — the first copy is used")
            out[g]["copies"] = n
    missing = [g for g in GENES if g not in out]
    err = (f"{ref['accession']}: {', '.join(missing)} not annotated in this reference"
           if missing else "")
    return out, ref, err


def references_for(species: str, spec: str, r: dict, cache: Path) -> list[str]:
    """Which reference(s) to compare this isolate with: the two K. pneumoniae strains the BI's
    method names, a reference given in the form, or the closest type strain of any other species."""
    if spec:
        return [x.strip() for x in re.split(r"[,;\s]+", spec) if x.strip()]
    if KP_RE.search(species or ""):
        return list(KP_REFS)
    ts = (r.get("typestrain") or {}).get("type_strains") or []
    acc = next((t.get("accession", "") for t in ts if t.get("accession")), "")
    return [acc] if acc else []


# ══════════════════════════════════════════════════════════════════════════════
#  the isolate's genes
# ══════════════════════════════════════════════════════════════════════════════
def _bakta_gff(r: dict, sdir: Path) -> Path | None:
    p = (r.get("bakta") or {}).get("files", {}).get("gff3")
    if p and Path(p).exists():
        return Path(p)
    if (sdir / "bakta").is_dir():
        return next(iter(sorted((sdir / "bakta").glob("*.gff3"))), None)
    return None


def annotated_genes(r: dict, sdir: Path, asm: Path) -> dict:
    """The genes the isolate's own annotation already names."""
    try:
        import wgs_variants as WV
    except Exception:                                       # pragma: no cover - import guard
        return {}
    gff = _bakta_gff(r, sdir)
    if not gff:
        return {}
    feats = WV.load_features(gff)
    seqs = WV.read_fasta(asm)
    out: dict = {}
    for contig, fl in feats.items():
        for f in fl:
            if f["type"] != "CDS":
                continue
            key = _gene_key(f.get("gene", ""))
            for g, meta in GENES.items():
                if g in out or not key:
                    continue
                if key == g.lower() or key in meta["aka"]:
                    s = seqs.get(contig, "")
                    nt = "".join(s[a - 1:b] for a, b in f["segs"])
                    if f["strand"] == "-":
                        nt = _revcomp(nt)
                    nt = nt[f.get("phase", 0):]      # a CDS cut by a contig end starts mid-codon
                    out[g] = {"nt": nt, "protein": translate(nt, f.get("table", 11)),
                              "source": "annotation", "contig": contig, "start": f["start"],
                              "end": f["end"], "strand": f["strand"],
                              "locus_tag": f.get("locus_tag", ""),
                              "pseudo": bool(f.get("pseudo"))}
    return out


def blast_gene(asm: Path, query_nt: str, work: Path, logf: Path, tag: str) -> dict:
    """Every HSP of the reference gene against the assembly, chained — so an insertion inside the
    gene is seen as a gap in the subject rather than hidden by taking the best HSP alone."""
    bn = H.find_tool("blastn")
    if not bn or not query_nt:
        return {}
    work.mkdir(parents=True, exist_ok=True)
    q = work / f"{tag}.fa"
    H.write_fasta(q, [(tag, query_nt)])
    outp = work / f"{tag}.tsv"
    if H.run(bn, ["-query", q, "-subject", asm, "-outfmt",
                  "6 sseqid sstart send qstart qend qlen pident bitscore", "-evalue", "1e-10",
                  "-max_target_seqs", "5"], logf, stdout_to=outp, quiet_ok=True) != 0:
        return {}
    rows = []
    for line in outp.read_text().splitlines():
        v = line.split("\t")
        if len(v) >= 8:
            rows.append({"contig": v[0], "ss": int(v[1]), "se": int(v[2]), "qs": int(v[3]),
                         "qe": int(v[4]), "qlen": int(v[5]), "pident": float(v[6]),
                         "bits": float(v[7])})
    if not rows:
        return {}
    best = max(rows, key=lambda x: x["bits"])
    plus = best["ss"] <= best["se"]
    same = [x for x in rows if x["contig"] == best["contig"] and (x["ss"] <= x["se"]) == plus]
    same.sort(key=lambda x: x["qs"])
    keep, last_q = [], 0
    for x in same:                                   # one HSP per stretch of the query
        if x["qs"] > last_q - 20:
            keep.append(x)
            last_q = max(last_q, x["qe"])
    # B7: two hits of the same gene far apart on one contig are two copies, not one gene with a
    # 200 kb insertion — chain only what sits within a mobile element's reach of its neighbour
    keep.sort(key=lambda x: min(x["ss"], x["se"]))
    chained = [keep[0]]
    for x in keep[1:]:
        prev = max(max(y["ss"], y["se"]) for y in chained)
        if min(x["ss"], x["se"]) - prev <= MAX_INSERTION:
            chained.append(x)
    keep = sorted(chained, key=lambda x: x["qs"])
    lo = min(min(x["ss"], x["se"]) for x in keep)
    hi = max(max(x["ss"], x["se"]) for x in keep)
    # the hit covers the query from qs_first to qe_last; the gene starts earlier on the contig by
    # exactly that much. Without this the region starts mid-codon and an intact gene reads as
    # truncated (every protein below is translated from the first base of the region).
    qs_first = min(x["qs"] for x in keep)
    qe_last = max(x["qe"] for x in keep)
    pad_start, pad_end = qs_first - 1, best["qlen"] - qe_last
    if plus:
        lo, hi = lo - pad_start, hi + pad_end
    else:
        lo, hi = lo - pad_end, hi + pad_start
    covered = sum(x["qe"] - x["qs"] + 1 for x in keep)
    gap = 0
    if len(keep) > 1:
        ends = sorted(((min(x["ss"], x["se"]), max(x["ss"], x["se"])) for x in keep))
        gap = max(b[0] - a[1] - 1 for a, b in zip(ends, ends[1:]))
    seqs = H.read_fasta(asm)
    seq = next((s for n, s in seqs if n.split()[0] == best["contig"]), "")
    # the gene may run off the end of the contig: whatever of the padding could not be taken is
    # the frame the region starts in, so the protein below is still read in the right frame
    lost = max(0, 1 - lo) if plus else max(0, hi - len(seq))
    lo, hi = max(1, lo), min(len(seq), hi)
    region = seq[lo - 1:hi].upper()
    if not plus:
        region = _revcomp(region)
    frame = (3 - (lost % 3)) % 3
    return {"contig": best["contig"], "strand": "+" if plus else "-", "start": lo, "end": hi,
            "region": region, "covered": min(covered, best["qlen"]), "qlen": best["qlen"],
            "gap": gap, "pident": best["pident"], "hsps": len(keep), "frame": frame,
            "partial": bool(lost)}


def _orf(region: str, frame: int = 0) -> str:
    """The protein a blast-recovered region codes for. frame > 0 when the gene runs off the end
    of a contig and the region therefore starts part-way into a codon."""
    return translate(region[frame:])


# ══════════════════════════════════════════════════════════════════════════════
#  what sits inside an interrupted gene
# ══════════════════════════════════════════════════════════════════════════════
def insertion_name(iselems: list[dict], contig: str, start: int, end: int) -> list[str]:
    """The IS element(s) ISEScan found inside the interrupted gene, named by family."""
    out = []
    for e in iselems or []:
        if e["contig"] == contig and e["end"] >= start and e["start"] <= end:
            fam = (e.get("family") or "").strip()
            out.append(f"{fam} family insertion sequence" if fam else "insertion sequence")
    return list(dict.fromkeys(out))


def insertion_features(r: dict, sdir: Path, contig: str, start: int, end: int) -> list[str]:
    """What the isolate's own annotation calls the features inside an insertion. ISfinder has no
    API and its database may not be redistributed, so the insertion is named from Bakta."""
    try:
        import wgs_variants as WV
    except Exception:                                       # pragma: no cover - import guard
        return []
    gff = _bakta_gff(r, sdir)
    if not gff:
        return []
    mobile, other = [], []
    for f in WV.load_features(gff).get(contig, []):
        if f["end"] < start or f["start"] > end:
            continue
        name = (f.get("product") or f.get("gene") or "").strip()
        if not name:
            continue
        if re.search(r"transpos|insertion sequence|\bIS\d|integrase|recombinase", name, re.I):
            mobile.append(name)
        else:
            other.append(name)
    return list(dict.fromkeys(mobile or other))[:4]


# ══════════════════════════════════════════════════════════════════════════════
#  PROVEAN (optional)
# ══════════════════════════════════════════════════════════════════════════════
def provean_scores(protein: str, subs: list[dict], work: Path, logf: Path, db: str,
                   threads: int = 4) -> dict:
    """{label: score} from PROVEAN, or {} when it is not installed. A score is never invented:
    a substitution PROVEAN did not answer for keeps an empty cell."""
    pv = H.find_tool("provean")
    only = [s["label"] for s in subs if s["kind"] == "substitution"]
    if not pv or not only:
        return {}
    work.mkdir(parents=True, exist_ok=True)
    fa, var = work / "query.fa", work / "variants.txt"
    H.write_fasta(fa, [("query", protein)])
    var.write_text("\n".join(only) + "\n")
    outp = work / "provean.tsv"
    # PROVEAN takes no database option: its BLAST database is set inside provean.sh when it is
    # installed (setup_wgs.sh --colistin writes it there). Passing one makes it print its usage.
    if H.run(pv, ["-q", fa, "-v", var, "--num_threads", threads, "--tmp_dir", work],
             logf, stdout_to=outp, timeout=3600, quiet_ok=True) != 0:
        return {}
    out = {}
    for line in outp.read_text().splitlines():
        v = line.split("\t")
        if len(v) >= 2 and re.fullmatch(r"[A-Z]\d+[A-Z]", v[0].strip()):
            try:
                out[v[0].strip()] = float(v[1])
            except ValueError:
                pass
    return out


def sift_db_for(provean_db: str) -> str:
    """SIFT4G takes a protein FASTA, not a BLAST prefix. setup_wgs.sh --colistin leaves the
    SwissProt FASTA beside the BLAST database it builds from it."""
    if not provean_db:
        return ""
    d = Path(provean_db).parent
    for name in ("uniprot_sprot.fasta", Path(provean_db).name + ".fasta"):
        if (d / name).is_file():
            return str(d / name)
    return ""


def sift_scores(protein: str, subs: list[dict], work: Path, logf: Path, db: str,
                threads: int = 4) -> dict:
    """{label: score} from SIFT4G — the second of the three tools the customer's method names
    (PolyPhen-2, the third, scores human proteins only and cannot be pointed at a bacterial one).
    Below 0.05 SIFT calls a substitution one that affects protein function."""
    sf = H.find_tool("sift4g")
    only = [s["label"] for s in subs if s["kind"] == "substitution"]
    if not sf or not db or not Path(db).is_file() or not only:
        return {}
    work.mkdir(parents=True, exist_ok=True)
    fa = work / "query.fa"
    H.write_fasta(fa, [("query", protein)])
    sub = work / "subst"
    sub.mkdir(parents=True, exist_ok=True)
    (sub / "query.subst").write_text("\n".join(only) + "\n")
    od = work / "out"
    od.mkdir(parents=True, exist_ok=True)
    if H.run(sf, ["-q", fa, "-d", db, "--subst", sub, "--out", od, "-t", threads],
             logf, timeout=3600, quiet_ok=True) != 0:
        return {}
    out = {}
    for f in sorted(od.rglob("*.SIFTprediction")):
        for line in f.read_text(errors="replace").splitlines():
            v = [x.strip() for x in re.split(r"[\t ]+", line.strip()) if x.strip()]
            if not v or not re.fullmatch(r"[A-Z]\d+[A-Z]", v[0]):
                continue
            for tok in v[1:]:                 # the score is the first number in [0, 1] after it,
                try:                          # whichever column SIFT4G put it in
                    x = float(tok)
                except ValueError:
                    continue
                if 0.0 <= x <= 1.0:
                    out[v[0]] = x
                    break
    return out


def is_elements(asm: Path, work: Path, logf: Path, threads: int = 4) -> list[dict]:
    """Every insertion sequence ISEScan finds in this assembly, with its family (IS5, IS1, …) —
    the answer ISfinder gives on its web form, computed here instead. [] when ISEScan is not
    installed; then the insertion is named from the isolate's own annotation."""
    ie = H.find_tool("isescan.py") or H.find_tool("isescan")
    if not ie:
        return []
    work.mkdir(parents=True, exist_ok=True)
    plain = work / "assembly.fasta"
    if not plain.exists():
        plain.write_bytes(Path(asm).read_bytes())
    if not any((work / "is").rglob("*.csv")):          # an earlier run of this sample is kept
        if H.run(ie, ["--seqfile", plain, "--output", work / "is", "--nthread", threads],
                 logf, timeout=3600, quiet_ok=True) != 0:
            return []
    out = []
    for f in sorted((work / "is").rglob("*.csv")):
        try:
            with open(f, newline="") as fh:
                for row in csv.DictReader(fh):
                    try:
                        a, b = int(row.get("isBegin") or 0), int(row.get("isEnd") or 0)
                    except ValueError:
                        continue
                    if a and b:
                        out.append({"contig": (row.get("seqID") or "").split()[0],
                                    "start": min(a, b), "end": max(a, b),
                                    "family": row.get("family") or row.get("cluster") or "",
                                    "type": row.get("type") or ""})
        except OSError:
            continue
    return out


# ══════════════════════════════════════════════════════════════════════════════
#  one isolate
# ══════════════════════════════════════════════════════════════════════════════
def _amr_rows(r: dict, gene: str) -> list[str]:
    """The AMRFinderPlus point-mutation rows on this gene, if it screened them."""
    out = []
    for x in r.get("amrfinder") or []:
        sym = (x.get("gene") or "")
        base = _gene_key(sym.split("_")[0])
        meth = (x.get("method") or "").upper() + " " + (x.get("subtype") or "").upper()
        if base in (gene.lower(),) + GENES[gene]["aka"] and "POINT" in meth:
            out.append(sym)
    return out


def analyse(S: str, r: dict, asm: Path, sdir: Path, refs: list[dict], work: Path, logf: Path,
            threads: int = 4, provean_db: str = "", get_is=None) -> dict:
    """One isolate against the reference(s). refs: [{"spec", "genes", "ref"}], the first primary."""
    if not refs:
        return {"status": "no reference genome for this species — nothing to compare with"}
    primary = refs[0]
    second = refs[1] if len(refs) > 1 else None
    ann = annotated_genes(r, sdir, asm)
    sift_db = sift_db_for(provean_db)
    scored = {"provean": False, "sift": False}
    used_is = {"ran": False}

    def is_near(contig, a, b):
        """ISEScan's answer for this window — run only when a gene really is interrupted."""
        if not get_is:
            return []
        used_is["ran"] = True
        return insertion_name(get_is(), contig, a, b)
    genes_out = []
    for g in GENES:
        ref_g = primary["genes"].get(g)
        if not ref_g:
            genes_out.append({"gene": g, "verdict": "no reference",
                              "detail": f"{g} is not annotated in {primary['ref'].get('accession', '')}",
                              "substitutions": []})
            continue
        iso = ann.get(g)
        source = "annotation"
        hit = {}
        if not iso:
            hit = blast_gene(asm, ref_g["nt"], work / S, logf, f"{S}_{g}")
            source = "blast"
            if not hit or hit["covered"] < 0.4 * hit.get("qlen", 1):
                genes_out.append({
                    "gene": g, "verdict": "absent", "source": source,
                    "detail": (f"no match for {g} in the assembly"
                               if not hit else
                               f"only {100 * hit['covered'] / max(1, hit['qlen']):.0f} % of {g} "
                               "is present in the assembly"),
                    "substitutions": [], "amrfinder": _amr_rows(r, g)})
                continue
            iso = {"nt": hit["region"], "protein": _orf(hit["region"], hit.get("frame", 0)),
                   "source": "blast",
                   "contig": hit["contig"], "start": hit["start"], "end": hit["end"],
                   "strand": hit["strand"]}
        ref_prot, iso_prot = ref_g["protein"], iso["protein"]
        subs = differences(ref_prot, iso_prot)
        kept = len(iso_prot) / max(1, len(ref_prot))
        verdict, detail = "intact", ""
        ins = None
        # an insertion shows up as a gap in the BLAST chain, or — when the annotator named the
        # gene and ran straight through the element — as inserted residues in the alignment
        big_ins = next((d for d in subs if d["kind"] == "insertion"
                        and 3 * d.get("length", 0) >= MIN_INSERTION), None)
        # an element inside the gene usually carries a stop codon, so the protein is short and
        # only the gene's own length gives it away: the CDS is far longer than the reference's
        longer = len(iso["nt"]) - len(ref_g["nt"])
        ends_at_c_term = any(d["kind"] == "deletion"
                             and d["pos"] + len(d["ref"]) - 1 >= len(ref_prot) for d in subs)
        if (hit and hit.get("gap", 0) >= MIN_INSERTION) or big_ins or longer >= MIN_INSERTION:
            verdict = "interrupted by an insertion"
            bp = (hit["gap"] if (hit and hit.get("gap", 0) >= MIN_INSERTION)
                  else 3 * big_ins["length"] if big_ins else longer)
            contig = (hit or iso).get("contig", "")
            a, b = (hit or iso).get("start", 0), (hit or iso).get("end", 0)
            feats = (is_near(contig, a, b)
                     or insertion_features(r, sdir, contig, a, b))
            ins = {"length": bp, "contig": contig, "features": feats}
            detail = (f"{bp} bp inserted inside {g}"
                      + (f" — it is: {'; '.join(feats)}" if feats else
                         " — nothing inside it is named by ISEScan or the annotation"))
        elif len(iso["nt"]) % 3 and iso.get("source") != "blast":
            verdict, detail = "frameshift", f"the coding sequence is {len(iso['nt'])} bp, not a whole number of codons"
        elif kept < 0.9 or ends_at_c_term:
            # the protein is short: a stop codon appeared (the gene is still the reference's
            # length), or an indel threw the reading frame (its length is not a multiple of 3)
            dlen = len(iso["nt"]) - len(ref_g["nt"])
            if dlen % 3:
                verdict = "frameshift"
                detail = (f"the gene is {abs(dlen)} bp "
                          f"{'longer' if dlen > 0 else 'shorter'} than the reference, not a whole "
                          f"number of codons — the reading frame is lost, and the protein stops "
                          f"at {len(iso_prot)} of {len(ref_prot)} residues")
            else:
                verdict = "truncated"
                detail = (f"the protein stops at {len(iso_prot)} of {len(ref_prot)} residues "
                          f"({100 * kept:.0f} %)"
                          + ("; the gene runs off the end of a contig, so this may be the "
                             "assembly rather than the isolate" if (hit or {}).get("partial")
                             else "; the gene itself is the reference's length, so a stop codon "
                             "appeared inside it" if abs(dlen) <= 3 else ""))
        elif iso.get("pseudo"):
            verdict, detail = "pseudogene", "the annotation calls this a pseudogene"
        elif subs:
            verdict = "substitutions"
            detail = ", ".join(s["label"] for s in subs[:8]) + ("…" if len(subs) > 8 else "")
        # evidence: does the second reference carry the same residue?
        if second and second["genes"].get(g):
            sec = differences(ref_prot, second["genes"][g]["protein"])
            in_sec = {s["label"] for s in sec}
            for s in subs:
                s["in_second_reference"] = s["label"] in in_sec
        pv = provean_scores(ref_prot, subs, work / S / f"provean_{g}", logf, provean_db, threads)
        sf = sift_scores(ref_prot, subs, work / S / f"sift_{g}", logf, sift_db, threads)
        scored["provean"] = scored["provean"] or bool(pv)
        scored["sift"] = scored["sift"] or bool(sf)
        for s in subs:
            sc = pv.get(s["label"])
            if sc is not None:
                s["provean"] = sc
                s["provean_verdict"] = "deleterious" if sc < PROVEAN_CUTOFF else "neutral"
            st = sf.get(s["label"])
            if st is not None:
                s["sift"] = st
                s["sift_verdict"] = ("affects function" if st < SIFT_CUTOFF else "tolerated")
        if ref_g.get("copies"):
            detail = (detail + "; " if detail else "") + \
                f"the reference annotates {g} {ref_g['copies']} times — the first copy was used"
        genes_out.append({"gene": g, "verdict": verdict, "detail": detail, "source": source,
                          "ref_length": len(ref_prot), "iso_length": len(iso_prot),
                          "substitutions": subs, "insertion": ins,
                          "amrfinder": _amr_rows(r, g),
                          "locus_tag": iso.get("locus_tag", "")})
    return {"status": "ok",
            "reference": {"accession": primary["ref"].get("accession", ""),
                          "organism": primary["ref"].get("organism", ""),
                          "strain": primary["ref"].get("strain", "")},
            "second_reference": ({"accession": second["ref"].get("accession", ""),
                                  "organism": second["ref"].get("organism", "")}
                                 if second else None),
            # "scored" = a score really came back, not merely that the tool is installed
            "provean": scored["provean"], "sift": scored["sift"],
            "provean_installed": bool(H.find_tool("provean")),
            "sift_installed": bool(H.find_tool("sift4g")),
            "isescan": bool(used_is["ran"] and (H.find_tool("isescan.py") or H.find_tool("isescan"))),
            "provean_db": provean_db,
            "genes": genes_out}


# ══════════════════════════════════════════════════════════════════════════════
#  the run
# ══════════════════════════════════════════════════════════════════════════════
def run_colistin(results: list[dict], out: Path, cache: Path, work: Path, logf: Path,
                 threads: int = 4, refs_spec: str = "", provean_db: str = "",
                 progress=None) -> int:
    """Adds r["colistin"] to every sample that assembled. Returns how many were analysed."""
    P = progress or (lambda pct, lab: None)
    ok = [r for r in results if r.get("status") == "ok"]
    done = 0
    loaded: dict = {}

    def load(spec: str):
        if spec not in loaded:
            genes, ref, err = reference_genes(spec, cache)
            if err:
                H.warn(f"colistin reference {spec}: {err}")
            loaded[spec] = {"spec": spec, "genes": genes, "ref": ref} if genes else None
        return loaded[spec]

    for r in ok:
        asm = out / "samples" / r["sample"] / f"{r['sample']}_assembly.fasta"
        if not asm.exists():
            continue
        sp = (r.get("identification") or {}).get("species", "")
        specs = references_for(sp, refs_spec, r, cache)
        refs = [x for x in (load(s) for s in specs) if x]
        P(0, f"[{r['sample']}] colistin genes (mgrB, phoP, phoQ, pmrA, pmrB)")
        cached: list = []

        def get_is(_asm=asm, _s=r["sample"], _c=cached):
            """ISEScan over the whole genome takes minutes, so it runs only when a gene really is
            interrupted, once per sample, and not again when its output is already there."""
            if not _c:
                _c.append(is_elements(_asm, work / _s / "isescan", logf, threads))
            return _c[0]
        try:
            r["colistin"] = analyse(r["sample"], r, asm, out / "samples" / r["sample"], refs,
                                    work, logf, threads, provean_db, get_is)
        except Exception as e:
            H.warn(f"[{r['sample']}] colistin analysis failed: {e}")
            r["colistin"] = {"status": f"failed: {e}"}
        done += r["colistin"].get("status") == "ok"
    # how many isolates of this run carry each substitution — the height of the lollipops
    seen: dict = {}
    for r in ok:
        for g in (r.get("colistin") or {}).get("genes", []):
            for s in g.get("substitutions", []):
                seen.setdefault((g["gene"], s["label"]), set()).add(r["sample"])
    for r in ok:
        for g in (r.get("colistin") or {}).get("genes", []):
            for s in g.get("substitutions", []):
                s["isolates_in_run"] = len(seen.get((g["gene"], s["label"]), ()))
    return done


def write_tables(results: list[dict], out: Path, write_csv) -> None:
    rows, summary = [], []
    for r in results:
        c = r.get("colistin") or {}
        if c.get("status") != "ok":
            continue
        ref = (c.get("reference") or {}).get("accession", "")
        for g in c.get("genes", []):
            summary.append({"sample": r["sample"], "gene": g["gene"], "verdict": g["verdict"],
                            "detail": g.get("detail", ""), "reference": ref,
                            "gene_from": g.get("source", ""),
                            "reference_protein_length": g.get("ref_length", ""),
                            "isolate_protein_length": g.get("iso_length", ""),
                            "insertion_bp": (g.get("insertion") or {}).get("length", ""),
                            "insertion_annotated_as": "; ".join(
                                (g.get("insertion") or {}).get("features", []) or []),
                            "amrfinder_point_mutations": "; ".join(g.get("amrfinder", []) or [])})
            for s in g.get("substitutions", []):
                rows.append({"sample": r["sample"], "gene": g["gene"], "change": s["label"],
                             "kind": s["kind"], "position": s["pos"],
                             "reference_aa": s["ref"], "isolate_aa": s["alt"],
                             "also_in_second_reference": ("yes" if s.get("in_second_reference")
                                                          else "no" if "in_second_reference" in s
                                                          else ""),
                             "isolates_in_run": s.get("isolates_in_run", ""),
                             "provean": s.get("provean", ""),
                             "provean_verdict": s.get("provean_verdict", ""),
                             "sift": s.get("sift", ""),
                             "sift_verdict": s.get("sift_verdict", ""),
                             "reference": ref})
    if summary:
        write_csv(out / "colistin_summary.csv", summary)
    if rows or summary:
        write_csv(out / "colistin_variants.csv", rows,
                  ["sample", "gene", "change", "kind", "position", "reference_aa", "isolate_aa",
                   "also_in_second_reference", "isolates_in_run", "provean", "provean_verdict",
                   "sift", "sift_verdict", "reference"])


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="Colistin-resistance genes of a finished WGS run")
    ap.add_argument("--results", required=True)
    ap.add_argument("--work_dir", default="")
    ap.add_argument("--samples", default="")
    ap.add_argument("--refs", default="", help="reference accessions; blank = the two "
                                               "K. pneumoniae strains, or the closest type strain")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--ref_cache", default=str(Path.home() / ".ngamp_wgs_refs"))
    ap.add_argument("--provean_db", default="", help="BLAST protein database for PROVEAN")
    a = ap.parse_args(argv)
    import ont_wgs_pipeline as OW
    import wgs_extras as WX
    for mod in (WX,):
        mod.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
                 read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
                 fetch_genome=OW.fetch_ncbi_genome, run_abricate=OW.run_abricate)
    bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
         read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
         fetch_genome=OW.fetch_ncbi_genome)
    out = Path(a.results)
    rj = out / "wgs_results.json"
    if not rj.exists():
        OW.log("ERROR: not a finished WGS result folder (wgs_results.json missing)")
        return 2
    results = json.loads(rj.read_text())
    want = {s.strip() for s in a.samples.split(",") if s.strip()}
    sel = [r for r in results if not want or r["sample"] in want]
    work = Path(a.work_dir) if a.work_dir else out / "_colistin_work"
    n = run_colistin(sel, out, Path(a.ref_cache), work, out / "logs_colistin.log",
                     a.threads, a.refs, a.provean_db,
                     progress=lambda p, lab: OW.progress(50, lab))
    for r in sel:
        sp = out / "samples" / r["sample"] / "result.json"
        if sp.parent.is_dir():
            sp.write_text(json.dumps(r, indent=1, default=str))
    rj.write_text(json.dumps(results, indent=1, default=str))
    write_tables(results, out, OW.write_csv)
    try:
        import wgs_report
        (out / "wgs_report.html").write_text(wgs_report.build_html(out), encoding="utf-8")
    except Exception as e:
        OW.warn(f"report not rebuilt: {e}")
    OW.log(f"  colistin genes read for {n} sample(s)")
    return 0 if n else 1


def bind(**kw):
    for k, v in kw.items():
        setattr(H, k, v)


if __name__ == "__main__":
    raise SystemExit(main())
