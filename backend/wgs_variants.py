#!/usr/bin/env python3
"""Consensus sequence and variant table of an isolate against its mapping reference (v2.72).

  reads     samtools mpileup of the reads-vs-reference BAM → haploid calls: SNP / insertion / deletion
            where ≥ min_af of the reads at ≥ min_dp agree; sites where a second base holds 20–80 % are
            listed as "mixed" (IUPAC code in the consensus); positions under cons_dp reads are N.
  assembly  the minimap2 asm20 alignment of the contigs (cs tags): every difference in the reference
            stretches the contigs cover; uncovered stretches are N in the consensus.

Each variant is placed in the reference annotation when there is one (NCBI GFF3 next to the genome):
locus tag, gene, product, position in the CDS, codon and amino-acid change, effect (synonymous,
missense, nonsense, frameshift …).

Files (in the mapping folder): reference_consensus.fasta, variants.vcf, variants.tsv, variants.xlsx.
"""
from __future__ import annotations

import bisect
import gzip
import io
import re
import subprocess
import urllib.parse
import urllib.request
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_aa):
    CODON[_b[_i // 16] + _b[(_i // 4) % 4] + _b[_i % 4]] = _a
CODON4 = dict(CODON, TGA="W")            # mitochondria / Mycoplasma (transl_table=4)
STARTS = {"ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA"}   # bacterial (table 11) start codons
COMP = str.maketrans("ACGTNacgtnRYKMSWBDHV", "TGCANtgcanYRMKSWVHDB")
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GT"): "K", frozenset("AC"): "M",
         frozenset("CG"): "S", frozenset("AT"): "W"}
XLSX_MAX = 50_000
COLS = ["contig", "position", "ref", "alt", "type", "depth", "alt_reads", "alt_freq", "status",
        "locus_tag", "gene", "product", "feature", "cds_position", "codon_change", "aa_change", "effect"]


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: Path) -> dict:
    op = gzip.open if str(path).endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0] if line[1:].split() else "", []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


# ── reference annotation ───────────────────────────────────────────────────────
def fetch_gff(ref: dict, timeout: int = 180) -> Path | None:
    """The GFF3 of the reference: beside a local FASTA, else NCBI (Datasets for GCF_/GCA_, the
    nucleotide viewer for NC_/NZ_/CP…), cached next to the genome."""
    p = Path(ref.get("path") or "")
    acc = re.sub(r"^(RS_|GB_)", "", ref.get("accession") or "")
    stem = re.sub(r"\.(fa|fasta|fna|fas)(\.gz)?$", "", p.name, flags=re.I)
    for cand in [p.with_name(stem + x) for x in (".gff3", ".gff", ".gff3.gz", ".gff.gz")]:
        if cand.exists() and cand.stat().st_size > 100:
            return cand
    if not p.parent.exists():
        return None
    out = p.parent / f"{stem}.gff3.gz"
    if out.exists() and out.stat().st_size > 100:
        return out
    data = None
    try:
        if re.match(r"^GC[AF]_\d+\.\d+$", acc):
            url = (f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
                   "?include_annotation_type=GENOME_GFF")
            req = urllib.request.Request(url, headers={"User-Agent": "NextGen-Amplicon"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                z = r.read(400_000_001)
            if len(z) > 400_000_000:
                return None
            with zipfile.ZipFile(io.BytesIO(z)) as zf:
                g = [n for n in zf.namelist() if n.endswith((".gff", ".gff3"))]
                data = zf.read(g[0]) if g else None
        elif p.name.startswith("nuccore_") and acc:
            url = ("https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?"
                   + urllib.parse.urlencode({"db": "nuccore", "report": "gff3", "id": acc, "retmode": "text"}))
            req = urllib.request.Request(url, headers={"User-Agent": "NextGen-Amplicon"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read(200_000_001)
    except Exception:
        return None
    if not data or not data.lstrip().startswith(b"##gff"):
        return None
    import os
    tmp = out.with_name(out.name + f".{os.getpid()}.tmp")
    try:
        with gzip.open(tmp, "wb") as fh:
            fh.write(data)
        tmp.replace(out)
    except OSError:                              # a read-only genome folder: annotate without caching
        tmp.unlink(missing_ok=True) if tmp.parent.exists() else None
        import tempfile
        t2 = Path(tempfile.mkdtemp(prefix="ngamp_gff_")) / out.name
        with gzip.open(t2, "wb") as fh:
            fh.write(data)
        return t2
    return out


def load_features(gff: Path | None) -> dict:
    """{contig: [features sorted by start]}; feature = {start, end, strand, type, segs, locus_tag,
    gene, product}. CDS segments sharing an ID are joined."""
    if not gff:
        return {}
    op = gzip.open if str(gff).endswith(".gz") else open
    genes, cds = {}, {}
    other = []
    try:
        with op(gff, "rt", errors="replace") as fh:
            for line in fh:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#") or not line.strip():
                    continue
                v = line.rstrip("\n").split("\t")
                if len(v) < 9:
                    continue
                at = dict(kv.split("=", 1) for kv in v[8].split(";") if "=" in kv)
                at = {k: urllib.parse.unquote(x) for k, x in at.items()}
                c, t, s, e, st = v[0], v[2], int(v[3]), int(v[4]), v[6]
                if t == "gene" or t == "pseudogene":
                    genes[at.get("ID", "")] = at
                elif t == "CDS":
                    key = (c, at.get("ID") or f"{s}-{e}")
                    f = cds.setdefault(key, {"contig": c, "strand": st, "type": "CDS", "segs": [], "at": at,
                                             "phases": []})
                    f["segs"].append((s, e))
                    f["phases"].append(int(v[7]) if v[7] in ("0", "1", "2") else 0)
                elif t in ("rRNA", "tRNA", "ncRNA", "tmRNA"):
                    other.append({"contig": c, "strand": st, "type": t, "segs": [(s, e)], "at": at})
    except (OSError, ValueError, EOFError):
        return {}
    out = defaultdict(list)
    for f in list(cds.values()) + other:
        at = f.pop("at")
        g = genes.get(at.get("Parent", ""), {})
        ph = f.pop("phases", [0])
        if len(f["segs"]) > 1 and f["segs"][-1][0] < f["segs"][0][0] and f["strand"] == "+":
            f["skip"] = True                     # wraps the origin of a circular replicon: not annotated
        order = sorted(range(len(f["segs"])), key=lambda i: f["segs"][i])
        f["segs"] = [f["segs"][i] for i in order]
        ph = [ph[i] for i in order] if len(ph) == len(order) else [0] * len(order)
        f["phase"] = (ph[0] if f["strand"] == "+" else ph[-1]) if ph else 0
        f["table"] = int(at.get("transl_table") or 11) if str(at.get("transl_table") or "11").isdigit() else 11
        f.update({"start": f["segs"][0][0], "end": f["segs"][-1][1],
                  "locus_tag": at.get("locus_tag") or g.get("locus_tag") or g.get("old_locus_tag") or "",
                  "gene": at.get("gene") or g.get("gene") or g.get("Name") or "",
                  "product": at.get("product") or g.get("description") or "",
                  "pseudo": "pseudo" in at or at.get("pseudo") == "true"})
        out[f["contig"]].append(f)
    for c in out:
        out[c] = sorted((f for f in out[c] if not f.get("skip")), key=lambda f: f["start"])
    return dict(out)


class Annotator:
    def __init__(self, feats: dict, ref: dict):
        self.f, self.ref = feats, ref
        self.starts = {c: [x["start"] for x in v] for c, v in feats.items()}
        self.maxlen = {c: min(200_000, max((x["end"] - x["start"] for x in v), default=0)) for c, v in feats.items()}
        self.snps = {}                           # (contig, pos) → alt of the called SNPs

    def at(self, contig: str, pos: int) -> dict | None:
        v = self.f.get(contig)
        if not v:
            return None
        i = bisect.bisect_right(self.starts[contig], pos)
        lo = bisect.bisect_left(self.starts[contig], pos - self.maxlen[contig])
        best = None
        for f in v[lo:i]:
            if f["start"] <= pos <= f["end"] and any(a <= pos <= b for a, b in f["segs"]):
                if best is None or (f["type"] == "CDS" and best["type"] != "CDS"):
                    best = f
        return best

    def cds_seq(self, f: dict) -> str:
        s = self.ref.get(f["contig"], "")
        seq = "".join(s[a - 1:b] for a, b in f["segs"])
        return rc(seq) if f["strand"] == "-" else seq

    def cds_index(self, f: dict, pos: int) -> int:
        """0-based position of reference base pos in the CDS (5'→3')."""
        off = 0
        for a, b in f["segs"]:
            if a <= pos <= b:
                off += pos - a
                break
            off += b - a + 1
        total = sum(b - a + 1 for a, b in f["segs"])
        return off if f["strand"] == "+" else total - 1 - off

    def genomic(self, f: dict, i: int) -> int:
        """Reference position of CDS offset i (0-based, 5'→3')."""
        total = sum(b - a + 1 for a, b in f["segs"])
        off = i if f["strand"] == "+" else total - 1 - i
        for a, b in f["segs"]:
            if off <= b - a:
                return a + off
            off -= b - a + 1
        return -1

    def annotate(self, v: dict) -> dict:
        pos = v["position"]
        f = self.at(v["contig"], pos)
        if f is None and v["type"] in ("INS", "DEL"):   # the anchor base sits just before the gene
            f = self.at(v["contig"], pos + 1)
            pos += 1
        if f is None:
            return {**v, "feature": "intergenic", "effect": "intergenic"}
        out = {**v, "locus_tag": f["locus_tag"], "gene": f["gene"], "product": f["product"],
               "feature": f["type"] + (" (pseudogene)" if f["pseudo"] else "")}
        if f["type"] != "CDS":
            out["effect"] = "non-coding gene"
            return out
        i = self.cds_index(f, pos)
        out["cds_position"] = i + 1
        ph = f.get("phase", 0)                    # a CDS cut at a contig end starts mid-codon
        if v["type"] in ("SNP", "mixed"):
            if i < ph:
                out["effect"] = "CDS (incomplete first codon)"
                return out
            seq = self.cds_seq(f)[ph:]
            i -= ph
            k = i // 3
            codon = seq[3 * k: 3 * k + 3]
            if len(codon) < 3:
                out["effect"] = "CDS (incomplete codon)"
                return out
            if v["alt"] not in "ACGT" or len(v["alt"]) != 1:
                out["effect"] = "ambiguous"
                return out
            nc = list(codon)                     # every called SNP of this codon together
            for j in range(3):
                g = self.genomic(f, ph + 3 * k + j)
                a = v["alt"] if g == v["position"] else self.snps.get((v["contig"], g))
                if a:
                    nc[j] = a if f["strand"] == "+" else a.translate(COMP)
            nc = "".join(nc)
            tab = CODON4 if f.get("table") == 4 else CODON
            a0, a1 = tab.get(codon, "X"), tab.get(nc, "X")
            out["codon_change"] = f"{codon}>{nc}"
            if k == 0 and ph == 0 and codon in STARTS:          # the start codon: ATG / GTG / TTG (table 11)
                a0 = "M"
                a1 = "M" if nc in STARTS else a1
                out["aa_change"] = f"M1{a1}"
                out["effect"] = "synonymous" if nc in STARTS else "start lost"
                return out
            out["aa_change"] = f"{a0}{k + 1}{a1}"
            out["effect"] = ("synonymous" if a0 == a1 else "nonsense (stop gained)" if a1 == "*" else
                             "stop lost" if a0 == "*" else "missense")
        else:
            d = abs(len(v["alt"]) - len(v["ref"]))
            out["effect"] = (f"in-frame {'insertion' if v['type'] == 'INS' else 'deletion'} ({d} bp)" if d % 3 == 0
                             else f"frameshift ({'+' if v['type'] == 'INS' else '-'}{d} bp)")
            out["aa_change"] = f"codon {i // 3 + 1}"
        return out


# ── calling: reads ─────────────────────────────────────────────────────────────
_START = re.compile(r"\^.")


def _parse_bases(b: str):
    """(base counts incl. 'REF', insertion counts, deletion counts) of one mpileup column."""
    cnt, ins, dels = Counter(), Counter(), Counter()
    i, n = 0, len(b)
    while i < n:
        ch = b[i]
        if ch == "^":
            i += 2
            continue
        if ch == "$":
            i += 1
            continue
        if ch in "+-":
            j = i + 1
            while j < n and b[j].isdigit():
                j += 1
            L = int(b[i + 1:j] or 0)
            (ins if ch == "+" else dels)[b[j:j + L].upper()] += 1
            i = j + L
            continue
        if ch in ".,":
            cnt["REF"] += 1
        elif ch in "*#":
            cnt["*"] += 1
        elif ch not in "<>":
            cnt[ch.upper()] += 1
        i += 1
    return cnt, ins, dels


def call_reads(samtools, bam: Path, ref_fa: Path, ref: dict, logf: Path, min_dp: int = 10,
               min_af: float = 0.8, mixed_af: float = 0.2, cons_dp: int = 5, base_q: int = 13) -> tuple[list, dict]:
    """(variants, consensus {contig: seq}) from the reads-vs-reference BAM (haploid). Where the reads
    disagree with the reference but no allele reaches a call, the consensus has N (no reference bias)."""
    cmd = [str(samtools.path), "mpileup", "-aa", "-A", "-B", "-Q", str(base_q), "-q", "20", "-d", "100000",
           "-f", str(ref_fa), str(bam)]
    variants, cons = [], defaultdict(list)
    skip = Counter()
    with open(logf, "a") as lf:
        lf.write("$ " + " ".join(cmd) + "\n")
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lf, text=True, env=samtools.env(),
                             bufsize=1 << 20)
        for line in p.stdout:
            v = line.split("\t", 6)
            if len(v) < 5:
                continue
            c, pos, rb, dp, b = v[0], int(v[1]), v[2].upper(), int(v[3]), v[4]
            out = cons[c]
            if skip[c] > 0:                       # bases removed by a called deletion
                skip[c] -= 1
                continue
            if dp < cons_dp:
                out.append("N")
                continue
            if "^" in b:
                b = _START.sub("", b)
            refn = b.count(".") + b.count(",")
            if "+" not in b and "-" not in b and refn >= dp * (1 - mixed_af):
                out.append(rb)
                continue
            cnt, ins, dels = _parse_bases(b)
            depth = sum(cnt.values()) or dp
            alt, n_alt = max(((k, x) for k, x in cnt.items() if k not in ("REF", "*", "N")),
                             key=lambda kv: kv[1], default=("", 0))
            base = rb
            if alt and depth >= min_dp:
                af = n_alt / depth
                if af >= min_af:
                    base = alt
                    variants.append({"contig": c, "position": pos, "ref": rb, "alt": alt, "type": "SNP",
                                     "depth": depth, "alt_reads": n_alt, "alt_freq": round(af, 3),
                                     "status": "PASS"})
                elif af >= mixed_af and cnt.get("REF", 0) / depth >= mixed_af:
                    base = IUPAC.get(frozenset(rb + alt), "N")
                    variants.append({"contig": c, "position": pos, "ref": rb, "alt": alt, "type": "mixed",
                                     "depth": depth, "alt_reads": n_alt, "alt_freq": round(af, 3),
                                     "status": "mixed site"})
                elif cnt.get("REF", 0) / depth < 1 - mixed_af:
                    base = "N"                   # the reads do not support the reference, nor one allele
            out.append(base)
            for kind, d in (("INS", ins), ("DEL", dels)):
                if not d or depth < min_dp:
                    continue
                seq, n_i = d.most_common(1)[0]
                if n_i / depth >= min_af and seq and "N" not in seq:
                    if kind == "INS":
                        out.append(seq)
                        variants.append({"contig": c, "position": pos, "ref": rb, "alt": rb + seq, "type": "INS",
                                         "depth": depth, "alt_reads": n_i, "alt_freq": round(n_i / depth, 3),
                                         "status": "PASS"})
                    else:
                        skip[c] = len(seq)
                        variants.append({"contig": c, "position": pos, "ref": rb + seq, "alt": rb, "type": "DEL",
                                         "depth": depth, "alt_reads": n_i, "alt_freq": round(n_i / depth, 3),
                                         "status": "PASS"})
        p.wait()
    if p.returncode != 0:
        raise RuntimeError(f"samtools mpileup failed (exit {p.returncode})")
    return variants, {c: "".join(v) for c, v in cons.items()}


# ── calling: assembly (PAF cs) ─────────────────────────────────────────────────
def call_paf(paf: Path, ref: dict) -> tuple[list, dict]:
    alns = []
    for line in paf.read_text().splitlines():
        v = line.split("\t")
        if len(v) < 12 or "tp:A:P" not in line:
            continue
        cs = next((x[5:] for x in v[12:] if x.startswith("cs:Z:")), "")
        if cs:
            alns.append((int(v[8]) - int(v[7]), v[5], int(v[7]), cs))
    alns.sort(key=lambda a: -a[0])
    covered = {c: bytearray(len(s)) for c, s in ref.items()}
    edits = defaultdict(dict)                       # contig → {0-based pos: (kind, data)}
    variants = []
    for _, c, ts, cs in alns:
        if c not in covered:
            continue
        cov, s, pos = covered[c], ref[c], ts
        region = []
        for op, val in re.findall(r"([:*+\-~])([0-9a-z]+)", cs):
            if op == ":":
                region.append((pos, pos + int(val)))
                pos += int(val)
            elif op == "*":
                if not cov[pos]:
                    edits[c][pos] = ("SNP", val[1].upper())
                    variants.append({"contig": c, "position": pos + 1, "ref": val[0].upper(),
                                     "alt": val[1].upper(), "type": "SNP", "status": "PASS"})
                region.append((pos, pos + 1))
                pos += 1
            elif op == "+":
                if pos > 0 and not cov[pos - 1]:
                    edits[c][("ins", pos - 1)] = ("INS", val.upper())
                    variants.append({"contig": c, "position": pos, "ref": s[pos - 1],
                                     "alt": s[pos - 1] + val.upper(), "type": "INS", "status": "PASS"})
            elif op == "-":
                L = len(val)
                if pos > 0 and not cov[pos]:
                    edits[c][("del", pos)] = ("DEL", L)
                    variants.append({"contig": c, "position": pos, "ref": s[pos - 1] + val.upper(),
                                     "alt": s[pos - 1], "type": "DEL", "status": "PASS"})
                region.append((pos, pos + L))
                pos += L
        for a, b in region:
            cov[a:b] = b"\x01" * (b - a)
    cons = {}
    for c, s in ref.items():
        cov, e, out, i = covered[c], edits.get(c, {}), [], 0
        while i < len(s):
            if ("del", i) in e:
                i += e[("del", i)][1]
                continue
            out.append((e[i][1] if i in e else s[i]) if cov[i] else "N")
            if ("ins", i) in e:
                out.append(e[("ins", i)][1])
            i += 1
        cons[c] = "".join(out)
    variants.sort(key=lambda v: (v["contig"], v["position"]))
    return variants, cons


# ── output ─────────────────────────────────────────────────────────────────────
def write_outputs(variants: list, cons: dict, ref: dict, outdir: Path, sample: str, acc: str,
                  mode: str) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / "reference_consensus.fasta", "w") as fh:
        for c, s in cons.items():
            fh.write(f">{c} consensus of {sample} on {acc} ({mode}; N = not covered)\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    with open(outdir / "variants.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##source=NextGen-Amplicon wgs_variants\n"
                 f"##reference={acc}\n")
        for c, s in ref.items():
            fh.write(f"##contig=<ID={c},length={len(s)}>\n")
        fh.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="SNP, INS, DEL or mixed">\n'
                 '##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
                 '##INFO=<ID=AF,Number=1,Type=Float,Description="Share of reads with the ALT allele">\n'
                 '##INFO=<ID=ANN,Number=1,Type=String,Description="gene|locus_tag|effect|aa_change">\n'
                 '##FILTER=<ID=mixed,Description="Second base at 20-80 % of the reads">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for v in variants:
            info = [f"TYPE={v['type']}"] + ([f"DP={v['depth']}", f"AF={v['alt_freq']}"] if v.get("depth") else [])
            ann = "|".join(str(v.get(k, "") or "").replace(";", ",").replace(" ", "_")
                           for k in ("gene", "locus_tag", "effect", "aa_change"))
            if ann.strip("|"):
                info.append("ANN=" + ann)
            fh.write(f"{v['contig']}\t{v['position']}\t.\t{v['ref']}\t{v['alt']}\t.\t"
                     f"{'PASS' if v['status'] == 'PASS' else 'mixed'}\t{';'.join(info)}\n")
    with open(outdir / "variants.tsv", "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for v in variants:
            fh.write("\t".join(str(v.get(k, "") if v.get(k) is not None else "") for k in COLS) + "\n")
    try:
        from openpyxl import Workbook
        wb = Workbook(write_only=True)           # streamed: 100k rows in a few MB of memory
        ws = wb.create_sheet("Variants")
        ws.append(COLS)
        for v in sorted(variants, key=_prio)[:XLSX_MAX]:
            ws.append([v.get(k, "") if v.get(k) is not None else "" for k in COLS])
        if len(variants) > XLSX_MAX:
            ws.append([f"… {len(variants) - XLSX_MAX:,} more variants (the lowest predicted effect) in variants.tsv"])
        wb.save(outdir / "variants.xlsx")
    except Exception:
        pass
    return summary(variants)


def summary(variants: list) -> dict:
    t = Counter(v["type"] for v in variants)
    eff = Counter(v.get("effect", "") for v in variants if v["type"] != "mixed")
    return {"snp": t.get("SNP", 0), "ins": t.get("INS", 0), "del": t.get("DEL", 0), "mixed": t.get("mixed", 0),
            "effects": dict(eff.most_common()),
            "top": [v for v in sorted(variants, key=_prio) if v["type"] != "mixed"][:40]}


_RANK = {"nonsense (stop gained)": 0, "start lost": 0, "stop lost": 1}


def _prio(v):
    e = v.get("effect", "")
    r = _RANK.get(e, 2 if e.startswith("frameshift") else 3 if e == "missense" else
                  4 if e.startswith("in-frame") else 6 if e == "synonymous" else 5)
    return (r, v["contig"], v["position"])


def run(mode: str, outdir: Path, ref: dict, ref_fa: Path, sample: str, logf: Path, samtools=None,
        bam: Path | None = None, paf: Path | None = None, min_dp: int = 10, min_af: float = 0.8,
        base_q: int = 13) -> dict:
    seqs = read_fasta(ref_fa)
    if mode == "reads":
        variants, cons = call_reads(samtools, bam, ref_fa, ref, logf, min_dp=min_dp, min_af=min_af, base_q=base_q)
        for c, s in seqs.items():               # contigs without any read
            cons.setdefault(c, "N" * len(s))
    else:
        variants, cons = call_paf(paf, seqs)
    gff = fetch_gff(ref)
    feats = load_features(gff)
    if feats:
        an = Annotator(feats, seqs)
        an.snps = {(v["contig"], v["position"]): v["alt"] for v in variants if v["type"] == "SNP"}
        variants = [an.annotate(v) for v in variants]
    s = write_outputs(variants, cons, seqs, outdir, sample, ref.get("accession", ""), mode)
    s.update({"annotated": bool(feats), "gff": Path(gff).name if gff else "",
              "consensus_N": sum(x.count("N") for x in cons.values()),
              "consensus_len": sum(len(x) for x in cons.values()), "mode": mode,
              "min_dp": min_dp if mode == "reads" else None, "min_af": min_af if mode == "reads" else None})
    return s
