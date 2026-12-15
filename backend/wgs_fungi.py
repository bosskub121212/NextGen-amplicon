#!/usr/bin/env python3
"""Fungal isolates in the WGS pipeline (ont_wgs_pipeline.py --kingdom fungi).

What changes from bacteria:
  species      ITS cut from the assembly's rDNA (barrnap --kingdom euk: 18S … 5.8S … 28S),
               BLAST against NCBI ITS RefSeq (type / reference material; local database, else
               UNITE, else NCBI web BLAST) → genus / species; then skani ANI against the fungal
               type-material genomes of that genus (wgs_taxonomy.typestrain_analysis, ANIb
               left out: 30-60 Mb genomes) and a genome tree
  completeness compleasm (BUSCO fungi_odb10 or a narrower lineage) instead of CheckM2;
               duplicated BUSCOs and bacterial k-mers (GTDB sketch, when installed) for
               contamination
  genes        AUGUSTUS with the species model closest to the genus, run on contig chunks in
               parallel, instead of Bakta
  replicons    a circular 15-250 kb contig = mitochondrial genome (putative); no plasmid calls
  skipped      MLST, AMRFinderPlus, VFDB, PlasmidFinder, MOB-suite, CARD, COG, CGView — they
               describe bacteria
"""
from __future__ import annotations

import re
import shutil
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

H = None          # ont_wgs_pipeline, bound by bind()


def bind(module):
    global H
    H = module


# ── rDNA and ITS ──────────────────────────────────────────────────────────────
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rdna_features(asm: Path, out_gff: Path, threads: int, logf: Path) -> list[dict]:
    br = H.find_tool("barrnap")
    if not br:
        H.warn("barrnap not installed — rDNA / ITS extraction skipped")
        return []
    # barrnap 0.9 calls the eukaryote models "euk"; barrnap 1.x has "fun" (fungi) instead
    if not any(H.run(br, ["--kingdom", k, "--threads", threads, asm], logf, stdout_to=out_gff,
                     quiet_ok=True) == 0 for k in ("fun", "euk")):
        H.warn(f"barrnap (eukaryote / fungal mode) failed — see {logf.name}")
        return []
    feats = []
    for line in out_gff.read_text().splitlines():
        if line.startswith("#"):
            continue
        v = line.split("\t")
        if len(v) >= 9:
            nm = re.search(r"Name=([^;]+)", v[8])
            feats.append({"contig": v[0], "start": int(v[3]), "end": int(v[4]), "strand": v[6],
                          "name": nm.group(1) if nm else "", "partial": "partial" in v[8].lower()})
    return feats


def extract_its(feats: list[dict], seqs: dict, S: str, flank: int = 60) -> list[tuple[str, str]]:
    """ITS1-5.8S-ITS2 between the end of each 18S and the start of the next 28S on the same
    contig and strand (with a little of both, as ITS references carry); where 18S / 28S were
    not found, 350 bp either side of a 5.8S gene. Identical copies (a collapsed rDNA array)
    are kept once."""
    out, seen = [], set()
    by = {}
    for f in feats:
        by.setdefault((f["contig"], f["strand"]), []).append(f)
    used58 = set()
    for (ctg, strand), fs in by.items():
        cs = seqs.get(ctg, "")
        s18 = [f for f in fs if f["name"].startswith("18S")]
        s28 = [f for f in fs if f["name"].startswith("28S")]
        s58 = [f for f in fs if f["name"].startswith("5_8S") or f["name"].startswith("5.8S")]
        for a in s18:
            if strand == "+":
                nxt = [b for b in s28 if 0 < b["start"] - a["end"] < 3000]
                b = min(nxt, key=lambda x: x["start"], default=None)
                if b:
                    lo, hi = max(1, a["end"] - flank), min(len(cs), b["start"] + flank)
            else:
                nxt = [b for b in s28 if 0 < a["start"] - b["end"] < 3000]
                b = max(nxt, key=lambda x: x["end"], default=None)
                if b:
                    lo, hi = max(1, b["end"] - flank), min(len(cs), a["start"] + flank)
            if not b:
                continue
            sq = cs[lo - 1:hi]
            if strand == "-":
                sq = sq.translate(COMP)[::-1]
            for m in s58:
                if lo <= m["start"] <= hi:
                    used58.add((ctg, m["start"]))
            if sq and sq not in seen:
                seen.add(sq)
                out.append((f"{S}_ITS_{len(out) + 1} {ctg}:{lo}-{hi}({strand}) len={len(sq)}", sq))
        for m in s58:
            if (ctg, m["start"]) in used58:
                continue
            lo, hi = max(1, m["start"] - 350), min(len(cs), m["end"] + 350)
            sq = cs[lo - 1:hi]
            if strand == "-":
                sq = sq.translate(COMP)[::-1]
            if sq and sq not in seen:
                seen.add(sq)
                out.append((f"{S}_ITS_{len(out) + 1} {ctg}:{lo}-{hi}({strand}) len={len(sq)} (around 5.8S)", sq))
    return out


def its_database(dbp: dict, db_root: Path) -> tuple[str, str]:
    """('local:<db>' | 'web:ITS_RefSeq_Fungi', label). NCBI ITS RefSeq (setup_wgs.sh downloads
    the BLAST database), else a UNITE FASTA of the amplicon pipelines, else NCBI web BLAST."""
    cands = [dbp.get("its_refseq", ""), str(db_root / "its_refseq" / "ITS_RefSeq_Fungi")]
    for c in cands:
        if c and any(Path(c + x).exists() for x in (".nsq", ".nal", ".00.nsq", ".ndb")):
            return f"local:{c}", "NCBI ITS RefSeq (fungal type and reference material), local"
    for k, v in dbp.items():
        if k.lower().startswith("unite") and v and Path(v).is_file() and \
                re.search(r"\.(fa|fasta|fas|fna)(\.gz)?$", v, re.I) and not v.endswith(".gz"):
            return f"local:{v}", f"UNITE ({Path(v).name}), local"
    return "web:ITS_RefSeq_Fungi", "NCBI ITS RefSeq (fungal type and reference material), NCBI web BLAST"


def classify_its(its: list[tuple[str, str]], dbp: dict, db_root: Path, work: Path, threads: int) -> dict:
    """BLAST every ITS copy; hits and the call (ITS thresholds, Vu et al. 2019)."""
    import sanger_pipeline as SP
    if not its:
        return {}
    mode, label = its_database(dbp, db_root)
    work.mkdir(parents=True, exist_ok=True)
    fasta = "".join(f">{n.split()[0]}\n{s}\n" for n, s in its)
    P = dict(SP.DEFAULTS, MAX_BLAST_HITS=50, EVALUE=1e-20)
    try:
        if mode.startswith("local:"):
            xml = SP.local_blast(fasta, mode[6:], P, work, threads)
        else:
            xml = SP.web_blast(fasta, mode[4:], P, work, max_wait=1800)
    except Exception as e:
        H.warn(f"ITS BLAST failed ({label}): {e}")
        return {"db": label, "error": str(e)}
    parsed = SP.parse_blast_xml(xml)
    copies = []
    for n, s in its:
        qid = n.split()[0]
        hits = (parsed.get(qid) or {}).get("hits", [])
        for h in hits:                       # UNITE titles: …|k__Fungi;…;s__Aspergillus_niger
            m = re.search(r"s__([A-Za-z]+_[^;|]+)", h["title"])
            if m:
                h["species"] = m.group(1).replace("_", " ")
        idn = SP.identify(hits, P, "ITS")
        copies.append({"id": qid, "location": n.split(" ", 1)[1] if " " in n else "", "length": len(s),
                       "hits": hits[:15], "identification": {k: v for k, v in idn.items() if k != "top"},
                       "top": idn.get("top")})
    best = max(copies, key=lambda c: ((c["top"] or {}).get("bitscore", 0)), default=None)
    return {"db": label, "copies": copies, "best": best}


# ── D1/D2 of the LSU (28S) rDNA: the second yeast barcode (Kurtzman & Robnett 1998) ─────────
D1D2_LEN = 650          # NL1 … NL4: the first ~600 bp of the 28S gene


def extract_d1d2(feats: list[dict], seqs: dict, S: str, length: int = D1D2_LEN) -> list[tuple[str, str]]:
    """The 5' end of every 28S gene barrnap found (D1/D2 domains), as the gene reads; identical copies once.
    A 28S cut short at its 3' end gives what is there (≥ 300 bp); one cut at its 5' end is skipped."""
    out, seen = [], set()
    for f in feats:
        if not f["name"].startswith("28S"):
            continue
        cs = seqs.get(f["contig"], "")
        # a 28S cut off at its 5' end by the contig edge has lost D1/D2: an inner piece is not it
        if (f["strand"] == "+" and f["start"] <= 3) or (f["strand"] == "-" and f["end"] >= len(cs) - 2):
            continue
        if f["strand"] == "+":
            lo, hi = f["start"], min(f["end"], f["start"] + length - 1)
            sq = cs[lo - 1:hi]
        else:
            lo, hi = max(f["start"], f["end"] - length + 1), f["end"]
            sq = cs[lo - 1:hi].translate(COMP)[::-1]
        if len(sq) >= 300 and sq not in seen:
            seen.add(sq)
            out.append((f"{S}_D1D2_{len(out) + 1} {f['contig']}:{lo}-{hi}({f['strand']}) len={len(sq)}", sq))
    return out


LSU_DB = "28S_fungal_sequences"
LSU_LABEL = "NCBI 28S rRNA (LSU) of fungal type and reference material (RefSeq Targeted Loci)"


def lsu_database(dbp: dict, db_root: Path) -> tuple[str, str]:
    """v2.67.1: NCBI's fungal 28S RefSeq (type / reference material, NG_ accessions). The older
    LSU_eukaryote_rRNA set is not used: it is not type material, and W_anomalus' best hit there was
    W. sydowiorum (97.8 %) where the type-material set has Hansenula anomala NG_057174 (99.7 %)."""
    for c in (dbp.get("lsu_fungi", ""), str(db_root / "lsu_fungi" / LSU_DB)):
        if c and any(Path(c + x).exists() for x in (".nsq", ".nal", ".00.nsq", ".ndb")):
            return f"local:{c}", f"{LSU_LABEL}, local"
    return f"web:{LSU_DB}", f"{LSU_LABEL}, NCBI web BLAST"


def classify_lsu(d1d2: list[tuple[str, str]], dbp: dict, db_root: Path, work: Path, threads: int) -> dict:
    """BLAST the D1/D2 copies; ≥ 99 % identity is the same species for yeasts (≤ 1 % substitutions,
    Kurtzman & Robnett 1998)."""
    import sanger_pipeline as SP
    if not d1d2:
        return {}
    mode, label = lsu_database(dbp, db_root)
    work.mkdir(parents=True, exist_ok=True)
    fasta = "".join(f">{n.split()[0]}\n{s}\n" for n, s in d1d2)
    P = dict(SP.DEFAULTS, MAX_BLAST_HITS=30, EVALUE=1e-20)
    try:
        xml = (SP.local_blast(fasta, mode[6:], P, work, threads) if mode.startswith("local:")
               else SP.web_blast(fasta, mode[4:], P, work, max_wait=1800))
    except Exception as e:
        H.warn(f"D1/D2 (LSU) BLAST failed ({label}): {e}")
        return {"db": label, "error": str(e)}
    parsed = SP.parse_blast_xml(xml)
    copies = []
    for n, s in d1d2:
        qid = n.split()[0]
        hits = (parsed.get(qid) or {}).get("hits", [])
        idn = SP.identify(hits, P, "LSU")
        copies.append({"id": qid, "location": n.split(" ", 1)[1] if " " in n else "", "length": len(s),
                       "hits": hits[:15], "identification": {k: v for k, v in idn.items() if k != "top"},
                       "top": idn.get("top")})
    best = max(copies, key=lambda c: ((c["top"] or {}).get("bitscore", 0)), default=None)
    return {"db": label, "copies": copies, "best": best}


# ── completeness: compleasm (BUSCO) ───────────────────────────────────────────
PHYLUM_LINEAGES = {"Ascomycota": "ascomycota", "Basidiomycota": "basidiomycota", "Mucoromycota": "mucoromycota",
                   "Microsporidia": "microsporidia", "Chytridiomycota": "chytridiomycota"}


def phylum_lineage(genus: str) -> str:
    """The BUSCO lineage of the genus' phylum (NCBI Taxonomy), '' when unknown / offline."""
    try:
        import taxsyn
        return PHYLUM_LINEAGES.get(taxsyn.lineage(genus).get("phylum", ""), "")
    except Exception:
        return ""


def run_compleasm_protein(faa: Path, out: Path, lineage: str, threads: int, lib: Path, logf: Path) -> dict:
    """BUSCO on the predicted proteins (compleasm protein: hmmsearch) — the proteome's completeness."""
    cm = H.find_tool("compleasm")
    if not cm or not Path(faa).exists():
        return {}
    lib.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    lin = re.sub(r"_odb\d+$", "", lineage or "") or "fungi"
    if H.run(cm, ["protein", "-p", faa, "-o", out, "-l", lin, "-t", max(1, int(threads)), "-L", lib],
             logf, timeout=12 * 3600, quiet_ok=True) != 0:
        H.warn(f"compleasm protein mode ({lin}) failed — see {logf.name}")
        return {}
    summ = next(iter(sorted(out.rglob("summary.txt"))), None)
    if not summ:
        return {}
    txt = summ.read_text()
    m = re.search(r"##\s*lineage:\s*(\S+)", txt)          # protein mode leaves no <lineage>_odbNN folder
    res = parse_compleasm_summary(txt, m.group(1) if m else lin)
    res["mode"] = "proteins"
    return res
def run_compleasm(asm: Path, out: Path, lineage: str, threads: int, lib: Path, logf: Path) -> dict:
    """BUSCO completeness with compleasm (miniprot + hmmsearch; BUSCO-compatible numbers)."""
    cm = H.find_tool("compleasm")
    if not cm:
        H.warn("compleasm not installed (setup_wgs.sh: ngamp-fungi) — BUSCO completeness skipped")
        return {}
    lib.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    lin = re.sub(r"_odb\d+$", "", lineage or "") or "fungi"
    if H.run(cm, ["run", "-a", asm, "-o", out, "-l", lin, "-t", max(1, int(threads)), "-L", lib],
             logf, timeout=12 * 3600) != 0:
        H.warn(f"compleasm failed — see {logf.name}")
        return {}
    summ = next(iter(sorted(out.rglob("summary.txt"))), None)
    if not summ:
        return {}
    used = next((d.name for d in sorted(out.iterdir()) if d.is_dir() and re.match(r".+_odb\d+$", d.name)), "")
    res = parse_compleasm_summary(summ.read_text(), used or lin)
    shutil.copy(summ, out / "busco_summary.txt") if summ.parent != out else None
    return res


def parse_compleasm_summary(text: str, lineage: str) -> dict:
    """compleasm summary.txt ('S:93.20%, 2072' … 'N:2137') → percentages, counts, complete."""
    res = {"tool": "compleasm", "lineage": lineage}
    for line in text.splitlines():
        m = re.match(r"\s*([SDFIMN]):\s*([\d.]+)%?\s*,?\s*(\d+)?", line)
        if m:
            k = {"S": "single", "D": "duplicated", "F": "fragmented", "I": "incomplete",
                 "M": "missing", "N": "n"}[m.group(1)]
            if k == "n":
                res["n"] = int(float(m.group(2)))
            else:
                res[k] = float(m.group(2))
                if m.group(3):
                    res[k + "_n"] = int(m.group(3))
    if "single" in res:
        res["complete"] = round(res.get("single", 0) + res.get("duplicated", 0), 2)
    return res


# ── genes: AUGUSTUS ───────────────────────────────────────────────────────────
AUGUSTUS_MODELS = [  # genus (or genus prefix) → AUGUSTUS species model
    ("Saccharomyces", "saccharomyces_cerevisiae_S288C"), ("Candida", "candida_albicans"),
    ("Nakaseomyces", "saccharomyces_cerevisiae_S288C"), ("Meyerozyma", "pichia_stipitis"),
    ("Pichia", "pichia_stipitis"), ("Scheffersomyces", "pichia_stipitis"), ("Kluyveromyces", "kluyveromyces_lactis"),
    ("Debaryomyces", "debaryomyces_hansenii"), ("Lodderomyces", "lodderomyces_elongisporus"),
    ("Yarrowia", "yarrowia_lipolytica"), ("Schizosaccharomyces", "schizosaccharomyces_pombe"),
    ("Aspergillus", "aspergillus_nidulans"), ("Penicillium", "aspergillus_nidulans"),
    ("Talaromyces", "aspergillus_nidulans"), ("Paecilomyces", "aspergillus_nidulans"),
    ("Fusarium", "fusarium_graminearum"), ("Trichoderma", "fusarium_graminearum"),
    ("Neurospora", "neurospora_crassa"), ("Magnaporthe", "magnaporthe_grisea"),
    ("Pyricularia", "magnaporthe_grisea"), ("Botrytis", "botrytis_cinerea"), ("Sclerotinia", "botrytis_cinerea"),
    ("Chaetomium", "chaetomium_globosum"), ("Verticillium", "verticillium_longisporum1"),
    ("Cryptococcus", "cryptococcus_neoformans_neoformans_B"), ("Ustilago", "ustilago_maydis"),
    ("Coprinopsis", "coprinus_cinereus"), ("Coprinus", "coprinus_cinereus"), ("Laccaria", "laccaria_bicolor"),
    ("Phanerochaete", "phanerochaete_chrysosporium"), ("Schizophyllum", "schizophyllum_commune"),
    ("Pleurotus", "coprinus_cinereus"), ("Ganoderma", "phanerochaete_chrysosporium"),
    ("Rhizopus", "rhizopus_oryzae"), ("Mucor", "rhizopus_oryzae"), ("Encephalitozoon", "encephalitozoon_cuniculi_GB"),
    # Tremellomycetes yeasts (Trichosporonales, Tremellales): Cryptococcus is the closest model (v2.67.1)
    ("Vanrija", "cryptococcus_neoformans_neoformans_B"), ("Trichosporon", "cryptococcus_neoformans_neoformans_B"),
    ("Cutaneotrichosporon", "cryptococcus_neoformans_neoformans_B"),
    ("Apiotrichum", "cryptococcus_neoformans_neoformans_B"), ("Papiliotrema", "cryptococcus_neoformans_neoformans_B"),
    ("Naganishia", "cryptococcus_neoformans_neoformans_B"),
]
YEAST_GENERA = {"Saccharomyces", "Candida", "Pichia", "Kluyveromyces", "Debaryomyces", "Yarrowia",
                "Schizosaccharomyces", "Meyerozyma", "Lodderomyces", "Nakaseomyces", "Torulaspora",
                "Zygosaccharomyces", "Hanseniaspora", "Wickerhamomyces", "Kodamaea", "Clavispora",
                "Issatchenkia", "Rhodotorula", "Cyberlindnera", "Starmerella", "Metschnikowia", "Hansenula",
                "Ogataea", "Kazachstania", "Lachancea", "Millerozyma", "Barnettozyma"}
BASIDIO_GENERA = {"Cryptococcus", "Ustilago", "Coprinopsis", "Coprinus", "Laccaria", "Phanerochaete",
                  "Schizophyllum", "Pleurotus", "Ganoderma", "Trametes", "Agaricus", "Lentinula",
                  "Rhodotorula", "Malassezia", "Trichosporon", "Puccinia"}


def augustus_models() -> set:
    au = H.find_tool("augustus")
    if not au:
        return set()
    cands = []
    import os
    if os.environ.get("AUGUSTUS_CONFIG_PATH"):
        cands.append(Path(os.environ["AUGUSTUS_CONFIG_PATH"]))
    root = au.bindir.parent
    cands += [root / "config", *sorted(root.glob("share/augustus*/config"))]
    for c in cands:
        if (c / "species").is_dir():
            return {p.name for p in (c / "species").iterdir() if p.is_dir()}
    return set()


# v2.67.1: the model by the genus' place in NCBI Taxonomy when the genus is not in the table — a yeast
# genome predicted with the Aspergillus model gave 578 genes (W. anomalus, 20 Mb; proteome BUSCO 1.6 %).
# (rank, name, model, why) — first match wins, narrowest ranks first.
LINEAGE_MODELS = [
    ("order", "Serinales", "pichia_stipitis", "CTG-clade yeast (Serinales)"),
    ("subphylum", "Saccharomycotina", "saccharomyces_cerevisiae_S288C", "budding yeast (Saccharomycotina)"),
    ("class", "Schizosaccharomycetes", "schizosaccharomyces_pombe", "fission yeast"),
    ("class", "Tremellomycetes", "cryptococcus_neoformans_neoformans_B", "Tremellomycetes (closest: Cryptococcus)"),
    ("subphylum", "Ustilaginomycotina", "ustilago_maydis", "Ustilaginomycotina (closest: Ustilago)"),
    ("class", "Agaricomycetes", "coprinus_cinereus", "mushroom-forming basidiomycete (Agaricomycetes)"),
    ("order", "Hypocreales", "fusarium_graminearum", "Hypocreales (closest: Fusarium)"),
    ("order", "Sordariales", "neurospora_crassa", "Sordariales (closest: Neurospora)"),
    ("order", "Magnaporthales", "magnaporthe_grisea", "Magnaporthales (closest: Magnaporthe)"),
    ("class", "Leotiomycetes", "botrytis_cinerea", "Leotiomycetes (closest: Botrytis)"),
    ("class", "Eurotiomycetes", "aspergillus_nidulans", "Eurotiomycetes (closest: Aspergillus)"),
    ("phylum", "Mucoromycota", "rhizopus_oryzae", "Mucoromycota (closest: Rhizopus)"),
    ("phylum", "Basidiomycota", "coprinus_cinereus", "generic basidiomycete model"),
    ("phylum", "Ascomycota", "aspergillus_nidulans", "generic filamentous-ascomycete model"),
]


def _lineage(genus: str) -> dict:
    try:
        import taxsyn
        return taxsyn.lineage(genus) or {}
    except Exception:
        return {}


def pick_model(genus: str, models: set, wanted: str = "", lineage: dict | None = None) -> tuple[str, str]:
    """(model, why) — the setting, else the genus table, else the genus' lineage (NCBI Taxonomy: order,
    class, subphylum, phylum), else the yeast / basidiomycete genus lists, else a filamentous model."""
    if wanted and wanted != "auto":
        return wanted, "set for the run"
    g = (genus or "").strip()
    ok = (lambda m: not models or m in models)
    for gg, m in AUGUSTUS_MODELS:
        if g.startswith(gg) and ok(m):
            return m, f"model for {gg}" if gg == g else f"closest model ({gg})"
    lin = lineage if lineage is not None else (_lineage(g) if g else {})
    for rank, name, m, why in LINEAGE_MODELS:
        if lin.get(rank) == name and ok(m):
            return m, why
    if g in YEAST_GENERA:
        return "saccharomyces_cerevisiae_S288C", "generic yeast model"
    if g in BASIDIO_GENERA:
        return "coprinus_cinereus", "generic basidiomycete model"
    return "aspergillus_nidulans", "generic filamentous-fungus model"


def gene_warning(genes: dict, asm_bp: int, busco_sets: list) -> str:
    """A note when the gene prediction looks wrong for the genome: < 150 genes per Mb (fungi: ~250-500)
    or the proteome's BUSCO ≥ 20 points below the assembly's on the same set."""
    if not genes or not genes.get("genes"):
        return ""
    why = []
    per_mb = genes["genes"] / max(asm_bp / 1e6, 0.001)
    if asm_bp >= 2_000_000 and per_mb < 150:
        why.append(f"{genes['genes']:,} genes in {asm_bp / 1e6:.1f} Mb ({per_mb:.0f} per Mb; fungal genomes have "
                   "about 250–500)")
    by = {}
    for b in busco_sets or []:
        by.setdefault(b.get("lineage"), {})["p" if str(b.get("mode")) == "proteins" else "g"] = b.get("complete")
    for lin, d in by.items():
        if d.get("g") is not None and d.get("p") is not None and d["g"] - d["p"] >= 20:
            why.append(f"BUSCO {lin}: {d['p']:.1f} % on the proteins vs {d['g']:.1f} % on the assembly")
            break
    if genes.get("chunks_failed"):
        why.append(f"AUGUSTUS failed on {genes['chunks_failed']} of {genes.get('chunks', '?')} parts of the assembly")
    if not why:
        return ""
    return ("The gene prediction looks incomplete (" + "; ".join(why) + f"). The AUGUSTUS model "
            f"{genes.get('model', '')} may not suit this genome: run again with a closer AUGUSTUS model set.")


def run_augustus(asm: Path, out: Path, model: str, threads: int, logf: Path, S: str) -> dict:
    """Ab initio genes on contig chunks in parallel; GFF3 + proteins."""
    au = H.find_tool("augustus")
    if not au:
        H.warn("AUGUSTUS not installed (setup_wgs.sh: ngamp-fungi) — gene prediction skipped")
        return {}
    out.mkdir(parents=True, exist_ok=True)
    recs = [(n.split()[0], s) for n, s in H.read_fasta(asm)]
    recs = [r for r in recs if len(r[1]) >= 2000]
    nch = max(1, min(int(threads), 16, len(recs)))
    bins = [[] for _ in range(nch)]
    load = [0] * nch
    for n, s in sorted(recs, key=lambda r: -len(r[1])):
        i = load.index(min(load))
        bins[i].append((n, s))
        load[i] += len(s)
    tmp = out / "chunks"
    tmp.mkdir(exist_ok=True)

    def one(i):
        fa, gff = tmp / f"c{i}.fa", tmp / f"c{i}.gff"
        H.write_fasta(fa, bins[i])
        rc = H.run(au, [f"--species={model}", "--gff3=on", "--protein=on", "--uniqueGeneId=true",
                        "--genemodel=partial", fa], logf, stdout_to=gff, timeout=24 * 3600, quiet_ok=True)
        return rc, gff
    with ThreadPoolExecutor(max_workers=nch) as ex:
        done = list(ex.map(one, range(nch)))
    if all(rc != 0 for rc, _ in done):
        H.warn(f"AUGUSTUS failed (model {model}) — see {logf.name}")
        return {}
    failed = sum(1 for rc, _ in done if rc != 0)
    if failed:
        H.warn(f"AUGUSTUS failed on {failed} of {nch} parts of the assembly — their genes are missing; see {logf.name}")
    gff_out, faa = out / f"{S}_augustus.gff3", out / f"{S}_proteins.faa"
    genes, cds_len, prot = 0, [], []
    with open(gff_out, "w") as g:
        g.write("##gff-version 3\n")
        for rc, gff in done:
            if rc != 0 or not gff.exists():
                continue
            cur, collecting, pid = [], False, ""
            for line in open(gff):
                if line.startswith("# start gene"):
                    pid = line.split()[-1]
                if line.startswith("# protein sequence = ["):
                    collecting, cur = True, [line.split("[", 1)[1]]
                elif collecting and line.startswith("# "):
                    cur.append(line[2:])
                if collecting and "]" in line:
                    p = "".join(cur).replace("]", "").replace("\n", "").replace(" ", "").strip()
                    prot.append((f"{pid}.t1", p))
                    collecting = False
                if line.startswith("#"):
                    continue
                v = line.rstrip("\n").split("\t")
                if len(v) >= 9:
                    g.write(line)
                    if v[2] == "gene":
                        genes += 1
                    elif v[2] == "CDS":
                        cds_len.append(int(v[4]) - int(v[3]) + 1)
    H.write_fasta(faa, prot)
    shutil.rmtree(tmp, ignore_errors=True)
    plen = [len(p) for _, p in prot]
    exons = len(cds_len)
    return {"tool": "AUGUSTUS", "model": model, "genes": genes, "proteins": len(prot),
            "chunks": nch, "chunks_failed": failed,
            "mean_protein_length": round(sum(plen) / len(plen), 1) if plen else 0,
            "exons_per_gene": round(exons / genes, 2) if genes else 0,
            "coding_bp": sum(cds_len),
            "files": {"gff3": str(gff_out), "faa": str(faa)}}


# ── replicons and contamination ───────────────────────────────────────────────
def classify_contigs_fungi(contigs: list[dict]) -> None:
    """No chromosomes / plasmids from an assembly alone: contigs stay contigs, except the
    mitochondrial genome — a 15-250 kb contig, circular (or named so), and AT-rich: fungal
    mtDNA runs well below the nuclear GC (S. cerevisiae 17 % vs 38 %). Size and circularity
    alone also catch small nuclear chromosomes (yeast chromosome I, 230 kb, 'complete')."""
    tot = sum(c.get("length", 0) for c in contigs) or 1
    mean_gc = sum(float(c.get("gc") or 0) * c.get("length", 0) for c in contigs) / tot
    for c in contigs:
        c["type"] = "contig"
        gc = c.get("gc")
        low = gc is not None and float(gc) <= mean_gc - 5
        named = "mito" in str(c.get("contig", "")).lower()
        if 15_000 <= c["length"] <= 250_000 and (named or (c.get("circular") and low)):
            c["type"] = "mitochondrial (putative)"


def bacterial_share(sm_hits: list[dict]) -> float:
    """% of the assembly's k-mers explained by GTDB (bacteria / archaea) genomes."""
    return round(sum(float(h.get("f_query") or 0) for h in sm_hits), 2)
