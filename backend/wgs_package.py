"""wgs_package.py — one ONT-WGS sample as the lab delivers it.

    build_package(result_dir, sample, out_dir) -> manifest

out_dir/<sample>/ gets eight numbered folders (the lab's layout) holding that sample's
result files, plus tables the app derives from them:

    1.QcReads            read_statistics.tsv (before / after filtering); Illumina: fastp report + table
    2.Assembly           assembly FASTA + graph + Flye info, assembly_statistics.tsv (QUAST-style),
                         QUAST/ (report + Icarus), Other_assembler/ (Unicycler comparison)
    3.Completeness       CheckM2 quality report (fungi: BUSCO genes, compleasm)
    4.Taxonomy           identification.tsv, Contig-based Taxonomy/, 16S/, MLST/, Phylogeny/,
                         Read-based Taxonomy/ (readtax.py), TYGS/ (tygs.py) when present
    5.ANI                type-strain ANIb / ANIm / TETRA, skani to the closest genome, ANI matrix
    6.Annotation         Bakta outputs, COG/ (COGclassifier), Genome map/ (CGView PNG / SVG)
    7.AMR                AMRFinderPlus, CARD, VFDB, PlasmidFinder, MOB-suite
    8.readsMappingToRef  reads / assembly vs the closest reference genome

Tool logs and pipeline internals never go in. A folder whose step produced nothing gets
NOT_AVAILABLE.txt. Large files are hard-linked when possible, never read into memory.
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
from pathlib import Path

FOLDERS = ["1.QcReads", "2.Assembly", "3.Completeness", "4.Taxonomy", "5.ANI", "6.Annotation", "7.AMR",
           "8.readsMappingToRef"]


def safe(name: str) -> str:
    # \w misses Thai vowel / tone marks (ก้อง and ก่อง would both become ก_อง): keep the Thai block
    return re.sub(r"[^\w\u0E00-\u0E7F.\-]+", "_", name).strip("_.") or "sample"


def _fasta_lengths(path: Path) -> tuple[list[int], int]:
    lens, gc, cur = [], 0, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    lens.append(cur)
                cur = 0
                continue
            s = line.strip().upper()
            cur += len(s)
            gc += s.count("G") + s.count("C")
    if cur:
        lens.append(cur)
    return lens, gc


def assembly_stats(fasta: Path) -> list[tuple[str, object]]:
    """QUAST-style 'statistics without reference' of an assembly FASTA."""
    lens, gc = _fasta_lengths(Path(fasta))
    lens.sort(reverse=True)
    tot = sum(lens)
    rows: list[tuple[str, object]] = [("# contigs", len(lens))]
    for t in (0, 1000, 5000, 10000, 25000, 50000):
        rows.append((f"# contigs (>= {t} bp)", sum(1 for L in lens if L >= t)))
    rows += [("Largest contig", lens[0] if lens else 0), ("Total length", tot)]
    for t in (0, 1000, 5000, 10000, 25000, 50000):
        rows.append((f"Total length (>= {t} bp)", sum(L for L in lens if L >= t)))

    def nx(f):
        acc = 0
        for i, L in enumerate(lens, 1):
            acc += L
            if acc >= f * tot:
                return L, i
        return 0, 0
    n50, l50 = nx(0.5)
    n90, l90 = nx(0.9)
    aun = round(sum(L * L for L in lens) / tot) if tot else 0
    rows += [("N50", n50), ("N90", n90), ("auN", aun), ("L50", l50), ("L90", l90),
             ("GC (%)", round(100 * gc / tot, 2) if tot else 0.0)]
    return rows


def _put(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def _tsv(path: Path, head: list[str], rows: list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(head)
        w.writerows(rows)


def _is_internal(p: Path) -> bool:
    n = p.name
    return n.endswith(".log") or n.startswith(".done") or n.startswith("log_")


_STATE_FILES = {"state.json", "tygs.json"}


def _copy_tree(src: Path, dst: Path) -> None:
    for f in sorted(src.rglob("*")):
        rel = f.relative_to(src)
        if any(p.startswith(".") for p in rel.parts) or f.name in _STATE_FILES:
            continue                       # raw TYGS answers (other genomes of the job), app state
        if f.is_file() and not _is_internal(f):
            _put(f, dst / f.relative_to(src))


def contig_class_map(res: dict, sd: Path) -> tuple[dict, dict]:
    """({contig: class}, {contig: BUSCO genes}) for the contig table and the G+C × depth plot."""
    import wgs_qc_extra as WQ
    bc = {}
    if (sd / "busco").is_dir():
        ft = next(iter(sorted((sd / "busco").rglob("full_table_busco_format.tsv"))), None) or \
            next(iter(sorted((sd / "busco").rglob("full_table.tsv"))), None)
        if ft:
            bc = WQ.busco_contigs(ft)
    mito = set((res.get("organelle") or {}).get("contigs") or []) | \
        {c["contig"] for c in res.get("contigs") or [] if str(c.get("type", "")).startswith("mitochondrial")}
    return WQ.contig_classes(res.get("contigs") or [], bc, mito), bc


def write_methods(result_dir: Path, res: dict, dest: Path) -> list[list]:
    """Software, versions, settings and databases of the run (summary.json) as a table; returns its rows."""
    try:
        sm = json.loads((Path(result_dir) / "summary.json").read_text())
    except Exception:
        sm = {}
    rows = [["Software", k, str(v)] for k, v in sorted((sm.get("tool_versions") or {}).items())]
    rows += [["Setting", k, str(v)] for k, v in (sm.get("settings") or {}).items() if v not in (None, "", False)]
    rows += [["Database", k, str(v)] for k, v in (sm.get("databases") or {}).items() if v]
    for k, lab in (("busco", "BUSCO lineage"), ("its", "ITS database"), ("lsu", "D1/D2 database")):
        v = res.get(k) or {}
        if v.get("lineage") or v.get("db"):
            rows.append(["Database", lab, str(v.get("lineage") or v.get("db"))])
    gn = res.get("genes") or {}
    if gn.get("model"):
        rows.append(["Setting", "AUGUSTUS gene model", gn["model"]])
    sm_ = res.get("self_mapping") or {}
    if sm_.get("preset"):
        rows.append(["Setting", "reads → assembly (minimap2 -x)", sm_["preset"]])
    rows.append(["Run", "pipeline version", str(sm.get("pipeline_version", ""))])
    rows.append(["Run", "app version", str(sm.get("app_version", ""))])
    rows.append(["Run", "date", str(sm.get("timestamp", ""))])
    _tsv(dest, ["Kind", "Item", "Version / value"], rows)
    return rows


def build_package(result_dir: Path, sample: str, out_dir: Path, name: str | None = None) -> dict:
    """The sample's eight-folder package; returns {"dir", "folders", "files", "missing"}."""
    result_dir, out_dir = Path(result_dir), Path(out_dir)
    sd = result_dir / "samples" / sample
    if not sd.is_dir():
        raise FileNotFoundError(f"no results for sample {sample!r}")
    try:
        res = json.loads((sd / "result.json").read_text())
    except Exception:
        res = {}
    S = sample
    root = out_dir / (name or safe(S))
    if root.exists():
        shutil.rmtree(root)
    fungi = res.get("kingdom") == "fungi"
    folders = [f for f in FOLDERS if not (fungi and f == "7.AMR")]     # AMR tools are bacterial: no folder
    F = {f: root / f for f in folders}
    for p in F.values():
        p.mkdir(parents=True)

    def take(rel: str, folder: str, dest: str | None = None) -> bool:
        p = sd / rel
        if p.is_file():
            _put(p, F[folder] / (dest or p.name))
            return True
        return False

    # 1. reads
    raw, flt = res.get("reads_raw") or {}, res.get("reads_filtered") or {}
    if raw:
        pct = lambda a, b: round(100 * a / b, 2) if a is not None and b else ""
        _tsv(F["1.QcReads"] / "read_statistics.tsv", ["Metric", "Before filtering", "After filtering", "% kept"],
             [["Reads", raw.get("reads", ""), flt.get("reads", ""), pct(flt.get("reads"), raw.get("reads"))],
              ["Total bases", raw.get("bases", ""), flt.get("bases", ""), pct(flt.get("bases"), raw.get("bases"))],
              ["Mean read length", raw.get("mean_len", ""), flt.get("mean_len", ""), ""],
              ["Median read length", raw.get("median_len", ""), flt.get("median_len", ""), ""],
              ["Read N50", raw.get("n50", ""), flt.get("n50", ""), ""],
              ["Mean read quality (Q)", raw.get("mean_q", ""), flt.get("mean_q", ""), ""]])
    q = res.get("short_qc") or {}
    if q:
        bq, aq = q.get("before") or {}, q.get("after") or {}
        pct2 = lambda a, b: round(100 * a / b, 2) if a is not None and b else ""
        _tsv(F["1.QcReads"] / "illumina_read_statistics.tsv", ["Metric", "Before fastp", "After fastp", "% kept"],
             [["Reads", bq.get("reads", ""), aq.get("reads", ""), pct2(aq.get("reads"), bq.get("reads"))],
              ["Total bases", bq.get("bases", ""), aq.get("bases", ""), pct2(aq.get("bases"), bq.get("bases"))],
              ["Mean read length", bq.get("mean_len", ""), aq.get("mean_len", ""), ""],
              ["Bases >= Q30 (%)", bq.get("q30", ""), aq.get("q30", ""), ""],
              ["GC (%)", bq.get("gc", ""), aq.get("gc", ""), ""],
              ["Insert size peak (bp)", q.get("insert_peak", ""), "", ""],
              ["Duplication (%)", q.get("duplication", ""), "", ""]])
        for f in ("fastp.html", "fastp.json"):
            take(f"short_read_qc/{f}", "1.QcReads")
    # 2. assembly
    asm = sd / f"{S}_assembly.fasta"
    if take(f"{S}_assembly.fasta", "2.Assembly"):
        _tsv(F["2.Assembly"] / "assembly_statistics.tsv", ["Statistics without reference", f"{S}_assembly"],
             [[k, v] for k, v in assembly_stats(asm)])
    take(f"{S}_assembly_graph.gfa", "2.Assembly")
    take("flye_assembly_info.txt", "2.Assembly")
    qd = sd / "quast"                              # v2.58: QUAST (report + Icarus viewer)
    if (qd / "report.tsv").is_file():
        for f in ("report.html", "report.tsv", "report.txt", "report.pdf", "transposed_report.tsv", "icarus.html"):
            if (qd / f).is_file():
                _put(qd / f, F["2.Assembly"] / "QUAST" / f)
        if (qd / "icarus_viewers").is_dir():
            _copy_tree(qd / "icarus_viewers", F["2.Assembly"] / "QUAST" / "icarus_viewers")
    if (sd / "other_assembler").is_dir():          # v2.58: the assembler that was not picked
        _copy_tree(sd / "other_assembler", F["2.Assembly"] / "Other_assembler")
    if res.get("contigs"):
        keys = ["contig", "length", "gc", "depth", "circular", "type"]
        if fungi:                      # v2.67: classes (BUSCO genes, mitochondrion, repeats) for fungi only
            cls, bc = contig_class_map(res, sd)
            _tsv(F["2.Assembly"] / "contigs.tsv", keys + ["class", "busco_genes"],
                 [[c.get(k, "") for k in keys] + [cls.get(c["contig"], ""), bc.get(c["contig"], 0)]
                  for c in res["contigs"]])
        else:
            _tsv(F["2.Assembly"] / "contigs.tsv", keys, [[c.get(k, "") for k in keys] for c in res["contigs"]])
    # v2.67: reads mapped back to the assembly; the mitochondrial genome apart (fungi)
    sm = res.get("self_mapping") or {}
    if sm:
        _tsv(F["2.Assembly"] / "read_mapping_to_assembly.tsv", ["Metric", "Value"],
             [[k, sm.get(v, "")] for k, v in (
                 ("Reads (primary)", "reads_total"), ("Reads mapped", "reads_mapped"), ("Mapped (%)", "mapped_pct"),
                 ("Properly paired (%)", "properly_paired_pct"), ("Insert size, mean (bp)", "insert_mean"),
                 ("Insert size, SD (bp)", "insert_sd"), ("Insert size, peak (bp)", "insert_peak"),
                 ("Read length, mean (bp)", "read_length_mean"), ("Mismatch / error rate", "error_rate"),
                 ("minimap2 preset", "preset")) if sm.get(v) not in (None, "")])
        if (sd / "self_mapping").is_dir():
            for f in sorted((sd / "self_mapping").glob("*.txt")):
                _put(f, F["2.Assembly"] / "Read_mapping" / f.name)
    org = res.get("organelle") or {}
    if org.get("contigs") and take(f"{S}_mitochondrion.fasta", "2.Assembly", f"Mitochondrion/{S}_mitochondrion.fasta"):
        _tsv(F["2.Assembly"] / "Mitochondrion" / "mitochondrion_summary.tsv", ["Metric", "Value"],
             [["Contigs", ", ".join(org["contigs"])], ["Length (bp)", org.get("length", "")],
              ["G+C (%)", org.get("gc", "")], ["Mean read depth (x)", org.get("mean_depth", "")],
              ["Nuclear median depth (x)", org.get("nuclear_median_depth", "")],
              ["Share of read bases (%)", org.get("read_share_pct", "")],
              ["G+C of the reads, measured (%)", org.get("reads_gc", "")],
              ["G+C of the reads, expected from the assembly (%)", org.get("expected_read_gc", "")],
              ["G+C of the reads, expected without the mitochondrion (%)", org.get("expected_read_gc_nuclear", "")],
              ["G+C of the assembly (%)", org.get("assembly_gc", "")]])
    # 3. completeness (bacteria: CheckM2; fungi: BUSCO genes with compleasm)
    take("checkm2/quality_report.tsv", "3.Completeness", "checkm2_quality_report.tsv")
    bu = res.get("busco") or {}
    if bu:
        _tsv(F["3.Completeness"] / "busco_summary.tsv", ["BUSCO genes", "%", "n"],
             [[k, bu.get(v, ""), bu.get(v + "_n", "")] for k, v in (
                 ("Complete, single copy", "single"), ("Complete, duplicated", "duplicated"),
                 ("Fragmented", "fragmented"), ("Incomplete", "incomplete"), ("Missing", "missing"))]
             + [["Lineage", bu.get("lineage", ""), bu.get("n", "")]])
        sets = res.get("busco_sets") or []
        if sets:
            _tsv(F["3.Completeness"] / "busco_all_sets.tsv",
                 ["Lineage", "Input", "Complete (%)", "Single (%)", "Duplicated (%)", "Fragmented (%)", "Missing (%)",
                  "BUSCO genes"],
                 [[b.get("lineage", ""), "proteins (AUGUSTUS)" if b.get("mode") == "proteins" else "assembly",
                   b.get("complete", ""), b.get("single", ""), b.get("duplicated", ""), b.get("fragmented", ""),
                   b.get("missing", ""), b.get("n", "")] for b in sets])
            for d in sorted(sd.glob("busco_*")):
                if d.is_dir():
                    hit = next(iter(sorted(d.rglob("summary.txt"))), None)
                    if hit:
                        _put(hit, F["3.Completeness"] / f"compleasm_summary_{d.name[len('busco_'):]}.txt")
        for f, dest in (("summary.txt", "compleasm_summary.txt"),
                        ("full_table_busco_format.tsv", "compleasm_full_table_busco_format.tsv"),
                        ("full_table.tsv", "compleasm_full_table.tsv")):
            hit = next(iter(sorted((sd / "busco").rglob(f))), None) if (sd / "busco").is_dir() else None
            if hit:
                _put(hit, F["3.Completeness"] / dest)
    # 4. taxonomy
    idn = res.get("identification") or {}
    if idn:
        syn = []
        try:                                       # other names (NCBI Taxonomy): Hansenula / Wickerhamomyces …
            import taxsyn
            _cur, syn = taxsyn.label(idn.get("species", ""), prefer=[S])
        except Exception:
            pass
        _tsv(F["4.Taxonomy"] / "identification.tsv", ["Strain", "Identification result", "Synonyms (NCBI Taxonomy)",
                                                       "Call", "Method", "ANI (%)", "Reference", "Accession"],
             [[S, idn.get("species", ""), "; ".join(syn), idn.get("call", ""), idn.get("method", ""),
               idn.get("ani", "") or "", idn.get("reference", ""), idn.get("accession", "")]])
    take("sourmash_gather.csv", "4.Taxonomy", "Contig-based Taxonomy/sourmash_gather_gtdb.csv")
    for f in ("contig_taxonomy.tsv", "contigs_classified.tsv", "contig_centrifuger_report.tsv"):   # v2.72
        take(f"contig_taxonomy/{f}", "4.Taxonomy", f"Contig-based Taxonomy/{f}")
    if res.get("kingdom") != "fungi":                 # fungi: the rDNA goes with the ITS below
        take(f"{S}_16S.fasta", "4.Taxonomy", f"16S/{S}_16S.fasta")
        take("barrnap.gff", "4.Taxonomy", "16S/barrnap.gff")
        take("taxonomy/type_strain_16S.csv", "4.Taxonomy", "16S/type_strain_16S.csv")
    take("mlst.tsv", "4.Taxonomy", "MLST/mlst.tsv")
    # fungi: the ITS cut from the rDNA and its BLAST hits
    if take(f"{S}_ITS.fasta", "4.Taxonomy", f"ITS/{S}_ITS.fasta"):
        take("barrnap.gff", "4.Taxonomy", "ITS/barrnap_rDNA.gff")
    its = res.get("its") or {}
    rows = [[c.get("id", ""), i + 1, h.get("accession", ""), h.get("species", ""), h.get("strain", ""),
             h.get("pident", ""), h.get("query_coverage", ""), h.get("alignment_length", ""), h.get("evalue", ""),
             h.get("type_material", "")]
            for c in its.get("copies") or [] for i, h in enumerate(c.get("hits") or [])]
    if rows:
        _tsv(F["4.Taxonomy"] / "ITS" / "its_blast_hits.tsv",
             ["its_copy", "rank", "accession", "species", "strain", "identity", "query_coverage",
              "alignment_length", "evalue", "type_material"], rows)
    # fungi: D1/D2 of the 28S and its BLAST hits (v2.67)
    take(f"{S}_D1D2.fasta", "4.Taxonomy", f"D1D2/{S}_D1D2.fasta")
    lsu = res.get("lsu") or {}
    rows = [[c.get("id", ""), i + 1, h.get("accession", ""), h.get("species", ""), h.get("strain", ""),
             h.get("pident", ""), h.get("query_coverage", ""), h.get("alignment_length", ""), h.get("evalue", ""),
             h.get("type_material", "")]
            for c in lsu.get("copies") or [] for i, h in enumerate(c.get("hits") or [])]
    if rows:
        _tsv(F["4.Taxonomy"] / "D1D2" / "d1d2_blast_hits.tsv",
             ["d1d2_copy", "rank", "accession", "species", "strain", "identity", "query_coverage",
              "alignment_length", "evalue", "type_material"], rows)
    for f in sorted((sd / "taxonomy").glob("*_tree.nwk")) + sorted((sd / "taxonomy").glob("*_alignment.fasta")):
        _put(f, F["4.Taxonomy"] / "Phylogeny" / f.name)
    # MLST tree / core-gene tree (run-level folders, one tree per scheme / genus)
    for key, base, dest in (("mlst_tree", "mlst_tree", "MLST"),
                            ("core_tree", "core_gene_tree", "Phylogeny/Core-gene tree")):
        tr = res.get(key) or {}
        if tr.get("status") != "ok":
            continue
        d = Path((tr.get("files") or {}).get("tree", "")).parent
        if not d.is_dir():
            d = result_dir / base / (tr.get("scheme") or re.sub(r"[^\w.-]+", "_", tr.get("group", "")))
        if d.is_dir():
            for f in sorted(d.iterdir()):
                if f.is_file():
                    _put(f, F["4.Taxonomy"] / dest / f.name)
    for sub, dest in (("readtax", "Read-based Taxonomy"), ("tygs", "TYGS")):
        if (sd / sub).is_dir():
            if fungi and sub == "readtax":         # tools with no fungi in their database left out
                import readtax
                readtax.copy_for_fungi(sd / sub, F["4.Taxonomy"] / dest, _put)
            else:
                _copy_tree(sd / sub, F["4.Taxonomy"] / dest)
    # 5. ANI
    take("taxonomy/type_strain_ani.csv", "5.ANI")
    take("taxonomy/ani_matrix_skani.tsv", "5.ANI")
    take("skani.tsv", "5.ANI", "skani_closest_genome.tsv")
    # 6. annotation (bacteria: Bakta; fungi: AUGUSTUS gene models)
    if (sd / "bakta").is_dir():
        _copy_tree(sd / "bakta", F["6.Annotation"])
    if (sd / "prokka").is_dir():               # v2.73: Prokka alone, or beside Bakta
        _copy_tree(sd / "prokka", F["6.Annotation"] if not (sd / "bakta").is_dir()
                   else F["6.Annotation"] / "Prokka")
    if (sd / "genes").is_dir():
        for f in sorted((sd / "genes").iterdir()):
            if f.is_file() and f.suffix in (".gff3", ".gff", ".faa", ".fna", ".tsv", ".gtf"):
                _put(f, F["6.Annotation"] / "AUGUSTUS" / f.name)
    if (sd / "cog").is_dir():
        for f in sorted((sd / "cog").iterdir()):
            if f.is_file() and f.suffix in (".tsv", ".png", ".html") and f.name != "rpsblast.tsv":
                _put(f, F["6.Annotation"] / "COG" / f.name)
    if (sd / "cgview").is_dir():
        for f in sorted((sd / "cgview").iterdir()):
            if f.is_file() and not f.name.endswith("_small.png"):
                _put(f, F["6.Annotation"] / "Genome map" / f.name)
    # 7. AMR
    if not fungi:
        take("amrfinder.tsv", "7.AMR", "amrfinderplus.tsv")
        take("abricate_card.tsv", "7.AMR", "card_abricate.tsv")
        take("abricate_vfdb.tsv", "7.AMR", "virulence_vfdb.tsv")
        take("abricate_plasmidfinder.tsv", "7.AMR", "plasmidfinder.tsv")
        if (sd / "mob_recon").is_dir():
            _copy_tree(sd / "mob_recon", F["7.AMR"] / "MOB-suite")
        try:                                   # v2.81: the QRDR rows of this isolate on their own
            import wgs_extras as _WX
            _q = _WX.qrdr_rows(res)
            if _q:
                _tsv(F["7.AMR"] / "qrdr_point_mutations.tsv",
                     ["Gene", "Substitution", "Class", "Subclass", "Method", "% Identity",
                      "% Coverage", "Contig"],
                     [[x["gene"], x["mutation"], x.get("class", ""), x.get("subclass", ""),
                       x.get("method", ""), x.get("identity", ""), x.get("coverage", ""),
                       x.get("contig", "")] for x in _q])
        except Exception:
            pass
        try:                                   # v2.82: the colistin genes of this isolate
            _c = res.get("colistin") or {}
            if _c.get("status") == "ok":
                _ref = (_c.get("reference") or {}).get("accession", "")
                _tsv(F["7.AMR"] / "Colistin" / "colistin_genes.tsv",
                     ["Gene", "Verdict", "What was found", "Substitutions", "Reference",
                      "Read from"],
                     [[g["gene"], g.get("verdict", ""), g.get("detail", ""),
                       "; ".join(x.get("label", "") for x in g.get("substitutions", []) or []),
                       _ref, g.get("source", "")]
                      for g in _c.get("genes", [])])
                _tsv(F["7.AMR"] / "Colistin" / "colistin_substitutions.tsv",
                     ["Gene", "Change", "Kind", "Position", "Reference aa", "Isolate aa",
                      "Also in the second reference", "Isolates in this run", "PROVEAN",
                      "PROVEAN verdict", "SIFT", "SIFT verdict", "Reference"],
                     [[g["gene"], x.get("label", ""), x.get("kind", ""), x.get("pos", ""),
                       x.get("ref", ""), x.get("alt", ""),
                       ("yes" if x.get("in_second_reference") else
                        "no" if "in_second_reference" in x else ""),
                       x.get("isolates_in_run", ""), x.get("provean", ""),
                       x.get("provean_verdict", ""), x.get("sift", ""),
                       x.get("sift_verdict", ""), _ref]
                      for g in _c.get("genes", []) for x in g.get("substitutions", []) or []])
        except Exception:
            pass
        if (sd / "serovar").is_dir():          # v2.81: SISTR / SeqSero2 output, Salmonella only
            for _f in sorted((sd / "serovar").rglob("*")):
                if _f.is_file() and _f.suffix in (".json", ".tsv", ".txt", ".csv"):
                    _put(_f, F["4.Taxonomy"] / "Serovar" / _f.name)
    # 8. mapping
    if (sd / "mapping").is_dir():
        _copy_tree(sd / "mapping", F["8.readsMappingToRef"])

    try:                                           # v2.67: versions, settings, databases of every step
        write_methods(result_dir, res, root / "Methods_software_versions_settings.tsv")
    except Exception:
        pass
    files, missing = [], {}
    for f in folders:
        got = sorted(str(p.relative_to(root)) for p in F[f].rglob("*") if p.is_file())
        if not got:
            missing[f] = "this step produced no output in this run"
            (F[f] / "NOT_AVAILABLE.txt").write_text(
                f"{f}: not available — this step did not produce output in this run "
                "(the report says why).\n")
        files += got
    return {"dir": str(root), "sample": S, "folders": folders, "files": files, "missing": missing}
