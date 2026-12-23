#!/usr/bin/env python3
"""What the BI asked for on the WGS pipeline (v2.81.0).

Six things, one check group each: the genome map draws one gene source (CARD by default), the
customer's own reference genomes join the trees, every Salmonella gets a serovar from two tools,
the QRDR mutations are a table of their own, the isolate summary table is filled from the
metadata and the run and stays editable, and it is on record which mcr genes this computer can
find. Nothing here needs a bioinformatics tool installed: the two serovar tools are faked at the
boundary (H.find_tool / H.run), everything else is real code on real files.
"""
from __future__ import annotations
import csv, json, sys, tempfile, traceback
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


# ── a genome with three kinds of marked gene, for the map checks ────────────────
MARKS = [("card", "c1", 100, 400, "+", "blaCTX-M-15"),
         ("amr", "c1", 500, 800, "+", "blaNDM-1"),
         ("vf", "c1", 900, 1200, "-", "")]
CONTIGS = [("c1", "ACGT" * 500)]
FEATS = [{"type": "CDS", "contig": "c1", "start": 10, "end": 300, "strand": "+", "gene": "dnaA",
          "id": "f1", "cog": "L", "product": "chromosomal replication initiator"},
         {"type": "CDS", "contig": "c1", "start": 400, "end": 700, "strand": "-", "gene": "",
          "id": "f2", "cog": "", "product": "hypothetical protein"}]


def _map_rings(WX):
    """The map marks the gene source that was picked, and says so — the other screens keep
    their tables (that is the whole point of the change)."""
    card, _ = WX.cgview_xml("S1", CONTIGS, FEATS, MARKS, "S1", gene_rings=("card",))
    allr, _ = WX.cgview_xml("S1", CONTIGS, FEATS, MARKS, "S1", gene_rings=("card", "amr", "vf"))
    vf, _ = WX.cgview_xml("S1", CONTIGS, FEATS, MARKS, "S1", gene_rings=("vf",))
    check("CARD only: the CARD gene is drawn and labelled", "blaCTX-M-15" in card)
    check("CARD only: the AMRFinderPlus and VFDB rings are not drawn",
          "blaNDM-1" not in card and "Virulence factor" not in card)
    check("CARD only: the legend names CARD alone",
          "CARD resistance gene" in card and "AMRFinderPlus AMR gene" not in card)
    check("all: the three rings of v2.80 come back unchanged",
          "blaCTX-M-15" in allr and "blaNDM-1" in allr and "Virulence factor (VFDB)" in allr)
    check("VFDB only: neither resistance ring is drawn",
          "blaCTX-M-15" not in vf and "blaNDM-1" not in vf and "Virulence factor (VFDB)" in vf)
    check("the four choices are known to the module",
          sorted(WX.GENE_RING_SETS) == ["all", "amr", "card", "vf"], sorted(WX.GENE_RING_SETS))
    import wgs_report as WR
    note = WR._rings_note({"gene_rings": ["card"]})
    check("the report's caption says only CARD is marked",
          "Only the CARD resistance genes are marked" in note, note)
    check("a map with all three rings adds no such note", WR._rings_note({"gene_rings":
                                                                          ["card", "amr", "vf"]}) == "")
    check("a run from before v2.81 (no gene_rings) is captioned as it always was",
          WR._rings_note({}) == "")


def _refs(WX):
    """The customer's reference genomes: accessions and files, labelled or not."""
    with tempfile.TemporaryDirectory() as t:
        fa = Path(t) / "k12.fasta"
        fa.write_text(">c\nACGT\n")
        got = WX.parse_refs(f"GCF_000005845.2, K-12={fa}, GCF_000005845.2")
        check("an accession and a labelled file are both read", len(got) == 2, got)
        check("the accession names itself", got[0] == ("GCF_000005845.2", "GCF_000005845.2"), got)
        check("the labelled file keeps its label", got[1][0] == "K-12", got)
        check("the same reference twice is one reference", [v for _, v in got].count(str(fa)) == 1)
        check("a file is recognised as a file", WX.local_genome(str(fa)) == fa)
        check("an accession is not mistaken for a file",
              WX.local_genome("GCF_000005845.2") is None)
        check("a path that is not there is not silently used",
              WX.local_genome(str(Path(t) / "gone.fasta")) is None)
        unlabelled = WX.parse_refs(str(fa))
        check("an unlabelled file is named after itself", unlabelled == [("k12", str(fa))],
              unlabelled)
        check("nothing given means no references", WX.parse_refs("") == [] and WX.parse_refs(None) == [])
        check("a plain list of accessions is understood too",
              WX.parse_refs(["GCF_1.1", str(fa)])[0][1] == "GCF_1.1")
    _refs_reach_the_trees(WX)


def _refs_reach_the_trees(WX):
    """run_extras must hand the references to both trees, ahead of the automatic ones, and warn
    rather than fail when one cannot be read."""
    seen = {"mlst": None, "core": None, "warn": []}
    old = dict(WX.H.__dict__)
    old_m, old_c = WX.mlst_tree, WX.core_tree
    with tempfile.TemporaryDirectory() as t:
        out = Path(t) / "res"
        (out / "samples" / "S1").mkdir(parents=True)
        (out / "samples" / "S1" / "S1_assembly.fasta").write_text(">c\nACGT\n")
        fa = Path(t) / "mine.fasta"
        fa.write_text(">c\nACGT\n")
        res = [{"sample": "S1", "status": "ok", "mlst": {"scheme": "ecoli", "st": "131"},
                "identification": {"species": "Escherichia coli", "genus": "Escherichia"},
                "typestrain": {"type_strains": [{"accession": "GCF_000005845.2",
                                                 "organism": "E. coli", "strain": "K-12"}]}}]
        try:
            WX.bind(warn=lambda m: seen["warn"].append(str(m)), log=lambda *a: None,
                    find_tool=lambda n: None, fetch_genome=lambda a, c: None)
            WX.mlst_tree = lambda part, odir, threads, logf, refs=None, **k: (
                seen.__setitem__("mlst", refs) or {})
            WX.core_tree = lambda groups, *a, **k: (seen.__setitem__("core", groups) or {})
            WX.run_extras(res, out, ["mlst_tree", "core_tree"], 2, Path(t) / "cache",
                          Path(t) / "db", Path(t) / "log.txt",
                          user_refs=f"Mine={fa}, GCF_000005845.2")
        finally:
            WX.mlst_tree, WX.core_tree = old_m, old_c
            WX.H.__dict__.clear()
            WX.H.__dict__.update(old)
    check("the MLST tree is given the reference file it can read",
          seen["mlst"] and seen["mlst"][0][0] == "Mine", seen["mlst"])
    check("an accession that could not be downloaded is left out of the MLST tree, with a warning",
          len(seen["mlst"] or []) == 1 and any("could not be read" in w for w in seen["warn"]),
          seen["warn"])
    refs = (seen["core"] or [{}])[0].get("refs") or []
    check("the core-gene tree gets the customer's genomes first",
          refs and refs[0][0] == "Mine (reference)" and refs[0][1] == str(fa), refs[:2])
    check("the automatic type strains still follow them",
          any("GCF_000005845.2" == v for _, v in refs[1:]), refs)


def _serovar(WX):
    """SISTR and SeqSero2 side by side, with the tools faked at the boundary."""
    runs = {"serovar": "Typhimurium", "seqsero": "Typhimurium", "rc": 0}

    def find_tool(name):
        if name in ("sistr", "SeqSero2_package.py"):
            return SimpleNamespace(name=name, path=Path("/x") / name, bindir=Path("/x"))
        return None

    def run(tool, args, logf, **kw):
        a = [str(x) for x in args]
        if tool.name == "sistr":
            o = Path(a[a.index("-o") + 1])
            o.parent.mkdir(parents=True, exist_ok=True)
            o.with_suffix(".json").write_text(json.dumps(
                [{"serovar": runs["serovar"], "serovar_antigen": "Typhimurium",
                  "serogroup": "B", "h1": "i", "h2": "1,2", "cgmlst_ST": 1234,
                  "qc_status": "PASS"}]))
        else:
            d = Path(a[a.index("-d") + 1])
            d.mkdir(parents=True, exist_ok=True)
            (d / "SeqSero_result.tsv").write_text(
                "Sample name\tPredicted serotype\tPredicted antigenic profile\tNote\n"
                f"S1\t{runs['seqsero']}\t1,4,[5],12:i:1,2\t\n")
        return runs["rc"]

    old = dict(WX.H.__dict__)
    WX.bind(find_tool=find_tool, run=run)
    try:
        with tempfile.TemporaryDirectory() as t:
            sd = Path(t) / "samples" / "S1"
            sd.mkdir(parents=True)
            asm = sd / "S1_assembly.fasta"
            asm.write_text(">c\nACGT\n")
            logf = Path(t) / "log.txt"
            r = WX.serovar("S1", asm, sd, 2, logf, species="Salmonella enterica")
            check("a Salmonella isolate gets a serovar", r.get("serovar") == "Typhimurium", r)
            check("both tools ran and agree", r.get("both_run") and r.get("agree"), r)
            check("the antigenic formula comes along",
                  (r.get("sistr") or {}).get("serovar_antigen") == "Typhimurium")
            runs["seqsero"] = "Enteritidis"
            r2 = WX.serovar("S1", asm, sd, 2, logf, species="Salmonella enterica")
            check("a disagreement is reported, not resolved",
                  r2.get("both_run") and not r2.get("agree")
                  and "Typhimurium" in r2.get("disagreement", "")
                  and "Enteritidis" in r2.get("disagreement", ""),
                  r2.get("disagreement"))
            runs["serovar"] = "-"
            runs["seqsero"] = "N/A"
            r5 = WX.serovar("S1", asm, sd, 2, logf, species="Salmonella enterica")
            check("two tools that both found nothing have not disagreed",
                  r5.get("no_call") and not r5.get("disagreement"), r5.get("disagreement"))
            runs["serovar"], runs["seqsero"] = "Typhimurium", "Typhimurium"
            r3 = WX.serovar("S1", asm, sd, 2, logf, species="Escherichia coli")
            check("a non-Salmonella isolate is skipped, not failed",
                  "not applicable" in r3.get("status", ""), r3)
            check("the long and the short serovar name are one name",
                  WX._norm_serovar("Salmonella enterica subsp. enterica serovar Typhimurium")
                  == WX._norm_serovar("Typhimurium"))
            check("two different serovars are not made equal",
                  WX._norm_serovar("Typhimurium") != WX._norm_serovar("Enteritidis"))
        WX.bind(find_tool=lambda n: None)
        with tempfile.TemporaryDirectory() as t:
            sd = Path(t)
            asm = sd / "a.fasta"
            asm.write_text(">c\nACGT\n")
            r4 = WX.serovar("S1", asm, sd, 2, sd / "l.txt", species="Salmonella enterica")
            check("neither tool installed: the report says so and the run goes on",
                  "not installed" in str(r4.get("status", "")) + str(r4.get("note", "")), r4)
    finally:
        WX.H.__dict__.clear()
        WX.H.__dict__.update(old)


AMR_ROWS = [
    {"gene": "gyrA_S83L", "type": "AMR", "method": "POINTX", "subtype": "POINT",
     "class": "QUINOLONE", "subclass": "QUINOLONE", "identity": "100", "coverage": "100",
     "contig": "c1", "name": "gyrA"},
    {"gene": "parC_S80I", "type": "AMR", "method": "POINTN", "subtype": "POINT",
     "class": "QUINOLONE", "subclass": "QUINOLONE", "identity": "99.9", "coverage": "100",
     "contig": "c1", "name": "parC"},
    {"gene": "pmrB_Y358N", "type": "AMR", "method": "POINTX", "subtype": "POINT",
     "class": "COLISTIN", "subclass": "COLISTIN", "contig": "c1", "name": "pmrB"},
    {"gene": "blaCTX-M-15", "type": "AMR", "method": "EXACTX", "subtype": "AMR",
     "class": "BETA-LACTAM", "subclass": "CEPHALOSPORIN", "contig": "c2", "name": "bla"},
    {"gene": "blaNDM-1", "type": "AMR", "method": "BLASTX", "subtype": "AMR",
     "class": "BETA-LACTAM", "subclass": "CARBAPENEM", "contig": "c3", "name": "bla"},
]


def _qrdr(WX):
    rows = WX.qrdr_rows({"amrfinder": AMR_ROWS})
    check("only the QRDR genes are in the QRDR table",
          [r["gene"] for r in rows] == ["gyrA", "parC"], rows)
    check("the substitution is split off the symbol",
          [r["mutation"] for r in rows] == ["S83L", "S80I"], rows)
    check("an acquired gene is not read as a point mutation",
          all("bla" not in r["gene"] for r in rows))
    check("a point mutation outside the QRDR stays out of this table",
          all(r["gene"] != "pmrB" for r in rows))
    check("nothing found means no rows, not an error", WX.qrdr_rows({}) == [])
    bare = WX.qrdr_rows({"amrfinder": [{"gene": "gyrA", "type": "AMR", "method": "POINTX",
                                        "subtype": "POINT", "class": "QUINOLONE"}]})
    check("a point row with no substitution in its symbol does not invent one",
          bare and bare[0]["mutation"] == "", bare)
    import wgs_report as WR
    html = WR.section_qrdr({"amrfinder": AMR_ROWS})
    check("the report prints the QRDR table", "QRDR point mutations" in html and "S83L" in html)
    check("the report says the rows come from the screen already run",
          "not a second one" in html)
    empty = WR.section_qrdr({"amrfinder": [], "amr_organism": "Escherichia"})
    check("an organism screened with nothing found says so",
          "None found in gyrA" in empty, empty[:80])
    check("no organism-specific screen means no QRDR claim at all",
          WR.section_qrdr({"amrfinder": []}) == "")


def _mcr(WX):
    with tempfile.TemporaryDirectory() as t:
        db = Path(t) / "amrdb"
        db.mkdir()
        (db / "ReferenceGeneCatalog.txt").write_text(
            "allele\tgene_family\nmcr-1.1\tmcr-1\nmcr-2.1\tmcr-2\nmcr-9.1\tmcr-9\nblaNDM-1\tblaNDM\n")
        got = WX.mcr_catalogue(str(db))
        check("the mcr genes of this computer's catalogue are listed",
              got["screened"] == ["mcr-1", "mcr-2", "mcr-9"], got)
        check("the ones it cannot find are named too",
              "mcr-13" in got["missing"] and "mcr-1" not in got["missing"], got)
        old = dict(WX.H.__dict__)
        WX.bind(find_tool=lambda n: None)
        try:
            none = WX.mcr_catalogue(str(Path(t) / "nothing"))
        finally:
            WX.H.__dict__.clear()
            WX.H.__dict__.update(old)
        check("no catalogue: the report claims no screen rather than a clean result",
              none["status"] != "ok" and none["screened"] == [], none)
    import wgs_report as WR
    html = WR.section_mcr({"mcr_screen": {"status": "ok", "screened": ["mcr-1", "mcr-2"],
                                          "missing": ["mcr-3"]}})
    check("the report names what was looked for and what was not",
          "mcr-1, mcr-2" in html and "mcr-3" in html and "not looked for" in html, html[:120])
    check("a run with no mcr information says nothing", WR.section_mcr({}) == "")


# ── the isolate table ───────────────────────────────────────────────────────────
RESULTS = [
    {"sample": "S1", "status": "ok",
     "identification": {"species": "Salmonella enterica"},
     "mlst": {"scheme": "senterica", "st": "34", "alleles": ""},
     "serovar": {"status": "ok", "serovar": "Typhimurium", "both_run": True, "agree": True},
     "amrfinder": AMR_ROWS[:4]},          # the QRDR rows and an ESBL — no carbapenemase
    {"sample": "S2", "status": "ok",
     "identification": {"species": "Klebsiella pneumoniae"},
     "mlst": {"scheme": "kpneumoniae", "st": "16"},
     "amrfinder": [AMR_ROWS[4]]},
]


def _isolate_table():
    import wgs_isolate_table as WIT
    import wgs_report as WR
    with tempfile.TemporaryDirectory() as t:
        out = Path(t)
        (out / "wgs_results.json").write_text(json.dumps(RESULTS))
        with open(out / "metadata.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sampleId", "group", "source", "MIC_meropenem", "species"])
            w.writerow(["S1", "A", "stool", "0.25", "Salmonella enterica"])
            w.writerow(["S2", "B", "blood", ">16", "Klebsiella oxytoca"])
        T = WIT.build(out)
        keys = [c["key"] for c in T["columns"]]
        check("the fixed columns are the ones the BI's table uses",
              keys[:6] == ["code", "source", "species", "st", "serovar", "carbapenemase"], keys)
        check("every MIC column of the metadata becomes a column",
              "mic::MIC_meropenem" in keys, keys)
        c = {r["sample"]: r["cells"] for r in T["rows"]}
        check("what only the customer knows comes from the metadata",
              c["S1"]["source"]["value"] == "stool" and c["S1"]["mic::MIC_meropenem"]["value"] == "0.25")
        check("what the run found fills the rest",
              c["S1"]["st"]["value"] == "34 (senterica)" and c["S1"]["serovar"]["value"] == "Typhimurium")
        check("the carbapenemase gene is read off the AMR result",
              c["S2"]["carbapenemase"]["value"] == "blaNDM-1", c["S2"]["carbapenemase"])
        check("an isolate without one is left empty, not guessed",
              c["S1"]["carbapenemase"]["value"] == "")
        check("the customer's value wins where the two disagree, with the run's kept beside it",
              c["S2"]["species"]["value"] == "Klebsiella oxytoca"
              and c["S2"]["species"]["conflict"] is True
              and c["S2"]["species"]["run"] == "Klebsiella pneumoniae", c["S2"]["species"])
        check("a cell both agree on is not marked as a disagreement",
              c["S1"]["species"]["conflict"] is False)
        # an edit survives, and is the value the report shows
        WIT.save(out, {"S2": {"source": "urine", "carbapenemase": "blaNDM-1, blaOXA-48"}})
        T2 = WIT.build(out)
        c2 = {r["sample"]: r["cells"] for r in T2["rows"]}
        check("an edit is kept and wins over both",
              c2["S2"]["source"]["value"] == "urine" and c2["S2"]["source"]["from"] == "edited")
        check("the table knows it has been edited", T2["edited"] and T2["saved_at"])
        check("a cell that was not edited is untouched", c2["S1"]["source"]["value"] == "stool")
        p = WIT.write_csv(out, T2)
        txt = p.read_text(encoding="utf-8-sig")
        check("isolate_table.csv carries the values as shown",
              "urine" in txt and "Typhimurium" in txt and "MIC_meropenem" in txt, txt[:80])
        html = WR.section_isolates(out, RESULTS)
        check("the report carries the isolate table", "<h2>Isolates</h2>" in html and "urine" in html)
        check("the report marks the cell the two disagree on",
              "this run: Klebsiella pneumoniae" in html)
        check("the report says where each value came from",
              "the one the uploaded metadata.csv gives, else what this run found" in html
              and "corrected by hand" in html, html[-400:])
        WIT.save(out, {})
        check("undoing the edits brings the metadata value back",
              WIT.build(out)["rows"][1]["cells"]["source"]["value"] == "blood")
        # a run with no metadata at all
        (out / "metadata.csv").unlink()
        T3 = WIT.build(out)
        check("a job with no metadata.csv still has a table, from the run alone",
              T3["has_metadata"] is False
              and T3["rows"][0]["cells"]["st"]["value"] == "34 (senterica)")
        check("the report still prints it", "<h2>Isolates</h2>" in WR.section_isolates(out, RESULTS))
    _isolate_edits_vs_run()


def _isolate_edits_vs_run():
    """An edit wins, but never silently: the run's own value stays visible beside it. And a
    sample the customer listed that this run has no result for is named, not dropped."""
    import wgs_isolate_table as WIT
    import wgs_report as WR
    with tempfile.TemporaryDirectory() as t:
        out = Path(t)
        (out / "wgs_results.json").write_text(json.dumps(RESULTS))
        with open(out / "metadata.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sampleId", " MIC_meropenem", "Microbiology"])
            w.writerow(["S1", "0.5", "ward 3"])
            w.writerow(["S9", "2", "ward 4"])          # in the metadata, not in this run
        T = WIT.build(out)
        keys = [c["key"] for c in T["columns"]]
        check("a header with stray spaces still carries its value",
              T["rows"][0]["cells"]["mic::MIC_meropenem"]["value"] == "0.5", keys)
        check("a column merely starting with 'mic' is not taken for an MIC",
              "mic::Microbiology" not in keys, keys)
        check("an isolate of the metadata that this run has no result for is named",
              T["not_in_run"] == ["S9"], T["not_in_run"])
        WIT.save(out, {"S1": {"species": "Salmonella bongori"}})
        c = WIT.build(out)["rows"][0]["cells"]["species"]
        check("an edit that contradicts the run is marked, not hidden",
              c["value"] == "Salmonella bongori" and c["from"] == "edited"
              and c["conflict"] is True and c["run"] == "Salmonella enterica", c)
        html = WR.section_isolates(out, RESULTS)
        check("the report shows the run's value beside the edited one",
              "edited by hand" in html and "this run: Salmonella enterica" in html)
        check("the report names the isolate it has no result for", "S9" in html)
        WIT.save(out, {"S1": {"species": "Salmonella enterica"}})
        check("an edit that agrees with the run is not marked as a disagreement",
              WIT.build(out)["rows"][0]["cells"]["species"]["conflict"] is False)


def _map_choice_reaches_the_map(WX):
    """The setting must arrive at the drawing, not only at the XML helper."""
    seen = {}
    old_map = WX.cgview_map
    old = dict(WX.H.__dict__)
    with tempfile.TemporaryDirectory() as t:
        out = Path(t) / "res"
        (out / "samples" / "S1").mkdir(parents=True)
        (out / "samples" / "S1" / "S1_assembly.fasta").write_text(">c\nACGT\n")
        res = [{"sample": "S1", "status": "ok", "identification": {"species": "E. coli"}}]
        try:
            WX.bind(warn=lambda m: None, log=lambda *a: None, find_tool=lambda n: None)
            WX.cgview_map = lambda S, a, r, sdir, logf, **k: (
                seen.update(k) or {"status": "ok"})
            WX.run_extras(res, out, ["cgview"], 2, Path(t) / "c", Path(t) / "d",
                          Path(t) / "log.txt", map_genes="vf")
        finally:
            WX.cgview_map = old_map
            WX.H.__dict__.clear()
            WX.H.__dict__.update(old)
    check("the gene source picked in the form reaches the drawing",
          tuple(seen.get("gene_rings") or ()) == ("vf",), seen.get("gene_rings"))
    seen.clear()
    old = dict(WX.H.__dict__)
    with tempfile.TemporaryDirectory() as t:
        out = Path(t) / "res"
        (out / "samples" / "S1").mkdir(parents=True)
        (out / "samples" / "S1" / "S1_assembly.fasta").write_text(">c\nACGT\n")
        res = [{"sample": "S1", "status": "ok", "identification": {"species": "E. coli"}}]
        try:
            WX.bind(warn=lambda m: None, log=lambda *a: None, find_tool=lambda n: None)
            WX.cgview_map = lambda S, a, r, sdir, logf, **k: (seen.update(k) or {"status": "ok"})
            WX.run_extras(res, out, ["cgview"], 2, Path(t) / "c", Path(t) / "d",
                          Path(t) / "log.txt", map_genes="nonsense")
        finally:
            WX.cgview_map = old_map
            WX.H.__dict__.clear()
            WX.H.__dict__.update(old)
    check("a setting that makes no sense falls back to CARD, it does not draw nothing",
          tuple(seen.get("gene_rings") or ()) == ("card",), seen.get("gene_rings"))


def _wiring():
    """The settings reach the pipeline, the endpoint and the console."""
    m = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    pl = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text(encoding="utf-8")
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    sh = (ROOT / "setup_wgs.sh").read_text(encoding="utf-8")
    for f in ("wgs_map_genes", "wgs_ref_genomes", "wgs_run_serovar"):
        check(f"RunParams carries {f}", f"    {f}:" in m)
    check("the run command passes the map choice", '"--map_genes", params.wgs_map_genes' in m)
    check("the run command passes the reference genomes", '"--ref_genomes", params.wgs_ref_genomes.strip()' in m)
    check("the serovar step can be turned off", '"--skip_serovar"' in m)
    check("the pipeline takes the three new options",
          all(x in pl for x in ('"--map_genes"', '"--ref_genomes"', '"--skip_serovar"')))
    check("the serovar step is part of the run-level extras", '("serovar", args.skip_serovar)' in pl)
    check("the mcr screen is recorded with the run",
          '"mcr_screen": _mcr,' in pl and "_mcr = WX.mcr_catalogue(" in pl)
    check("the mcr screen can never end a run that has finished its work",
          "never let this end a run" in pl)
    check("the isolate table is written from this run's own results",
          "WIT.write_csv(out, WIT.build(out, results))" in pl
          and pl.index('(out / "wgs_results.json").write_text') < pl.index("WIT.write_csv(out,"))
    check("the isolate table is written with the other tables", "import wgs_isolate_table as WIT" in pl)
    check("the job page can read the isolate table", '@app.get("/wgs/{job_id}/isolate_table")' in m)
    check("saving the table rebuilds the report without re-running anything",
          '@app.post("/wgs/{job_id}/isolate_table")' in m and "wgs_report.html" in
          m.split('@app.post("/wgs/{job_id}/isolate_table")', 1)[1][:1600])
    check("adding the serovar to a finished run is offered", '"serovar": "Salmonella serovar' in m)
    check("the console has the map-source setting", '["wgs_map_genes",' in page)
    check("the console has the reference-genome box", '["wgs_ref_genomes",' in page)
    check("the console has the serovar switch", '["wgs_run_serovar",' in page)
    check("the console has the isolate-table panel", "function wgsIsolatePanel(" in page)
    check("the isolate table has its own place on the genome page", 'id="wgIso"' in page)
    check("the panel saves to the endpoint", '"/wgs/" + enc + "/isolate_table"' in page)
    check("the console is still ES5 (no arrow functions in the new panel)",
          "=>" not in page.split("function wgsIsolatePanel(", 1)[1].split("function wgsTygsPanel(", 1)[0])
    check("setup_wgs.sh installs the two serovar tools",
          "--sero" in sh and "sistr_cmd" in sh and "seqsero2" in sh)
    check("the serovar tools are looked for in their own environments",
          '"ngamp-sero"' in pl and '"ngamp-seqsero"' in pl)
    check("SeqSero2 is installed apart from SISTR (its recipe pins biopython 1.73)",
          "ngamp-seqsero" in sh and "python=3.7 seqsero2" in sh)
    check("a tool that is installed but throws is not reported as working",
          "is installed but does not start" in sh and "*Traceback*" in sh)
    check("a failed SeqSero2 install does not stop the serovar being reported",
          "the serovar will come from SISTR alone" in sh)
    check("a missing serovar tool names the command that installs it",
          "setup_wgs.sh --sero" in sh)
    check("setup_wgs.sh can report what a computer has without installing anything",
          "--status)        DO_TOOLS=0; DO_DBS=0" in sh)


def _argparse():
    import ont_wgs_pipeline as OW
    a = OW.parse_args(["--input", "x", "--output", "y"])
    check("the map marks CARD unless told otherwise", a.map_genes == "card", a.map_genes)
    check("the serovar step is on by default", a.skip_serovar is False)
    check("no reference genomes unless given", a.ref_genomes == "")
    b = OW.parse_args(["--input", "x", "--output", "y", "--map_genes", "all",
                       "--ref_genomes", "GCF_1.1", "--skip_serovar"])
    check("the three options are read", b.map_genes == "all" and b.ref_genomes == "GCF_1.1"
          and b.skip_serovar is True)
    ok = True
    try:
        OW.parse_args(["--input", "x", "--output", "y", "--map_genes", "nonsense"])
        ok = False
    except SystemExit:
        pass
    check("a gene source that does not exist is refused", ok)


def main():
    print("What the BI asked for on the WGS pipeline (v2.81.0)")
    import wgs_extras as WX
    import ont_wgs_pipeline as OW
    WX.bind(find_tool=OW.find_tool, run=OW.run, log=OW.log, warn=OW.warn,
            read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
            fetch_genome=OW.fetch_ncbi_genome, run_abricate=OW.run_abricate)
    for fn, arg in ((_map_rings, WX), (_map_choice_reaches_the_map, WX), (_refs, WX),
                    (_serovar, WX), (_qrdr, WX), (_mcr, WX)):
        try:
            fn(arg)
        except Exception:
            check(fn.__name__, False, traceback.format_exc()[-400:])
    for fn in (_isolate_table, _wiring, _argparse):
        try:
            fn()
        except Exception:
            check(fn.__name__, False, traceback.format_exc()[-400:])
    print("")
    if FAILS:
        print(f"{len(FAILS)} check(s) failed: " + ", ".join(FAILS))
        return 1
    print("All WGS BI checks passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(1)
