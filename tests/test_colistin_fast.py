#!/usr/bin/env python3
"""The colistin-resistance genes of a WGS isolate (v2.82.0).

mgrB, phoP, phoQ, pmrA and pmrB against a reference strain: the substitutions in the reference's
numbering, the verdict when a gene is disrupted, the insertion inside mgrB named from the
isolate's own annotation, the evidence columns, the lollipop figure and the two tables. The whole
analysis is run here on a fixture genome — a reference FASTA + GFF written to disk and an
"isolate" assembly built from it with the damage put in on purpose — so nothing is mocked except
the two tools that must come from conda (blastn is used when it is there, and the checks that
need it skip cleanly when it is not).
"""
from __future__ import annotations
import json, re, shutil, subprocess, sys, tempfile, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


# ── a small genome: five genes, each a real ORF ────────────────────────────────
CODONS = {"M": "ATG", "K": "AAA", "F": "TTT", "L": "CTG", "S": "AGC", "A": "GCG", "D": "GAT",
          "G": "GGC", "T": "ACC", "N": "AAT", "H": "CAT", "E": "GAA", "P": "CCG", "Q": "CAG",
          "C": "TGC", "R": "CGT", "V": "GTG", "I": "ATT", "W": "TGG", "Y": "TAT"}
PROTS = {
    "mgrB": "MKKFRWVVLGLVVLLSGCSEQSAHRHDSWFNRTVTHDAEPRQ",
    "phoP": "MRVLVVEDNALLRHHLKVQIQDAGHQVDAAEDAREADYYLNEHIPDLAILDLGLPDEDGLSLIRRWRSNDVSLPILVLTARDSWQDKVEVLSAGADDYLSKPFHIEELLARIRAILRRSH",
    "phoQ": "MKKLLRLFFPLSLRVRFLLATAAVVLVLSLAYGMVALIGYSVSFDKTTFRLLRGESNLFYTLAKWENNKLHVELPENLDMQSPTMTLIYDENGQLLWAQRDVPWLMKMIQPDWLKSNGFHEIEADVNDTSLLLSGDHSIQQQLQEVREDDDDAEMTHSVAVNVYPATSRMPKLTIVVVDTIPVELKSSYMVWSWFIYVLSANLLLVIPLLWVAAAWSLRPIEALAQEVRELEEHNRELLNPATTRELTSLVRNLNRLLKSERERYDKYRTTLTDLTHSLKTPLAVLQSTLRSLRSEKMSVSDAEPVMLEQISRISQQIGYYLHRASMRGGTLLSRELHPVAPLLDNLTSALNKVYQRKGVNISLDISPEISFVGEQNDFVEVMGNVLDNACKYCLEFVEISARQTDEHLYIVVEDDGPGIPLSKREVIFDRGQRVDTLRPGQGVGLAVAREITEQYEGKIVAGDSMLGGARMEVIFGRQHSAPKDIKDGYTPR",
    "pmrA": "MKILIVEDDMLIGDGIKTGLSKMGFAVDWFTQGRDALHALQNNSYDLVLLDLNLPDMSGLDVLRTLRSADIHTPVLILSARSAVEDRVKGLDSGADDYLVKPFALEELNARLRALLRRGSSQ",
    "pmrB": "MLVKLLSRQLLLLWLIVFSVTLLSLFAVKWVSEHSFQQQLDTVMAQSLLPLSHLQGEPWLSAMRQQSGIQLSMFADRDVLWQDGDTQLHLLSHAPHWQQAISSLHSPQRSLVRHDGRYWLLSRAPLNFPDGDVALLLLYPVERLDVLSQSLTVWLVLTAVVLAVLSALGGLWLASRLLKPLSQLSEQVSSFNAQPTQEMVVEQSEMKIGSLALSLKTLASNTQQLLSAQQSLLDNVSHELRTPLARIHAAAELMQSHSEHSAWHSALNSLTSDVNDLSELVDDLLTYSRLDRLSQVCETVDVSALLRELLYSLSPQLLSQSGEVQLSSAQQCWIKGNPDLLQRAMRNLLSNALRYGKSQVCVRLAESDGQLLLTVDDDGPGIAPEQRQSVFEPFVRLDASRNRDSGGCGLGLAIVKSIAELHQGSVSVDEAEQGGARFSVHWPRQEEASHE",
}
GENE_START = 1000
SPACER = "ATGCCGATTGCATTGCCATGGCCATTGACCGTTAGCCGTTGACCGATTGCCAGTTGACCGGT" * 2


def _nt(prot: str) -> str:
    return "".join(CODONS.get(a, "GCG") for a in prot) + "TAA"


def _write_reference(d: Path) -> tuple[Path, Path, dict]:
    """A one-contig reference FASTA + GFF3 carrying the five genes, nothing else."""
    seq, gff, pos = [], [], 1
    layout = {}
    seq.append(SPACER)
    pos += len(SPACER)
    for g, prot in PROTS.items():
        nt = _nt(prot)
        layout[g] = (pos, pos + len(nt) - 1, nt)
        gff.append(f"ref\ttest\tgene\t{pos}\t{pos + len(nt) - 1}\t.\t+\t.\tID=gene-{g};gene={g}")
        gff.append(f"ref\ttest\tCDS\t{pos}\t{pos + len(nt) - 1}\t.\t+\t0\t"
                   f"ID=cds-{g};Parent=gene-{g};gene={g};locus_tag=REF_{g};product=test {g}")
        seq.append(nt)
        seq.append(SPACER)
        pos += len(nt) + len(SPACER)
    fa = d / "nuccore_TEST_REF.1.fna"
    fa.write_text(">ref test reference\n" + "\n".join(
        "".join(seq)[i:i + 70] for i in range(0, len("".join(seq)), 70)) + "\n")
    gp = d / "nuccore_TEST_REF.1.gff3"
    gp.write_text("##gff-version 3\n" + "\n".join(gff) + "\n")
    return fa, gp, layout


def _isolate(ref_fa: Path, out: Path, layout: dict) -> None:
    """The same genome with the damage the BI looks for: phoQ D150G, pmrB truncated by a stop,
    mgrB interrupted by a 600 bp 'IS element', phoP and pmrA untouched."""
    seq = "".join(l.strip() for l in ref_fa.read_text().splitlines()[1:])
    # phoQ: one substitution at residue 150
    s, e, nt = layout["phoQ"]
    i = s - 1 + 3 * 149
    seq = seq[:i] + CODONS["G"] + seq[i + 3:]
    # pmrB: a stop codon a third of the way in
    s, e, nt = layout["pmrB"]
    i = s - 1 + 3 * 120
    seq = seq[:i] + "TAA" + seq[i + 3:]
    # mgrB: 600 bp inserted in the middle
    s, e, nt = layout["mgrB"]
    i = s - 1 + 60
    ins = "GGATCCTTAGGCCTTAAGGCATCGATCGTAGCTAGCTTAACCGGTTAACCGGTTAAGGCCTTAAGG" * 10
    seq = seq[:i] + ins[:600] + seq[i:]
    out.write_text(">contig1 isolate\n" + "\n".join(seq[i:i + 70] for i in range(0, len(seq), 70)) + "\n")


def _bakta_gff(d: Path, iso: Path, layout: dict) -> Path:
    """The isolate's own annotation: phoP, phoQ and pmrA named, an IS transposase where the
    insertion is, and no mgrB (the interruption destroyed it) — the shape Bakta really gives."""
    off = 0
    rows = ["##gff-version 3"]
    s, e, nt = layout["mgrB"]
    rows.append(f"contig1\tbakta\tgene\t{s + 60}\t{s + 660}\t.\t+\t.\tID=gene-is;gene=tnpA")
    rows.append(f"contig1\tbakta\tCDS\t{s + 60}\t{s + 660}\t.\t+\t0\tID=cds-is;Parent=gene-is;"
                f"gene=tnpA;locus_tag=ISO_00001;product=IS5 family transposase")
    off = 600
    for g in ("phoP", "phoQ", "pmrA"):
        a, b, nt = layout[g]
        rows.append(f"contig1\tbakta\tgene\t{a + off}\t{b + off}\t.\t+\t.\tID=gene-{g};gene={g}")
        rows.append(f"contig1\tbakta\tCDS\t{a + off}\t{b + off}\t.\t+\t0\tID=cds-{g};"
                    f"Parent=gene-{g};gene={g};locus_tag=ISO_{g};product=test {g}")
    p = d / "isolate.gff3"
    p.write_text("\n".join(rows) + "\n")
    return p


def _alignment():
    import wgs_colistin as WC
    ref = "MKKFTLSLLLSLALSLSLSACSNDNNHEESPKQ"
    check("one substitution is one row, in the reference's numbering",
          [d["label"] for d in WC.differences(ref, ref.replace("ALS", "GLS"))] == ["A13G"])
    check("a truncation is one finding, not one per missing residue",
          [d["label"] for d in WC.differences(ref, ref[:12])] == ["A13_Q33del"],
          WC.differences(ref, ref[:12]))
    check("an internal deletion keeps its range",
          [d["label"] for d in WC.differences(ref, ref[:8] + ref[12:])] == ["L9_L12del"],
          WC.differences(ref, ref[:8] + ref[12:]))
    check("inserted residues are one row too",
          [d["label"] for d in WC.differences("MAAA", "MAKKAA")] == ["2insKK"],
          WC.differences("MAAA", "MAKKAA"))
    check("an identical protein has nothing to report", WC.differences(ref, ref) == [])
    check("the start codon reads as M, as the annotation does",
          WC.translate("GTGAAATTTTAA") == "MKF", WC.translate("GTGAAATTTTAA"))
    check("translation stops at the first stop codon",
          WC.translate("ATGAAATAAAAATTT") == "MK", WC.translate("ATGAAATAAAAATTT"))


def _end_to_end():
    """The real analysis on the fixture genome."""
    import ont_wgs_pipeline as OW
    import wgs_colistin as WC
    WC.bind(find_tool=OW.find_tool, run=OW.run, log=lambda *a: None, warn=lambda *a: None,
            read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
            fetch_genome=OW.fetch_ncbi_genome)
    have_blast = bool(OW.find_tool("blastn"))
    with tempfile.TemporaryDirectory() as t:
        d = Path(t)
        cache = d / "refs"
        cache.mkdir()
        ref_fa, ref_gff, layout = _write_reference(cache)
        out = d / "results"
        sdir = out / "samples" / "S1"
        sdir.mkdir(parents=True)
        asm = sdir / "S1_assembly.fasta"
        _isolate(ref_fa, asm, layout)
        gff = _bakta_gff(sdir, asm, layout)
        genes, ref, err = WC.reference_genes(str(ref_fa), cache)
        check("the reference's own annotation gives all five genes",
              sorted(genes) == ["mgrB", "phoP", "phoQ", "pmrA", "pmrB"], (sorted(genes), err))
        check("the reference protein is the one the GFF describes",
              genes["phoQ"]["protein"] == PROTS["phoQ"], genes.get("phoQ", {}).get("protein", "")[:40])
        r = {"sample": "S1", "status": "ok", "identification": {"species": "Klebsiella pneumoniae"},
             "bakta": {"files": {"gff3": str(gff)}},
             "amrfinder": [{"gene": "pmrB_T157P", "type": "AMR", "method": "POINTX",
                            "subtype": "POINT", "class": "COLISTIN"}]}
        res = WC.analyse("S1", r, asm, sdir, [{"spec": "x", "genes": genes, "ref": ref}],
                         d / "work", d / "log.txt")
        check("the analysis runs on an isolate", res.get("status") == "ok", res.get("status"))
        by = {g["gene"]: g for g in res.get("genes", [])}
        check("every gene is reported, found or not", sorted(by) == sorted(PROTS), sorted(by))
        check("an untouched gene is intact",
              by["phoP"]["verdict"] == "intact" and not by["phoP"]["substitutions"],
              by.get("phoP"))
        check("the substitution is found, in the reference's numbering",
              [s["label"] for s in by["phoQ"]["substitutions"]] == ["D150G"],
              by["phoQ"]["substitutions"])
        check("a gene read from the annotation says so", by["phoQ"]["source"] == "annotation")
        check("AMRFinderPlus's own point mutation on the gene is carried along",
              by["pmrB"]["amrfinder"] == ["pmrB_T157P"], by["pmrB"]["amrfinder"])
        if have_blast:
            check("a gene missing from the annotation is still found in the assembly",
                  by["pmrB"]["source"] == "blast", by["pmrB"]["source"])
            check("a premature stop is reported as a truncation, not as 300 substitutions",
                  by["pmrB"]["verdict"] == "truncated"
                  and len(by["pmrB"]["substitutions"]) <= 1, (by["pmrB"]["verdict"],
                                                              len(by["pmrB"]["substitutions"])))
            check("an interrupted mgrB is reported as interrupted",
                  by["mgrB"]["verdict"] == "interrupted by an insertion", by["mgrB"]["verdict"])
            check("the insertion is measured",
                  550 <= (by["mgrB"].get("insertion") or {}).get("length", 0) <= 650,
                  by["mgrB"].get("insertion"))
            check("the insertion is named from the isolate's own annotation",
                  any("transposase" in x.lower()
                      for x in (by["mgrB"].get("insertion") or {}).get("features", [])),
                  (by["mgrB"].get("insertion") or {}).get("features"))
        else:
            check("blastn checks (skipped — blastn is not installed here)", True)
        # the second reference marks a difference between reference strains
        other = dict(genes)
        other["phoQ"] = dict(genes["phoQ"],
                             protein=PROTS["phoQ"][:149] + "G" + PROTS["phoQ"][150:])
        res2 = WC.analyse("S1", r, asm, sdir,
                          [{"spec": "a", "genes": genes, "ref": ref},
                           {"spec": "b", "genes": other, "ref": dict(ref, accession="SECOND")}],
                          d / "work2", d / "log.txt")
        s2 = {g["gene"]: g for g in res2["genes"]}["phoQ"]["substitutions"][0]
        check("a change the second reference carries too is marked as such",
              s2.get("in_second_reference") is True, s2)
        check("the report names the second reference",
              (res2.get("second_reference") or {}).get("accession") == "SECOND")
        check("no PROVEAN installed means no score, not a zero",
              all("provean" not in s for g in res["genes"] for s in g["substitutions"]))
        # the tables
        rows = []
        WC.run_colistin([r], out, cache, d / "w3", d / "log.txt", refs_spec=str(ref_fa))
        check("run_colistin fills the isolate in", (r.get("colistin") or {}).get("status") == "ok")
        check("how many isolates of the run carry a change is counted",
              all(s.get("isolates_in_run", 0) >= 1
                  for g in r["colistin"]["genes"] for s in g["substitutions"]))
        written = {}

        def wcsv(path, data, cols=None):
            written[Path(path).name] = data
        WC.write_tables([r], out, wcsv)
        check("the two tables are written",
              "colistin_summary.csv" in written and "colistin_variants.csv" in written,
              sorted(written))
        summ = {x["gene"]: x for x in written.get("colistin_summary.csv", [])}
        check("the summary table carries the verdict of every gene",
              len(summ) == 5 and summ["phoP"]["verdict"] == "intact", sorted(summ))
        var = written.get("colistin_variants.csv", [])
        check("the variant table carries the substitution and where it came from",
              any(v["change"] == "D150G" and v["gene"] == "phoQ" for v in var), var[:2])


def _regressions():
    """One check per thing a reviewer found wrong before the release went out."""
    import ont_wgs_pipeline as OW
    import wgs_colistin as WC
    WC.bind(find_tool=OW.find_tool, run=OW.run, log=lambda *a: None, warn=lambda *a: None,
            read_fasta=OW.read_fasta, write_fasta=OW.write_fasta,
            fetch_genome=OW.fetch_ncbi_genome)
    with tempfile.TemporaryDirectory() as t:
        d = Path(t)
        cache = d / "refs"
        cache.mkdir()
        ref_fa, ref_gff, layout = _write_reference(cache)
        genes, ref, _ = WC.reference_genes(str(ref_fa), cache)
        out = d / "results"
        sdir = out / "samples" / "S1"
        sdir.mkdir(parents=True)
        asm = sdir / "S1_assembly.fasta"

        # 1. a gene the annotation named, with a mobile element inside it, is still "interrupted"
        seq = "".join(l.strip() for l in ref_fa.read_text().splitlines()[1:])
        s0, e0, nt = layout["mgrB"]
        ins = ("GGATCCTTAGGCCTTAAGGCATCGATCGTAGCTAGCTTAACCGGTTAACCGGTTAAGGCC" * 12)[:600]
        iso = seq[:s0 - 1 + 60] + ins + seq[s0 - 1 + 60:]
        asm.write_text(">contig1\n" + "\n".join(iso[i:i + 70] for i in range(0, len(iso), 70)) + "\n")
        gff = d / "ann.gff3"
        gff.write_text("##gff-version 3\n"
                       f"contig1\tbakta\tgene\t{s0}\t{e0 + 600}\t.\t+\t.\tID=g;gene=mgrB\n"
                       f"contig1\tbakta\tCDS\t{s0}\t{e0 + 600}\t.\t+\t0\tID=c;Parent=g;gene=mgrB;"
                       "locus_tag=ISO_1;product=MgrB\n")
        r = {"sample": "S1", "status": "ok", "identification": {"species": "K. pneumoniae"},
             "bakta": {"files": {"gff3": str(gff)}}}
        res = WC.analyse("S1", r, asm, sdir, [{"spec": "x", "genes": genes, "ref": ref}],
                         d / "w1", d / "log.txt")
        mg = {g["gene"]: g for g in res["genes"]}["mgrB"]
        check("a gene the annotator named can still be reported as interrupted",
              mg["verdict"] == "interrupted by an insertion", (mg["verdict"], mg.get("detail")))
        check("the insertion found that way is measured in base pairs",
              550 <= (mg.get("insertion") or {}).get("length", 0) <= 650, mg.get("insertion"))

        # 2. ISEScan is asked for only when a gene really is interrupted
        calls = []
        WC.analyse("S1", r, asm, sdir, [{"spec": "x", "genes": genes, "ref": ref}], d / "w2",
                   d / "log.txt", get_is=lambda: calls.append(1) or [])
        check("ISEScan is asked for when a gene is interrupted", calls == [1], calls)
        clean = seq
        asm.write_text(">contig1\n" + "\n".join(clean[i:i + 70] for i in range(0, len(clean), 70)) + "\n")
        calls2 = []
        r2 = dict(r, bakta={"files": {"gff3": str(_bakta_gff(d, asm, layout))}})
        WC.analyse("S1", r2, asm, sdir, [{"spec": "x", "genes": genes, "ref": ref}], d / "w3",
                   d / "log.txt", get_is=lambda: calls2.append(1) or [])
        check("ISEScan is not run when nothing is interrupted (it takes minutes a genome)",
              calls2 == [], calls2)

        # 3. the BLAST path keeps the reading frame even when the hit does not start at base 1
        if OW.find_tool("blastn"):
            one = clean[: layout["phoQ"][0] - 1] + layout["phoQ"][2] + clean[layout["phoQ"][1]:]
            cut = one[layout["phoQ"][0] - 1 + 1:]        # the contig starts one base into phoQ
            p2 = d / "shift.fasta"
            p2.write_text(">c2\n" + "\n".join(cut[i:i + 70] for i in range(0, len(cut), 70)) + "\n")
            hit = WC.blast_gene(p2, genes["phoQ"]["nt"], d / "w4", d / "log.txt", "q")
            prot = WC._orf(hit.get("region", ""), hit.get("frame", 0))
            check("a gene running off the end of a contig is still read in frame",
                  prot.startswith(genes["phoQ"]["protein"][1:20]), (hit.get("frame"), prot[:25]))
            check("and the report can say the assembly cut it, not the isolate",
                  hit.get("partial") is True, hit.get("partial"))
        else:
            check("the BLAST frame check (skipped — blastn is not installed here)", True)

        # 4. two copies of a gene far apart are not one gene with a huge insertion
        runs = []

        def fake_run(tool, args, logf, stdout_to=None, **kw):
            Path(stdout_to).write_text(
                "c1\t5000\t5306\t1\t307\t1464\t99.0\t500\n"
                "c1\t205000\t205155\t310\t465\t1464\t98.0\t200\n")
            runs.append(args)
            return 0
        old_run, old_ft, old_rf = WC.H.run, WC.H.find_tool, WC.H.read_fasta
        try:
            WC.bind(run=fake_run, find_tool=lambda n: type("T", (), {"name": n})(),
                    read_fasta=lambda p: [("c1", "A" * 210000)])
            h = WC.blast_gene(Path("x.fasta"), "A" * 1464, d / "w5", d / "log.txt", "q")
        finally:
            WC.bind(run=old_run, find_tool=old_ft, read_fasta=old_rf)
        check("a second copy 200 kb away is not read as a 200 kb insertion",
              h.get("gap", 0) < WC.MAX_INSERTION and h.get("hsps") == 1, (h.get("gap"), h.get("hsps")))

        # 5. a stop near the end of the protein is a truncation, not a list of substitutions
        short = dict(genes)
        full = genes["mgrB"]["protein"]
        rr = {"sample": "S2", "status": "ok", "identification": {"species": "K. pneumoniae"}}
        subs = WC.differences(full, full[:-4])
        check("losing the last residues reads as one deletion that reaches the C-terminus",
              len(subs) == 1 and subs[0]["pos"] + len(subs[0]["ref"]) - 1 == len(full), subs)

        # 6. a scorer that is installed but answers nothing is not reported as having scored
        res3 = WC.analyse("S1", r2, asm, sdir, [{"spec": "x", "genes": genes, "ref": ref}],
                          d / "w6", d / "log.txt", provean_db=str(d / "nope"))
        check("a score is claimed only when a score came back",
              res3["provean"] is False and res3["sift"] is False, (res3["provean"], res3["sift"]))


def _report():
    import wgs_report as WR
    r = {"colistin": {"status": "ok",
                      "reference": {"organism": "Klebsiella pneumoniae", "strain": "MGH 78578",
                                    "accession": "NC_009648.1"},
                      "second_reference": {"accession": "CP014696.2"},
                      "provean": False, "provean_db": "",
                      "genes": [
                          {"gene": "mgrB", "verdict": "interrupted by an insertion",
                           "detail": "768 bp inserted inside mgrB — the annotation calls it: IS5 family transposase",
                           "source": "blast", "ref_length": 47, "iso_length": 12,
                           "substitutions": [], "insertion": {"length": 768,
                                                              "features": ["IS5 family transposase"]},
                           "amrfinder": []},
                          {"gene": "phoQ", "verdict": "substitutions", "detail": "D150G",
                           "source": "annotation", "ref_length": 487, "iso_length": 487,
                           "substitutions": [{"pos": 150, "ref": "D", "alt": "G",
                                              "kind": "substitution", "label": "D150G",
                                              "in_second_reference": False,
                                              "isolates_in_run": 3}],
                           "amrfinder": []}]}}
    h = WR.section_colistin(r)
    check("the report has the colistin section", "Colistin resistance" in h)
    check("the disrupted gene is marked, not buried", "interrupted by an insertion" in h
          and "768 bp" in h)
    check("the insertion is named as the annotation named it", "IS5 family transposase" in h)
    check("the substitution and its evidence are printed",
          "D150G" in h and "not in the second reference" in h and "3 isolates" in h)
    check("the report says plainly which scoring tool was not installed",
          "Not installed on the computer that ran this" in h and "PROVEAN" in h
          and "SIFT4G" in h and "--colistin" in h, h[:300])
    check("the report explains why PolyPhen-2 is not among them",
          "PolyPhen-2 is not run" in h and "human proteins only" in h)
    check("the report refuses to call the isolate resistant",
          "not by itself a resistant isolate" in h)
    check("the lollipop figure is drawn", "<svg" in h and "D150G" in h)
    check("the table the BI can redraw from is named", "colistin_variants.csv" in h)
    svg = WR._lolliplot("phoQ", 487, [{"pos": 150, "label": "D150G", "kind": "substitution",
                                       "isolates_in_run": 3},
                                      {"pos": 155, "label": "A155T", "kind": "substitution",
                                       "isolates_in_run": 1}])
    check("two changes close together do not sit on one another",
          svg.count("<text") >= 4 and "paint-order" in svg)
    check("a gene with nothing on it gets no figure", WR._lolliplot("phoP", 100, []) == "")
    crowded = [{"pos": 10 + i, "label": "A%dG" % (10 + i), "kind": "substitution",
                "isolates_in_run": 1} for i in range(8)]
    svg = WR._lolliplot("mgrB", 47, crowded)
    ht = int(re.search(r'height="(\d+)"', svg).group(1))
    ys = [float(y) for y in re.findall(r'<text[^>]*y="(-?[\d.]+)"', svg)]
    check("eight changes in one loop all stay inside the picture",
          min(ys) > 0 and max(ys) < ht, (ht, min(ys), max(ys)))
    told = WR._colistin_tools({"provean": False, "provean_installed": True, "sift": False,
                               "sift_installed": False, "provean_db": "/db/swissprot"})
    check("a scorer that is installed but answered nothing is not reported as having scored",
          "installed but returned no score" in told and "Substitutions scored with" not in told,
          told[:160])
    r2 = {"colistin": {"status": "no reference genome for this species — nothing to compare with"}}
    check("a species with no reference says so instead of an empty table",
          "nothing to compare with" in WR.section_colistin(r2))
    check("a run from before v2.82 shows no colistin section at all",
          WR.section_colistin({}) == "")


def _wiring():
    m = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    pl = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text(encoding="utf-8")
    xr = (ROOT / "backend" / "wgs_extras.py").read_text(encoding="utf-8")
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    sh = (ROOT / "setup_wgs.sh").read_text(encoding="utf-8")
    for f in ("wgs_run_colistin", "wgs_colistin_refs"):
        check(f"RunParams carries {f}", f"    {f}:" in m)
    check("the run command can turn the step off", '"--skip_colistin"' in m)
    check("the run command passes the reference strain", '"--colistin_refs"' in m)
    check("the pipeline takes the options", '"--skip_colistin"' in pl and '"--colistin_refs"' in pl)
    check("the step is part of the run-level extras",
          '("colistin", args.skip_colistin)' in pl and '"colistin"' in xr)
    check("it can be added to a finished run from the job page",
          '"colistin": "Colistin genes' in m)
    check("the console has the switch and the reference box",
          '["wgs_run_colistin",' in page and '["wgs_colistin_refs",' in page)
    check("setup_wgs.sh can install the colistin extras",
          "--colistin)" in sh and "ngamp-provean" in sh)
    check("a missing scoring tool names the command that installs it",
          "setup_wgs.sh --colistin" in sh)
    check("setup_wgs.sh installs SIFT4G and ISEScan too",
          "sift4g" in sh and "isescan" in sh)
    check("the three tools are looked for in their own environments",
          '"ngamp-provean"' in pl and '"ngamp-isescan"' in pl and '"ngamp-sift"' in pl)
    check("the colistin tables are written with the other tables",
          "WC.write_tables(results, out, write_csv)" in xr)
    check("the delivered package carries the colistin table",
          "colistin_genes.tsv" in (ROOT / "backend" / "wgs_package.py").read_text(encoding="utf-8"))


def _argparse():
    import ont_wgs_pipeline as OW
    a = OW.parse_args(["--input", "x", "--output", "y"])
    check("the colistin step is on by default", a.skip_colistin is False)
    check("no reference strain unless given", a.colistin_refs == "")
    b = OW.parse_args(["--input", "x", "--output", "y", "--skip_colistin",
                       "--colistin_refs", "NC_009648.1"])
    check("the two options are read",
          b.skip_colistin is True and b.colistin_refs == "NC_009648.1")


def main():
    print("Colistin resistance: mgrB, phoP, phoQ, pmrA, pmrB (v2.82.0)")
    for fn in (_alignment, _end_to_end, _regressions, _report, _wiring, _argparse):
        try:
            fn()
        except Exception:
            check(fn.__name__, False, traceback.format_exc()[-500:])
    print("")
    if FAILS:
        print(f"{len(FAILS)} check(s) failed: " + ", ".join(FAILS))
        return 1
    print("All colistin checks passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(1)
