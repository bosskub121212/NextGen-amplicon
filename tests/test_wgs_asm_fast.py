#!/usr/bin/env python3
"""WGS v2.58: Unicycler as a second assembler (alone or compared with Flye / SPAdes) and QUAST on every
sample — argument builders, Unicycler / QUAST output parsing, the selection rule, pipeline wiring,
deliverables. No bioinformatics tools needed."""
import json
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


QUAST2 = """Assembly\tS1_Flye\tS1_Unicycler
# contigs (>= 0 bp)\t3\t2
# contigs\t3\t2
Largest contig\t4600000\t4641652
Total length\t4700000\t4700500
Reference length\t4641652\t4641652
GC (%)\t50.70\t50.72
N50\t4600000\t4641652
NGA50\t4590000\t4641000
L50\t1\t1
# misassemblies\t2\t0
Genome fraction (%)\t99.120\t99.871
# mismatches per 100 kbp\t3.10\t1.20
# indels per 100 kbp\t0.50\t0.40
"""
QUAST1 = """Assembly\tS1_SPAdes
# contigs\t85
Largest contig\t512000
Total length\t4650000
GC (%)\t50.6
N50\t150000
L50\t9
"""


def t_module(tmp: Path):
    import wgs_assemblers as WA
    fa = tmp / "uni.fasta"
    fa.write_text(">1 length=4641652 depth=1.00x circular=true\n" + "A" * 1200 + "\n"
                  ">2 length=900 depth=8.5x\n" + "C" * 900 + "\n"
                  ">3 length=1500 depth=2.25\n" + "G" * 1500 + "\n")
    recs, info = WA.parse_unicycler_fasta(fa, 1000)
    check("unicycler: contigs below min length dropped, longest first", [r[0] for r in recs] == ["3", "1"], recs)
    check("unicycler: circular=true read", info["1"]["circular"] is True and info["3"]["circular"] is False, info)
    check("unicycler: depth with and without x kept as relative depth", info["1"]["rel_depth"] == 1.0
          and info["3"]["rel_depth"] == 2.25, info)
    check("fix6: Unicycler's relative depth is not shown as read depth", info["1"]["cov"] == "", info)

    sr_pe = {"paired": True, "r1": Path("/w/r1.fq.gz"), "r2": Path("/w/r2.fq.gz")}
    sr_se = {"paired": False, "r1": Path("/w/r1.fq.gz"), "r2": None}
    a = [str(x) for x in WA.unicycler_args(sr_pe, Path("/w/long.fq.gz"), Path("/w/uni"), 8, 500)]
    check("unicycler args: paired + long", a[a.index("-1") + 1] == "/w/r1.fq.gz" and a[a.index("-2") + 1] == "/w/r2.fq.gz"
          and a[a.index("-l") + 1] == "/w/long.fq.gz" and "--min_fasta_length" in a and "500" in a, a)
    b = [str(x) for x in WA.unicycler_args(sr_se, None, Path("/w/uni"), 8, 500)]
    check("unicycler args: single-end, no long reads", "-s" in b and "-l" not in b and "-1" not in b, b)

    q = [str(x) for x in WA.quast_args([(Path("/a.fa"), "S1_Flye"), (Path("/b.fa"), "S1_Unicycler")], Path("/q"), 4, 500,
                                       Path("/ref.fna"))]
    check("quast args: labels, reference, min contig", q[q.index("--labels") + 1] == "S1_Flye,S1_Unicycler"
          and q[q.index("-r") + 1] == "/ref.fna" and q[q.index("--min-contig") + 1] == "500"
          and q[-2:] == ["/a.fa", "/b.fa"], q)
    q1 = [str(x) for x in WA.quast_args([(Path("/a.fa"), "S1_SPAdes")], Path("/q"), 4, 500, None)]
    check("quast args: no reference → no -r", "-r" not in q1, q1)

    (tmp / "r2.tsv").write_text(QUAST2)
    R = WA.parse_quast_report(tmp / "r2.tsv")
    check("quast: two columns", R["labels"] == ["S1_Flye", "S1_Unicycler"], R["labels"])
    check("quast: numbers parsed", R["by"]["S1_Unicycler"]["Genome fraction (%)"] == 99.871
          and R["by"]["S1_Flye"]["# contigs"] == 3, R["by"])
    (tmp / "r1.tsv").write_text(QUAST1)
    R1 = WA.parse_quast_report(tmp / "r1.tsv")
    check("quast: one column without reference rows", R1["labels"] == ["S1_SPAdes"]
          and "Genome fraction (%)" not in R1["by"]["S1_SPAdes"] and R1["by"]["S1_SPAdes"]["N50"] == 150000)
    check("quast: missing file → None", WA.parse_quast_report(tmp / "nope.tsv") is None)

    C = lambda circ, comp, n, lab="Flye": {"label": lab, "circular_chromosome": circ, "completeness": comp, "contigs": n}  # noqa
    r = WA.choose_assembly(C(False, 99.9, 1), C(True, 98.0, 5, "Unicycler"))
    check("rule: a circular chromosome wins first", r["picked"] == "unicycler" and r["step"] == "circular", r)
    r = WA.choose_assembly(C(True, 98.0, 3), C(True, 99.5, 4, "Unicycler"))
    check("rule: completeness ≥ 1 point decides next", r["picked"] == "unicycler" and r["step"] == "completeness", r)
    check("rule: the reason names both values", "99.5" in r["reason"] and "98.0" in r["reason"], r["reason"])
    r = WA.choose_assembly(C(True, 98.0, 3), C(True, 98.6, 2, "Unicycler"))
    check("rule: < 1 point → fewer contigs decides", r["picked"] == "unicycler" and r["step"] == "contigs", r)
    r = WA.choose_assembly(C(True, None, 3), C(True, 99.0, 4, "Unicycler"))
    check("rule: completeness missing on one side → step skipped", r["picked"] == "current" and r["step"] == "contigs", r)
    r = WA.choose_assembly(C(True, 99.0, 2), C(True, 99.0, 2, "Unicycler"))
    check("rule: tie → the current method", r["picked"] == "current" and r["step"] == "tie" and r["label"] == "Flye", r)


def t_pipeline(tmp: Path):
    import ont_wgs_pipeline as OW
    a = OW.parse_args(["--input", "x", "--output", "y", "--assembler", "both"])
    check("cli: --assembler both", a.assembler == "both")
    check("cli: default assembler", OW.parse_args(["--input", "x", "--output", "y"]).assembler == "default")
    W = OW._wanted_assembler
    check("wanted: hybrid + both", W("hybrid", False, "both") == "both")
    check("wanted: short + unicycler", W("short", False, "unicycler") == "unicycler")
    check("wanted: long-only → current method (Review Focus 4)", W("long", False, "both") == "default")
    check("wanted: supplied assembly → current", W("assembly", False, "unicycler") == "default")
    check("wanted: fungi → current", W("short", True, "both") == "default")
    check("wanted: default stays default", W("hybrid", False, "default") == "default")
    check("tools: unicycler and QUAST envs known", OW.TOOL_ENVS.get("unicycler") == ["ngamp-unicycler"]
          and OW.TOOL_ENVS.get("quast.py") == ["ngamp-quast"])

    # _unicycler_step with fake tools
    wdir = tmp / "w"
    (wdir / "logs").mkdir(parents=True)
    args = a
    args.threads, args.min_contig, args.skip_short_polish = 2, 500, True
    sr = {"paired": True, "r1": tmp / "r1.fq.gz", "r2": tmp / "r2.fq.gz", "sig": "srsig"}
    calls = []

    def fake_run(tool, argv, logfile, **kw):
        calls.append([str(x) for x in argv])
        out = Path(argv[argv.index("-o") + 1])
        out.mkdir(parents=True, exist_ok=True)
        (out / "assembly.fasta").write_text(">1 length=2000 depth=1.0x circular=true\n" + "A" * 2000 + "\n"
                                            ">2 length=300 depth=3x\n" + "C" * 300 + "\n")
        (out / "assembly.gfa").write_text("H\n")
        return 0
    old_run, old_find = OW.run, OW.find_tool
    try:
        OW.run, OW.find_tool = fake_run, (lambda n: "unicycler" if n == "unicycler" else None)
        d, info, lab = OW._unicycler_step("S1", sr, None, "lsig", wdir, args, wdir / "logs", lambda *x: None, "short")
        check("unicycler step: filtered draft + circular info", d.exists() and info["1"]["circular"] is True
              and "2" not in info, info)
        n = len(calls)
        OW._unicycler_step("S1", sr, None, "lsig", wdir, args, wdir / "logs", lambda *x: None, "short")
        check("unicycler step: Run again does not re-assemble (Review Focus 5)", len(calls) == n, calls)
        OW.run = lambda *x, **k: 1
        w2 = tmp / "w2"
        (w2 / "logs").mkdir(parents=True)
        e = None
        try:
            OW._unicycler_step("S1", sr, None, "lsig", w2, args, w2 / "logs", lambda *x: None, "short")
        except OW.UnicyclerFailed as ex:
            e = ex
        check("unicycler step: failure raises UnicyclerFailed", e is not None)
        check("unicycler step: a failed step is not marked done", not any(w2.glob(".done*"))
              and not OW.is_done(w2, "unicycler", "x"), list(w2.iterdir()))
        OW.find_tool = lambda n: None
        e = None
        try:
            OW._unicycler_step("S1", sr, None, "lsig", w2, args, w2 / "logs", lambda *x: None, "short")
        except OW.UnicyclerFailed as ex:
            e = ex
        check("unicycler step: not installed → UnicyclerFailed", e is not None)
    finally:
        OW.run, OW.find_tool = old_run, old_find

    src = (ROOT / "backend" / "ont_wgs_pipeline.py").read_text(encoding="utf-8")
    i7c = src.index("# ── 7c. mapping to the closest reference genome")
    iq = src.index("# ── 7d. QUAST")
    i5b = src.index("# ── 5b. CheckM2")
    check("pipeline: QUAST runs after the closest-reference mapping", i7c < iq < i5b)
    check("pipeline: results carry assembler_choice and quast", 'res["assembler_choice"]' in src and 'res["quast"]' in src)
    check("pipeline: preflight refuses when Unicycler is missing",
          "ติดตั้ง Unicycler ก่อน: bash ~/r16s-app/setup_wgs.sh --tools-only" in src)
    check("pipeline: compare uses the written rule", "WA.choose_assembly(" in src)
    check("pipeline: default runs keep their caches (msig only changes for unicycler / both)",
          'if args.assembler != "default"' in src)


def _fake_result(tmp: Path, compared=True):
    import wgs_assemblers as WA
    sd = tmp / "res" / "samples" / "S1"
    (sd / "quast" / "icarus_viewers").mkdir(parents=True)
    (sd / "quast" / "report.tsv").write_text(QUAST2)
    (sd / "quast" / "report.html").write_text("<html>quast</html>")
    (sd / "quast" / "icarus.html").write_text("<html>icarus</html>")
    (sd / "quast" / "icarus_viewers" / "contig_size_viewer.html").write_text("x")
    (sd / "quast" / "basic_stats").mkdir()
    (sd / "quast" / "basic_stats" / "big.pdf").write_text("x" * 10)
    seq = "ACGT" * 600
    (sd / "S1_assembly.fasta").write_text(f">S1_c1 len={len(seq)}\n{seq}\n")
    (sd / "other_assembler").mkdir()
    (sd / "other_assembler" / "S1_flye_assembly.fasta").write_text(f">1\n{seq}\n")
    sel = WA.choose_assembly({"label": "Flye", "circular_chromosome": False, "completeness": 99.0, "contigs": 3},
                             {"label": "Unicycler", "circular_chromosome": True, "completeness": 99.2, "contigs": 2})
    q = WA.parse_quast_report(sd / "quast" / "report.tsv")
    q.update({"reference": {"accession": "GCF_000005845.2", "organism": "Escherichia coli K-12"}, "dir": "quast",
              "version": "5.2.0"})
    res = {"sample": "S1", "status": "ok", "seq_mode": "hybrid", "assembly": {"polish": "Polypolish + Pypolca"},
           "assembler": "Unicycler",
           "assembler_choice": {"requested": "both", "used": "Unicycler", "compared": compared, "note": "",
                                "selection": sel if compared else None,
                                "other": {"label": "Flye", "fasta": "other_assembler/S1_flye_assembly.fasta"}
                                if compared else None},
           "quast": q}
    (sd / "result.json").write_text(json.dumps(res))
    return sd, res


def t_deliverables(tmp: Path):
    import wgs_package as WP
    import wgs_report as WR
    sd, res = _fake_result(tmp)
    out = tmp / "pkg"
    WP.build_package(sd.parent.parent, "S1", out)
    root = out / "S1"
    check("package: QUAST folder with report + icarus", (root / "2.Assembly" / "QUAST" / "report.html").exists()
          and (root / "2.Assembly" / "QUAST" / "report.tsv").exists()
          and (root / "2.Assembly" / "QUAST" / "icarus_viewers" / "contig_size_viewer.html").exists())
    check("package: QUAST basic_stats left out", not (root / "2.Assembly" / "QUAST" / "basic_stats").exists())
    check("package: the other assembler's FASTA", (root / "2.Assembly" / "Other_assembler" / "S1_flye_assembly.fasta").exists())
    h = WR.section_quast(res)
    check("report: QUAST table with both assemblies", "QUAST" in h and "S1_Flye" in h and "S1_Unicycler" in h
          and "Genome fraction" in h, h[:300])
    check("report: reference named", "Escherichia coli K-12" in h and "GCF_000005845.2" in h)
    check("report: the selection reason (English)", "chromosome closed into a circular contig" in h, h[-400:])
    check("report: no QUAST → empty section", WR.section_quast({"sample": "S1"}) == "")
    import wgs_customer_report as CR
    used = set()
    c = CR.s_assembly("S1", res, root, used)
    check("customer report: Table 1 from QUAST with the reference", "Table 1. Assembly statistics (QUAST 5.2.0; reference: "
          "Escherichia coli K-12 GCF_000005845.2)" in c, c[-500:])
    check("customer report: Unicycler / QUAST cited", {"unicycler", "quast"} <= used, used)
    check("customer report: says which assembler and why (English)", "Unicycler" in c
          and "chromosome closed into a circular contig" in c)
    res2 = dict(res)
    res2.pop("quast")
    res2.pop("assembler_choice")
    c2 = CR.s_assembly("S1", res2, root, set())
    check("customer report: without QUAST → today's caption",
          "computed by the app in the way QUAST reports them" in c2)
    import result_preview_more as RP
    run_dir = sd.parent.parent
    (run_dir / "wgs_results.json").write_text(json.dumps([res]))
    pv = json.dumps(RP.build_wgs(run_dir), ensure_ascii=False)
    check("preview: QUAST table", "QUAST" in pv and "Genome fraction" in pv, pv[:300])
    check("fix8: preview keeps QUAST decimals", "99.87" in pv, pv[:500])


def t_wiring(tmp: Path):
    main_src = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    check("RunParams: wgs_assembler default 'default'", 'wgs_assembler:        str   = "default"' in main_src)
    check("main.py passes --assembler", '"--assembler"' in main_src)
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    for k in ('"wgs_assembler"', "วิธีประกอบจีโนม", "เทียบทั้งสองวิธี", '["unicycler"', '["both"'):
        check(f"form offers {k}", k in page)
    check("job page shows the assembler", "p.wgs_assembler" in page)
    sw = (ROOT / "setup_wgs.sh").read_text(encoding="utf-8")
    check("setup_wgs.sh: ngamp-unicycler env", "create -y -n ngamp-unicycler" in sw and "unicycler" in sw)
    check("setup_wgs.sh: ngamp-quast env", "create -y -n ngamp-quast" in sw and "quast" in sw)
    # without the pins the solver picks quast 4.6 (broken entry point) or 5.3 on Python 3.13 (no distutils)
    check("setup_wgs.sh: QUAST pinned to >=5.2 on Python 3.11", '"quast>=5.2" python=3.11' in sw)
    up = (ROOT / "upgrade.sh").read_text(encoding="utf-8")
    check("upgrade.sh checks both envs", "env_has ngamp-unicycler unicycler" in up and "env_has ngamp-quast quast.py" in up)
    fast = (ROOT / "tests" / "test_fast.py").read_text(encoding="utf-8")
    check("registered in test_fast", "import test_wgs_asm_fast" in fast)


def t_review_fixes(tmp: Path):
    import wgs_assemblers as WA
    import ont_wgs_pipeline as OW
    import wgs_report as WR
    # fix12: an English reason for the English reports
    r = WA.choose_assembly({"label": "Flye", "circular_chromosome": False, "completeness": 99.0, "contigs": 3},
                           {"label": "Unicycler", "circular_chromosome": True, "completeness": 99.2, "contigs": 2})
    check("fix12: English reason", "circular contig" in r.get("reason_en", "") and "Unicycler" in r["reason_en"], r)
    # fix1 / fix2 / fix9 / fix10: the comparison with a real run_checkm2 and a fake checkm2
    wdir, sdir = tmp / "cmpw", tmp / "cmps"
    (wdir / "logs").mkdir(parents=True)
    sdir.mkdir()
    db = tmp / "ckdb"
    db.mkdir()
    big = "ACGT" * 400
    cur = tmp / "cur.fa"
    cur.write_text(f">a\n{big}\n>b\n{big}\n>tiny\nACGTACGT\n")
    uni = tmp / "uni.fa"
    uni.write_text(f">1\n{big}\n>2\n{big}\n")
    calls = []

    def fake_run(tool, argv, logfile, **kw):
        argv = [str(x) for x in argv]
        calls.append(argv)
        od = Path(argv[argv.index("--output-directory") + 1])
        od.mkdir(parents=True, exist_ok=True)
        comp = "99.5" if "Unicycler" in str(od) else "97.0"
        (od / "quality_report.tsv").write_text("Name\tCompleteness\tContamination\n" f"assembly\t{comp}\t0.5\n")
        return 0
    old = OW.run, OW.find_tool
    try:
        OW.run = fake_run
        OW.find_tool = lambda n: OW.Tool("checkm2", Path("/bin/true"), Path("/bin")) if n == "checkm2" else None
        args = OW.parse_args(["--input", "x", "--output", "y", "--assembler", "both"])
        args.threads, args.min_contig = 2, 500
        res = OW._compare_assemblies("S1", "Flye", (cur, {}), (uni, {}), False, wdir, sdir, args,
                                     {"checkm2_db": str(db)}, wdir / "logs", lambda *x: None)
        check("fix1: comparison runs CheckM2 in folders it creates", len(calls) == 2, calls)
        check("fix1: picked by completeness", res["pick_uni"] and res["sel"]["step"] == "completeness", res["sel"])
        check("fix10: contigs below min contig not counted", res["sel"]["values"]["current"]["contigs"] == 2,
              res["sel"]["values"])
        OW._compare_assemblies("S1", "Flye", (cur, {}), (uni, {}), False, wdir, sdir, args,
                               {"checkm2_db": str(db)}, wdir / "logs", lambda *x: None)
        check("fix2: Run again re-uses both comparison CheckM2 results", len(calls) == 2, len(calls))
        check("fix1: the other assembly is kept", (sdir / "other_assembler" / "S1_flye_assembly.fasta").exists())
    finally:
        OW.run, OW.find_tool = old
    # fix3: short_polish follows the picked assembly
    res = {"short_polish": "Polypolish + Pypolca"}
    OW._apply_unicycler(res, "hybrid", "")
    check("fix3: Unicycler picked without polishing → no polish claimed", "short_polish" not in res
          and res["assembler"] == "Unicycler", res)
    res = {}
    OW._apply_unicycler(res, "hybrid", "Polypolish")
    check("fix3: Unicycler's own polish label", res.get("short_polish") == "Polypolish", res)
    # fix4: methods text
    ok_default = [{"quast": {"labels": ["S1_Flye"]}, "assembler_choice": {"applied": "default"}}]
    m = WR._methods_unicycler_quast(ok_default, lambda t: " 1.0")
    check("fix4: default run → QUAST sentence only", "QUAST" in m and "Unicycler" not in m, m)
    ok_both = [{"quast": {"labels": ["a", "b"]}, "seq_mode": "hybrid",
                "assembler_choice": {"applied": "both", "uni_polish": ""}}]
    m = WR._methods_unicycler_quast(ok_both, lambda t: " 1.0")
    check("fix4: compare run → Unicycler + rule", "Unicycler" in m and "fewer contigs" in m, m)
    check("fix4: no polish claimed when Unicycler was not polished", "Polypolish" not in m, m)
    # fix5: selection shown without QUAST
    sel = WA.choose_assembly({"label": "SPAdes", "circular_chromosome": False, "completeness": None, "contigs": 1},
                             {"label": "Unicycler", "circular_chromosome": False, "completeness": None, "contigs": 3})
    h = WR.section_quast({"assembler_choice": {"selection": sel}})
    check("fix5: selection printed when QUAST is missing", "fewer contigs" in h or "SPAdes" in h, h)
    h = WR.section_quast({"assembler_choice": {"note": WA.UNICYCLER_NA}})
    check("fix5: note printed when QUAST is missing", WA.UNICYCLER_NA in h or "Unicycler" in h, h)


SECTIONS = [("module", t_module), ("pipeline", t_pipeline), ("deliverables", t_deliverables), ("wiring", t_wiring),
            ("review fixes", t_review_fixes)]


def main():
    print("WGS: Unicycler + QUAST")
    tmp = Path(tempfile.mkdtemp(prefix="wgsasm_"))
    for name, fn in SECTIONS:
        try:
            fn(tmp)
        except Exception:
            check(f"{name}: section ran", False, traceback.format_exc())


if __name__ == "__main__":
    main()
    print("\n" + ("all WGS assembler checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
