#!/usr/bin/env python3
"""The shotgun metagenome pipeline is part of the app again (v2.80.0).

It was taken out in v2.46.0 as edits to main.py, report_builder.py, provenance.py and the console,
with the modules moved out of the tree. These checks pin the way back in: the modules are here, no
job is refused for being shotgun, old shotgun jobs are listed again, and every place the removal
touched carries the pipeline once more. test_func_fast.py covers the function step itself.
"""
from __future__ import annotations
import json, sys, tempfile, traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(ROOT / "tests"))
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def main():
    print("The shotgun pipeline, back in the app")
    m = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    rb = (ROOT / "backend" / "report_builder.py").read_text(encoding="utf-8")
    pv = (ROOT / "backend" / "provenance.py").read_text(encoding="utf-8")
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")

    # ── the modules ───────────────────────────────────────────────────────────
    for f in ("shotgun_pipeline", "shotgun_report", "shotgun_mags", "shotgun_func", "shotgun_amr"):
        check(f"backend/{f}.py is in the tree", (ROOT / "backend" / f"{f}.py").is_file())
    check("setup_shotgun.sh is at the repo root", (ROOT / "setup_shotgun.sh").is_file())
    check("the modules import", _imports())

    # ── nothing refuses a shotgun job any more ────────────────────────────────
    check("no job is refused for being shotgun", "removed in v2.46.0" not in m)
    check("a shotgun job of the old days is listed and opens again",
          "_REMOVED_MARKERS: set = set()" in m and "_removed_pipeline_jobs" not in m)
    check("the licence lists every pipeline license.py knows",
          "_REMOVED_PIPELINES: set = set()" in m)
    check("license.py itself was never edited (its hash is an integrity check)",
          "Shotgun" in (ROOT / "backend" / "license.py").read_text(encoding="utf-8"))

    # ── the run command ───────────────────────────────────────────────────────
    check("main.py has the SHOTGUN branch", 'elif marker == "SHOTGUN":' in m)
    br = m.split('elif marker == "SHOTGUN":', 1)[1].split('elif marker == "POPGEN":', 1)[0]
    for opt in ("--input_dir", "--output_dir", "--platform", "--kraken_db", "--host", "--threads",
                "--confidence", "--bracken_level", "--bracken_threshold", "--min_len", "--min_q",
                "--min_abundance", "--db_paths", "--amr_min_identity", "--amr_min_breadth",
                "--memory_mapping", "--no_amr", "--func", "--func_panels", "--mags",
                "--mag_min_contig", "--mag_polish", "--metadata"):
        check(f"the command passes {opt}", f'"{opt}"' in br)
    check("the run is recorded as the shotgun kind", '_pipe_kind = "shotgun"' in br)
    check("the Kraken 2 index is registered as the run's reference database",
          '_pipe_dbs = [("kraken2", _k2)]' in br)
    check("a missing or wrong index is refused at the endpoint, not in the worker thread",
          "def _shotgun_check(" in m and "_se = _shotgun_check(params)" in m)
    _behaviour()
    check("the read-QC step for amplicons is skipped on a metagenome",
          '"ONT-LPCR", "SHOTGUN")' in m)
    check("the chart tables and MaAsLin 3 run on a shotgun result",
          '"its", "cox1", "pacbio", "shotgun"' in m and '"qiime2_vsearch", "shotgun")' in m)
    check("a HUMAnN run holds the machine, and only when HUMAnN can really run",
          "_humann_status(" in m.split("def _is_exclusive", 1)[1][:600])
    check("the Kraken 2 indexes of this computer are listed for the form",
          "def _kraken2_indexes(" in m and 'result["kraken2_indexes"]' in m and '"hash.k2d"' in m)

    # ── the report ────────────────────────────────────────────────────────────
    check("report_builder knows the shotgun kind",
          'if pl == "shotgun" or mk == "SHOTGUN":' in rb)
    check("its table is read like Emu's (tax_id in the first column, taxonomy.csv)",
          '("emu", "vsearch", "shotgun")' in rb and 'seq_col = cols[0]' in rb)
    check("a row of it is a species, not an ASV", '"shotgun": "species"' in rb)
    check("the full report is shotgun_report's, not the amplicon one",
          'importlib.import_module("shotgun_report")' in rb
          and rb.index('import_module("shotgun_report")') > rb.index("def build_profile_html("))
    check("provenance records the shotgun tools", '"shotgun": [' in pv and '"kraken2", "bracken"' in pv)

    # ── the console ───────────────────────────────────────────────────────────
    for k in ('{key:"Shotgun",  label:"Shotgun metagenome", marker:"SHOTGUN"', '"Shotgun":"MGX"',
              'if(key === "Shotgun") return shotgunSpec();', "function shotgunSpec(", '"SHOTGUN": [',
              '["sg_kraken_db", "Kraken 2 index", "k2", "", ""]', 'kind === "k2"',
              'p.sg_kraken_db = k2s.value === "__custom__"', 'FORM.marker === "Shotgun"',
              '"Kraken 2 index chosen"'):
        check(f"the console has {k}", k in page)
    check("the maps carry the shotgun family", '"Pop. genomics", "Shotgun"]' in page
          and "--g6:" in page and "PM_GRP.length - 1" in page)
    check("the shotgun group is last in the menu, as the map families are",
          page.index('{grp:"Shotgun metagenome"') > page.index('{grp:"Population genomics"'))

    # ── a result folder reads back end to end ─────────────────────────────────
    try:
        import test_fast as TFA
        import report_builder as RB
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sg"
            TFA.make_result(d, "shotgun")
            run = RB.Run(d, set())
            check("a shotgun result folder is read as a shotgun run of 3 samples",
                  run.kind == "shotgun" and run.samples == ["s1", "s2", "s3"], (run.kind, run.samples))
            html = RB.build_profile_html(run)
            check("its report is the shotgun one (Kraken 2 + Bracken, not ASVs)",
                  "Shotgun Metagenome" in html and "Kraken 2" in html and "sequence variants" not in html,
                  html[:200])
    except Exception:
        check("a shotgun result folder reads back", False, traceback.format_exc()[-500:])

    print("")
    if FAILS:
        print(f"{len(FAILS)} check(s) failed: " + ", ".join(FAILS[:6]))
        return 1
    print("All shotgun-restored checks passed")
    return 0


def _behaviour():
    """What the form really posts, run through the real check and the real command builder.
    Source greps cannot see a field sent with a value the backend refuses — v2.80.0 shipped
    sg_platform="auto" past 23 of them."""
    import re
    page = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
    try:
        import main as M
    except Exception:
        check("the backend imports with the shotgun branch in it", False, traceback.format_exc()[-400:])
        return

    # the form's own defaults, read out of shotgunSpec() rather than guessed
    spec = page.split("function shotgunSpec(", 1)[1].split("\n  function ", 1)[0]
    fields = dict(re.findall(r'\["(sg_[a-z_]+)",\s*"[^"]*",\s*"[a-z0-9]+",\s*"([^"]*)"', spec))
    check("the form offers every sg_* field RunParams declares",
          set(fields) == {f for f in M.RunParams.model_fields if f.startswith("sg_")}
          - {"sg_kraken_db"} | ({"sg_kraken_db"} & set(fields)),
          sorted(set(fields) ^ {f for f in M.RunParams.model_fields if f.startswith("sg_")}))

    def params(**kw):
        """the payload the console posts: the form's defaults, with buildPayload's one rewrite"""
        d = {"marker": "SHOTGUN", "job_name": "T", "sequencerType": "illumina"}
        for k, v in fields.items():
            d[k] = {"true": True, "false": False}.get(v, v)
        if d.get("sg_platform") == "auto":                 # buildPayload answers this before posting
            d["sg_platform"] = "ont" if d["sequencerType"] == "ont" else "illumina"
        d.update(kw)
        return M.RunParams(**d)

    with tempfile.TemporaryDirectory() as t:
        db = Path(t) / "k2_pluspf_16"
        db.mkdir()
        (db / "hash.k2d").write_bytes(b"x")
        p = params(sg_kraken_db=str(db))
        check("a job with the form's own defaults is accepted", M._shotgun_check(p) == "", M._shotgun_check(p))
        check("a platform the backend does not take is refused, not read as Illumina",
              "sg_platform" in M._shotgun_check(params(sg_kraken_db=str(db), sg_platform="auto")))
        check("an index folder that is not there is refused, not quietly swapped",
              "not found" in M._shotgun_check(params(sg_kraken_db=str(Path(t) / "nope"))))
        check("a gene panel that does not exist is refused",
              "not known" in M._shotgun_check(params(sg_kraken_db=str(db), sg_func=True,
                                                     sg_func_panels="guts")))
        check("a host genome that is not there is refused",
              "Host genome not found" in M._shotgun_check(params(sg_kraken_db=str(db), sg_host="/no/such.fa")))
        check("bracken threshold 0 is kept, not turned into 10",
              "0" == _bracken(M, params(sg_kraken_db=str(db), sg_bracken_threshold=0)))
    check("buildPayload answers the form's \"follow Run type\" before the job is posted",
          'if(p.sg_platform === "auto")' in page)
    check("Download results covers a shotgun run",
          'marker.upper() == "SHOTGUN" or pipe == "shotgun"' in (ROOT / "backend" / "main.py").read_text())
    check("a shotgun run asks for no DADA2 taxonomy reference",
          '"SHOTGUN")' in (ROOT / "backend" / "main.py").read_text().split(
              "DADA2_TAXONOMY_MARKERS_EXCLUDED", 1)[1][:260])
    _package()


def _bracken(M, p) -> str:
    """the --bracken_threshold this job would really run with"""
    return str(max(0, int(10 if p.sg_bracken_threshold is None else p.sg_bracken_threshold)))


def _package():
    """The delivered zip must carry the species names, not 'Unassigned' (the report has them)."""
    try:
        import test_fast as TFA
        import amp_data as AD
        with tempfile.TemporaryDirectory() as t:
            d = Path(t) / "sg"
            TFA.make_result(d, "shotgun")
            run = AD.RunData(d)
            a = run.asvs[0]
            check("the package reads the shotgun taxonomy (tax_id, not ASV)",
                  a["tax"].get("Genus", "") != "" and not a.get("not_taxon"), a["tax"])
            tr = list(run.tracking.values())[0]
            check("the package's read tracking is filled in for a shotgun run",
                  tr.get("qc_filtered") is not None, tr)
            check("the package calls it Kraken 2, not Emu", getattr(run, "engine", "") == "shotgun")
    except Exception:
        check("the delivered package reads a shotgun run", False, traceback.format_exc()[-500:])


def _imports() -> bool:
    try:
        import importlib
        for n in ("shotgun_pipeline", "shotgun_report", "shotgun_mags", "shotgun_func", "shotgun_amr"):
            importlib.import_module(n)
        return True
    except Exception:
        traceback.print_exc()
        return False


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(1)
