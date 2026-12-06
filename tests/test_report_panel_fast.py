#!/usr/bin/env python3
"""Report (PDF / Word), the same panel for every pipeline: samples to report per run, several ONT-WGS
runs in one report, a title for the population-genomics report, and the wiring."""
import inspect
import json
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {str(detail)[:300]}"))
    if not cond:
        FAILS.append(name)


def _wgs(d: Path, name: str, samples):
    (d / "samples").mkdir(parents=True, exist_ok=True)
    res = [{"sample": s, "status": "ok", "identification": {"species": "Bacillus velezensis", "call": "species"},
            "assembly": {"total_length": 4_000_000, "contigs": 2, "circular": 0, "mean_depth": None},
            "contigs": [{"contig": s + "_c1", "length": 4_000_000, "gc": 46, "depth": "", "circular": False,
                         "type": "contig"}], "input_type": "assembly", "input_file": s + ".fa"} for s in samples]
    (d / "wgs_results.json").write_text(json.dumps(res))
    (d / "summary.json").write_text(json.dumps({"job_name": name, "input": "assembly", "settings": {},
                                                "tool_versions": {"mlst": "2.35"}, "databases": {}, "warnings": []}))
    return d


def main():
    print("Report panel: samples to report, several WGS runs, every pipeline")
    tmp = Path(tempfile.mkdtemp(prefix="repp_"))
    try:
        import wgs_report as WR
        a = _wgs(tmp / "A", "RunA", ["BV", "GM51", "X1"])
        b = _wgs(tmp / "B", "RunB", ["BV", "Y2"])
        h = WR.build_html(a, samples=["BV", "X1"], more=[(b, None, "RunB")])
        check("WGS: only the ticked samples of run A, all of run B",
              "X1" in h and "Y2" in h and "GM51" not in h, "")
        check("WGS: a name used by two runs gets the run in its heading",
              "BV (RunA)" in h and "BV (RunB)" in h)
        check("WGS: both runs named at the top", "RunA + RunB" in h)
        try:
            WR.build_html(a, samples=["nope"])
            ok = False
        except ValueError:
            ok = True
        check("WGS: no chosen sample in the run -> a clear error", ok)
        import popgen_report as PR
        check("PopGen: the report takes a title", "title" in inspect.signature(PR.build_html).parameters)
        m = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
        check("main.py: samples per run, PopGen and several WGS runs in /report",
              all(x in m for x in ("samples:   Optional[Dict[str, List[str]]]", "pr.build_html(",
                                   "more = [(_out_of(k)", "no sample ticked for")))
        check("main.py: no longer refuses a second WGS run", "Pick one ONT-WGS run" not in m)
        fe = (ROOT / "frontend-beta" / "index.html").read_text(encoding="utf-8")
        check("console: one Report (PDF / Word) for every pipeline, samples per run, packages from the panel",
              all(x in fe for x in ("function repKind(", "Samples to report", "openDownloadDialog(jid, dl.id, pre)",
                                     "function openDownloadDialog(jid, boxId, preset)")))
        check("console: WGS and PopGen pages open the same panel",
              fe.count('id="ampPdf"') >= 2 and 'openReport(id, "wgRepBox")' in fe)
    except Exception:
        traceback.print_exc()
        FAILS.append("report panel: exception")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILS else 0)
