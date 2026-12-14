#!/usr/bin/env python3
"""v2.64: U2Bio orders (jobs named U2BI…) — U2Bio's letterhead on every report of every pipeline, the content
of the report unchanged; other orders untouched."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "backend"))
FAILS: list = []


def check(name, cond, detail=""):
    print(("  ok    " if cond else "  FAIL  ") + name + ("" if cond else f"  {detail}"))
    if not cond:
        FAILS.append(name)


def main():
    print("U2Bio letterhead")
    import u2bio as U2
    doc = ('<!DOCTYPE html><html><head><style>@page{@bottom-right{content:"x"}}</style></head>'
           '<body class="r"><h1>16S report</h1><svg viewBox="0 0 10 10"></svg><p>data</p></body></html>')
    b = U2.brand(doc, "amplicon", "U2BI-200")
    check("U2BI orders only (any case, _ or -); others unchanged",
          U2.is_u2bio("U2BI-200") and U2.is_u2bio(" u2bi_7") and not U2.is_u2bio("SS-1") and not U2.is_u2bio("")
          and U2.brand(doc, "amplicon", "SS-1") == doc and U2.brand(doc, "amplicon", "") == doc)
    check("letterhead first in the body: logo, green title in two lines, order and date; report content kept",
          b.index('class="u2b-head"') < b.index("<h1>16S report</h1>") and "data:image/png;base64," in b
          and "METAGENOMIC<br>SEQUENCING REPORT" in b and "Order ID: U2BI-200 | Date:" in b
          and "<p>data</p>" in b and "<svg viewBox" in b and '<body class="r">' in b)
    check("'Page n' at the top right of every page; the report's own page counters off",
          '"Page " counter(page)' in b and "@bottom-right { content: none; }" in b and b.index("u2b-head") > 0)
    check("branded once", U2.brand(b, "amplicon", "U2BI-200") == b)
    w = U2.brand(doc, "wgs", "U2BI-200", word=True)
    check("Word: the logo as inline SVG (docx_export's pictures), no layout table",
          "<image " in w and 'class="u2b-head"' not in w and "WHOLE GENOME SEQUENCING REPORT" in w)
    tok = U2.use("U2BI-9")
    check("the order set for a build (package thread) is used when none is given",
          "U2BI-9" in U2.brand(doc, "popgen") and "POPULATION<br>GENOMICS REPORT" in U2.brand(doc, "popgen"))
    U2.reset(tok)
    check("…and nothing after it is reset", U2.brand(doc, "popgen") == doc)

    src = {n: (ROOT / "backend" / n).read_text(encoding="utf-8") for n in
           ("main.py", "custom_report.py", "amp_package.py", "amp_combined.py", "wgs_customer_report.py",
            "popgen_report.py")}
    m = src["main.py"]
    check("Report button: every pipeline (amplicon, comparison, multi-marker, WGS, PopGen) branded, Word too",
          m.count('U2.brand(doc, "amplicon")') == 1 and 'U2.brand(doc, "wgs")' in m and 'U2.brand(doc, "popgen")' in m
          and '_report_docx(doc, stem, "amplicon")' in m and '_report_docx(doc, stem, "wgs")' in m
          and '_report_docx(doc, stem, "popgen")' in m and "U2.use(_u2_order)" in m and 'req.company = ""' in m)
    check("WGS one report per sample (zip) branded", 'U2.brand(doc, "wgs", lab)' in m)
    check("Sanger U2BI: the customer reports, then every result (QC, chromatograms, trees, methods) on the letterhead",
          'docs.append(_WH(string=sr.U2.brand(full, "sanger_run", order)' in m
          and m.count('"sanger_run", order)') >= 3)
    check("Download results / customer report builds know the order (their own thread)",
          m.count('.use((jobs.get(job_id) or {}).get("job_name") or "")') == 3)
    check("package and customer report builders brand their HTML, PDF and Word",
          all('_U2.brand(' in src[n] and 'word=True' in src[n]
              for n in ("custom_report.py", "amp_package.py", "amp_combined.py", "wgs_customer_report.py"))
          and '_U2.brand(build_html(out, job), "popgen", job)' in src["popgen_report.py"])


if __name__ == "__main__":
    main()
    print("\n" + ("all U2Bio checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
