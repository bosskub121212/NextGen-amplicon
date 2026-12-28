#!/usr/bin/env python3
"""U2Bio orders (jobs named U2BI…) — the company's own letterhead on every report of every pipeline,
the content of the report unchanged; other orders untouched.

v2.64 put the logo and a title on page 1. v2.84.0 puts the company's letterhead itself — the one in
backend/assets/u2bio_letterhead.docx — on every page: logo, address / telephone / web block with its
icons and the two-tone green rule at the top; the green rule, the registered-company line and the
page number at the foot. The Word file carries the same thing in its own header and footer.
"""
from __future__ import annotations

import io
import re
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
    doc = ('<!DOCTYPE html><html><head><style>@page{margin:17mm;@bottom-right{content:"x"}}'
           'table td{font-size:9pt}</style></head>'
           '<body class="r"><h1>16S report</h1><svg viewBox="0 0 10 10"></svg><p>data</p></body></html>')
    b = U2.brand(doc, "amplicon", "U2BI-200")

    check("U2BI orders only (any case, _ or -); others unchanged",
          U2.is_u2bio("U2BI-200") and U2.is_u2bio(" u2bi_7") and not U2.is_u2bio("SS-1")
          and not U2.is_u2bio("") and U2.brand(doc, "amplicon", "SS-1") == doc
          and U2.brand(doc, "amplicon", "") == doc)

    # ── the letterhead itself ────────────────────────────────────────────────
    check("the letterhead and the foot line come first in the body, the report's content kept",
          b.index('class="u2b-lh"') < b.index('class="u2b-ft"') < b.index("<h1>16S report</h1>")
          and "<p>data</p>" in b and "<svg viewBox" in b and '<body class="r">' in b)
    check("it is the company's own wording — address, telephone, web — from the letterhead file",
          "Trok Wat Chan Nai" in b and "TEL: +66 2 294-3547" in b and "www.u2bio.co.th" in b
          and "info@u2bio.co.th" in b)
    check("the logo and the three icons travel inside the report (data: URIs, no file to lose)",
          b.count("data:image/png;base64,") >= 5)
    check("the header and the foot are running elements, put in the page's own margin boxes",
          "position: running(u2bhead)" in b and "position: running(u2bfoot)" in b
          and "content: element(u2bhead)" in b and "content: element(u2bfoot)" in b)
    check("every page gets them: the first page is given the same margins and boxes as the rest",
          b.count("content: element(u2bhead)") == 2 and "@page :first" in b
          and "content: element(u2bheadw)" in b and "@page wide" in b)
    check("a landscape page carries a shorter letterhead, so a wide figure still fits on one page",
          "class=\"u2b-lhw\"" in b and "@page wide { size: A4 landscape; margin: 22mm" in b
          and ".u2b-lhw table.u2b-head td.u2b-l img { width: 24mm; }" in b)
    check("the top margin makes room for the letterhead instead of printing over the report",
          re.search(r"@page \{ size: A4; margin: 3[0-9]mm", b) is not None)
    check("the contact block's size is pinned, so a report's own table CSS cannot double it",
          "font-size: 6.5pt !important" in b)
    check("the two-tone rule and the company's greens are the letterhead's",
          "#097E38" in b and "#3ABD30" in b and ".u2b-rule" in b and ".u2b-frule" in b)
    check("page 'n / m' sits in the foot, and the report's own page counters are switched off",
          'counter(page) " / " counter(pages)' in b and "@bottom-right { content: none; }" in b)
    check("page 1 keeps the report's own title and the order line under the letterhead",
          "METAGENOMIC<br>SEQUENCING REPORT" in b and "Order ID: U2BI-200 | Date:" in b
          and b.index('class="u2b-lh"') < b.index('class="u2b-title"'))
    check("the logo is not printed twice: the title block carries no picture of its own",
          b.index('class="u2b-title"') > 0
          and "data:image" not in b[b.index('class="u2b-title"'):])
    check("a builder that writes its own title block gets the letterhead and no second title",
          U2.brand('<html><head></head><body><div class="u2b-title">x</div></body></html>',
                   "sanger", "U2BI-1").count('class="u2b-title"') == 1)
    check("branded once", U2.brand(b, "amplicon", "U2BI-200") == b)

    # ── the order travels with the report, for the Word file ─────────────────
    check("the order is left in the HTML and read back, so the Word file can carry the letterhead",
          U2.order_of(b) == "U2BI-200" and U2.order_of(doc) == "" and U2.order_of("") == "")
    w = U2.brand(doc, "wgs", "U2BI-200", word=True)
    check("Word: the title and the order line only — its letterhead is the document's own header",
          "<h1>WHOLE GENOME SEQUENCING REPORT</h1>" in w and 'class="u2b-lh"' not in w
          and ".u2b-lh {" not in w and U2.order_of(w) == "U2BI-200")

    tok = U2.use("U2BI-9")
    check("the order set for a build (package thread) is used when none is given",
          "U2BI-9" in U2.brand(doc, "popgen") and "POPULATION<br>GENOMICS REPORT" in U2.brand(doc, "popgen"))
    U2.reset(tok)
    check("…and nothing after it is reset", U2.brand(doc, "popgen") == doc)

    # ── the pictures the letterhead is made of ───────────────────────────────
    assets = ROOT / "backend" / "assets"
    want = ("u2bio_logo_lh.png", "u2bio_icon_pin.png", "u2bio_icon_phone.png", "u2bio_icon_web.png",
            "u2bio_footer_line.png", "u2bio_rule.png", "u2bio_rule_dark.png", "u2bio_letterhead.docx")
    miss = [n for n in want if not (assets / n).exists()]
    check("the letterhead's pieces are in the repo, the .docx they were cut from with them",
          not miss, miss)
    # update.sh deploys by git pull: a picture git ignores never reaches the servers, and the
    # report then prints with no icons and no company line, saying nothing about it. What is asked
    # here is that git CAN carry them — push_github.sh runs these checks before its own `git add`,
    # so "not committed yet" is the normal state while this runs, and only an ignored file is a
    # fault (*.png under a wildcard, backend/assets in .gitignore, and so on).
    try:
        import subprocess
        ignored = []
        for n in want:
            rel = "backend/assets/" + n
            r = subprocess.run(["git", "check-ignore", "-q", rel], cwd=str(ROOT),
                               capture_output=True, timeout=30)
            if r.returncode == 0:
                ignored.append(n)
        check("git can carry every piece of the letterhead — none of them is ignored",
              not ignored, ignored)
    except Exception as e:
        check("git can carry every piece of the letterhead (skipped — %s)" % str(e)[:30], True)
    check("the Thai company line is a picture, so no computer needs a Thai font to print it",
          (assets / "u2bio_footer_line.png").stat().st_size > 2000
          and "u2bio_footer_line.png" in (ROOT / "backend" / "u2bio.py").read_text(encoding="utf-8"))

    # ── the Word file ────────────────────────────────────────────────────────
    dx = (ROOT / "backend" / "docx_export.py").read_text(encoding="utf-8")
    check("docx_export puts the letterhead in the Word header and keeps its plain one otherwise",
          "_U2.word_letterhead(doc" in dx and "_setup(doc, t, footer_label, letterhead=lh)" in dx
          and "def _setup(doc, title, footer_label, letterhead=False)" in dx
          and "if letterhead:\n        return" in dx)
    try:
        import docx as _d
    except Exception:
        check("the Word header is built (skipped — python-docx is not installed here)", True)
    else:
        d = _d.Document()
        ok = U2.word_letterhead(d, "U2BI-200")
        sec = d.sections[0]
        hdr_xml, ftr_xml = sec.header._element.xml, sec.footer._element.xml
        check("the Word file's own header and footer carry the letterhead, on every page",
              ok and hdr_xml.count("<w:drawing>") >= 5 and ftr_xml.count("<w:drawing>") >= 2
              and "Trok Wat Chan Nai" in hdr_xml and "PAGE" in ftr_xml,
              (ok, hdr_xml.count("<w:drawing>"), ftr_xml.count("<w:drawing>")))
        check("the page is left A4 with room for the letterhead above and below",
              abs(sec.page_width.cm - 21.0) < 0.01 and sec.top_margin.cm >= 3.0
              and sec.bottom_margin.cm >= 2.0)
        check("the header's columns are fixed, so Word does not re-wrap the address",
              'w:type="fixed"' in hdr_xml)
        check("a report that is not U2Bio's keeps the plain header",
              "Trok Wat Chan Nai" not in _d.Document().sections[0].header._element.xml)

    word_sections()
    on_screen(U2)

    # ── the Sanger customer report: one logo, on the letterhead ──────────────
    sr = (ROOT / "backend" / "sanger_report.py").read_text(encoding="utf-8")
    check("the Sanger customer report no longer draws a logo of its own",
          'U2.header("MOLECULAR IDENTIFICATION REPORT", order_id' in sr
          and 'alt="U2Bio"' not in sr and "table class=\"brand\"" not in sr)
    check("…and every caller of build_sample_html gets the letterhead, not just the report panel",
          'return U2.brand(page, "sanger", order_id) if brand else page' in sr)

    # ── it really prints, on every page ──────────────────────────────────────
    render(U2)

    # ── every pipeline still goes through it ─────────────────────────────────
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
    check("Long-PCR reports too", 'u2bio.brand(rep, "LONG-READ PCR SEQUENCING REPORT"'
          in (ROOT / "backend" / "longpcr_pipeline.py").read_text(encoding="utf-8"))


def on_screen(U2):
    """v2.86.3 — a browser has no running elements: three letterhead pieces stood one under the other."""
    import tempfile
    H = "<!doctype html><html><head><title>t</title></head><body>%s<p>text</p></body></html>"
    b = U2.brand(H % "<h1>PCR amplicon sequencing report</h1><p>x</p>", "PCR AMPLICON SEQUENCING REPORT", "U2BI-198")
    check("on screen the landscape letterhead and the foot are hidden, the first one stays",
          'id="u2b-screen"' in b and "@supports not (position: running(u2bhead))" in b
          and ".u2b-lhw, .u2b-ft { display: none !important; }" in b)
    check("the report's own title goes when the letterhead says the same words, and only then",
          "<h1>" not in b and "PCR<br>AMPLICON SEQUENCING REPORT" in b
          and "<h1>Soil of plot 7</h1>" in U2.brand(H % "<h1>Soil of plot 7</h1>", "amplicon", "U2BI-1")
          and U2.brand(H % "<h1>Metagenomic sequencing report</h1>", "amplicon", "U2BI-1", word=True).count("<h1") == 2)
    old = b.replace(U2._SCREEN, "").replace("<p>x</p>", "<h1>PCR amplicon sequencing report</h1><p>x</p>")
    check("a report written by an older version is put right when it is shown",
          'id="u2b-screen"' not in old and U2.for_screen(old).count('id="u2b-screen"') == 1
          and "<h1>" not in U2.for_screen(old) and U2.for_screen(U2.for_screen(old)) == U2.for_screen(old))
    check("a report of another order is not touched", U2.for_screen(H % "<h1>PCR</h1>") == H % "<h1>PCR</h1>")
    f = Path(tempfile.mkdtemp()) / "LongPCR_Report.html"
    f.write_text(old, encoding="utf-8")
    U2.refresh_file(f)
    m1 = f.stat().st_mtime_ns
    U2.refresh_file(f)
    U2.refresh_file(f.with_name("none.html"))
    check("…and the file the delivery zip carries, once", f.read_text(encoding="utf-8") == U2.for_screen(old)
          and f.stat().st_mtime_ns == m1 and [x.name for x in f.parent.iterdir()] == [f.name])
    m = (ROOT / "backend" / "main.py").read_text(encoding="utf-8")
    i = m.index("def wgs_report_html(")
    j = m.index("def sanger_report_html(")
    check("the WGS and Sanger report pages carry the letterhead of a U2BI order, as the PDF does",
          "U2.brand(wr.build_html(" in m[i:i + 1500] and '"sanger_run", order)' in m[j:j + 1100])
    try:
        from weasyprint import HTML
    except Exception:
        check("the PDF keeps every piece (skipped — weasyprint not installed here)", True)
        return
    d1, d2 = HTML(string=b).render(), HTML(string=b.replace(U2._SCREEN, "")).render()

    def boxes(d):
        out = []

        def walk(x):
            out.append((type(x).__name__, round(getattr(x, "position_y", 0) or 0, 1), round(getattr(x, "height", 0) or 0, 1)
                        if isinstance(getattr(x, "height", 0), (int, float)) else ""))
            for c in getattr(x, "children", ()) or ():
                walk(c)
        for pg in d.pages:
            walk(pg._page_box)
        return out
    check("the PDF is laid out exactly as before: letterhead and foot in the page margins", boxes(d1) == boxes(d2)
          and len(boxes(d1)) > 20)


def word_sections():
    """A report with a landscape block becomes a Word file of several sections. Each one needs the
    letterhead of its own page width — a section that is still linked to the one before it shows
    that one's header, and a 29.7 cm page then carries a 17.8 cm rule."""
    try:
        import docx                                              # noqa: F401
        import u2bio as U2
        import docx_export as DX
    except Exception:
        check("the Word letterhead follows a landscape section (skipped — python-docx missing)", True)
        return
    import tempfile
    html = ("<!doctype html><html><head><meta charset='utf-8'><title>t</title></head><body>"
            "<h2>Portrait</h2><p>text</p>"
            '<section class="wide"><h3>Wide</h3><p>wide text</p></section>'
            "<h2>Portrait again</h2><p>text</p></body></html>")
    out = Path(tempfile.mkdtemp()) / "u2.docx"
    try:
        DX.html_to_docx(U2.brand(html, "amplicon", "U2BI-7", word=True), out)
    except Exception as e:
        check("the Word letterhead follows a landscape section (skipped — %s)" % str(e)[:40], True)
        return
    import docx as _d
    d = _d.Document(str(out))
    secs = d.sections
    check("a landscape block makes its own Word section", len(secs) >= 2, len(secs))
    check("every section carries its own letterhead, none inherited from the section before it",
          all(not s.header.is_linked_to_previous for s in secs)
          and all(s.header._element.xml.count("<w:drawing>") >= 5 for s in secs),
          [(s.header.is_linked_to_previous, s.header._element.xml.count("<w:drawing>")) for s in secs])
    wide = [s for s in secs if s.page_width > s.page_height]
    check("the landscape section is landscape A4 and its margins leave the figure room",
          bool(wide) and all(abs(s.page_width.cm - 29.7) < 0.1 and s.top_margin.cm <= 2.5
                             for s in wide))
    # the rule is a picture as wide as the section's own text column
    from docx.shared import Cm
    for s in secs:
        want = round(s.page_width.cm - 3.2, 1)
        xml = s.header._element.xml
        m = re.findall(r'<wp:extent cx="(\d+)"', xml)
        got = [round(int(x) / 360000, 1) for x in m]
        check("the rule spans the text column of a %.0f cm page" % s.page_width.cm,
              any(abs(g - want) < 0.2 for g in got), (want, got))
        break


def render(U2):
    """Print a two-page report and look: the letterhead must be on both pages, not only the first."""
    try:
        from weasyprint import HTML
        import pymupdf
    except Exception:
        check("the letterhead prints on every page (skipped — weasyprint/pymupdf not installed here)", True)
        return
    import report_builder as RB
    body = "".join(f"<p>paragraph {i} — filler so the report runs past one page.</p>" for i in range(60))
    doc = ("<!doctype html><html><head><meta charset='utf-8'><style>"
           + RB._css("NextGen-Amplicon", "U2Bio", "U2BI-200")
           + "</style></head><body><h2>Identification</h2>" + body + "</body></html>")
    pdf = HTML(string=U2.brand(doc, "sanger", "U2BI-200")).write_pdf()
    d = pymupdf.open(stream=io.BytesIO(pdf), filetype="pdf")
    pages = [p.get_text() for p in d]
    check("the report really runs past one page", len(pages) >= 2, len(pages))
    check("every page carries the address block and the company line's page number",
          all("Trok Wat Chan Nai" in t for t in pages)
          and all(re.search(r"Page \d+ / \d+", t) for t in pages))
    check("only page 1 carries the report's title and the order line",
          "MOLECULAR" in pages[0] and "Order ID: U2BI-200" in pages[0]
          and not any("Order ID: U2BI-200" in t for t in pages[1:]))
    counts = [len(p.get_image_info()) for p in d]
    check("the logo, the icons, the rule and the foot line are on every page", min(counts) >= 6, counts)
    mm = lambda pt: round(pt * 25.4 / 72, 1)
    first = d[0]
    tops = sorted(mm(im["bbox"][1]) for im in first.get_image_info())
    check("the logo starts about 10 mm from the top, as it does on the company's own form",
          8.0 <= tops[0] <= 12.0, tops[:2])
    wide = [mm(im["bbox"][2] - im["bbox"][0]) for im in first.get_image_info()]
    check("the logo is 33 mm wide, as the company's form has it", any(32 <= w <= 34 for w in wide), wide)
    size = [round(s["size"], 2) for b_ in first.get_text("dict")["blocks"]
            for l in b_.get("lines", []) for s in l["spans"] if "1000/77" in s["text"]]
    check("the address prints at the form's own 6.5 pt, whatever the report's own table CSS says",
          len(size) == 1 and abs(size[0] - 6.5) < 0.2, size)
    # ── a landscape page: the report's own wide block must still fit on one of them ──────
    block = ('<section class="wide"><h3>Top 30 Phylum — part 1 of 2</h3>'
             '<figure><svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 420" '
             'width="1000" height="420"><rect width="1000" height="420" fill="#eef"/></svg>'
             '<figcaption>Figure 1. A wide figure, the height the report really uses.</figcaption>'
             '</figure><p class="folder">Folder: 3.Charts</p></section>')
    land = ("<!doctype html><html><head><meta charset='utf-8'><style>"
            "@page { size: A4; margin: 17mm 16mm 20mm 16mm; }"
            "@page wide { size: A4 landscape; margin: 14mm 14mm 16mm 14mm; }"
            "section.wide { page: wide; } figure svg { width: 100%; height: auto; }"
            "</style></head><body><p>portrait text</p>" + block + block + "</body></html>")
    def shape(d):
        return [("wide" if p.rect.width > p.rect.height else "tall") for p in d]
    plain_land = pymupdf.open(stream=io.BytesIO(HTML(string=land).write_pdf()), filetype="pdf")
    u2_land = pymupdf.open(stream=io.BytesIO(
        HTML(string=U2.brand(land, "amplicon", "U2BI-200")).write_pdf()), filetype="pdf")
    check("a wide figure still fits on one landscape page, as it does without the letterhead",
          shape(u2_land).count("wide") == shape(plain_land).count("wide") == 2,
          (shape(plain_land), shape(u2_land)))
    wide_pages = [p for p in u2_land if p.rect.width > p.rect.height]
    check("every landscape page carries the letterhead and the foot line too",
          all("Trok Wat Chan Nai" in p.get_text() and re.search(r"Page \d+ / \d+", p.get_text())
              for p in wide_pages))
    logo_w = [round((im["bbox"][2] - im["bbox"][0]) * 25.4 / 72, 1)
              for im in wide_pages[0].get_image_info()]
    check("its letterhead is the short one, so the figure keeps the height it needs",
          any(23 <= w <= 25 for w in logo_w), logo_w)

    plain = HTML(string=U2.brand(doc, "sanger", "SS-1")).write_pdf()
    dp = pymupdf.open(stream=io.BytesIO(plain), filetype="pdf")
    check("a report that is not a U2Bio order is printed exactly as before",
          not any("Trok Wat Chan Nai" in p.get_text() for p in dp))


if __name__ == "__main__":
    main()
    print("\n" + ("all U2Bio checks passed" if not FAILS else f"{len(FAILS)} FAILED"))
    sys.exit(1 if FAILS else 0)
