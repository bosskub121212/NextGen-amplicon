"""u2bio.py — U2Bio's own letterhead on every customer report of a U2Bio order.

Jobs named U2BI… (U2BI-195, U2BI_180 …) are the lab's own orders: whatever the pipeline, the reports
sent to the customer are printed on the company's letterhead — the one in
``assets/u2bio_letterhead.docx``, which the lab uses for its paper documents:

  * every page: the U2Bio logo top left, the address / telephone / web block top right with its
    three icons, and the two-tone green rule under them; a green rule and the company's registered
    line (Thai) at the foot, with "Page n / m" at the bottom right,
  * page 1 only: the report's own title (MOLECULAR IDENTIFICATION REPORT and so on) and the
    "Order ID | Date" line under the letterhead.

Other orders stay white label — nothing here touches them.

    brand(doc, title, order=None, word=False) -> doc   # a whole HTML report, branded when the order is U2Bio
    use(order)                                         # the order of the reports built in this thread / task

The report builders call brand() on the HTML they are about to write; the order comes from the caller,
or from use() set where the build starts (a package build runs in its own thread).

The letterhead's own pieces live beside this file, cut from that .docx so that they are the company's
and not a copy of it:

    assets/u2bio_logo_lh.png      the logo as the letterhead carries it
    assets/u2bio_icon_pin.png     the three icons of the contact block
    assets/u2bio_icon_phone.png
    assets/u2bio_icon_web.png
    assets/u2bio_footer_line.png  the registered-company line, as a picture: it is Thai, and a
                                  computer that builds a report need not have a Thai font for it
    assets/u2bio_rule.png         the two-tone rule and its plain twin, for the Word file (the PDF
    assets/u2bio_rule_dark.png    draws them in CSS)

The page is left at the size the report already uses (A4); the letterhead is fitted to it.
"""
from __future__ import annotations

import base64
import contextvars
import html as _html
import re
from datetime import datetime
from pathlib import Path

ORDER_RE = re.compile(r"^\s*u2bi", re.I)
_ORDER: contextvars.ContextVar[str] = contextvars.ContextVar("u2bio_order", default="")
_ASSETS: dict = {}

TITLES = {
    "sanger": "MOLECULAR IDENTIFICATION REPORT",
    "amplicon": "METAGENOMIC SEQUENCING REPORT",
    "wgs": "WHOLE GENOME SEQUENCING REPORT",
    "popgen": "POPULATION GENOMICS REPORT",
    "sanger_run": "SANGER SEQUENCING REPORT",
}

# The company's own wording, from the letterhead. Changing the lab's address means changing it here
# and in assets/u2bio_letterhead.docx — they are one document in two forms.
ADDRESS = ("1000/77, 1st Floor, Trok Wat Chan Nai, Rama III Road,<br>"
           "Bang Khlo, Bang Kho Laem, Bangkok, 10120")
TEL = "TEL: +66 2 294-3547"
WEB = "www.u2bio.co.kr &nbsp; www.u2bio.co.th &nbsp; info@u2bio.co.th"

GREEN_DARK = "#097E38"          # the long part of the rule, as the letterhead has it
GREEN_LIGHT = "#3ABD30"         # its last fifth
TITLE_GREEN = "#0B7A0B"

# Margin boxes hold the letterhead, so the page's own margins make room for it: the top margin is
# the letterhead's height plus the gap the .docx leaves (header 1 cm from the edge), the bottom the
# rule, the company line and the page number.
_MARGINS = "35mm 16mm 18mm 16mm"
# A landscape page is 210 mm tall and a report's wide figures need ~165 mm of it. The portrait
# letterhead (29 mm) would leave 157 mm, and the flagship report (more than 24 samples) then paid
# for it with a near-blank page per figure. The landscape pages carry a shorter letterhead: the
# same logo and rule, at two thirds, with the contact block beside it.
_MARGINS_WIDE = "22mm 14mm 13mm 14mm"


def _boxes(head: str) -> str:
    return ("""
  @top-center { content: element(""" + head + """); width: 100%; vertical-align: top; }
  @bottom-center { content: element(u2bfoot); width: 100%; vertical-align: top; }
  @bottom-right { content: none; }
  @bottom-left { content: none; }
  @top-right { content: none; }
  @top-left { content: none; }
""")


_BOXES = _boxes("u2bhead")

CSS = """
@page { size: A4; margin: """ + _MARGINS + ";" + _BOXES + """ }
@page :first { margin: """ + _MARGINS + ";" + _BOXES + """ }
@page wide { size: A4 landscape; margin: """ + _MARGINS_WIDE + ";" + _boxes("u2bheadw") + """ }
.u2b-lh { position: running(u2bhead); padding-top: 9mm; }   /* the gap the .docx leaves above the logo */
.u2b-lhw { position: running(u2bheadw); padding-top: 4mm; }
.u2b-ft { position: running(u2bfoot); }
.u2b-lh, .u2b-lhw, .u2b-ft { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; color: #000; }
.u2b-lhw table.u2b-head td.u2b-l img { width: 24mm; }
.u2b-lhw .u2b-rule { margin-top: 2.5mm; height: 1.2mm; }
.u2b-lhw table.u2b-c td { font-size: 5.6pt !important; }
table.u2b-head { width: 100% !important; border-collapse: collapse !important; border: 0 !important;
                 margin: 0 !important; background: none !important; table-layout: fixed; }
table.u2b-head tr, table.u2b-head td { border: 0 !important; background: none !important;
                                       padding: 0 !important; }
table.u2b-head td.u2b-l { width: 38%; text-align: left !important; vertical-align: top !important; }
table.u2b-head td.u2b-l img { width: 33mm; height: auto; display: block; margin-top: 1mm; }
table.u2b-head td.u2b-r { text-align: right !important; vertical-align: top !important;
                          font-size: 6.5pt !important; line-height: 1.3 !important; }
table.u2b-c { border-collapse: collapse !important; border: 0 !important; margin: 0 0 0 auto !important;
              background: none !important; width: auto !important; }
table.u2b-c tr, table.u2b-c td { border: 0 !important; background: none !important;
                                 padding: 0 !important; vertical-align: middle !important; }
/* The size is set on the cells that hold the text: a report's own "table td { font-size: … }"
   beats anything only inherited from the row above it, and the block then prints twice its size. */
table.u2b-c td { font-size: 6.5pt !important; line-height: 1.3 !important; }
table.u2b-c td.u2b-ct { text-align: right !important; padding-right: 2mm !important; white-space: nowrap; }
table.u2b-c td.u2b-ci { width: 5mm; text-align: right !important; }
table.u2b-c td.u2b-ci img { width: 4.3mm; height: auto; display: block; }
.u2b-rule { height: 1.5mm; width: 100%; margin-top: 4mm; background: linear-gradient(to right, """ \
    + GREEN_DARK + " 0%, " + GREEN_DARK + " 83%, " + GREEN_LIGHT + " 83%, " + GREEN_LIGHT + """ 100%); }
.u2b-frule { height: 1.5mm; width: 100%; background: """ + GREEN_DARK + """; }
.u2b-fline { text-align: center; margin-top: 1.2mm; }
/* the picture is a tight crop of the form's line, so this width is what prints it at the
   form's own 6.5 pt */
.u2b-fline img { width: 150mm; height: auto; display: inline-block; }
.u2b-pg { font-size: 7pt; color: #4a4a4a; text-align: right; margin-top: 0.6mm; }
.u2b-pg::after { content: "Page " counter(page) " / " counter(pages); }
.u2b-title { margin: 0 0 7mm; break-inside: avoid; }
.u2b-t { color: """ + TITLE_GREEN + """; font-family: "Liberation Sans", Arial, Helvetica, sans-serif;
         font-size: 19pt; font-weight: 700; line-height: 1.15; }
.u2b-s { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 9.5pt;
         margin-top: 1.5mm; color: #000; }
"""

# A browser has no running elements: there the page's letterhead, the landscape pages' and the foot (with
# "Page 0 / 0") were printed one under the other at the top of the report. On screen, and when a browser prints,
# the letterhead stands once at the top. WeasyPrint does not read @supports, so the PDF is not touched.
SCREEN_CSS = """
@supports not (position: running(u2bhead)) {
  .u2b-lhw, .u2b-ft { display: none !important; }
  .u2b-lh { padding-top: 0; margin-bottom: 7mm; }
}
"""
_SCREEN = '<style id="u2b-screen">' + SCREEN_CSS + "</style>"


def is_u2bio(*names) -> bool:
    """Any of the names (job name, order ID) is a U2Bio order."""
    return any(ORDER_RE.match(str(n or "")) for n in names)


def use(order: str):
    """The order of the reports built from here on in this thread / task (a token for reset())."""
    return _ORDER.set(str(order or ""))


def reset(token) -> None:
    try:
        _ORDER.reset(token)
    except Exception:
        pass


def current() -> str:
    return _ORDER.get()


def asset_path(name: str) -> Path:
    return Path(__file__).with_name("assets") / name


def asset_uri(name: str) -> str:
    """One of the letterhead's pictures as a data: URI — PDF, Word and the browser all show it."""
    if _ASSETS.get(name):
        return _ASSETS[name]
    f = asset_path(name)
    if not f.exists():
        return ""                      # not cached: the backend outlives an update that adds it
    _ASSETS[name] = "data:image/png;base64," + base64.b64encode(f.read_bytes()).decode()
    return _ASSETS[name]


def logo_uri() -> str:
    """The logo of the letterhead (the small one of the older reports when it is not installed)."""
    return asset_uri("u2bio_logo_lh.png") or asset_uri("u2bio_logo.png")


def _contact_row(text: str, icon: str) -> str:
    img = asset_uri(icon)
    cell = f'<img src="{img}" alt="">' if img else ""
    return f'<tr><td class="u2b-ct">{text}</td><td class="u2b-ci">{cell}</td></tr>'


def letterhead() -> str:
    """The running header: logo, contact block, green rule — the top of the company's own form."""
    logo = logo_uri()
    img = f'<img src="{logo}" alt="U2Bio">' if logo else ""
    rows = (_contact_row(ADDRESS, "u2bio_icon_pin.png")
            + _contact_row(TEL, "u2bio_icon_phone.png")
            + _contact_row(WEB, "u2bio_icon_web.png"))
    return ('<div class="u2b-lh"><table class="u2b-head"><tr>'
            f'<td class="u2b-l">{img}</td>'
            f'<td class="u2b-r"><table class="u2b-c">{rows}</table></td>'
            '</tr></table><div class="u2b-rule"></div></div>')


def letterhead_wide() -> str:
    """The same letterhead for a landscape page, two thirds the height: the page is 210 mm tall and
    a wide figure needs most of it."""
    return letterhead().replace('class="u2b-lh"', 'class="u2b-lhw"', 1)


def footline() -> str:
    """The running footer: green rule, the registered-company line, the page number."""
    line = asset_uri("u2bio_footer_line.png")
    pic = f'<div class="u2b-fline"><img src="{line}" alt=""></div>' if line else ""
    return ('<div class="u2b-ft"><div class="u2b-frule"></div>' + pic
            + '<div class="u2b-pg"></div></div>')


def _title_html(title: str) -> str:
    """'MOLECULAR IDENTIFICATION REPORT' → MOLECULAR<br>IDENTIFICATION REPORT (the lab's two lines)."""
    w = title.split()
    if len(w) >= 3:
        return _html.escape(w[0]) + "<br>" + _html.escape(" ".join(w[1:]))
    return _html.escape(title)


def header(title: str, order: str, sub: str = "", word: bool = False) -> str:
    """Page 1 under the letterhead: the report's title and the 'Order ID | Date' line.

    In Word the letterhead itself is the document's header (docx_export writes it); here only the
    title block is returned, so the logo is never printed twice."""
    date = datetime.now().strftime("%d %B %Y")
    line = sub or f"Order ID: {order} | Date: {date}"
    if word:
        # h1 is Word's Title style in docx_export — the report's own name, under the letterhead
        return f"<h1>{_html.escape(title)}</h1><p>{_html.escape(line)}</p>"
    return (f'<div class="u2b-title"><div class="u2b-t">{_title_html(title)}</div>'
            f'<div class="u2b-s">{_html.escape(line)}</div></div>')


def _fixed(table) -> None:
    """Fix a table's layout: Word otherwise re-measures the letterhead's columns and the address
    wraps mid-line."""
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    el = table._tbl.find(qn("w:tblPr"))
    if el is None:
        return
    old = el.find(qn("w:tblLayout"))
    if old is not None:
        el.remove(old)
    lay = OxmlElement("w:tblLayout")
    lay.set(qn("w:type"), "fixed")
    el.append(lay)


def word_sections(doc) -> bool:
    """The letterhead on every section of the document, each at its own page width. docx_export
    starts a new section for every landscape block, and a section inherits nothing: without this
    the wide pages carry a rule two thirds of the way across and a contact block mid-page."""
    ok = True
    for i in range(len(doc.sections)):
        ok = word_letterhead(doc, section=i) and ok
    return ok


def word_letterhead(doc, order: str = "", section: int = 0) -> bool:
    """Put the letterhead into a python-docx document: the company's header and footer, on every
    page, as Word's own running header and footer. Returns False when a piece is missing, and then
    docx_export keeps its plain header instead of writing half a letterhead.

    Called by docx_export, which finds the order in the comment brand() leaves in the HTML — the
    Word file and the PDF then carry the same letterhead, from the same pictures."""
    try:
        from docx.shared import Cm, Pt
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.enum.table import WD_ALIGN_VERTICAL
    except Exception:
        return False
    for n in ("u2bio_logo_lh.png", "u2bio_rule.png", "u2bio_rule_dark.png", "u2bio_footer_line.png"):
        if not asset_path(n).exists():
            return False
    sec = doc.sections[section]
    try:
        return _word_letterhead(sec, Cm, Pt, WD_ALIGN_PARAGRAPH, WD_ALIGN_VERTICAL)
    except Exception:
        # A half-written header is worse than none: clear what was written and leave each part with
        # the empty paragraph docx_export's own header expects.
        for part in (sec.header, sec.footer):
            for el in list(part.paragraphs):
                el._p.getparent().remove(el._p)
            for t in list(part.tables):
                t._tbl.getparent().remove(t._tbl)
            part.add_paragraph()
        return False


def _cell_margins_zero(table) -> None:
    """Word pads every cell by 1.9 mm on each side. The letterhead is measured from the page, so
    the contact block has to reach the margin, not 4 mm short of it."""
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    pr = table._tbl.find(qn("w:tblPr"))
    if pr is None:
        return
    old = pr.find(qn("w:tblCellMar"))
    if old is not None:
        pr.remove(old)
    mar = OxmlElement("w:tblCellMar")
    for side in ("top", "left", "bottom", "right"):
        el = OxmlElement("w:" + side)
        el.set(qn("w:w"), "0")
        el.set(qn("w:type"), "dxa")
        mar.append(el)
    pr.append(mar)


def _word_letterhead(sec, Cm, Pt, WD_ALIGN_PARAGRAPH, WD_ALIGN_VERTICAL) -> bool:
    logo = asset_path("u2bio_logo_lh.png")
    rule, frule = asset_path("u2bio_rule.png"), asset_path("u2bio_rule_dark.png")
    line = asset_path("u2bio_footer_line.png")
    wide = sec.page_width > sec.page_height
    if not wide:                       # a new python-docx document is Letter; the reports are A4
        sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(1.6)
    sec.top_margin = Cm(2.4) if wide else Cm(3.5)
    sec.bottom_margin = Cm(1.8) if wide else Cm(2.2)
    sec.header_distance, sec.footer_distance = Cm(1.0), Cm(0.8)
    # the text column of this section, which the rules span
    width = Cm(round(sec.page_width.cm - 3.2, 2))
    logo_w = Cm(2.4) if wide else Cm(3.3)
    pt = Pt(5.6) if wide else Pt(6.5)

    def blank(container):
        # A section Word adds after the first one shows the header of the section before it until
        # it is unlinked — writing into it would re-write the portrait letterhead and every
        # landscape page would still carry a rule two thirds of the way across.
        try:
            if container.is_linked_to_previous:
                container.is_linked_to_previous = False
        except Exception:
            pass
        for p in list(container.paragraphs):
            p._p.getparent().remove(p._p)
        for t in list(container.tables):
            t._tbl.getparent().remove(t._tbl)

    def tight(p, before=0, after=0):
        p.paragraph_format.space_before = Pt(before)
        p.paragraph_format.space_after = Pt(after)
        p.paragraph_format.line_spacing = 1.0

    # ── header: logo | contact block, then the two-tone rule ──────────────────
    hdr = sec.header
    blank(hdr)
    t = hdr.add_table(rows=1, cols=2, width=width)
    t.autofit = False
    _fixed(t)
    left_w = Cm(6.8) if not wide else Cm(5.5)
    right_w = Cm(round(width.cm - left_w.cm, 2))
    t.columns[0].width = t.rows[0].cells[0].width = left_w
    t.columns[1].width = t.rows[0].cells[1].width = right_w
    _cell_margins_zero(t)
    lp = t.rows[0].cells[0].paragraphs[0]
    tight(lp)
    lp.add_run().add_picture(str(logo), width=logo_w)
    cell = t.rows[0].cells[1]
    cell.vertical_alignment = WD_ALIGN_VERTICAL.TOP
    rows = [(ADDRESS.replace("<br>", "\n"), "u2bio_icon_pin.png"),
            (TEL, "u2bio_icon_phone.png"),
            (WEB.replace("&nbsp;", " "), "u2bio_icon_web.png")]
    # text | icon, a row each: an icon put in the paragraph itself drops to a line of its own as
    # soon as the line above it wraps, and the block then reads as six lines instead of three
    ct = cell.add_table(rows=len(rows), cols=2)     # a cell's table takes no width argument
    ct.autofit = False
    _fixed(ct)                                      # or Word re-measures it and the lines wrap
    _cell_margins_zero(ct)
    icon_w = Cm(0.6)                     # the 4.3 mm picture, right-aligned in its own column
    text_w = Cm(round(right_w.cm - icon_w.cm, 2))
    ct.columns[0].width, ct.columns[1].width = text_w, icon_w
    for pair in ct.rows:
        pair.cells[0].width = text_w
        pair.cells[1].width = icon_w
    for (text, icon), row in zip(rows, ct.rows):
        tc, ic_cell = row.cells
        tc.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        ic_cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        p = tc.paragraphs[0]
        tight(p)
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        for i, part in enumerate(text.split("\n")):
            if i:
                p.add_run().add_break()
            r = p.add_run(part)
            r.font.name, r.font.size = "Arial", pt
        ic = asset_path(icon)
        ip = ic_cell.paragraphs[0]
        tight(ip)
        ip.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        if ic.exists():
            ip.add_run().add_picture(str(ic), width=Cm(0.43))
    for tbl in (t, ct):
        try:
            from docx_export import _table_no_borders
            _table_no_borders(tbl)
        except Exception:
            pass
    # python-docx leaves the cell's own empty paragraph above the nested table
    if cell.paragraphs and not cell.paragraphs[0].text:
        cell.paragraphs[0]._p.getparent().remove(cell.paragraphs[0]._p)
    rp = hdr.add_paragraph()
    tight(rp, before=4)
    rp.add_run().add_picture(str(rule), width=width)

    # ── footer: the rule, the registered-company line, the page number ───────
    ftr = sec.footer
    blank(ftr)
    p = ftr.add_paragraph()
    tight(p)
    p.add_run().add_picture(str(frule), width=width)
    p = ftr.add_paragraph()
    tight(p, before=2)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(line), width=Cm(round(width.cm * 0.84, 2)))
    p = ftr.add_paragraph()
    tight(p)
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    for part in ("PAGE", " / ", "NUMPAGES"):
        if part.strip() == "/":
            r = p.add_run(part)
        else:
            from docx_export import _field                      # the same PAGE field helper
            r = _field(p, part)
        r.font.size, r.font.name = Pt(7), "Arial"
    return True


_BODY = re.compile(r"<body\b[^>]*>", re.I)
_HEAD_END = re.compile(r"</head\s*>", re.I)
_MARK = re.compile(r"<!--u2b order=\"([^\"]*)\"-->")


def order_of(doc: str) -> str:
    """The order a branded HTML report was built for (docx_export reads it to add the letterhead)."""
    m = _MARK.search(doc or "")
    return _html.unescape(m.group(1)) if m else ""


_H1 = re.compile(r"\s*<h1\b[^>]*>(.*?)</h1>", re.I | re.S)


def _drop_same_title(doc: str, title: str, start: int = 0) -> str:
    """The report's own <h1> goes when it says what the letterhead's title says already (word for word)."""
    m = _H1.search(doc, start)
    if m and " ".join(_html.unescape(re.sub(r"<[^>]+>", " ", m.group(1))).split()).upper() == title.upper():
        return doc[:m.start()] + doc[m.end():]
    return doc


def for_screen(doc: str) -> str:
    """A report branded by an older version, as a browser should show it (see SCREEN_CSS). Others come back as they are."""
    if "<!--u2b" not in doc or 'id="u2b-screen"' in doc or 'class="u2b-lh"' not in doc:
        return doc
    m = _HEAD_END.search(doc)
    doc = doc[:m.start()] + _SCREEN + doc[m.start():] if m else _SCREEN + doc
    t = re.search(r'<div class="u2b-t">(.*?)</div>', doc, re.S)
    if t:
        doc = _drop_same_title(doc, " ".join(_html.unescape(t.group(1).replace("<br>", " ")).split()), t.end())
    return doc


def refresh_file(path) -> None:
    """for_screen() on a report already on disk: the delivery zip carries the file itself. Never raises."""
    try:
        p = Path(path)
        old = p.read_text(encoding="utf-8")
        new = for_screen(old)
        if new != old:
            tmp = p.with_name(p.name + ".tmp")
            tmp.write_text(new, encoding="utf-8")
            tmp.replace(p)
    except Exception:
        pass


def brand(doc: str, title: str, order: str | None = None, sub: str = "", word: bool = False) -> str:
    """The report on U2Bio's letterhead when its order is U2Bio's (order, else the one set by use());
    unchanged otherwise. Applied once (a branded report is left as it is)."""
    order = current() if order is None else order
    if not is_u2bio(order) or "<!--u2b" in doc:
        return doc
    # A builder that writes its own title block (the Sanger customer report does: it has a target
    # line of its own) gets the letterhead around it and no second title.
    own_title = 'class="u2b-title"' in doc or "<h1>MOLECULAR IDENTIFICATION REPORT</h1>" in doc
    title = TITLES.get(title, title)
    if not own_title and not word:
        doc = _drop_same_title(doc, title)
    css = "" if word else f"<style>{CSS}</style>{_SCREEN}"
    m = _HEAD_END.search(doc)
    if css:
        doc = doc[:m.start()] + css + doc[m.start():] if m else css + doc
    # The order travels with the HTML: docx_export reads it and puts the letterhead into the Word
    # file's own header and footer, where the PDF has it in the page margins.
    mark = '<!--u2b order="' + _html.escape(str(order).strip(), quote=True) + '"-->'
    block = mark + ("" if word else letterhead() + letterhead_wide() + footline()) \
        + ("" if own_title else header(title, str(order).strip(), sub, word))
    b = _BODY.search(doc)
    return doc[:b.end()] + block + doc[b.end():] if b else block + doc
