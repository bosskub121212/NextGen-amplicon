"""u2bio.py — U2Bio's letterhead on every customer report of a U2Bio order.

Jobs named U2BI… (U2BI-195, U2BI_180 …) are the lab's own orders: whatever the pipeline, the reports
sent to the customer carry the U2Bio logo and title at the top of page 1 (as the lab's MOLECULAR
IDENTIFICATION REPORT) and "Page n" at the top right of every page. Other orders stay white label.

    brand(doc, title, order=None, word=False) -> doc   # a whole HTML report, branded when the order is U2Bio
    use(order)                                         # the order of the reports built in this thread / task

The report builders call brand() on the HTML they are about to write; the order comes from the caller,
or from use() set where the build starts (a package build runs in its own thread).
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
_LOGO: dict = {}

TITLES = {
    "sanger": "MOLECULAR IDENTIFICATION REPORT",
    "amplicon": "METAGENOMIC SEQUENCING REPORT",
    "wgs": "WHOLE GENOME SEQUENCING REPORT",
    "popgen": "POPULATION GENOMICS REPORT",
    "sanger_run": "SANGER SEQUENCING REPORT",
}

_PAGE = ('@top-right { content: "Page " counter(page); font-family: "Liberation Sans", Arial, Helvetica, sans-serif; '
         'font-size: 10pt; font-weight: 400; color: #000; border: none; } '
         '@bottom-right { content: none; } @bottom-center { content: none; }')
CSS = """
@page { """ + _PAGE + """ }
@page :first { """ + _PAGE + """ }
@page wide { """ + _PAGE + """ }
table.u2b-head { width: 100% !important; border-collapse: collapse !important; border: 0 !important;
                 margin: 0 0 9mm !important; break-inside: avoid; background: none !important; }
table.u2b-head tr, table.u2b-head td { border: 0 !important; padding: 0 !important; background: none !important;
                                       vertical-align: middle !important; }
table.u2b-head td.u2b-l { width: 45%; text-align: left !important; }
table.u2b-head td.u2b-l img { width: 55mm; height: auto; display: block; }
table.u2b-head td.u2b-r { text-align: right !important; font-family: "Liberation Sans", Arial, Helvetica, sans-serif;
                          color: #000; }
.u2b-t { color: #0B7A0B; font-size: 20pt; font-weight: 700; line-height: 1.15; letter-spacing: 0; }
.u2b-s { font-size: 10pt; margin-top: 1mm; color: #000; }
"""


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


def logo_uri() -> str:
    """The U2Bio logo as a data: URI (inside the HTML: PDF, Word and the browser all show it)."""
    if "uri" not in _LOGO:
        f = Path(__file__).with_name("assets") / "u2bio_logo.png"
        _LOGO["uri"] = ("data:image/png;base64," + base64.b64encode(f.read_bytes()).decode()) if f.exists() else ""
    return _LOGO["uri"]


def _title_html(title: str) -> str:
    """'MOLECULAR IDENTIFICATION REPORT' → MOLECULAR<br>IDENTIFICATION REPORT (the lab's two lines)."""
    w = title.split()
    if len(w) >= 3:
        return _html.escape(w[0]) + "<br>" + _html.escape(" ".join(w[1:]))
    return _html.escape(title)


def header(title: str, order: str, sub: str = "", word: bool = False) -> str:
    """The letterhead block: logo left, green title right, 'Order ID | Date' under it."""
    date = datetime.now().strftime("%d %B %Y")
    line = sub or f"Order ID: {order} | Date: {date}"
    logo = logo_uri()
    if word:
        # Word (docx_export) takes pictures from inline SVG only, and squeezes them in layout tables:
        # the logo (~5.5 cm), then the title lines
        img = (f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
               f'viewBox="0 0 179 82" width="179" height="82"><image x="0" y="0" width="179" height="82" '
               f'xlink:href="{logo}" href="{logo}"/></svg>') if logo else ""
        return img + f"<p><b>{_html.escape(title)}</b></p><p>{_html.escape(line)}</p>"
    img = f'<img src="{logo}" alt="U2Bio">' if logo else ""
    return (f'<table class="u2b-head"><tr><td class="u2b-l">{img}</td><td class="u2b-r">'
            f'<div class="u2b-t">{_title_html(title)}</div><div class="u2b-s">{_html.escape(line)}</div>'
            f"</td></tr></table>")


_BODY = re.compile(r"<body\b[^>]*>", re.I)
_HEAD_END = re.compile(r"</head\s*>", re.I)


def brand(doc: str, title: str, order: str | None = None, sub: str = "", word: bool = False) -> str:
    """The report with U2Bio's letterhead when its order is U2Bio's (order, else the one set by use());
    unchanged otherwise. Applied once (a branded report is left as it is)."""
    order = current() if order is None else order
    if not is_u2bio(order) or 'class="u2b-head"' in doc or "<!--u2b-->" in doc:
        return doc
    title = TITLES.get(title, title)
    css = "" if word else f"<style>{CSS}</style>"
    m = _HEAD_END.search(doc)
    if css:
        doc = doc[:m.start()] + css + doc[m.start():] if m else css + doc
    block = "<!--u2b-->" + header(title, str(order).strip(), sub, word)
    b = _BODY.search(doc)
    return doc[:b.end()] + block + doc[b.end():] if b else block + doc
