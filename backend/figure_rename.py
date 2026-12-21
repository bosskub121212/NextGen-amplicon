#!/usr/bin/env python3
"""Sample names inside the pictures of a finished run (v2.78.1).

A rename changes the tables and the text results, and the figures that are drawn from the tables are
drawn again. What is left are the pictures the pipeline itself drew: the names are inside the file.

  * PDF — the text of a figure is in the content stream as plain strings. Each one is rewritten in
    place (pikepdf), so position, rotation, size and colour stay exactly as they were. The file is
    only kept when it still parses and really carries the new name; a font that cannot draw the new
    characters (a subset font) is left alone and reported.
  * SVG — plain text: the rename has already fixed it, so a PNG / PDF drawn from an SVG beside it is
    rendered again (cairosvg).
  * PNG / JPEG with no SVG — nothing can be done; they are reported so the owner can decide.
"""
from __future__ import annotations

import re
from pathlib import Path

PDF_EXT = {".pdf"}
RASTER_EXT = {".png", ".jpg", ".jpeg", ".tif", ".tiff"}
MAX_PDF = 300_000_000


def _font_can_draw(font, chars: set) -> bool:
    """A base-14 font draws everything; a subset font only what its widths / ToUnicode cover."""
    try:
        desc = font.get("/FontDescriptor")
        if desc is None:
            return True                                    # base-14 (Helvetica, Times…)
        if not any(k in desc for k in ("/FontFile", "/FontFile2", "/FontFile3")):
            return True
        first = int(font.get("/FirstChar", 0))
        widths = font.get("/Widths")
        if widths is None:
            return True                                    # composite font: assume the writer embedded what it used
        have = {chr(first + i) for i, w in enumerate(widths) if float(w) > 0}
        return chars <= have
    except Exception:
        return True


def _fonts_of(page) -> list:
    try:
        return list((page.get("/Resources") or {}).get("/Font", {}).values())
    except Exception:
        return []


def pdf_rename(path: Path, sub, new_chars: set) -> str:
    """Rewrite the sample names inside a PDF figure. '' when it was changed, else why not."""
    try:
        import pikepdf
    except ImportError:
        return "pikepdf is not installed"
    try:
        if path.stat().st_size > MAX_PDF:
            return "too large"
        with pikepdf.open(path, allow_overwriting_input=True) as pdf:
            changed = False
            for page in pdf.pages:
                if not all(_font_can_draw(f, new_chars) for f in _fonts_of(page)):
                    return "a font of this figure cannot draw the new name"
                try:
                    ops = pikepdf.parse_content_stream(page)
                except Exception as e:
                    return f"content stream not readable ({e})"
                out, hit = [], False
                for ins in ops:
                    op = str(ins.operator)
                    if op == "Tj":
                        b = bytes(ins.operands[0])
                        nb = sub(b)
                        if nb != b:
                            hit = True
                            ins = pikepdf.ContentStreamInstruction([pikepdf.String(nb)], ins.operator)
                    elif op == "TJ":
                        parts = list(ins.operands[0])
                        joined = b"".join(bytes(x) for x in parts if isinstance(x, pikepdf.String))
                        nb = sub(joined)
                        if nb != joined:                   # one string: the kerning of that run is dropped
                            hit = True
                            ins = pikepdf.ContentStreamInstruction(
                                [pikepdf.Array([pikepdf.String(nb)])], ins.operator)
                    out.append(ins)
                if hit:
                    page.Contents = pdf.make_stream(pikepdf.unparse_content_stream(out))
                    changed = True
            if not changed:
                return "no sample name in this figure"
            pdf.save(path.with_name(path.name + ".__fig__"))
    except Exception as e:
        path.with_name(path.name + ".__fig__").unlink(missing_ok=True)
        return f"not rewritten ({e})"
    tmp = path.with_name(path.name + ".__fig__")
    try:                                                   # it must still open and carry the new name
        import pikepdf
        with pikepdf.open(tmp) as pdf:
            txt = b""
            for page in pdf.pages[:20]:
                for ins in pikepdf.parse_content_stream(page):
                    if str(ins.operator) in ("Tj", "TJ"):
                        for x in (ins.operands[0] if str(ins.operator) == "TJ" else ins.operands):
                            if isinstance(x, pikepdf.String):
                                txt += bytes(x)
            if sub(txt) != txt:
                tmp.unlink(missing_ok=True)
                return "an old name is still in the figure"
        tmp.replace(path)
        return ""
    except Exception as e:
        tmp.unlink(missing_ok=True)
        return f"the rewritten figure did not verify ({e})"


def svg_rerender(path: Path, log=print) -> list:
    """A PNG / PDF drawn from this SVG is drawn again from the renamed SVG."""
    out = []
    try:
        import cairosvg
    except ImportError:
        return out
    for suffix, fn in ((".png", "svg2png"), (".pdf", "svg2pdf")):
        tgt = path.with_suffix(suffix)
        if not tgt.exists():
            continue
        try:
            getattr(cairosvg, fn)(url=str(path), write_to=str(tgt))
            out.append(str(tgt))
        except Exception as e:
            log(f"  [WARN] {tgt.name} not drawn again from its SVG: {e}")
    return out


def rename_pictures(root: Path, sub, pairs: list, since: float, log=print) -> tuple:
    """(what carries the new name now, [(file, why not)]). A figure a redraw step has just written is
    left alone; an SVG is text, so the rename already fixed it and its PNG / PDF is drawn again."""
    new_chars = {c for _o, n in pairs for c in n}
    fixed, failed, from_svg = [], [], set()
    try:
        import pikepdf                                      # noqa: F401
        have_pdf = True
    except ImportError:
        have_pdf = False
    for p in sorted(root.rglob("*.svg")):
        if p.is_file() and not p.is_symlink():
            for t in svg_rerender(p, log):
                fixed.append(str(Path(t).relative_to(root)))
                from_svg.add(Path(t))
    pdfs_skipped = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.is_symlink() or p in from_svg:
            continue
        ext = p.suffix.lower()
        if ext not in PDF_EXT and ext not in RASTER_EXT:
            continue
        try:
            fresh = p.stat().st_mtime >= since
        except OSError:
            continue
        if fresh:                                          # drawn again a moment ago: already right
            continue
        rel = str(p.relative_to(root))
        if ext in PDF_EXT:
            if not have_pdf:
                pdfs_skipped.append(rel)
                continue
            why = pdf_rename(p, sub, new_chars)
            if not why:
                fixed.append(rel)
            elif why != "no sample name in this figure":
                failed.append((rel, why))
        elif not p.with_suffix(".svg").is_file():
            failed.append((rel, "a picture with no source to draw it from — Run again rebuilds it"))
    if pdfs_skipped:                                       # one line, not one per figure
        log(f"  pikepdf is not installed: {len(pdfs_skipped)} PDF figure(s) keep the old names inside")
        failed.append((f"{len(pdfs_skipped)} PDF figure(s)", "pikepdf is not installed (pip install pikepdf)"))
    return fixed, failed
