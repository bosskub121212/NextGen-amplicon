#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
wgs_isolate_table.py — the isolate summary table of a WGS report (v2.81).

One row per sample: the isolate code, where it came from, species, ST, serovar, the
carbapenemase gene and every MIC column the customer's metadata.csv carries. The table is
filled twice over:

  * from the customer's own metadata.csv (uploaded with the job), and
  * from what the run found (species, ST, serovar, carbapenemase gene).

Metadata wins where it has a value; the run fills what it left empty; a cell where the two
disagree keeps both and is marked. Edits made on the job page are saved in isolate_table.json
beside the results and win over both — so the table can be corrected without re-running
anything, and a rebuilt report keeps the correction.

    python wgs_isolate_table.py RESULTS_DIR [--csv]
"""
from __future__ import annotations

import csv
import json
import re
import time
from pathlib import Path

# The fixed columns, in the order the BI's papers use them. "meta" = only the customer can
# know it; "run" = the pipeline finds it; "both" = either, with the customer's value first.
BASE_COLUMNS = [
    {"key": "code", "label": "Isolate", "source": "both"},
    {"key": "source", "label": "Source", "source": "meta"},
    {"key": "species", "label": "Species", "source": "both"},
    {"key": "st", "label": "ST", "source": "both"},
    {"key": "serovar", "label": "Serovar", "source": "both"},
    {"key": "carbapenemase", "label": "Carbapenemase gene", "source": "both"},
]
# metadata.csv headers read into the fixed columns (lower-cased, non-letters dropped)
META_ALIASES = {
    "code": ("code", "isolate", "isolatecode", "isolateid", "strain", "sampleid", "sample"),
    "source": ("source", "specimen", "samplesource", "specimentype", "isolationsource",
               "origin", "site"),
    "species": ("species", "organism", "identification"),
    "st": ("st", "mlst", "sequencetype"),
    "serovar": ("serovar", "serotype"),
    "carbapenemase": ("carbapenemase", "carbapenemasegene", "carba"),
}
MIC_RE = re.compile(r"^mic$|^mic[_\- ](.+)$", re.I)
CARBAPENEMASE_RE = re.compile(r"\b(bla)?(KPC|NDM|VIM|IMP|OXA|GES|SPM|SIM|GIM|AIM|DIM)\b", re.I)


def _key(h: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", (h or "").lower())


def _read_metadata(out: Path) -> tuple[list[str], dict[str, dict]]:
    """metadata.csv of the job → (header list, {sample: {header: value}})."""
    p = out / "metadata.csv"
    if not p.is_file():
        return [], {}
    try:
        with open(p, newline="", encoding="utf-8-sig") as fh:
            rd = csv.DictReader(fh)
            heads = [(h or "").strip() for h in (rd.fieldnames or [])]
            idc = next((h for h in heads if _key(h) in ("sampleid", "sample", "id", "code",
                                                        "isolate")), heads[0] if heads else "")
            rows = {}
            raw = {h.strip(): h for h in (rd.fieldnames or [])}   # the header as written
            for r in rd:
                s = (r.get(raw.get(idc, idc)) or "").strip()
                if s:
                    rows[s] = {h: (r.get(raw.get(h, h)) or "").strip() for h in heads}
            return heads, rows
    except Exception:
        return [], {}


def carbapenemase_genes(r: dict) -> str:
    """The carbapenemase gene(s) of one isolate: the AMRFinderPlus rows whose subclass names
    carbapenem, plus any bla gene family known to hydrolyse it. CARD hits fill in when
    AMRFinderPlus did not run."""
    names = []
    for x in r.get("amrfinder") or []:
        if (x.get("type") or "").upper() != "AMR":
            continue
        sub = f"{x.get('class', '')} {x.get('subclass', '')}".upper()
        gene = (x.get("gene") or "").strip()
        if "CARBAPENEM" in sub and gene:
            names.append(gene)
    if not names:
        for h in r.get("card") or []:
            gene = (h.get("gene") or "").strip()
            if CARBAPENEMASE_RE.search(gene) and "carbapenem" in (h.get("drug_class") or "").lower():
                names.append(gene)
    return ", ".join(dict.fromkeys(names))


def run_values(r: dict) -> dict:
    """What the run itself knows about this isolate."""
    idn = r.get("identification") or {}
    ml = r.get("mlst") or {}
    sv = r.get("serovar") or {}
    st = str(ml.get("st") or "").strip()
    sero = ""
    if sv.get("status") == "ok":
        sero = (sv.get("serovar") or "").strip()
        if sv.get("both_run") and not sv.get("agree"):
            sero = (f"{(sv.get('sistr') or {}).get('serovar') or '-'} / "
                    f"{(sv.get('seqsero2') or {}).get('serovar') or '-'} (tools disagree)")
    return {
        "code": r.get("sample", ""),
        "source": "",
        "species": (idn.get("species") or "").strip(),
        "st": ("" if st in ("", "-") else
               (f"{st} ({ml.get('scheme')})" if ml.get("scheme") else st)),
        "serovar": sero,
        "carbapenemase": carbapenemase_genes(r),
    }


def _meta_value(meta: dict, heads: list[str], key: str) -> str:
    for h in heads:
        if _key(h) in META_ALIASES.get(key, ()):
            v = (meta.get(h) or "").strip()
            if v:
                return v
    return ""


def _saved(out: Path) -> dict:
    p = Path(out) / "isolate_table.json"
    if not p.is_file():
        return {}
    try:
        return json.loads(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def build(out, results=None) -> dict:
    """The table as the report and the job page show it. Every cell says where its value came
    from, so an edit, a metadata value and a run value are never confused for one another."""
    out = Path(out)
    if results is None:
        try:
            results = json.loads((out / "wgs_results.json").read_text())
        except Exception:
            results = []
    heads, meta_rows = _read_metadata(out)
    saved = _saved(out)
    saved_rows = saved.get("rows") or {}
    mic_cols = [{"key": f"mic::{h.strip()}", "label": h.strip(), "source": "meta"}
                for h in heads if MIC_RE.match(h)]
    columns = BASE_COLUMNS + mic_cols
    rows = []
    for r in results:
        S = r.get("sample", "")
        rv = run_values(r) if r.get("status") == "ok" else {"code": S}
        meta = meta_rows.get(S) or {}
        cells = {}
        for c in columns:
            k = c["key"]
            if k.startswith("mic::"):
                mval, rval = (meta.get(k[5:]) or "").strip(), ""
            else:
                mval, rval = _meta_value(meta, heads, k), (rv.get(k) or "").strip()
            edit = (saved_rows.get(S) or {}).get(k)
            value = edit if edit is not None else (mval or rval)
            # a cell disagrees with the run whenever what is shown is not what the run found —
            # an edit does not make the run's value go away, it only wins over it
            conflict = bool(rval and value and _key(value) != _key(rval))
            cells[k] = {"value": value, "meta": mval, "run": rval,
                        "from": ("edited" if edit is not None else
                                 "metadata" if mval else "run" if rval else ""),
                        "conflict": conflict}
        rows.append({"sample": S, "status": r.get("status", ""), "cells": cells})
    seen = {r.get("sample", "") for r in results}
    return {"columns": columns, "rows": rows, "has_metadata": bool(meta_rows),
            "not_in_run": sorted(s for s in meta_rows if s not in seen),
            "saved_at": saved.get("saved_at", ""), "edited": bool(saved_rows)}


def save(out, rows: dict, note: str = "") -> dict:
    """rows: {sample: {column key: value}} — only what the user actually changed is kept."""
    out = Path(out)
    clean = {}
    for s, cells in (rows or {}).items():
        keep = {str(k): ("" if v is None else str(v)) for k, v in (cells or {}).items()}
        if keep:
            clean[str(s)] = keep
    data = {"rows": clean, "note": note,
            "saved_at": time.strftime("%Y-%m-%dT%H:%M:%S")}
    (out / "isolate_table.json").write_text(json.dumps(data, indent=1, ensure_ascii=False),
                                            encoding="utf-8")
    return data


def write_csv(out, table: dict | None = None) -> Path:
    """isolate_table.csv beside the other run tables — the values as shown, nothing else."""
    out = Path(out)
    t = table or build(out)
    p = out / "isolate_table.csv"
    with open(p, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow([c["label"] for c in t["columns"]])
        for row in t["rows"]:
            w.writerow([row["cells"].get(c["key"], {}).get("value", "") for c in t["columns"]])
    return p


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description="The isolate summary table of a WGS run")
    ap.add_argument("results")
    ap.add_argument("--csv", action="store_true", help="also write isolate_table.csv")
    a = ap.parse_args(argv)
    t = build(Path(a.results))
    if a.csv:
        print(write_csv(Path(a.results), t))
    else:
        print(json.dumps(t, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
