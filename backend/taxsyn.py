"""taxsyn.py — other names of a species, from NCBI Taxonomy, for reports.

A yeast reported as Hansenula anomala (its current NCBI name) is better known to many customers as
Wickerhamomyces anomalus or Pichia anomala: the report names both. Looked up once per name and kept in
databases/taxonomy_synonyms.json; without internet nothing is added (no error).

    synonyms("Hansenula anomala")            -> {"current": "Hansenula anomala", "synonyms": [...]}
    label("Hansenula anomala", prefer=[...]) -> ("Hansenula anomala", ["Wickerhamomyces anomalus", "Pichia anomala"])
"""
from __future__ import annotations

import json
import re
import threading
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

CACHE = Path(__file__).with_name("databases") / "taxonomy_synonyms.json"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
_LOCK = threading.Lock()
_MEM: dict = {}
BINOMIAL = re.compile(r"^([A-Z][a-z]+ [a-z][a-z-]+)\b")


def _get(url: str, timeout: float) -> str:
    import time
    req = urllib.request.Request(url, headers={"User-Agent": "NextGen-Amplicon (taxsyn)"})
    for i in range(3):                       # NCBI allows 3 requests a second without a key: back off
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            if i == 2:
                raise
            time.sleep(0.6 * (i + 1))
    return ""


def _load() -> dict:
    if not _MEM:
        try:
            _MEM.update(json.loads(CACHE.read_text()))
        except (OSError, ValueError):
            pass
    return _MEM


def _save() -> None:
    try:
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        tmp = CACHE.with_suffix(".tmp")
        tmp.write_text(json.dumps(_MEM, ensure_ascii=False, indent=1))
        tmp.replace(CACHE)
    except OSError:
        pass


def parse_taxon_xml(xml: str) -> dict:
    """The top taxon of an efetch reply: current name and synonyms [(binomial, year or 0)]."""
    root = ET.fromstring(xml)
    t = root.find("Taxon")
    if t is None:
        return {}
    cur = (t.findtext("ScientificName") or "").strip()
    syn = []
    on = t.find("OtherNames")
    for el in (on if on is not None else []):
        if el.tag not in ("Synonym", "GenbankSynonym", "EquivalentName"):
            continue
        txt = (el.text or "").strip()
        m = BINOMIAL.match(txt)
        # a subspecies / variety of another species is not another name of this one
        if not m or m.group(1) == cur or re.match(r"\s*(subsp|var|pv|f|biovar|serovar)\.?\s", txt[m.end():]):
            continue
        y = re.findall(r"\b(1[7-9]\d\d|20\d\d)\b", txt)
        syn.append((m.group(1), int(y[-1]) if y else 0))
    seen, out = set(), []
    for n, y in sorted(syn, key=lambda p: -p[1]):        # the newest combinations first
        if n not in seen:
            seen.add(n)
            out.append(n)
    return {"current": cur, "synonyms": out}


def synonyms(name: str, timeout: float = 8.0) -> dict:
    """{"current", "synonyms"} for a binomial, {} when unknown / offline (offline is not cached)."""
    name = (name or "").strip()
    m = BINOMIAL.match(name)
    if not m or " sp." in name:
        return {}
    key = m.group(1)
    with _LOCK:
        c = _load()
        if key in c:
            return c[key]
    try:
        q = urllib.parse.quote(f'"{key}"[All Names]')
        ids = json.loads(_get(f"{EUTILS}esearch.fcgi?db=taxonomy&retmode=json&term={q}", timeout)) \
            .get("esearchresult", {}).get("idlist", [])
        got = parse_taxon_xml(_get(f"{EUTILS}efetch.fcgi?db=taxonomy&id={ids[0]}", timeout)) if len(ids) == 1 else {}
    except Exception:
        return {}
    with _LOCK:
        _MEM[key] = got
        _save()
    return got


def _short(n: str) -> str:
    g, e = n.split(" ", 1)
    return f"{g[0]}_{e}".lower()


def label(name: str, prefer=(), limit: int = 2, timeout: float = 8.0) -> tuple[str, list[str]]:
    """(name to show, other names): the current NCBI name and up to `limit` synonyms, the ones the customer
    used first (prefer: sample name such as 'W_anomalus', or another tool's call)."""
    s = synonyms(name, timeout)
    if not s:
        return name, []
    cur = s.get("current") or name
    others = [n for n in ([name] if name != cur else []) + list(s.get("synonyms") or []) if n != cur]
    pref = [str(p or "").lower().replace(" ", "_") for p in prefer if p]

    def liked(n):
        sh, full = _short(n), n.lower().replace(" ", "_")
        return any(sh in p or full in p or p == sh or p == full for p in pref)
    others = sorted(dict.fromkeys(others), key=lambda n: (not liked(n), others.index(n)))
    return cur, others[:limit]


def text(name: str, prefer=(), limit: int = 2) -> str:
    """'Hansenula anomala (syn. Wickerhamomyces anomalus, Pichia anomala)' — plain text."""
    cur, oth = label(name, prefer, limit)
    return cur + (f" (syn. {', '.join(oth)})" if oth else "")


# ── lineage (rank → name) of a taxon: picks the BUSCO lineage of a fungus (phylum) ─────────────
LIN_CACHE = Path(__file__).with_name("databases") / "taxonomy_lineages.json"
_LMEM: dict = {}


def parse_lineage_xml(xml: str) -> dict:
    root = ET.fromstring(xml)
    t = root.find("Taxon")
    if t is None:
        return {}
    out = {}
    lx = t.find("LineageEx")
    for el in (lx if lx is not None else []):
        r, n = (el.findtext("Rank") or "").strip(), (el.findtext("ScientificName") or "").strip()
        if r and r not in ("no rank", "clade") and n:
            out[r] = n
    r, n = (t.findtext("Rank") or "").strip(), (t.findtext("ScientificName") or "").strip()
    if r and n:
        out[r] = n
    return out


def lineage(name: str, timeout: float = 8.0) -> dict:
    """{'kingdom': 'Fungi', 'phylum': 'Basidiomycota', …, 'genus': 'Vanrija'} for a genus or species name;
    {} when unknown / offline (offline is not cached)."""
    key = (name or "").strip().split(" sp.")[0].strip()
    if not key:
        return {}
    with _LOCK:
        if not _LMEM:
            try:
                _LMEM.update(json.loads(LIN_CACHE.read_text()))
            except (OSError, ValueError):
                pass
        if key in _LMEM:
            return _LMEM[key]
    try:
        q = urllib.parse.quote(f'"{key}"[All Names]')
        ids = json.loads(_get(f"{EUTILS}esearch.fcgi?db=taxonomy&retmode=json&term={q}", timeout)) \
            .get("esearchresult", {}).get("idlist", [])
        got = parse_lineage_xml(_get(f"{EUTILS}efetch.fcgi?db=taxonomy&id={ids[0]}", timeout)) if len(ids) == 1 else {}
    except Exception:
        return {}
    with _LOCK:
        _LMEM[key] = got
        try:
            LIN_CACHE.parent.mkdir(parents=True, exist_ok=True)
            tmp = LIN_CACHE.with_suffix(".tmp")
            tmp.write_text(json.dumps(_LMEM, ensure_ascii=False, indent=1))
            tmp.replace(LIN_CACHE)
        except OSError:
            pass
    return got
