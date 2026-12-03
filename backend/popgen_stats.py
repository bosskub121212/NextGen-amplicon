#!/usr/bin/env python3
"""Population genomics (SNP) — statistics, parsers, conversions and figures, pure Python.

Used by popgen_pipeline.py on the filtered (and LD-pruned) VCF:
  read_vcf / iter_sites     genotypes as alt-allele counts (0/1/2, -1 = missing)
  pop_stats                 per population: individuals, Ho, He (Nei's unbiased), FIS = 1 - Ho/He
                            (haploid: He = Nei's unbiased gene diversity; Ho and FIS are not defined)
  pairwise_fst              Weir & Cockerham (1984) theta between every pair of populations,
                            multi-locus ratio of sums (sum a / sum (a + b + c)); haploid data use the
                            haploid (one allele per individual) form of the same ANOVA estimator
  clonality                 multilocus genotypes (MLG), Simpson's genotypic diversity, index of
                            association I_A and rbarD (Agapow & Burt 2001) — for clonal organisms (fungi)
  to_phylip                 SNP matrix for IQ-TREE (heterozygotes as IUPAC codes, missing as N)
  evanno                    ΔK of Evanno et al. (2005) from STRUCTURE Ln P(D) per K and replicate
  readers                   ADMIXTURE CV error / Q matrix, STRUCTURE Ln P(D), PLINK2 eigenvec
  svg_*                     PCA, admixture bars, tree, FST heatmap — the report's figures
"""
from __future__ import annotations

import gzip
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("AC"): "M", frozenset("GT"): "K",
         frozenset("CG"): "S", frozenset("AT"): "W"}
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948",
           "#7a5c3a", "#41aab4", "#9c9c9c", "#b5651d"]


@dataclass
class Genotypes:
    samples: list = field(default_factory=list)
    sites: list = field(default_factory=list)       # (chrom, pos, ref, alt)
    G: list = field(default_factory=list)           # per site: alt-allele count per sample
    ploidy: int = 2                                 # 1 when every call is haploid (GT "0" / "1")


def _gt(field_: str) -> int:
    """Alt-allele count on the diploid scale: 0, 1, 2; a haploid call counts 0 or 2; -1 = missing."""
    a = re.split(r"[/|]", field_.split(":", 1)[0])
    if not a or any(x in (".", "") for x in a):
        return -1
    if len(a) == 1:
        return 0 if a[0] == "0" else 2
    return sum(1 for x in a if x != "0")


def _is_haploid_gt(field_: str) -> bool | None:
    g = field_.split(":", 1)[0]
    if g in (".", ""):
        return None
    return not re.search(r"[/|]", g)


def vcf_ploidy(source, max_sites: int = 500) -> int:
    """1 when the called genotypes are haploid ("0" / "1"), else 2 — read from the first sites."""
    seen = 0
    for line in _lines(source):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        fmt = f[8].split(":")
        gi = fmt.index("GT") if "GT" in fmt else 0
        for x in f[9:]:
            parts = x.split(":")
            h = _is_haploid_gt(parts[gi]) if gi < len(parts) else None
            if h is False:
                return 2
        seen += 1
        if seen >= max_sites:
            break
    return 1 if seen else 2


def _lines(source):
    if isinstance(source, (list, tuple)):
        yield from source
        return
    p = Path(source)
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt") as fh:
        yield from fh


def iter_sites(source):
    """Yield (samples, (chrom, pos, ref, alt), genotype list) per variant line."""
    samples = []
    for line in _lines(source):
        line = line.rstrip("\n")
        if line.startswith("##") or not line:
            continue
        f = line.split("\t")
        if line.startswith("#CHROM"):
            samples = f[9:]
            continue
        fmt = f[8].split(":")
        gi = fmt.index("GT") if "GT" in fmt else 0
        gts = []
        for x in f[9:]:
            parts = x.split(":")
            gts.append(_gt(parts[gi]) if gi < len(parts) else -1)
        yield samples, (f[0], int(f[1]), f[3], f[4]), gts


def read_vcf(source, max_sites: int | None = None) -> Genotypes:
    g = Genotypes()
    for samples, site, gts in iter_sites(source):
        g.samples = samples
        g.sites.append(site)
        g.G.append(gts)
        if max_sites and len(g.sites) >= max_sites:
            break
    if not g.samples:                       # header only
        for line in _lines(source):
            if line.startswith("#CHROM"):
                g.samples = line.rstrip("\n").split("\t")[9:]
                break
    g.ploidy = vcf_ploidy(source)
    return g


def read_vcf_text(lines) -> Genotypes:
    return read_vcf(list(lines))


def _rows(src):
    """(samples, genotype rows) from a Genotypes object or a VCF path (streamed)."""
    if isinstance(src, Genotypes):
        for gts in src.G:
            yield src.samples, gts
    else:
        for samples, _site, gts in iter_sites(src):
            yield samples, gts


def _pop_index(samples, pops):
    names = []
    for s in samples:
        p = pops.get(s)
        if p and p not in names:
            names.append(p)
    names.sort()
    idx = {p: [i for i, s in enumerate(samples) if pops.get(s) == p] for p in names}
    return names, idx


def _ploidy(src, ploidy):
    if ploidy:
        return ploidy
    return src.ploidy if isinstance(src, Genotypes) else vcf_ploidy(src)


def _counts(gts, cols):
    """(n individuals typed, alt-allele frequency, heterozygote share) of one population at one site."""
    typed = [gts[i] for i in cols if gts[i] >= 0]
    n = len(typed)
    if n == 0:
        return 0, 0.0, 0.0
    return n, sum(typed) / (2 * n), sum(1 for x in typed if x == 1) / n


def pop_stats(src, pops, ploidy: int | None = None) -> dict:
    """{population: {n, loci, Ho, He, FIS}} — means over loci typed in >= 2 individuals of that population.
    Haploid: He is Nei's unbiased gene diversity over n haploid individuals; Ho and FIS are NaN."""
    hap = _ploidy(src, ploidy) == 1
    acc, names = {}, None
    for samples, gts in _rows(src):
        if names is None:
            names, idx = _pop_index(samples, pops)
            acc = {p: [0, 0.0, 0.0, 0] for p in names}       # loci, sum Ho, sum He, max n
        for p in names:
            n, q, h = _counts(gts, idx[p])
            if n < 2:
                continue
            a = acc[p]
            a[0] += 1
            a[1] += h
            m = n if hap else 2 * n                                  # alleles sampled
            a[2] += (m / (m - 1)) * (1 - q * q - (1 - q) * (1 - q))
            a[3] = max(a[3], n)
    out = {}
    for p in names or []:
        loci, sho, she, n = acc[p]
        ho = sho / loci if loci else float("nan")
        he = she / loci if loci else float("nan")
        out[p] = {"n": n, "loci": loci, "Ho": ho, "He": he,
                  "FIS": (1 - ho / he) if loci and he > 0 else float("nan")}
        if hap:
            out[p]["Ho"] = out[p]["FIS"] = float("nan")
    return out


def _wc_abc(stats):
    """Weir & Cockerham (1984) a, b, c for one biallelic locus; stats = [(n, p, h) per population]."""
    stats = [s for s in stats if s[0] > 0]
    r = len(stats)
    if r < 2:
        return None
    nsum = sum(s[0] for s in stats)
    nbar = nsum / r
    if nbar <= 1:
        return None
    nc = (nsum - sum(s[0] ** 2 for s in stats) / nsum) / (r - 1)
    pbar = sum(n * p for n, p, _h in stats) / nsum
    s2 = sum(n * (p - pbar) ** 2 for n, p, _h in stats) / ((r - 1) * nbar)
    hbar = sum(n * h for n, _p, h in stats) / nsum
    pq = pbar * (1 - pbar)
    a = nbar / nc * (s2 - 1 / (nbar - 1) * (pq - (r - 1) / r * s2 - hbar / 4))
    b = nbar / (nbar - 1) * (pq - (r - 1) / r * s2 - (2 * nbar - 1) / (4 * nbar) * hbar)
    c = hbar / 2
    return a, b, c


def _wc_haploid(stats):
    """Weir (1996) haploid theta components (numerator, denominator) from [(n, p, _) per population]."""
    stats = [s for s in stats if s[0] > 0]
    r = len(stats)
    N = sum(s[0] for s in stats)
    if r < 2 or N - r <= 0:
        return None
    pbar = sum(n * p for n, p, _h in stats) / N
    msp = sum(n * (p - pbar) ** 2 for n, p, _h in stats) / (r - 1)
    msg = sum(n * p * (1 - p) for n, p, _h in stats) / (N - r)
    nc = (N - sum(s[0] ** 2 for s in stats) / N) / (r - 1)
    return msp - msg, msp + (nc - 1) * msg


def pairwise_fst(src, pops, ploidy: int | None = None) -> dict:
    """{(popA, popB): Weir & Cockerham theta} for every pair (names sorted, each pair once)."""
    hap = _ploidy(src, ploidy) == 1
    names, sums = None, {}
    for samples, gts in _rows(src):
        if names is None:
            names, idx = _pop_index(samples, pops)
            sums = {(a, b): [0.0, 0.0] for i, a in enumerate(names) for b in names[i + 1:]}
        cache = {p: _counts(gts, idx[p]) for p in names}
        for (a, b), s in sums.items():
            if hap:
                nd = _wc_haploid([cache[a], cache[b]])
                if nd is None:
                    continue
                s[0] += nd[0]
                s[1] += nd[1]
                continue
            abc = _wc_abc([cache[a], cache[b]])
            if abc is None:
                continue
            s[0] += abc[0]
            s[1] += sum(abc)
    return {k: (v[0] / v[1] if v[1] else float("nan")) for k, v in sums.items()}


def clonality(src, pops) -> dict:
    """{population (and "All"): {n, loci, MLG, simpson, Ia, rbarD}} over loci typed in every individual of
    that group. MLG = distinct multilocus genotypes; simpson = 1 - sum n_i(n_i - 1) / (N(N - 1)) over MLGs;
    I_A and rbarD as Agapow & Burt (2001), distance per locus = |g_a - g_b| (scale-free)."""
    rows = list(_rows(src))
    if not rows:
        return {}
    samples = rows[0][0]
    names, idx = _pop_index(samples, pops)
    groups = [(p, idx[p]) for p in names]
    if len(names) > 1:
        groups.append(("All", [i for p in names for i in idx[p]]))
    out = {}
    for name, cols in groups:
        n = len(cols)
        a1 = [0] * n
        a2 = [0] * n
        geno = [[] for _ in range(n)]
        loci, svar, ssd = 0, 0.0, 0.0
        for _s, gts in rows:
            g = [gts[i] for i in cols]
            if any(x < 0 for x in g):
                continue
            c = [g.count(0), g.count(1), g.count(2)]
            if max(c) == n:                                      # monomorphic here: no information
                continue
            bit = 1 << loci
            loci += 1
            for k, x in enumerate(g):
                geno[k].append(x)
                if x >= 1:
                    a1[k] |= bit
                if x == 2:
                    a2[k] |= bit
            P = n * (n - 1) / 2
            m1 = (c[0] * c[1] + c[1] * c[2] + 2 * c[0] * c[2]) / P
            m2 = (c[0] * c[1] + c[1] * c[2] + 4 * c[0] * c[2]) / P
            v = max(0.0, m2 - m1 * m1)
            svar += v
            ssd += v ** 0.5
        mlg = {}
        for k in range(n):
            mlg[tuple(geno[k])] = mlg.get(tuple(geno[k]), 0) + 1
        simpson = (1 - sum(x * (x - 1) for x in mlg.values()) / (n * (n - 1))) if n > 1 else float("nan")
        ia = rbd = float("nan")
        if n > 2 and loci > 1 and svar > 0:
            d = [bin(a1[i] ^ a1[j]).count("1") + bin(a2[i] ^ a2[j]).count("1")
                 for i in range(n) for j in range(i + 1, n)]
            mean = sum(d) / len(d)
            vo = sum((x - mean) ** 2 for x in d) / len(d)
            ia = vo / svar - 1
            den = ssd * ssd - svar
            rbd = (vo - svar) / den if den > 0 else float("nan")
        out[name] = {"n": n, "loci": loci, "MLG": len(mlg) if loci else (1 if n else 0),
                     "simpson": simpson, "Ia": ia, "rbarD": rbd}
    return out


def missing_depth(src) -> dict:
    """{sample: share of sites with no genotype}."""
    miss, n, samples = None, 0, []
    for samples, gts in _rows(src):
        if miss is None:
            miss = [0] * len(samples)
        n += 1
        for i, x in enumerate(gts):
            if x < 0:
                miss[i] += 1
    return {s: (miss[i] / n if n else 0.0) for i, s in enumerate(samples)}


def to_phylip(g: Genotypes) -> str:
    """Relaxed PHYLIP of the SNP matrix: hom ref / hom alt (or haploid call) as the base, heterozygote as
    its IUPAC code."""
    rows = {s: [] for s in g.samples}
    for (chrom, pos, ref, alt), gts in zip(g.sites, g.G):
        alt = alt.split(",")[0]
        het = IUPAC.get(frozenset(ref + alt), "N") if len(ref) == len(alt) == 1 else "N"
        for s, x in zip(g.samples, gts):
            rows[s].append("N" if x < 0 else ref if x == 0 else alt if x == 2 else het)
    w = max([len(s) for s in g.samples] + [10])
    out = [f"{len(g.samples)} {len(g.sites)}"]
    out += [f"{s.ljust(w)} {''.join(rows[s])}" for s in g.samples]
    return "\n".join(out) + "\n"


def evanno(lnp: dict) -> dict:
    """{K: ΔK} (Evanno et al. 2005) from {K: [Ln P(D) of each replicate]}; the smallest and largest K have none."""
    ks = sorted(lnp)
    mean = {k: sum(v) / len(v) for k, v in lnp.items() if v}
    out = {}
    for k in ks[1:-1]:
        v = lnp[k]
        if len(v) < 2 or k - 1 not in mean or k + 1 not in mean:
            continue
        m = mean[k]
        sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))
        if sd > 0:
            out[k] = abs(mean[k + 1] - 2 * m + mean[k - 1]) / sd
    return out


def admixture_cv(log_text: str):
    m = re.search(r"CV error \(K=\d+\):\s*([0-9.eE+-]+)", log_text)
    return float(m.group(1)) if m else None


def read_admixture_q(text: str) -> list:
    return [[float(x) for x in l.split()] for l in text.splitlines() if l.strip()]


def structure_lnp(text: str):
    m = re.search(r"Estimated Ln Prob of Data\s*=\s*([-0-9.eE+]+)", text)
    return float(m.group(1)) if m else None


def structure_q(text: str) -> list:
    """Inferred ancestry of individuals from a STRUCTURE _f output: one row of K proportions per individual."""
    rows, on = [], False
    for l in text.splitlines():
        if "Inferred ancestry of individuals" in l:
            on = True
            continue
        if on:
            if not l.strip():
                if rows:
                    break
                continue
            if ":" in l:
                try:
                    rows.append([float(x) for x in l.split(":", 1)[1].split()])
                except ValueError:                       # the "Label (%Miss) : Inferred clusters" header
                    continue
    return rows


def read_eigenvec(text: str) -> dict:
    out = {}
    for l in text.splitlines():
        if not l.strip() or l.startswith("#"):
            continue
        f = l.split()
        # "#FID IID PC1 ..." or "#IID PC1 ...": the sample is the last id column before the numbers
        nums = []
        for x in reversed(f):
            try:
                nums.append(float(x))
            except ValueError:
                break
        nums.reverse()
        out[f[len(f) - len(nums) - 1]] = nums
    return out


def pct_explained(eigenvalues) -> list:
    tot = sum(eigenvalues)
    return [100 * e / tot if tot else 0.0 for e in eigenvalues]


# ── figures (SVG) ──────────────────────────────────────────────────────────────
def _esc(s) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def pop_colours(pops: dict) -> dict:
    names = sorted({p for p in pops.values() if p})
    return {p: PALETTE[i % len(PALETTE)] for i, p in enumerate(names)}


def svg_pca(pcs: dict, pops: dict, pct, w=640, h=460, a=0, b=1) -> str:
    pts = [(s, v[a], v[b]) for s, v in pcs.items() if len(v) > max(a, b)]
    col = pop_colours(pops)
    m = 56
    xs = [p[1] for p in pts] or [0]
    ys = [p[2] for p in pts] or [0]
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    dx, dy = (x1 - x0) or 1, (y1 - y0) or 1
    X = lambda v: m + (v - x0) / dx * (w - 2 * m - 120)
    Y = lambda v: h - m - (v - y0) / dy * (h - 2 * m)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="sans-serif" font-size="11">',
         f'<rect x="{m}" y="{m}" width="{w - 2 * m - 120}" height="{h - 2 * m}" fill="none" stroke="#ccd"/>']
    for s, x, y in pts:
        o.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="4.5" fill="{col.get(pops.get(s), "#888")}" '
                 f'fill-opacity="0.85"><title>{_esc(s)}</title></circle>')
    pa = f"PC{a + 1} ({pct[a]:.1f}%)" if len(pct) > a else f"PC{a + 1}"
    pb = f"PC{b + 1} ({pct[b]:.1f}%)" if len(pct) > b else f"PC{b + 1}"
    o.append(f'<text x="{(w - 120) / 2:.0f}" y="{h - 16}" text-anchor="middle">{pa}</text>')
    o.append(f'<text x="16" y="{h / 2:.0f}" text-anchor="middle" transform="rotate(-90 16 {h / 2:.0f})">{pb}</text>')
    for i, (p, c) in enumerate(col.items()):
        o.append(f'<rect x="{w - 110}" y="{m + i * 18}" width="11" height="11" fill="{c}"/>'
                 f'<text x="{w - 94}" y="{m + i * 18 + 10}">{_esc(p)}</text>')
    o.append("</svg>")
    return "\n".join(o)


def svg_admixture(q: list, samples: list, pops: dict, k: int, w=900, h=260, title="") -> str:
    order = sorted(range(len(samples)), key=lambda i: (pops.get(samples[i], ""), samples[i]))
    n = len(order) or 1
    bw = (w - 80) / n
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="sans-serif" font-size="10">',
         f'<text x="40" y="16" font-weight="bold">{_esc(title or f"K = {k}")}</text>']
    top, bh = 26, h - 90
    for j, i in enumerate(order):
        y = top
        for c, v in enumerate(q[i] if i < len(q) else []):
            hh = v * bh
            o.append(f'<rect x="{40 + j * bw:.2f}" y="{y:.2f}" width="{bw + 0.3:.2f}" height="{hh:.2f}" fill="{PALETTE[c % len(PALETTE)]}"/>')
            y += hh
    # population labels under the bars
    j = 0
    while j < len(order):
        p = pops.get(samples[order[j]], "")
        k2 = j
        while k2 < len(order) and pops.get(samples[order[k2]], "") == p:
            k2 += 1
        xm = 40 + (j + k2) / 2 * bw
        o.append(f'<line x1="{40 + j * bw:.1f}" y1="{top}" x2="{40 + j * bw:.1f}" y2="{top + bh + 6}" stroke="#222" stroke-width="0.8"/>')
        o.append(f'<text x="{xm:.1f}" y="{top + bh + 22}" text-anchor="middle">{_esc(p)}</text>')
        j = k2
    o.append("</svg>")
    return "\n".join(o)


def parse_newick(s: str):
    """Newick → nested (name, length, children)."""
    s = s.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        kids = []
        if s[pos] == "(":
            pos += 1
            kids.append(node())
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            pos += 1                                     # ")"
        m = re.match(r"([^:,();\[]*)(?:\[[^\]]*\])?(?::([0-9.eE+-]+))?", s[pos:])
        pos += m.end()
        return {"name": m.group(1).strip("'"), "len": float(m.group(2)) if m.group(2) else 0.0, "kids": kids}

    return node()


def svg_tree(newick: str, pops: dict, w=760, row=16) -> str:
    root = parse_newick(newick)
    tips = []

    def depth(nd, d):
        nd["x"] = d + nd["len"]
        for k in nd["kids"]:
            depth(k, nd["x"])
        if not nd["kids"]:
            nd["y"] = len(tips)
            tips.append(nd)
        else:
            nd["y"] = sum(k["y"] for k in nd["kids"]) / len(nd["kids"])

    root["len"] = 0.0
    depth(root, 0.0)
    maxx = max((t["x"] for t in tips), default=1) or 1
    col = pop_colours(pops)
    h = row * len(tips) + 40
    X = lambda v: 20 + v / maxx * (w - 220)
    Y = lambda v: 20 + v * row
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="sans-serif" font-size="10">']

    def draw(nd):
        for k in nd["kids"]:
            o.append(f'<path d="M{X(nd["x"]):.1f},{Y(k["y"]):.1f}H{X(k["x"]):.1f}" stroke="#333" fill="none"/>')
            draw(k)
        if nd["kids"]:
            ys = [k["y"] for k in nd["kids"]]
            o.append(f'<path d="M{X(nd["x"]):.1f},{Y(min(ys)):.1f}V{Y(max(ys)):.1f}" stroke="#333" fill="none"/>')
        else:
            c = col.get(pops.get(nd["name"]), "#333")
            o.append(f'<text x="{X(nd["x"]) + 4:.1f}" y="{Y(nd["y"]) + 3.5:.1f}" fill="{c}">{_esc(nd["name"])}</text>')

    draw(root)
    o.append("</svg>")
    return "\n".join(o)


def svg_fst_heat(fst: dict, names: list, cell=56) -> str:
    n = len(names)
    w = h = 110 + cell * n
    vals = [v for v in fst.values() if v == v]
    vmax = max(vals + [0.05])
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="sans-serif" font-size="10">']
    for i, a in enumerate(names):
        o.append(f'<text x="96" y="{100 + i * cell + cell / 2 + 3:.0f}" text-anchor="end">{_esc(a)}</text>')
        o.append(f'<text x="{100 + i * cell + cell / 2:.0f}" y="92" text-anchor="middle">{_esc(a)}</text>')
        for j, b in enumerate(names):
            if i == j:
                continue
            v = fst.get((a, b), fst.get((b, a)))
            t = 0 if v is None or v != v else max(0.0, min(1.0, v / vmax))
            r, g_, bl = int(255 - 240 * t), int(255 - 148 * t), int(255 - 139 * t)
            o.append(f'<rect x="{100 + j * cell}" y="{100 + i * cell}" width="{cell - 2}" height="{cell - 2}" fill="rgb({r},{g_},{bl})"/>')
            o.append(f'<text x="{100 + j * cell + cell / 2 - 1:.0f}" y="{100 + i * cell + cell / 2 + 3:.0f}" text-anchor="middle" '
                     f'fill="{"#fff" if t > 0.55 else "#222"}">{"—" if v is None or v != v else f"{v:.3f}"}</text>')
    o.append("</svg>")
    return "\n".join(o)
