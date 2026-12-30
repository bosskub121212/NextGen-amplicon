"""amp_data.py — one finished amplicon run, read once for the customer report and the
Excel files.

kind "dada2" (16S, 12S / CytB): asv_table.csv, taxonomy_table.csv, read_tracking.csv,
cutadapt/<sample>.cutadapt.json (raw / trimmed counts, primer hits), blast/
taxonomy_blast.csv + blast_info.json (BLAST names, NCBI check), run_params.json.
kind "emu" (ONT 16S): asv_table.csv (tax_id rows), taxonomy.csv, read_tracking.csv
(input, qc_filtered, primer_trimmed, final), summary.json.

only(sample) / subset(samples) give a view of the run holding nothing of the other
samples — the basis of the one-package-per-sample customer report.
"""
from __future__ import annotations

import csv
import re
import json
import math
from pathlib import Path

RANKS = ["Phylum", "Class", "Order", "Family", "Genus", "Species"]
NA = {"", "NA", "nan", "None"}
TRACK_COLS = ["raw_data", "trimmed", "filtered", "denoisedF", "denoisedR", "merged", "Nonchim", "perc"]
EMU_TRACK_COLS = ["raw_data", "qc_filtered", "primer_trimmed", "final", "assigned", "perc"]
# Emu rows that are not a taxon: shown as "Unassigned" in the profiles, never counted as
# assigned reads or as a taxon in richness.
EMU_NOT_TAXA = {"unassigned", "unmapped", "mapped_unclassified"}


ORGANELLE_RE = re.compile(r"Mitochondria|Chloroplast(?!ida)")      # not SILVA's Chloroplastida (green plants)


def _v(x) -> str:
    x = (x or "").strip()
    # "Lactobacillus--other": the reference's label for an unresolved part of the genus, counted under it as in
    # the run report (report_builder.UNRESOLVED_RE)
    x = re.sub(r"--+(other|unclassified|uncultured|unknown)$", "", x, flags=re.I)
    return "" if x in NA else x


def _pr2(rank: str, v: str) -> str:
    """PR2 names: a rank PR2 leaves undefined ('Chlorophyta_X', '_XX') or 'Genus_sp.' is a blank;
    species are written 'Genus_epithet'."""
    if re.search(r"_X+$", v) or re.search(r"(?i)_sp\.?$", v):
        return ""
    return v.replace("_", " ") if rank == "Species" else v


def _unite(rank: str, v: str) -> str:
    """UNITE names as the ITS pipeline writes them since it cleans them (older ITS runs kept them raw):
    rank prefix dropped ('g__Aspergillus'), 'unidentified' and '..._Incertae_sedis' blank, species as
    the binomial ('Aspergillus niger'), 'Penicillium sp' no species. Other references pass unchanged."""
    if not v:
        return v
    raw, v = v, re.sub(r"^[a-z]__", "", v)
    if re.fullmatch(r"(?i)unidentified|incertae_sedis|.*_incertae_sedis", v):
        return ""
    # only a UNITE species ('s__Aspergillus_niger', 'Penicillium_sp'): MIDORI2's 'Genus_epithet_taxid' is not
    if rank == "Species" and (raw != v or re.fullmatch(r"[A-Z][a-z]+_(sp\.?|[a-z-]+)", v)):
        v = v.replace("_", " ")
        if re.search(r" sp\.?$", v):
            return ""
    return v


def label(asv: dict, rank: str) -> str:
    """Name at a rank, or '<deepest known higher rank> unidentified', or 'Unassigned'."""
    if _v(asv["tax"].get(rank, "")):
        return asv["tax"][rank]
    i = RANKS.index(rank)
    for r in RANKS[:i][::-1]:
        if _v(asv["tax"].get(r, "")):
            v = asv["tax"][r]
            # an NCBI group name already says it is unplaced: 'Bacteria (unclassified)', not '... unidentified'
            return v if v.endswith(" (unclassified)") else f"{v} unidentified"
    return "Unassigned"


def alpha(counts: list[int]) -> dict:
    """phyloseq::estimate_richness values (vegan estimateR bias-corrected Chao1)."""
    c = [x for x in counts if x > 0]
    s, n = len(c), sum(c)
    f1, f2 = sum(1 for x in c if x == 1), sum(1 for x in c if x == 2)
    chao = s + f1 * (f1 - 1) / (2 * (f2 + 1))
    se = math.sqrt(f1 * (f1 - 1) / (2 * (f2 + 1)) + f1 * (2 * f1 - 1) ** 2 / (4 * (f2 + 1) ** 2)
                   + f1 ** 2 * f2 * (f1 - 1) ** 2 / (4 * (f2 + 1) ** 4)) if f1 else 0.0
    p = [x / n for x in c] if n else []
    return {"Observed": s, "Chao1": round(chao, 2), "se.chao1": round(se, 2),
            "Shannon": round(0.0 - sum(q * math.log(q) for q in p), 2) if p else 0.0,
            "Simpson": round(1 - sum(q * q for q in p), 2) if p else 0.0}


class RunData:
    def __init__(self, run_dir: Path):
        self.dir = Path(run_dir)
        self.params = self._json("run_params.json")
        self.summary = self._json("summary.json")
        self.blast_info = self._json("blast/blast_info.json")
        self.kind = self._kind()
        # Emu and the VSEARCH OTU pipeline write the same shape (feature rows + taxonomy.csv +
        # input / qc_filtered / primer_trimmed / final tracking): kind says how to READ the run,
        # engine says which pipeline made it — what the report must describe.
        self.engine = "vsearch" if self.summary.get("pipeline") == "qiime2_vsearch" else self.kind
        mk = str(self.params.get("marker") or self.summary.get("marker") or "").upper()
        pl = str(self.summary.get("pipeline") or "").lower()
        if pl == "shotgun" or mk == "SHOTGUN":
            self.engine = "shotgun"        # read like Emu (species rows + taxonomy.csv), but it is Kraken 2
        if self.kind == "dada2" and (pl == "cox1" or mk in ("COX1", "COI")):
            self.engine = "cox1"           # COX1 pipeline: DADA2 + length / stop-codon filters (+ LULU)
        elif self.kind == "dada2" and (pl.startswith("pacbio") or mk == "PACBIO"):
            self.engine = "pacbio"         # PacBio HiFi full-length 16S: DADA2 PacBioErrfun, single reads
        elif self.kind == "dada2" and (pl == "its" or mk in ("ITS", "ITS1", "ITS2")):
            self.engine = "its"            # ITS Illumina: DADA2 + UNITE
        self.track_cols = EMU_TRACK_COLS if self.kind == "emu" else TRACK_COLS
        if self.kind == "emu":
            self._read_emu()
        else:
            self._read_asvs()
        self._mark_organelle(mk)
        self._add_dropped()
        if self.kind == "emu":
            self._read_emu_tracking()
        else:
            self._read_tracking()
        # NCBI check of the OTUs the reference left unassigned (VSEARCH runs; ncbi_unassigned.py)
        self.ncbi_un_info = None
        if self.engine == "vsearch":
            try:
                import ncbi_unassigned as NU
                rows, self.ncbi_un_info = NU.load(self.dir)
            except Exception:
                rows = {}
            for a in self.asvs:
                r = rows.get(str(a.get("id", "")).split(";")[0])
                if r:
                    a["ncbi_un"] = r
        self.peer_names = list(self.samples)          # every sample of the run (name lookups only)
        self.alpha = {s: alpha([a["counts"].get(s, 0) for a in self.asvs
                                if not a.get("not_taxon") and not a.get("set_aside")])
                      for s in self.samples}

    def _mark_organelle(self, marker: str):
        """a["set_aside"]: host mitochondria / chloroplasts and, for a bacterial marker, eukaryotes. They stay
        in the ASV table; the profiles, charts and diversity are of the community, as in the run report
        (report_builder.Run._classify). Nothing is set aside when nothing else would be left."""
        if marker == "SHOTGUN":
            return
        euk = not any(k in (marker or "16S") for k in ("18S", "12S", "ITS", "COX", "COI", "CYTB", "NEMA", "EUK"))
        hit = [a for a in self.asvs
               if any(ORGANELLE_RE.search(v) for v in a["tax"].values())
               or (euk and a.get("domain") == "Eukaryota")]
        core = set()
        if euk:                      # products of non-specific priming: no genus, and not a 16S amplicon
            from report_builder import nonspecific
            gone = {id(a) for a in hit}
            odd, no_core, _m = nonspecific(
                {a["sequence"]: (a["tax"].get("Genus"), a["tax"].get("Family")) for a in self.asvs if id(a) not in gone})
            core = set(no_core)
            odd = set(odd) | core
            hit += [a for a in self.asvs if id(a) not in gone and a["sequence"] in odd]
        if hit and len(hit) < len(self.asvs):
            for a in hit:            # "core": found by the 16S site, which R figures of rule 2 do not know
                a["set_aside"] = "core" if a["sequence"] in core else True

    def set_aside_reads(self, s: str) -> int:
        return sum(a["counts"].get(s, 0) for a in self.asvs if a.get("set_aside"))

    def set_aside_note(self, s: str) -> str:
        """The sentence a sample's own report carries about them ('' when there are none)."""
        n, tot = self.set_aside_reads(s), sum(a["counts"].get(s, 0) for a in self.asvs)
        if not n:
            return ""
        return (f"{n:,} of the {tot:,} reads ({100 * n / tot:.1f}%) are host organelle (mitochondria, chloroplast) or other "
                "off-target DNA that the primers also amplified. They are set aside: "
                + ("nothing else was found, so the profiles below are empty." if n == tot else
                   f"the profiles, charts and diversity below are of the remaining {tot - n:,} reads."))

    def _kind(self) -> str:
        sm = self.summary
        if sm.get("pipeline") == "emu" or (sm.get("platform") == "ONT" and not (self.dir / "taxonomy_table.csv").exists()):
            return "emu"
        try:
            head = (self.dir / "asv_table.csv").open().readline()
        except OSError:
            head = ""
        if "sequence" not in head and (self.dir / "taxonomy.csv").exists():
            return "emu"
        return "dada2"

    @property
    def counts_are_reads(self) -> bool:
        if self.kind != "emu" or getattr(self, "engine", "") == "vsearch":
            return True
        kind = self.summary.get("emu_counts")
        if kind:
            return kind != "ppm"
        # summary.json from before emu_counts was recorded: ppm columns sum to one million
        sums = [sum(a["counts"].get(s, 0) for a in getattr(self, "asvs", [])) for s in self.samples]
        sums = [x for x in sums if x]
        return not (sums and all(abs(x - 1_000_000) <= 10_000 for x in sums))

    def _read_emu(self):
        with open(self.dir / "asv_table.csv", newline="") as fh:
            rd = csv.reader(fh)
            head = next(rd)
            self.samples = [h for h in head[1:]]
            rows = [r for r in rd if r]
        tax, dom = {}, {}
        tp = self.dir / "taxonomy.csv"
        if tp.exists():
            with open(tp, newline="") as fh:
                rd = csv.DictReader(fh)
                # the id column: "ASV" from Emu and VSEARCH, "tax_id" from the shotgun pipeline.
                # Reading the name instead of the first column left every shotgun taxon Unassigned
                # in the delivered package while the report named it correctly (v2.80.0).
                idc = (rd.fieldnames or ["ASV"])[0]
                for r in rd:
                    t = {k: _v(r.get(k, "")) for k in RANKS}
                    # emu_pipeline writes "Genus sp." when Emu gave no species: not a species name
                    if t["Species"].endswith(" sp.") or t["Species"] == "sp.":
                        t["Species"] = ""
                    tax[r.get(idc, "")] = t
                    dom[r.get(idc, "")] = _v(r.get("Domain") or r.get("Kingdom") or "")
        asvs = []
        for r in rows:
            tid = r[0]
            counts = {s: int(round(float(v or 0))) for s, v in zip(self.samples, r[1:])}
            asvs.append({"id": tid, "sequence": "", "counts": counts, "total": sum(counts.values()),
                         "not_taxon": tid.strip().lower() in EMU_NOT_TAXA,
                         "tax": tax.get(tid, {k: "" for k in RANKS}), "domain": dom.get(tid, ""),
                         **{k: "" for k in ("best_hit", "pident", "qcov", "source", "accession", "rank_reached",
                                            "target", "ncbi_best", "ncbi_pident", "ncbi_accession", "agreement",
                                            "check")}})
        asvs.sort(key=lambda a: -a["total"])
        for i, a in enumerate(asvs, 1):
            a["sv"] = f"{self.id_prefix}{i:03d}"
        self.asvs = asvs

    @property
    def id_prefix(self) -> str:
        """SV001 … names a sequence variant; the rows of a metagenome are species."""
        return "SP" if getattr(self, "engine", "") == "shotgun" else "SV"

    def _read_emu_tracking(self):
        rows = {}
        tp = self.dir / "read_tracking.csv"
        if tp.exists():
            with open(tp, newline="") as fh:
                for r in csv.DictReader(fh):
                    rows[r.get("sample", "")] = r
        self.tracking = {}
        for s in self.samples:
            t = rows.get(s)
            num = lambda k: int(float(t[k])) if t and t.get(k) not in (None, "") else None
            placed = sum(a["counts"].get(s, 0) for a in self.asvs if not a.get("not_taxon"))
            assigned = placed if self.counts_are_reads else None
            raw = num("input")
            # the shotgun pipeline names its steps differently: after_qc instead of qc_filtered, and
            # host removal instead of primer trimming (which a metagenome run does not do)
            qcf = num("qc_filtered")
            if qcf is None:
                qcf = num("after_qc")
            prim = num("primer_trimmed")
            if prim is None and t and t.get("host_removed") not in (None, ""):
                prim = (qcf - num("host_removed")) if qcf is not None else None
            self.tracking[s] = {"raw_data": raw, "qc_filtered": qcf,
                                "primer_trimmed": prim, "final": num("final"),
                                "assigned": assigned,
                                "Nonchim": placed,
                                "perc": (round(100 * assigned / raw, 2) if raw else 0.0)
                                if raw is not None and assigned is not None else None,
                                "primer_hits": 0, "cutadapt_version": ""}

    def subset(self, samples) -> "RunData":
        """A view holding only these samples (run order kept): their ASVs, SV numbers
        counted again from their reads, their tracking and alpha, and BLAST / NCBI
        counts recomputed from their ASVs. The run itself is not changed."""
        import copy
        want = list(samples)
        bad = [x for x in want if x not in self.samples]
        if bad:
            raise ValueError(f"not in this run: {', '.join(bad)}")
        keep = [x for x in self.samples if x in want]
        r = copy.copy(self)
        r.samples = keep
        r.dropped = [x for x in getattr(self, "dropped", []) if x in keep]
        asvs = []
        for a in self.asvs:
            c = {x: a["counts"].get(x, 0) for x in keep}
            if sum(c.values()) > 0:
                b = dict(a)
                b["counts"], b["total"] = c, sum(c.values())
                asvs.append(b)
        asvs.sort(key=lambda a: -a["total"])
        for i, a in enumerate(asvs, 1):
            a["sv"] = f"{self.id_prefix}{i:03d}"
        r.asvs = asvs
        r.tracking = {x: self.tracking[x] for x in keep}
        r.alpha = {x: self.alpha[x] for x in keep}
        if self.blast_info:
            bi = {k: v for k, v in self.blast_info.items() if k not in ("ncbi_batches",)}
            agg = {}
            for a in asvs:
                if a.get("agreement"):
                    agg[a["agreement"]] = agg.get(a["agreement"], 0) + 1
            bi.update({"agreement": agg, "n_asv": len(asvs),
                       "n_species": sum(1 for a in asvs if a["tax"].get("Species")),
                       "n_unassigned": sum(1 for a in asvs if a.get("rank_reached") == "none"),
                       "n_non_target": sum(1 for a in asvs if a.get("target") == "no"),
                       "n_check": sum(1 for a in asvs if a.get("check") == "yes")})
            r.blast_info = bi
        return r

    def only(self, sample: str) -> "RunData":
        return self.subset([sample])

    def _json(self, rel):
        try:
            return json.loads((self.dir / rel).read_text())
        except Exception:
            return {}

    def _read_asvs(self):
        with open(self.dir / "asv_table.csv", newline="", encoding="utf-8-sig") as fh:
            rd = csv.reader(fh)
            head = next(rd)
            rows = [r for r in rd if r]
        by_id = False
        if head and head[0].strip().lower() in ("sample_id", "sampleid", "sample"):
            # COX1 and PacBio before v2.17: one row per SAMPLE, a column per ASV id (no sequences).
            # Turned the right way round: one row per ASV, its id where the sequence would be.
            samples = [r[0] for r in rows]
            rows = [[fid] + [rows[j][i] if i < len(rows[j]) else "0" for j in range(len(samples))]
                    for i, fid in enumerate(head) if i > 0]
            head, by_id = ["sequence"] + samples, True
        si = head.index("sequence") if "sequence" in head else 0
        self.samples = [h for i, h in enumerate(head) if i != si]
        tax = {}
        tp = self.dir / "taxonomy_table.csv"
        if tp.exists():
            with open(tp, newline="") as fh:
                rd = csv.reader(fh)
                th = next(rd)
                pr2 = "Supergroup" in th or "Subdivision" in th       # PR2 (18S eukaryotes)
                for r in rd:
                    tax[r[0]] = {h: _pr2(h, _v(v)) if pr2 else _unite(h, _v(v)) for h, v in zip(th[1:], r[1:])}
                    t_ = tax[r[0]]
                    # VSEARCH naming before v2.33.3 wrote the genus again as the species (MIDORI2 label cut
                    # at its space): a one-word species equal to its genus is no species
                    if t_.get("Species") and t_.get("Species") == t_.get("Genus"):
                        t_["Species"] = ""
        bl = {}
        bp = self.dir / "blast" / "taxonomy_blast.csv"
        if bp.exists():
            with open(bp, newline="") as fh:
                bl = {r["sequence"]: r for r in csv.DictReader(fh)}
        asvs = []
        for r in rows:
            seq = r[si]
            counts = {s: int(float(v or 0)) for s, v in zip(self.samples, [x for i, x in enumerate(r) if i != si])}
            b = bl.get(seq, {})
            t = {k: _v(tax.get(seq, {}).get(k, "")) for k in RANKS}
            # NCBI + LCA (ITS): an ASV whose passing hits agree only on the domain / kingdom ('uncultured
            # eukaryote' records) is named, not unassigned: 'Eukaryota (unclassified)' as an NCBI group name
            if not t["Phylum"] and self.summary.get("tax_method") == "ncbi_lca":
                k_ = _v(tax.get(seq, {}).get("Kingdom", ""))
                if k_:
                    t["Phylum"] = f"{k_} (unclassified)"
            asvs.append({"sequence": "" if by_id else seq, **({"id": seq} if by_id else {}),
                         "counts": counts, "total": sum(counts.values()), "tax": t,
                         "domain": _v(tax.get(seq, {}).get("Domain") or tax.get(seq, {}).get("Kingdom") or ""),
                         **{k: b.get(k, "") for k in ("best_hit", "pident", "qcov", "source", "accession",
                                                     "rank_reached", "target", "ncbi_best", "ncbi_pident",
                                                     "ncbi_accession", "agreement", "check")}})
        asvs.sort(key=lambda a: -a["total"])
        for i, a in enumerate(asvs, 1):
            a["sv"] = f"SV{i:03d}"
        self.asvs = asvs

    def _add_dropped(self):
        """Samples the pipeline dropped (no read left, so no column in asv_table.csv) are
        still part of the order: take them from read_tracking.csv and cutadapt/*.json."""
        known = list(self.samples)
        extra = []
        tp = self.dir / "read_tracking.csv"
        if tp.exists():
            with open(tp, newline="") as fh:
                rd = csv.reader(fh)
                next(rd, None)
                extra += [r[0] for r in rd if r]
        cd = self.dir / "cutadapt"
        if cd.is_dir():
            extra += sorted(p.name[:-len(".cutadapt.json")] for p in cd.glob("*.cutadapt.json"))
        self.dropped = []
        for s in extra:
            if s and s not in known:
                known.append(s)
                self.dropped.append(s)
        self.samples = known

    def _read_tracking(self):
        self.tracking = {}
        tp = self.dir / "read_tracking.csv"
        rows = {}
        if tp.exists():
            with open(tp, newline="") as fh:
                rd = csv.reader(fh)
                head = next(rd)
                for r in rd:
                    rows[r[0]] = dict(zip(head[1:], r[1:]))
        for s in self.samples:
            t = rows.get(s, {})
            num = lambda k: int(float(t.get(k) or 0))
            cj = self._json(f"cutadapt/{s}.cutadapt.json").get("read_counts", {})
            # raw = reads before primer removal (cutadapt input). Without cutadapt's own
            # counts it is unknown (None) — filterAndTrim's input is the trimmed count.
            raw = int(cj["input"]) if cj.get("input") is not None else None
            trimmed = int(cj.get("output") or 0) or num("input")
            nonchim = sum(a["counts"].get(s, 0) for a in self.asvs)
            self.tracking[s] = {"raw_data": raw, "trimmed": trimmed, "filtered": num("filtered"),
                                "denoisedF": num("denoisedF") or num("denoised_F") or num("denoised"),
                                "denoisedR": num("denoisedR") or num("denoised_R"),
                                "length_filtered": num("length_filtered"), "codon_filtered": num("codon_filtered"),
                                "merged": num("merged"), "Nonchim": nonchim,
                                "perc": (round(100 * nonchim / raw, 2) if raw else 0.0) if raw is not None else None,
                                "primer_hits": int(cj.get("read1_with_adapter") or 0),
                                "cutadapt_version": self._json(f"cutadapt/{s}.cutadapt.json").get("cutadapt_version", "")}

    def use_ncbi_names(self) -> int:
        """Name the OTUs the reference left unassigned by their NCBI check (ncbi_unassigned.py), so
        that bacteria, plants or animals the fungal primers also amplified appear in the profiles,
        tables, Krona and Excel. A name goes only as deep as the NCBI hit supports (genus / family /
        phylum); an OTU known only to its group (e.g. 'Bacteria') becomes '<group> (unclassified)'.
        The OTU is marked ncbi_named. Returns the number of OTUs named."""
        n = 0
        for a in self.asvs:
            r = a.get("ncbi_un")
            if not r or _v(a["tax"].get("Phylum", "")):
                continue
            g, rank = (r.get("group") or "").strip(), (r.get("rank") or "").strip()
            if not g or g in ("No NCBI match", "Unclassified record"):
                continue
            t = {k: "" for k in RANKS}
            depth = {"genus": 3, "family": 2, "phylum": 1}.get(rank, 0)
            t["Phylum"] = (r.get("phylum") or "").strip() if depth >= 1 else ""
            t["Family"] = (r.get("family") or "").strip() if depth >= 2 else ""
            if depth >= 2:                 # the tied records agree on the family: its class and order with it
                t["Class"] = (r.get("class") or "").strip()
                t["Order"] = (r.get("order") or "").strip()
            t["Genus"] = (r.get("genus") or "").strip() if depth >= 3 else ""
            if not t["Phylum"]:
                t["Phylum"] = f"{g} (unclassified)"
            a["tax"], a["ncbi_named"] = t, True
            n += 1
        self.ncbi_named = n
        return n

    def sample_asvs(self, s: str) -> list[dict]:
        """The sample's features of the community (host organelle / off-target ones are set aside)."""
        return [a for a in self.asvs if a["counts"].get(s, 0) > 0 and not a.get("set_aside")]

    def rank_table(self, rank: str, s: str | None = None) -> dict:
        """{label: reads} of the community, for one sample or for all samples summed."""
        out = {}
        for a in self.asvs:
            if a.get("set_aside"):
                continue
            n = a["counts"].get(s, 0) if s else a["total"]
            if n:
                k = label(a, rank)
                out[k] = out.get(k, 0) + n
        return dict(sorted(out.items(), key=lambda kv: -kv[1]))

    def non_target_share(self, s: str) -> float:
        tot = sum(a["counts"].get(s, 0) for a in self.asvs) or 1
        return 100 * sum(a["counts"].get(s, 0) for a in self.asvs if a.get("target") == "no") / tot


def load_run(run_dir: Path) -> RunData:
    return RunData(Path(run_dir))
