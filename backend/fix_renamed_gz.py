#!/usr/bin/env python3
"""fix_renamed_gz.py — put the new sample names into the gzipped tables of a run
that was renamed before v2.85.1.

PICRUSt2 writes every one of its tables as <name>.tsv.gz, and the rename matched
on the last suffix alone, so it skipped all of them: a renamed 16S run kept the
OLD sample names in its functional-prediction tables, and the pathway heatmap —
drawn from those tables — kept them too. From v2.85.1 the rename covers them;
this is for runs renamed before that.

  python3 ~/r16s-app/backend/fix_renamed_gz.py <results folder> [<upload folder>]

Reads the rename's own record (rename_history.json) and touches nothing but
gzipped text tables. Raw reads (.fastq.gz) are not text tables and are left
alone. Rebuild the job's report afterwards — the figure comes from the tables.
"""
import gzip, json, os, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sample_rename as SR

res = Path(sys.argv[1]).resolve()
up = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None
hist = res / "rename_history.json"
if not hist.is_file():
    sys.exit(f"no rename_history.json in {res} — this run was not renamed by the app")
h = json.loads(hist.read_text())                 # {current name: original name}
pairs = [(old, new) for new, old in h.items() if old != new]
if not pairs:
    sys.exit("nothing to put right")
samples, _fam = SR.samples_of(res)
protect = SR.protected_names(res, up if up and up.is_dir() else None, [])
sub = SR.make_sub(pairs, samples, protect)

done = []
for dp, _dn, fns in os.walk(res):
    for fn in fns:
        p = Path(dp) / fn
        if not fn.lower().endswith(".gz") or not SR._is_text(p) or p.is_symlink():
            continue
        with gzip.open(p, "rb") as fi:
            data = fi.read()
        new = b"".join(sub(line) for line in data.splitlines(keepends=True))
        if new != data:
            tmp = p.with_name(p.name + ".__fix__")
            with gzip.open(tmp, "wb") as fo:
                fo.write(new)
            tmp.replace(p)
            done.append(str(p.relative_to(res)))
print(f"renamed inside {len(done)} gzipped table(s):")
for d in done:
    print("  " + d)
print("\nNow rebuild the report for this job (Report (PDF / Word)) — the figure is drawn from these tables.")
