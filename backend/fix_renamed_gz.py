#!/usr/bin/env python3
"""fix_renamed_gz.py — put the new sample names into the gzipped tables of a run
that was renamed before v2.85.1.

PICRUSt2 writes every one of its tables as <name>.tsv.gz, and the rename matched
on the last suffix alone, so it skipped all of them: a renamed 16S run kept the
OLD sample names in its functional-prediction tables, and the pathway heatmap —
drawn from those tables — kept them too. From v2.85.1 the rename covers them;
this is for runs renamed before that.

  python3 ~/r16s-app/backend/fix_renamed_gz.py <results folder> [<upload folder>] [names]

names is only for a run with no record of its rename: '{"old name": "new name"}'.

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
# rename_history.json ({current: original}) only exists from v2.84.2. A run
# renamed before that left rename_notes.json ({"renamed": [{"from", "to"}]}),
# which says the same thing — and those are exactly the runs that need this.
hist, notes = res / "rename_history.json", res / "rename_notes.json"
if hist.is_file():
    h = json.loads(hist.read_text())
    pairs = [(o, n) for n, o in h.items() if o != n]
elif notes.is_file():
    d = json.loads(notes.read_text())
    pairs = [(r["from"], r["to"]) for r in d.get("renamed", [])
             if r.get("from") and r.get("to") and r["from"] != r["to"]]
    print(f"read the rename from {notes.name} (this run was renamed before v2.84.2)")
elif len(sys.argv) > 3:
    # neither record is there (an older rename, or one done by hand): the names
    # can be given directly, '{"old": "new", ...}'
    pairs = [(o, n) for o, n in json.loads(sys.argv[3]).items() if o != n]
    print(f"using the {len(pairs)} name(s) given on the command line")
else:
    sys.exit(f"no rename_history.json or rename_notes.json in {res} — this run was not "
             'renamed by the app. If you know the names, pass them as a third argument: '
             '\'{"old name": "new name"}\'')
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
