"""Synthetic ABIF (.ab1) files for tests: Gaussian peaks for a given sequence, poor quality at
both ends (as real reads have), optional low-quality errors and secondary peaks."""
import math
import random
import struct
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def write_ab1(path, seq, qual=None, sample="test", spacing=12, seed=1, mixed=()):
    rnd = random.Random(seed)
    n = len(seq)
    qual = qual or [rnd.randint(40, 60) for _ in range(n)]
    npts = n * spacing + 40
    tr = {b: [0] * npts for b in "GATC"}
    ploc = []
    for i, c in enumerate(seq):
        p = 20 + i * spacing
        ploc.append(p)
        h = 400 + 800 * min(qual[i], 60) / 60
        bases = [c] if c in "ACGT" else list("ACGT")
        for b in bases:
            for x in range(max(0, p - 10), min(npts, p + 11)):
                tr[b][x] += int(h * math.exp(-((x - p) ** 2) / 8.0))
        if i in mixed:
            o = next(b for b in "ACGT" if b != c)
            for x in range(max(0, p - 10), min(npts, p + 11)):
                tr[o][x] += int(0.6 * h * math.exp(-((x - p) ** 2) / 8.0))
        for b in "GATC":
            tr[b][p] += rnd.randint(0, 40)
    entries, blob = [], b""
    base_off = 128

    def add(name, num, etype, esize, data, count):
        nonlocal blob
        if len(data) <= 4:
            entries.append((name, num, etype, esize, count, len(data), data.ljust(4, b"\0")))
        else:
            off = base_off + len(blob)
            blob += data
            entries.append((name, num, etype, esize, count, len(data), struct.pack(">I", off)))
    add(b"PBAS", 2, 2, 1, seq.encode(), n)
    add(b"PCON", 2, 2, 1, bytes(min(255, q) for q in qual), n)
    add(b"PLOC", 2, 4, 2, struct.pack(f">{n}h", *ploc), n)
    for i, b in enumerate("GATC"):
        add(b"DATA", 9 + i, 4, 2, struct.pack(f">{npts}h", *[min(32767, v) for v in tr[b]]), npts)
    add(b"FWO_", 1, 2, 1, b"GATC", 4)
    sm = sample.encode()
    add(b"SMPL", 1, 18, 1, bytes([len(sm)]) + sm, len(sm) + 1)
    add(b"MCHN", 1, 18, 1, b"\x08TEST3730", 9)
    dir_off = base_off + len(blob)
    d = b"".join(struct.pack(">4sIHHII", nm, num, et, es, cnt, ds) + dat + b"\0\0\0\0"
                 for nm, num, et, es, cnt, ds, dat in entries)
    head = b"ABIF" + struct.pack(">H", 101) + struct.pack(">4sIHHIII", b"tdir", 1, 1023, 28,
                                                        len(entries), len(d), dir_off) + b"\0\0\0\0"
    head = head.ljust(base_off, b"\0")
    Path(path).write_bytes(head + blob + d)


def read_pair(target, f_range, r_range, seed=1, err_pos=(), mixed=()):
    """(forward seq+qual, reverse seq+qual) of target[f_range] and revcomp(target[r_range]),
    each with ~25 noisy bases at both ends."""
    rnd = random.Random(seed)

    def noisy(core):
        L = 25
        left = "".join(rnd.choice("ACGTN") for _ in range(L))
        right = "".join(rnd.choice("ACGTN") for _ in range(L))
        s = left + core + right
        q = [rnd.randint(2, 12) for _ in range(L)] + [rnd.randint(35, 60) for _ in core] + \
            [rnd.randint(2, 12) for _ in range(L)]
        return s, q
    f, fq = noisy(target[f_range[0]:f_range[1]])
    f = list(f)
    for p in err_pos:                    # wrong base, low quality, in the forward read
        i = 25 + p - f_range[0]
        if 0 <= i < len(f):
            f[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[f[i]] if f[i] in "ACGT" else "A"
            fq[i] = 8
    r, rq = noisy(revcomp(target[r_range[0]:r_range[1]]))
    return ("".join(f), fq), (r, rq)
