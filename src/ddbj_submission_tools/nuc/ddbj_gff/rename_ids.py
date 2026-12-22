"""gff_rename_ids: merge GFF3 files and give every feature a systematic ID.

`<seqid>_<type><n>` for top-level features (`chr1_gene12`, numbered per seqid and type
in coordinate order over all input files), then `-<type><n>` per level below
(`chr1_gene12-mRNA2-exon3`, numbered per parent and type in transcription order). All CDS
rows of one parent share one ID (`...-CDS1`): they form one joined CDS in the flatfile.
Only ID, Parent and Derives_from change. Files are parsed one by one, so the same ID in
two files never merges. --map writes old -> new IDs as TSV.
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter

from . import parse
from .model import GffDocument
from .writer import write

MAP_COLUMNS = ["new_id", "old_id", "file", "type", "seqid", "start", "end"]


def _loc(f):
    s = f.spans
    return s[0].seqid, min(x.start for x in s), max(x.end for x in s), s[0].strand


def _tx_order(f):
    _, start, end, strand = _loc(f)
    return (-end, -start) if strand == "-" else (start, end)


def rename(docs: list[tuple[str, GffDocument]]):
    """Return (merged document, map rows)."""
    new_id, origin, order, roots = {}, {}, [], []
    for path, doc in docs:
        for f in doc.features:
            origin[id(f)] = path
            if not f.parents:
                roots.append(f)

    def walk(f, nid):
        new_id[id(f)] = nid
        order.append(f)
        kids = [c for c in f.children if c.parents[0] is f]
        n = Counter()
        for c in sorted(kids, key=_tx_order):
            if c.type == "CDS":
                walk(c, f"{nid}-CDS1")
                continue
            n[c.type] += 1
            walk(c, f"{nid}-{c.type}{n[c.type]}")

    seqids = list(dict.fromkeys(_loc(f)[0] for f in roots))
    n = Counter()
    for f in sorted(roots, key=lambda f: (seqids.index(_loc(f)[0]), _loc(f)[1], _loc(f)[2])):
        seqid = _loc(f)[0]
        n[seqid, f.type] += 1
        walk(f, f"{seqid}_{f.type}{n[seqid, f.type]}")

    # old ID -> new ID per file (IDs are only unique within one file)
    renamed = {(path, old): new_id[id(f)] for path, doc in docs for old, f in doc.feature_index.items()}
    rows = []
    for f in order:
        path, a = origin[id(f)], f.attributes
        rows.append([new_id[id(f)], f.id or "", path, f.type, *map(str, _loc(f)[:3])])
        f.id = new_id[id(f)]
        a["ID"] = [f.id]
        for key in ("Parent", "Derives_from"):
            if key in a:
                a[key] = [renamed.get((path, v), v) for v in a[key]]

    directives, seen = [], set()
    for _, doc in docs:
        for d in doc.directives:
            if d.kind not in ("FASTA", "resolution-boundary") and d.raw not in seen:
                seen.add(d.raw)
                directives.append(d)
    return GffDocument(directives=directives, features=order), rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gff_rename_ids", description=__doc__.split("\n")[0])
    ap.add_argument("--gff", nargs="+", required=True, help="GFF3 files (run gff_from_tool first)")
    ap.add_argument("--out", help="merged GFF3 (default: stdout)")
    ap.add_argument("--map", help="TSV of old -> new IDs")
    args = ap.parse_args(argv)

    docs = []
    for path in args.gff:
        with open(path, encoding="ascii", errors="replace") as fh:
            doc = parse(fh.read())
        docs.append((path, doc))
    merged, rows = rename(docs)

    text = write(merged)
    if args.out:
        with open(args.out, "w", encoding="ascii") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)
    if args.map:
        with open(args.map, "w", encoding="ascii") as fh:
            fh.write("\n".join("\t".join(r) for r in [MAP_COLUMNS, *rows]) + "\n")
    return 0
