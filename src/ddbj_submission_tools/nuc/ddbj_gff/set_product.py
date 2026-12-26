"""gff_set_product: write product names from a table into a GFF3, on the CDS as in INSDC GFF.

The table is a 2-column TSV (ID, product). The ID may be a CDS, a transcript or a gene:
the product goes on that CDS, or on every CDS below the feature. A feature without a CDS
below it (tRNA, rRNA, ncRNA) takes the product itself; for a gene, its children do. A more
specific ID wins over a gene-level one. Existing products on those features are replaced;
nothing else changes. IDs not in the GFF and non-ASCII products (skipped) are listed on
stderr, and the exit status is then 1.
"""
from __future__ import annotations

import argparse
import sys

from ..gff2mss.product_map import load_product_map
from . import parse
from .writer import write


def _depth(f) -> int:
    return 1 + _depth(f.parents[0]) if f.parents else 0


def _targets(f) -> list:
    if f.type == "CDS":
        return [f]
    found, stack = [], list(f.children)
    while stack:
        c = stack.pop()
        if c.type == "CDS":
            found.append(c)
        else:
            stack.extend(c.children)
    if found:
        return found
    return (f.type == "gene" and list(f.children)) or [f]


def set_products(doc, table: dict[str, str]) -> list[str]:
    """Apply *table* to *doc* in place; return the IDs not found."""
    hits = [(doc.feature_index[k], v) for k, v in table.items() if k in doc.feature_index]
    for f, product in sorted(hits, key=lambda h: _depth(h[0])):  # specific IDs last, so they win
        for t in _targets(f):
            t.attributes["product"] = [product]
    return [k for k in table if k not in doc.feature_index]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gff_set_product", description=__doc__.split("\n")[0])
    ap.add_argument("--gff", required=True)
    ap.add_argument("--table", required=True, help="2-column TSV: ID (CDS, transcript or gene), product")
    ap.add_argument("--out", help="output GFF3 (default: stdout)")
    args = ap.parse_args(argv)

    with open(args.gff, encoding="ascii", errors="replace") as fh:
        doc = parse(fh.read())
    table = load_product_map(args.table)
    bad = [k for k, v in table.items() if not v.isascii()]
    for k in bad:  # flatfiles are ASCII; the name needs rewriting (e.g. beta-tubulin)
        sys.stderr.write(f"[gff_set_product] ERROR non-ascii product, skipped: {k}\t{table.pop(k)}\n")
    missing = set_products(doc, table)
    text = write(doc)
    if args.out:
        with open(args.out, "w", encoding="ascii") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)
    for k in missing:
        sys.stderr.write(f"[gff_set_product] WARNING not-in-gff: {k}\n")
    return 1 if missing or bad else 0
