"""gff_check_accessions: list other databases' accessions in GFF3 ID, Name and Dbxref.

ID ends up in the flatfile note (gff2mss: submitter_gene_id / submitter_transcript_id) and
Dbxref in /db_xref, so a RefSeq or Ensembl ID there carries another database's record into
the submission. Every Dbxref value but taxon: is listed; ID and Name values are matched against the
accession patterns below. Exit status 1 when anything is found.
"""
from __future__ import annotations

import argparse
import re

from .attributes import parse_attributes

_B, _E = r"(?<![A-Za-z0-9])", r"(?![A-Za-z0-9])"
PATTERNS = [(db, re.compile(_B + p + _E)) for db, p in [
    ("RefSeq", r"(?:AC|AP|NC|NG|NM|NP|NR|NT|NW|NZ|XM|XP|XR|WP|YP)_\d+(?:\.\d+)?"),
    ("NCBI Gene", r"LOC\d+"),
    ("Ensembl", r"ENS[A-Z]*[EGPTR]\d{11}(?:\.\d+)?"),
    # INSDC: versioned only (unversioned forms look like submitters' own names), except WGS
    ("INSDC", r"(?:[A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}\d{8}|[A-Z]{3}\d{5,7})\.\d+"
              r"|[A-Z]{4}\d{8,9}(?:\.\d+)?|[A-Z]{6}\d{9,11}(?:\.\d+)?"),
    ("UniProt", r"[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d(?:[A-Z][A-Z0-9]{2}\d){1,2}"),
    ("FlyBase", r"FB[a-z]{2}\d{7}"),
    ("WormBase", r"WBGene\d{8}"),
]]
COLUMNS = ["file", "line", "seqid", "type", "attribute", "value", "match", "database"]


def find(value: str) -> list[tuple[str, str]]:
    """[(database, matched text)] for accession-like tokens in *value*."""
    return [(db, m.group()) for db, rx in PATTERNS for m in rx.finditer(value)]


def check(path: str):
    with open(path, encoding="ascii", errors="replace") as fh:
        for n, line in enumerate(fh, 1):
            if line.startswith("##FASTA"):
                break
            cols = line.rstrip("\r\n").split("\t")
            if line.startswith("#") or len(cols) != 9:
                continue
            attrs = parse_attributes(cols[8])
            row = [path, str(n), cols[0], cols[2]]
            for key in ("ID", "Name"):
                for v in attrs.get(key, []):
                    for db, hit in find(v):
                        yield row + [key, v, hit, db]
            for v in attrs.get("Dbxref", []):
                if v.startswith("taxon:"):  # the organism, on region lines; not converted
                    continue
                yield row + ["Dbxref", v, v, v.partition(":")[0]]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gff_check_accessions", description=__doc__.split("\n")[0])
    ap.add_argument("gff", nargs="+")
    args = ap.parse_args(argv)
    print("\t".join(COLUMNS))
    found = 0
    for path in args.gff:
        for r in check(path):
            print("\t".join(r))
            found += 1
    return 1 if found else 0
