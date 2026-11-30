"""
batch_replicon_builder — DDBJ MSS files for organelle, plasmid, virus and phage sequences
(no annotation; one TSV row per sequence, all samples in one .ann/.fa pair).
"""

from __future__ import annotations

import argparse
import sys

from .core import CATEGORIES, run


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="batch_replicon_builder",
        description="Create one DDBJ MSS .ann/.fa pair for organelle, plasmid, virus or phage sequences",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("tsv", help="Sample TSV (2-row header: row1=feature names, row2=qualifier names)")
    parser.add_argument("fasta", help="Multi-FASTA; one sequence per TSV row (matched by _entry)")
    parser.add_argument("--common", "-m", required=True,
                        help="Common metadata JSON (SUBMITTER, REFERENCE, _sequence_category, ...)")
    parser.add_argument("--category", choices=CATEGORIES,
                        help="Sequence category; overrides _sequence_category in --common")
    parser.add_argument("--out-dir", "-o", default=".", help="Output directory (default: current directory)")
    parser.add_argument("--prefix", help="Output file name without extension (default: the TSV file name)")
    parser.add_argument("--hold-date", "-H", help="Hold date in YYYYMMDD format (DATE.hold_date)")

    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(1)
    args = parser.parse_args()
    try:
        ann, fa = run(args.tsv, args.fasta, args.common, out_dir=args.out_dir, prefix=args.prefix,
                      category=args.category, hold_date=args.hold_date)
    except Exception as exc:
        sys.exit(f"Error: {exc}")
    print(f"Ann : {ann}\nFA  : {fa}", file=sys.stderr)
