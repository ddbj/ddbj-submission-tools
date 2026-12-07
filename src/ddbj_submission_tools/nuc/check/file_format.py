"""Check the file-level format of MSS files: character encoding, line endings, extra quotes.

These problems are invisible when reading the file but break parsing or are silently
"cleaned up" by the validator (ANN0180), so the file you edit and the file that is registered differ.

For every file (.ann or FASTA):
    encoding   BOM, UTF-16, bytes that are not UTF-8 (error); non-ASCII characters (warning,
               DDBJ flat files are 7-bit ASCII)
    newline    CRLF, CR only, or mixed line endings (LF is expected)
For .ann files only:
    quote      a value wrapped in double quotes (MSS values are written without quotes),
               or with a single stray quote at one end
    space      leading/trailing spaces in a value

Usage:
    python -m ddbj_submission_tools.nuc.check.file_format DDBJ.ann DDBJ.fasta [--max-per-check 5]

Prints a TSV (level, file, line, check, message) and exits 1 if anything was found.
"""

import argparse
import sys
from collections import defaultdict

ANN_SUFFIXES = (".ann", ".annt.tsv", ".ann.txt", ".tsv", ".txt")


def check_file(path, is_ann):
    """Return a list of (level, line, check, message)."""
    data = open(path, "rb").read()
    out = []
    if data.startswith(b"\xef\xbb\xbf"):
        out.append(("ERROR", 1, "encoding", "UTF-8 BOM at the start of the file"))
        data = data[3:]
    elif data[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return [("ERROR", 1, "encoding", "UTF-16 file (save as ASCII/UTF-8)")]
    crlf, cr, lf = data.count(b"\r\n"), data.count(b"\r") - data.count(b"\r\n"), data.count(b"\n") - data.count(b"\r\n")
    if crlf and not (cr or lf):
        out.append(("WARNING", 1, "newline", f"CRLF line endings on all {crlf} lines (LF expected)"))
    elif crlf or cr:
        out.append(("ERROR", 1, "newline", f"mixed line endings: CRLF {crlf}, CR only {cr}, LF only {lf}"))
    text = data.decode("utf-8", errors="replace")
    for n, raw in enumerate(text.replace("\r\n", "\n").replace("\r", "\n").split("\n"), 1):
        if "�" in raw:
            out.append(("ERROR", n, "encoding", "bytes that are not valid UTF-8"))
        else:
            bad = sorted({c for c in raw if ord(c) > 127})
            if bad:
                out.append(("WARNING", n, "encoding", "non-ASCII characters: " + " ".join(bad)))
        if not is_ann:
            continue
        cols = raw.split("\t")
        if len(cols) < 5 or not cols[3]:
            continue
        v = cols[4]
        if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
            out.append(("WARNING", n, "quote", f"value wrapped in double quotes: {cols[3]}\t{v}"))
        elif v[:1] == '"' or v[-1:] == '"':
            out.append(("WARNING", n, "quote", f"stray double quote at one end of the value: {cols[3]}\t{v}"))
        if v != v.strip(" "):
            out.append(("WARNING", n, "space", f"leading/trailing space in the value: {cols[3]}\t{v!r}"))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="+", help=".ann and FASTA files")
    ap.add_argument("--max-per-check", type=int, default=5,
                    help="print at most this many lines per file and check (0: all); the total is always shown")
    args = ap.parse_args(argv)
    print("level\tfile\tline\tcheck\tmessage")
    total = 0
    for path in args.files:
        is_ann = path.lower().endswith(ANN_SUFFIXES)
        found = check_file(path, is_ann)
        total += len(found)
        shown = defaultdict(int)
        counts = defaultdict(int)
        for level, line, check, msg in found:
            counts[(level, check)] += 1
        for level, line, check, msg in found:
            shown[check] += 1
            if args.max_per_check and shown[check] > args.max_per_check:
                continue
            print(f"{level}\t{path}\t{line}\t{check}\t{msg}")
        for (level, check), c in counts.items():
            if args.max_per_check and c > args.max_per_check:
                print(f"# {path}: {check} {level}: {c} lines in total (first {args.max_per_check} shown)", file=sys.stderr)
    print(f"# {total} finding(s)", file=sys.stderr)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
