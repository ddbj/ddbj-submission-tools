"""Repair the file-level format problems that nuc.check.file_format finds.

What is repaired (the bytes only; no value is changed except as listed):
    BOM                  a UTF-8 BOM at the start is removed
    line endings         CRLF and CR become LF
    quotes (.ann)        a value wrapped in double quotes loses them
    spaces (.ann)        leading/trailing spaces of a value are removed

What is NOT repaired, because a person has to decide: UTF-16 files, bytes that are not
UTF-8, non-ASCII characters, a single stray double quote. They are reported and the exit
code is 1.

Usage:
    python -m ddbj_submission_tools.nuc.fix.file_format DDBJ.ann DDBJ.fasta --dry-run
    python -m ddbj_submission_tools.nuc.fix.file_format DDBJ.ann DDBJ.fasta --outdir fixed/
    python -m ddbj_submission_tools.nuc.fix.file_format DDBJ.ann --in-place     # keeps DDBJ.ann.orig

Exit code: 0 if nothing is left to fix by hand, 1 otherwise, 2 on a usage or file error.
"""

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

from ddbj_submission_tools.nuc.check.file_format import ANN_SUFFIXES, check_file

BACKUP_SUFFIX = ".orig"


def repair(data, is_ann):
    """Return (repaired bytes, {change name: count}). UTF-16 is returned unchanged."""
    changes = {}
    if data[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return data, changes
    if data.startswith(b"\xef\xbb\xbf"):
        data = data[3:]
        changes["bom"] = 1
    n = data.count(b"\r")
    if n:
        data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
        changes["newline"] = n
    if is_ann:
        lines = data.split(b"\n")
        for i, raw in enumerate(lines):
            cols = raw.split(b"\t")
            if len(cols) < 5 or not cols[3]:
                continue
            v = cols[4]
            if len(v) >= 2 and v[:1] == b'"' and v[-1:] == b'"':
                v = v[1:-1]
                changes["quote"] = changes.get("quote", 0) + 1
            if v != v.strip(b" "):
                v = v.strip(b" ")
                changes["space"] = changes.get("space", 0) + 1
            cols[4] = v
            lines[i] = b"\t".join(cols)
        data = b"\n".join(lines)
    return data, changes


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", type=Path, nargs="+", help=".ann and FASTA files")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--dry-run", action="store_true", help="report only; write nothing")
    mode.add_argument("--outdir", type=Path, help="write the repaired copies to this directory")
    mode.add_argument("--in-place", action="store_true", help="overwrite the file, keeping FILE.orig")
    args = ap.parse_args(argv)
    if args.outdir:
        args.outdir.mkdir(parents=True, exist_ok=True)
    left = 0
    for path in args.files:
        if not path.is_file():
            print(f"error: {path}: no such file", file=sys.stderr)
            return 2
        is_ann = path.name.lower().endswith(ANN_SUFFIXES)
        fixed, changes = repair(path.read_bytes(), is_ann)
        what = ", ".join(f"{k} {v}" for k, v in changes.items()) or "nothing to repair"
        print(f"{path}: {what}")
        if args.outdir:
            (args.outdir / path.name).write_bytes(fixed)
        elif args.in_place and changes:
            shutil.copy2(path, path.with_name(path.name + BACKUP_SUFFIX))
            path.write_bytes(fixed)
        # re-check what is left, on the repaired bytes
        with tempfile.NamedTemporaryFile(suffix=path.suffix) as f:
            f.write(fixed)
            f.flush()
            rest = check_file(f.name, is_ann)
        for level, line, check, msg in rest:
            print(f"  left for a person: {level} line {line} {check}: {msg}")
        left += len(rest)
    return 1 if left else 0


if __name__ == "__main__":
    sys.exit(main())
