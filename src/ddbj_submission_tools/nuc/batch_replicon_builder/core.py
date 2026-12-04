"""
batch_replicon_builder — DDBJ MSS files for organelle, plasmid, virus and phage sequences.

One TSV row is one sequence, written without annotation (source feature only). All
samples go into one .ann and one .fa. A segmented genome is one row per segment, told
apart by source/segment. A draft genome of several contigs per sample is out of scope
(use batch_wgs_builder).
"""

from __future__ import annotations

import gzip
from collections import Counter
import json
import os
import re
import sys
from dataclasses import dataclass, field

from ddbj_submission_tools.nuc.batch_wgs_builder.core import parse_tsv
from ddbj_submission_tools.nuc.common.common_builder import create_common, create_feature
from ddbj_submission_tools.nuc.common.fasta import parse_fasta_sequences
from ddbj_submission_tools.nuc.common.gap_annotator import GapAnnotator, annotate_gaps
from ddbj_submission_tools.nuc.common.models import AssemblyGapModel, _strip_trailing_commas
from ddbj_submission_tools.nuc.common.source_builder import (_ORGANELLE_CODE, _molecule_token,
                                                             source_feature_rows)

CATEGORIES = ("organelle", "plasmid", "virus", "phage")
COMPLETENESS = ("complete", "nearly complete", "partial")


def default_identifier(category: str) -> str:
    """The SOURCE_IDENTIFIER used when the common JSON has none."""
    return "isolate" if category in ("virus", "phage") else "strain"


def name_prefix(source: dict, identifier: str) -> str:
    """'@@[organism]@@ @@[<identifier>]@@', or '@@[organism]@@' alone when the row has no
    identifier value or the organism name already contains it as whole words
    (e.g. 'Lactobacillus phage pLHW1' with isolate 'pLHW1')."""
    value = str(source.get(identifier, "")).split()
    words = str(source.get("organism", "")).split()
    n = len(value)
    if not value or any(words[i:i + n] == value for i in range(len(words) - n + 1)):
        return "@@[organism]@@"
    return f"@@[organism]@@ @@[{identifier}]@@"


def ff_definition(category: str, completeness: str, source: dict, identifier: str) -> str:
    prefix = name_prefix(source, identifier)
    mol = _molecule_token(source.get("mol_type") or "genomic DNA")
    if category == "plasmid":
        return f"{prefix} plasmid @@[plasmid]@@ {mol}, {completeness} sequence"
    if category == "organelle":
        organelle = source.get("organelle", "")
        return f"{prefix} {_ORGANELLE_CODE.get(organelle, organelle)} {mol}, {completeness} genome"
    if source.get("segment"):
        return f"{prefix} {mol}, segment @@[segment]@@, {completeness} sequence"
    return f"{prefix} {mol}, {completeness} genome"


TOPOLOGIES = ("circular", "linear")
REQUIRED_SOURCE = ("organism", "geo_loc_name", "collection_date")
NO_VALUE = "-"   # a TSV cell of "-" drops the common JSON default for that qualifier
_SPLIT_DBLINK = ("biosample", "sequence read archive")
_DBLINK_KEYS = {"sample": "biosample", "sequence_read_archive": "sequence read archive"}
Row = list[str]


@dataclass
class Sample:
    entry: str
    completeness: str
    topology: str
    dblink: dict = field(default_factory=dict)
    st_comment: dict = field(default_factory=dict)
    comments: list = field(default_factory=list)
    source: dict = field(default_factory=dict)


def _dblink_value(qualifier: str, value):
    if qualifier not in _SPLIT_DBLINK:
        return value
    values = value if isinstance(value, list) else re.split(r"[;,]", str(value))
    return [str(v).strip() for v in values if str(v).strip()]


def read_samples(tsv_path: str, common: dict) -> list[Sample]:
    """One Sample per TSV row. The common JSON's SOURCE, DBLINK and ST_COMMENT are defaults for
    every entry; a TSV value wins over the default of the same qualifier. Empty cells are dropped
    (the default stays); a cell of "-" drops the default for that entry."""
    common_dblink = {_DBLINK_KEYS.get(k, k): v for k, v in (common.get("DBLINK") or {}).items()}
    samples = []
    for _, row in parse_tsv(tsv_path).iterrows():
        s = Sample("", "", "linear", source=dict(common.get("SOURCE") or {}),
                   dblink={k: _dblink_value(k, v) for k, v in common_dblink.items()},
                   st_comment=dict(common.get("ST_COMMENT") or {}))
        for (feature, qualifier), value in row.items():
            value = str(value).strip()
            if not value:
                continue
            if value == NO_VALUE:
                defaults = {"DBLINK": s.dblink, "ST_COMMENT": s.st_comment, "source": s.source}
                defaults.get(feature, {}).pop(qualifier, None)
                continue
            if feature == "_":
                if qualifier == "_entry":
                    s.entry = value
                elif qualifier in ("completeness", "topology"):
                    setattr(s, qualifier, value)
            elif feature == "DBLINK":
                s.dblink[qualifier] = _dblink_value(qualifier, value)
            elif feature == "ST_COMMENT":
                s.st_comment[qualifier] = value
            elif feature == "COMMENT":
                s.comments += [v.strip() for v in value.split(";") if v.strip()]
            elif feature == "source":
                s.source[qualifier] = value
        samples.append(s)
    return samples


def fasta_ids(fasta_path: str) -> list[str]:
    """Every sequence ID in the FASTA, in order and with repeats (same ID rule as parse_fasta_sequences)."""
    opener = gzip.open if fasta_path.endswith(".gz") else open
    with opener(fasta_path, "rt") as fh:
        ids = [line[1:].split()[0] if line[1:].split() else "" for line in fh if line.startswith(">")]
    return [i[4:] if i.startswith("lcl|") else i for i in ids]


def check(samples: list[Sample], category: str, identifier: str, fasta_ids) -> list[str]:
    """Every problem found, one message each; empty when the samples can be written.
    *fasta_ids* is every FASTA ID with repeats (see fasta_ids())."""
    if category not in CATEGORIES:
        return [f"_sequence_category must be one of {', '.join(CATEGORIES)} (got {category!r})"]
    errors = []
    seen: set[str] = set()
    segments: dict[tuple, list] = {}
    for s in samples:
        e = s.entry or "(no _entry)"
        if not s.entry:
            errors.append("a row has no _entry")
        elif s.entry in seen:
            errors.append(f"{e}: duplicate _entry")
        seen.add(s.entry)
        if s.completeness not in COMPLETENESS:
            errors.append(f"{e}: completeness must be one of {', '.join(COMPLETENESS)} (got {s.completeness!r})")
        if s.topology not in TOPOLOGIES:
            errors.append(f"{e}: topology must be circular or linear (got {s.topology!r})")
        elif s.topology == "circular" and s.completeness == "partial":
            errors.append(f"{e}: a partial sequence cannot be circular")
        src = s.source
        if category == "organelle" and not src.get("organelle"):
            errors.append(f"{e}: source/organelle is required for organelle sequences")
        if category == "plasmid" and not src.get("plasmid"):
            errors.append(f"{e}: source/plasmid is required for plasmid sequences")
        if category in ("virus", "phage"):
            for q in ("organelle", "plasmid"):
                if src.get(q):
                    errors.append(f"{e}: source/{q} is not allowed for {category} sequences")
            biosample = (s.dblink.get("biosample") or [""])[0]
            # with no identifier, isolates of one organism are still told apart by /isolate
            key = (biosample, src.get(identifier or "isolate", ""), src.get("organism", ""))
            segments.setdefault(key, []).append((e, src.get("segment", "")))
        elif src.get("segment"):
            errors.append(f"{e}: source/segment is only for virus and phage sequences")
    for (biosample, ident, organism), rows in segments.items():
        names = [seg for _, seg in rows]
        who = identifier or "isolate"
        label = f"sample {organism or '-'} / {biosample or '-'} / {who} {ident or '-'}"
        if any(names) and not all(names):
            errors.append(f"{label}: some rows have source/segment and some do not")
        dup = sorted({n for n in names if n and names.count(n) > 1})
        if dup:
            errors.append(f"{label}: segment {', '.join(dup)} appears more than once")
    counts = Counter(fasta_ids)
    ids = set(counts)
    errors += [f"{i}: appears more than once in the FASTA" for i in sorted(i for i, n in counts.items() if n > 1)]
    errors += [f"{i}: _entry not in the FASTA" for i in sorted(seen - ids - {""})]
    errors += [f"{i}: FASTA sequence not in the TSV" for i in sorted(ids - seen)]
    return errors


def gap_annotators(common: dict) -> list[GapAnnotator]:
    """assembly_gap rules from the common JSON's ASSEMBLY_GAP (object or list); none when absent."""
    raw = common.get("ASSEMBLY_GAP") or []
    cfgs = [AssemblyGapModel.model_validate(c) for c in (raw if isinstance(raw, list) else [raw])]
    return [GapAnnotator(linkage_evidence=c.linkage_evidence, min_gap_length=c.min_gap_length,
                         max_gap_length=c.max_gap_length, gap_type=c.gap_type,
                         estimated_length=c.estimated_length) for c in cfgs if c.enabled]


def missing_required(samples: list[Sample]) -> list[str]:
    """Required source qualifiers left empty; they are written with an empty value to fill in later."""
    return [f"{s.entry}: source/{q} is empty" for s in samples for q in REQUIRED_SOURCE if not s.source.get(q)]


def _entry_rows(s: Sample, category: str, identifier: str,
                gaps: list[GapAnnotator] = (), seq: str = "") -> list[Row]:
    rows: list[Row] = []
    if s.dblink:
        rows += create_feature("DBLINK", s.dblink)
    if s.comments:
        rows += create_feature("COMMENT", {"line": s.comments})
    if set(s.st_comment) - {"tagset_id"}:
        rows += create_feature("ST_COMMENT", {"tagset_id": "Genome-Assembly-Data", **s.st_comment})
    quals = {"mol_type": s.source.get("mol_type") or "genomic DNA",
             "ff_definition": ff_definition(category, s.completeness, s.source, identifier),
             "organism": s.source.get("organism") or ""}
    quals.update({k: v for k, v in s.source.items() if k not in quals})
    for q in REQUIRED_SOURCE:
        quals.setdefault(q, "")
    rows += source_feature_rows("", "1..E", quals)
    if s.topology == "circular":
        rows.append(["", "TOPOLOGY", "", "circular", ""])
    if gaps and seq:
        rows += annotate_gaps(list(gaps), seq)
    rows[0][0] = s.entry
    return rows


def build_ann(samples: list[Sample], common: dict, category: str, identifier: str,
              hold_date: str | None = None, seqs: dict[str, str] | None = None) -> list[Row]:
    """COMMON (SUBMITTER, REFERENCE, DATE, COMMENT) followed by one block per sample.
    With ASSEMBLY_GAP in the common JSON and *seqs*, N runs get assembly_gap features."""
    head = {k: common[k] for k in ("SUBMITTER", "REFERENCE", "DATE", "COMMENT") if common.get(k)}
    if hold_date:
        head["DATE"] = {**head.get("DATE", {}), "hold_date": hold_date}
    rows = create_common(dict(sorted(head.items(), key=lambda kv: ("SUBMITTER", "REFERENCE", "DATE",
                                                                    "COMMENT").index(kv[0]))))
    gaps = gap_annotators(common)
    for s in samples:
        rows += _entry_rows(s, category, identifier, gaps, (seqs or {}).get(s.entry, ""))
    return rows


def run(tsv_path: str, fasta_path: str, common_path: str, out_dir: str = ".",
        prefix: str | None = None, category: str | None = None,
        hold_date: str | None = None) -> tuple[str, str]:
    """Check every sample, then write <out_dir>/<prefix>.ann and .fa. Raises ValueError with all
    problems (one per line) and writes nothing when any sample is wrong. Empty required source
    qualifiers are not errors: they are written empty and reported on stderr."""
    with open(common_path, encoding="utf-8") as fh:
        common = json.loads(_strip_trailing_commas(fh.read()))
    category = category or common.get("_sequence_category", "")
    # No SOURCE_IDENTIFIER key: the category default. Written empty ("" or null): no identifier,
    # so ff_definition names the organism only.
    if "SOURCE_IDENTIFIER" in common:
        identifier = common["SOURCE_IDENTIFIER"] or ""
    else:
        identifier = default_identifier(category)
    samples = read_samples(tsv_path, common)
    seqs = parse_fasta_sequences(fasta_path)
    errors = check(samples, category, identifier, fasta_ids(fasta_path))
    if errors:
        raise ValueError("\n".join(errors))
    for warning in missing_required(samples):
        print(f"Warning: {warning} (written empty; fill it in before submitting)", file=sys.stderr)
    rows = build_ann(samples, common, category, identifier, hold_date, seqs)
    prefix = prefix or os.path.splitext(os.path.basename(tsv_path))[0]
    os.makedirs(out_dir, exist_ok=True)
    out_ann = os.path.join(out_dir, prefix + ".ann")
    out_fa = os.path.join(out_dir, prefix + ".fasta")
    with open(out_ann, "w") as fh:
        fh.writelines("\t".join(r) + "\n" for r in rows)
    with open(out_fa, "w") as fh:
        fh.writelines(f">{s.entry}\n{seqs[s.entry].lower()}\n//\n" for s in samples)
    return out_ann, out_fa
