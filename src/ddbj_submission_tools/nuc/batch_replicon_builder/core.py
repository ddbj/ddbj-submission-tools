"""
batch_replicon_builder — DDBJ MSS files for organelle, plasmid, virus and phage sequences.

One TSV row is one sequence, written without annotation (source feature only). All
samples go into one .ann and one .fa. A segmented genome is one row per segment, told
apart by source/segment. A draft genome of several contigs per sample is out of scope
(use batch_wgs_builder).
"""

from __future__ import annotations

from ddbj_submission_tools.nuc.common.source_builder import _ORGANELLE_CODE, _molecule_token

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
