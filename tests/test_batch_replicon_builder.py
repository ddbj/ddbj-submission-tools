"""batch_replicon_builder: organelle / plasmid / virus / phage sequences without annotation."""
import pytest

from ddbj_submission_tools.nuc.batch_replicon_builder import core as rb


# -- ff_definition --------------------------------------------------------------

def test_prefix_includes_identifier():
    assert rb.name_prefix({"organism": "Escherichia coli", "strain": "K-12"}, "strain") == \
        "@@[organism]@@ @@[strain]@@"


def test_prefix_drops_identifier_in_organism():
    assert rb.name_prefix({"organism": "Lactobacillus sp. SG25", "strain": "SG25"}, "strain") == "@@[organism]@@"
    assert rb.name_prefix({"organism": "Lactobacillus phage pLHW1", "isolate": "pLHW1"}, "isolate") == \
        "@@[organism]@@"


def test_prefix_keeps_identifier_on_partial_word():
    assert rb.name_prefix({"organism": "Lactobacillus sp. SG25", "strain": "SG2"}, "strain") == \
        "@@[organism]@@ @@[strain]@@"


def test_prefix_without_identifier_value():
    assert rb.name_prefix({"organism": "Example virus"}, "isolate") == "@@[organism]@@"


@pytest.mark.parametrize("category,completeness,source,expected", [
    ("phage", "complete", {"organism": "Example phage A1", "isolate": "A1", "mol_type": "genomic DNA"},
     "@@[organism]@@ DNA, complete genome"),
    ("virus", "nearly complete", {"organism": "Example virus", "isolate": "X1", "mol_type": "genomic RNA"},
     "@@[organism]@@ @@[isolate]@@ RNA, nearly complete genome"),
    ("virus", "complete", {"organism": "Example virus", "isolate": "X1", "mol_type": "genomic RNA", "segment": "4"},
     "@@[organism]@@ @@[isolate]@@ RNA, segment @@[segment]@@, complete sequence"),
    ("virus", "partial", {"organism": "Example virus", "isolate": "X1", "mol_type": "genomic RNA", "segment": "L"},
     "@@[organism]@@ @@[isolate]@@ RNA, segment @@[segment]@@, partial sequence"),
    ("organelle", "complete", {"organism": "Examplea testa", "strain": "S1", "organelle": "mitochondrion"},
     "@@[organism]@@ @@[strain]@@ mitochondrial DNA, complete genome"),
    ("organelle", "partial", {"organism": "Examplea testa", "strain": "S1", "organelle": "plastid:chloroplast"},
     "@@[organism]@@ @@[strain]@@ chloroplast DNA, partial genome"),
    ("plasmid", "complete", {"organism": "Examplea testa", "strain": "S1", "plasmid": "pS1"},
     "@@[organism]@@ @@[strain]@@ plasmid @@[plasmid]@@ DNA, complete sequence"),
])
def test_ff_definition(category, completeness, source, expected):
    ident = rb.default_identifier(category)
    assert rb.ff_definition(category, completeness, source, ident) == expected
