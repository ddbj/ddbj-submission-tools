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


# -- samples, checks and output -------------------------------------------------

import json  # noqa: E402

COMMON = {
    "SUBMITTER": {"ab_name": ["Mishima,T."], "contact": "Taro Mishima", "email": "example@example.org",
                  "institute": "Example Institute", "country": "Japan", "phone": "000"},
    "REFERENCE": [{"ab_name": ["Mishima,T."], "status": "Unpublished", "title": "Example genomes"}],
}


def phage(entry="A1", extra=None):
    row = {("_", "_entry"): entry, ("_", "completeness"): "complete", ("_", "topology"): "linear",
           ("DBLINK", "biosample"): f"SAMD000000{entry[-1]}",
           ("source", "mol_type"): "genomic DNA", ("source", "organism"): f"Example phage {entry}",
           ("source", "isolate"): entry, ("source", "geo_loc_name"): "Japan",
           ("source", "collection_date"): "2025-01"}
    row.update(extra or {})
    return row


def _write(tmp_path, rows, category="phage", seqs=None, common=None, name="samples"):
    cols = []
    for r in rows:
        cols += [c for c in r if c not in cols]
    lines = ["\t".join(c[0] for c in cols), "\t".join(c[1] for c in cols)]
    lines += ["\t".join(r.get(c, "") for c in cols) for r in rows]
    tsv = tmp_path / f"{name}.tsv"
    tsv.write_text("\n".join(lines) + "\n")
    if seqs is None:
        seqs = {r[("_", "_entry")]: "ACGT" * 30 for r in rows}
    fasta = tmp_path / f"{name}.fasta"
    fasta.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    cj = dict(COMMON if common is None else common)
    if category:
        cj["_sequence_category"] = category
    cpath = tmp_path / "common.json"
    cpath.write_text(json.dumps(cj))
    return str(tsv), str(fasta), str(cpath)


def errors_for(tmp_path, rows, category="phage", seqs=None):
    tsv, fasta, cpath = _write(tmp_path, rows, category, seqs)
    common = json.loads(open(cpath).read())
    samples = rb.read_samples(tsv, common)
    ids = set(rb.parse_fasta_sequences(fasta))
    return rb.check(samples, category, rb.default_identifier(category), ids)


def _one(errors, word):
    assert len(errors) == 1 and word in errors[0], errors


def test_check_rejects_unknown_category(tmp_path):
    _one(errors_for(tmp_path, [phage()], category="bacteria"), "_sequence_category")


@pytest.mark.parametrize("category,extra,word", [
    ("organelle", {}, "organelle"),
    ("plasmid", {}, "plasmid"),
    ("phage", {("source", "plasmid"): "pX"}, "plasmid"),
    ("plasmid", {("source", "plasmid"): "pX", ("source", "segment"): "1"}, "segment"),
    ("phage", {("_", "completeness"): "draft"}, "completeness"),
    ("phage", {("_", "topology"): "ring"}, "topology"),
    ("phage", {("_", "completeness"): "partial", ("_", "topology"): "circular"}, "circular"),
])
def test_check_reports_each_error(tmp_path, category, extra, word):
    _one(errors_for(tmp_path, [phage("A1", extra)], category=category), word)


def test_check_duplicate_and_missing_entries(tmp_path):
    _one(errors_for(tmp_path, [phage("A1"), phage("A1")]), "duplicate")
    errs = errors_for(tmp_path, [phage("A1")], seqs={"A2": "ACGT"})
    assert any("not in the FASTA" in e for e in errs) and any("not in the TSV" in e for e in errs)


def test_check_segments_of_one_sample(tmp_path):
    seg = lambda e, s: phage(e, {("DBLINK", "biosample"): "SAMD0000001", ("source", "isolate"): "X1",
                                   ("source", "organism"): "Example virus", **({("source", "segment"): s} if s else {})})
    _one(errors_for(tmp_path, [seg("S1", "1"), seg("S2", "")], category="virus"), "segment")
    _one(errors_for(tmp_path, [seg("S1", "1"), seg("S2", "1")], category="virus"), "segment")
    assert errors_for(tmp_path, [seg("S1", "1"), seg("S2", "2")], category="virus") == []


def test_plasmids_of_one_strain_are_fine(tmp_path):
    rows = [phage(e, {("DBLINK", "biosample"): "SAMD0000001", ("source", "organism"): "Examplea testa",
                        ("source", "strain"): "S1", ("source", "plasmid"): p})
            for e, p in (("P1", "pA"), ("P2", "pB"))]
    assert errors_for(tmp_path, rows, category="plasmid") == []


def _entries(ann_rows):
    """{entry: [feature, ...]} for the non-COMMON part."""
    out, cur = {}, None
    for r in ann_rows:
        if r[0]:
            cur = r[0]
            out.setdefault(cur, [])
        if r[1] and cur != "COMMON":
            out[cur].append(r[1])
    return out


def _build(tmp_path, rows, category="phage", hold_date=None):
    tsv, fasta, cpath = _write(tmp_path, rows, category)
    common = json.loads(open(cpath).read())
    samples = rb.read_samples(tsv, common)
    return rb.build_ann(samples, common, category, rb.default_identifier(category), hold_date)


def test_entry_order_and_contents(tmp_path):
    row = phage("A1", {("DBLINK", "project"): "PRJDB00001", ("COMMENT", "line"): "a; b",
                         ("ST_COMMENT", "Assembly Method"): "Velvet v. 1.2", ("_", "topology"): "circular"})
    ann = _build(tmp_path, [row])
    assert _entries(ann)["A1"] == ["DBLINK", "COMMENT", "ST_COMMENT", "source", "TOPOLOGY"]
    i = next(k for k, r in enumerate(ann) if r[1] == "ST_COMMENT")
    assert ann[i][3:] == ["tagset_id", "Genome-Assembly-Data"]
    assert [r[4] for r in ann if r[3] == "line"] == ["a", "b"]
    assert ["", "TOPOLOGY", "", "circular", ""] in ann
    src = next(r for r in ann if r[1] == "source")
    assert src[0] == "" and src[2] == "1..E"
    assert ["", "", "", "ff_definition", "@@[organism]@@ DNA, complete genome"] in ann
    assert next(r for r in ann if r[0] == "A1")[1] == "DBLINK"


def test_empty_cells_are_not_written(tmp_path):
    row = phage("A1", {("DBLINK", "biosample"): "", ("ST_COMMENT", "Assembly Method"): " ",
                         ("COMMENT", "line"): ""})
    ann = _build(tmp_path, [row])
    assert _entries(ann)["A1"] == ["source"]
    assert all(r[4] != "" or r[1] == "TOPOLOGY" or r[3] == "" for r in ann if r[3])


def test_common_block(tmp_path):
    ann = _build(tmp_path, [phage()], hold_date="20991231")
    common = [r for r in ann[:next(k for k, r in enumerate(ann) if r[0] not in ("", "COMMON"))]]
    assert common[0][0] == "COMMON"
    assert [r[1] for r in common if r[1]] == ["SUBMITTER", "REFERENCE", "DATE"]
    assert ["", "", "", "hold_date", "20991231"] in common or ["", "DATE", "", "hold_date", "20991231"] in common
    assert not any(r[3] == "phone" for r in common)
    assert not any(r[1] in ("DATATYPE", "KEYWORD", "DIVISION") for r in ann)


def test_run_writes_one_pair(tmp_path):
    rows = [phage(e, {("source", "organism"): "Examplea testa", ("source", "strain"): "S1",
                        ("source", "organelle"): o, ("_", "topology"): "circular"})
            for e, o in (("M1", "mitochondrion"), ("C1", "plastid:chloroplast"), ("M2", "mitochondrion"))]
    tsv, fasta, cpath = _write(tmp_path, rows, "organelle",
                               seqs={"C1": "AAAA", "M2": "CCCC", "M1": "GGGG"})
    ann, fa = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    assert ann.endswith("out/samples.ann") and fa.endswith("out/samples.fasta")
    assert open(fa).read() == ">M1\ngggg\n//\n>C1\naaaa\n//\n>M2\ncccc\n//\n"
    assert "chloroplast DNA, complete genome" in open(ann).read()


def test_fasta_ids_with_description_match(tmp_path):
    tsv, fasta, cpath = _write(tmp_path, [phage("seq1")], seqs={"lcl|seq1 some text": "ACGT"})
    ann, fa = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    assert open(fa).read().startswith(">seq1\n")


def test_nothing_written_on_error(tmp_path):
    rows = [phage("A1"), phage("A2", {("_", "completeness"): "draft"})]
    tsv, fasta, cpath = _write(tmp_path, rows)
    with pytest.raises(ValueError, match="completeness"):
        rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").iterdir())


def test_cli_category_overrides_json(tmp_path):
    rows = [phage("V1", {("source", "organism"): "Example virus"})]
    tsv, fasta, cpath = _write(tmp_path, rows, category="phage")
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"), category="virus")
    assert "@@[organism]@@ @@[isolate]@@ DNA, complete genome" in open(ann).read()


# -- examples and CLI -------------------------------------------------------------

import sys  # noqa: E402
from pathlib import Path  # noqa: E402

EXAMPLES = Path(__file__).resolve().parent.parent / "examples" / "batch_replicon_builder"


@pytest.mark.parametrize("name,category", [("phage", "phage"), ("virus_segmented", "virus"),
                                           ("organelle", "organelle"), ("plasmid", "plasmid")])
def test_examples_build(tmp_path, name, category):
    ann, fa = rb.run(str(EXAMPLES / f"{name}.tsv"), str(EXAMPLES / f"{name}.fasta"),
                     str(EXAMPLES / "common_example.json"), out_dir=str(tmp_path), category=category)
    assert Path(ann).stat().st_size and Path(fa).stat().st_size


def test_cli_main(tmp_path, monkeypatch):
    from ddbj_submission_tools.nuc.batch_replicon_builder import cli
    monkeypatch.setattr(sys, "argv", ["batch_replicon_builder", str(EXAMPLES / "phage.tsv"),
                                      str(EXAMPLES / "phage.fasta"), "-m", str(EXAMPLES / "common_example.json"),
                                      "--category", "phage", "-o", str(tmp_path)])
    cli.main()
    assert (tmp_path / "phage.ann").exists()


GAP = {"enabled": True, "linkage_evidence": "paired-ends", "min_gap_length": 10,
       "gap_type": "within scaffold", "estimated_length": "known"}


@pytest.mark.parametrize("with_gap", [True, False])
def test_assembly_gap_only_when_common_json_asks(tmp_path, with_gap):
    common = {**COMMON, **({"ASSEMBLY_GAP": [GAP]} if with_gap else {})}
    tsv, fasta, cpath = _write(tmp_path, [phage("A1", {("_", "topology"): "circular"})],
                               seqs={"A1": "ACGT" * 10 + "N" * 12 + "ACGT" * 10 + "NNN" + "ACGT"},
                               common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    rows = [line.rstrip("\n").split("\t") for line in open(ann)]
    feats = [r[1] for r in rows if r[1]]
    if with_gap:
        assert feats[-2:] == ["TOPOLOGY", "assembly_gap"]
        assert ["", "assembly_gap", "41..52", "estimated_length", "known"] in rows
    else:
        assert "assembly_gap" not in feats


def test_segments_grouped_per_organism_without_biosample_or_isolate(tmp_path):
    def row(e, organism, seg):
        r = phage(e, {("DBLINK", "biosample"): "", ("source", "isolate"): "", ("source", "organism"): organism})
        if seg:
            r[("source", "segment")] = seg
        return r
    rows = [row("a", "Example phage phi6", "S"), row("b", "Example phage phi6", "M"),
            row("c", "Example phage T4", ""), row("d", "Example phage phi8", "S")]
    assert errors_for(tmp_path, rows, category="phage") == []


def test_duplicate_fasta_id_is_an_error(tmp_path):
    tsv, fasta, cpath = _write(tmp_path, [phage("T4")])
    with open(fasta, "a") as fh:
        fh.write(">T4\nGGGG\n")
    with pytest.raises(ValueError, match="more than once in the FASTA"):
        rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))


@pytest.mark.parametrize("qualifier", ["organism", "geo_loc_name", "collection_date"])
def test_missing_required_is_written_empty_with_a_warning(tmp_path, capsys, qualifier):
    tsv, fasta, cpath = _write(tmp_path, [phage("A1", {("source", qualifier): ""})])
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    rows = [line.rstrip("\n").split("\t") for line in open(ann)]
    assert ["", "", "", qualifier, ""] in rows
    assert qualifier in capsys.readouterr().err
    assert rb.missing_required(rb.read_samples(tsv, {})) == [f"A1: source/{qualifier} is empty"]


def test_required_qualifier_from_common_source_is_enough(tmp_path):
    common = {**COMMON, "SOURCE": {"geo_loc_name": "Japan"}, "_sequence_category": "phage"}
    tsv, fasta, cpath = _write(tmp_path, [phage("A1", {("source", "geo_loc_name"): ""})], common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    assert "geo_loc_name\tJapan" in open(ann).read()


def test_tagset_id_alone_writes_no_st_comment(tmp_path):
    ann = _build(tmp_path, [phage("A1", {("ST_COMMENT", "tagset_id"): "Genome-Assembly-Data"})])
    assert "ST_COMMENT" not in _entries(ann)["A1"]


def test_common_dblink_and_st_comment_are_defaults(tmp_path):
    common = {**COMMON, "_sequence_category": "phage",
              "DBLINK": {"project": ["PRJDB00001"], "biosample": "SAMD0000009"},
              "ST_COMMENT": {"Assembly Method": "Velvet v. 1.2", "Sequencing Technology": "Illumina"}}
    rows = [phage("A1"), phage("A2", {("DBLINK", "biosample"): "", ("ST_COMMENT", "Assembly Method"): "SPAdes v. 4"})]
    tsv, fasta, cpath = _write(tmp_path, rows, common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    text = open(ann).read()
    blocks = text.split("\nA2\t")
    assert "project\tPRJDB00001" in blocks[0] and "biosample\tSAMD0000001" in blocks[0]
    assert "project\tPRJDB00001" in blocks[1] and "biosample\tSAMD0000009" in blocks[1]
    assert "Velvet" in blocks[0] and "SPAdes v. 4" in blocks[1] and "Velvet" not in blocks[1]
    assert text.count("Sequencing Technology\tIllumina") == 2
    assert not text.startswith("COMMON\tDBLINK") and "\tST_COMMENT\t" not in text.split("\nA1\t")[0]


def test_common_tagset_id_alone_writes_no_st_comment(tmp_path):
    common = {**COMMON, "_sequence_category": "phage", "ST_COMMENT": {"tagset_id": "Genome-Assembly-Data"}}
    tsv, fasta, cpath = _write(tmp_path, [phage("A1")], common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    assert "ST_COMMENT" not in open(ann).read()


def test_dash_drops_the_default(tmp_path):
    common = {**COMMON, "_sequence_category": "phage", "DBLINK": {"project": ["PRJDB00001"]},
              "ST_COMMENT": {"Assembly Method": "Velvet v. 1.2"},
              "SOURCE": {"host": "Examplebacter testus", "geo_loc_name": "Japan"}}
    rows = [phage("A1"), phage("A2", {("DBLINK", "project"): "-", ("ST_COMMENT", "Assembly Method"): "-",
                                      ("source", "host"): "-"})]
    tsv, fasta, cpath = _write(tmp_path, rows, common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    a1, a2 = open(ann).read().split("\nA2\t")
    assert "PRJDB00001" in a1 and "Velvet" in a1 and "Examplebacter testus" in a1
    assert "PRJDB00001" not in a2 and "ST_COMMENT" not in a2 and "host" not in a2
    assert "geo_loc_name\tJapan" in a2


def test_dash_on_a_required_qualifier_writes_it_empty(tmp_path, capsys):
    tsv, fasta, cpath = _write(tmp_path, [phage("A1", {("source", "collection_date"): "-"})])
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    assert "collection_date\t\n" in open(ann).read()
    assert "collection_date" in capsys.readouterr().err


def test_common_comment_in_common_and_entry_comment_added(tmp_path):
    common = {**COMMON, "_sequence_category": "phage", "COMMENT": {"line": ["Shared note."]}}
    rows = [phage("A1"), phage("A2", {("COMMENT", "line"): "Only for A2."})]
    tsv, fasta, cpath = _write(tmp_path, rows, common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    head, rest = open(ann).read().split("\nA1\t", 1)
    a1, a2 = rest.split("\nA2\t")
    assert "COMMENT\t\tline\tShared note." in head
    assert "COMMENT" not in a1 and "Shared note." not in a1 + a2
    assert "COMMENT\t\tline\tOnly for A2." in "A2\t" + a2


# -- SOURCE_IDENTIFIER written empty (issue #9) -------------------------------------

def _run_with(tmp_path, rows, category, **common_extra):
    common = {**COMMON, "_sequence_category": category, **common_extra}
    tsv, fasta, cpath = _write(tmp_path, rows, category, common=common)
    ann, _ = rb.run(tsv, fasta, cpath, out_dir=str(tmp_path / "out"))
    return open(ann).read()


@pytest.mark.parametrize("value", ["", None])
def test_empty_source_identifier_means_no_identifier(tmp_path, value):
    rows = [phage("V1", {("source", "organism"): "Example virus", ("source", "isolate"): "X1",
                         ("source", "mol_type"): "genomic RNA", ("source", "segment"): "1"}),
            phage("P1", {("source", "organism"): "Example phage", ("source", "isolate"): "Y2"})]
    text = _run_with(tmp_path, rows, "virus", SOURCE_IDENTIFIER=value)
    assert "ff_definition\t@@[organism]@@ RNA, segment @@[segment]@@, complete sequence\n" in text
    assert "ff_definition\t@@[organism]@@ DNA, complete genome\n" in text
    assert "isolate\tX1" in text and "isolate\tY2" in text


def test_missing_source_identifier_uses_the_category_default(tmp_path):
    text = _run_with(tmp_path, [phage("V1", {("source", "organism"): "Example virus"})], "virus")
    assert "ff_definition\t@@[organism]@@ @@[isolate]@@ DNA, complete genome\n" in text


def _seg(entry, isolate, segment):
    return phage(entry, {("DBLINK", "biosample"): "", ("source", "organism"): "Example virus",
                         ("source", "isolate"): isolate, ("source", "segment"): segment})


def test_no_identifier_still_groups_segments_by_isolate(tmp_path):
    rows = [_seg("a1", "A", "1"), _seg("a2", "A", "2"), _seg("b1", "B", "1"), _seg("b2", "B", "2")]
    common = {**COMMON, "_sequence_category": "virus", "SOURCE_IDENTIFIER": ""}
    tsv, fasta, cpath = _write(tmp_path, rows, "virus", common=common)
    samples = rb.read_samples(tsv, common)
    assert rb.check(samples, "virus", "", set(rb.parse_fasta_sequences(fasta))) == []
    dup = [_seg("a1", "A", "1"), _seg("a2", "A", "1")]
    tsv, fasta, cpath = _write(tmp_path, dup, "virus", common=common)
    errors = rb.check(rb.read_samples(tsv, common), "virus", "", set(rb.parse_fasta_sequences(fasta)))
    _one(errors, "segment 1 appears more than once")
    assert "isolate A" in errors[0]
