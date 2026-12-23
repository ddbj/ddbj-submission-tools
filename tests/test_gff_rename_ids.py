from ddbj_submission_tools.nuc.ddbj_gff import parse
from ddbj_submission_tools.nuc.ddbj_gff.rename_ids import main

H = "##gff-version 3\n"
# Gene predictor: minus-strand gene with two mRNAs; CDS rows share one ID (RefSeq style).
PRED = H + "\n".join("\t".join(r) for r in [
    ["chr1", "pred", "gene", "500", "900", ".", "-", ".", "ID=gene-SELENOP;Name=SELENOP"],
    ["chr1", "pred", "mRNA", "500", "900", ".", "-", ".", "ID=rna-XM_1.1;Parent=gene-SELENOP"],
    ["chr1", "pred", "exon", "500", "600", ".", "-", ".", "ID=exon-XM_1.1-2;Parent=rna-XM_1.1"],
    ["chr1", "pred", "exon", "800", "900", ".", "-", ".", "ID=exon-XM_1.1-1;Parent=rna-XM_1.1"],
    ["chr1", "pred", "CDS", "550", "600", ".", "-", "0", "ID=cds-XP_1.1;Parent=rna-XM_1.1"],
    ["chr1", "pred", "CDS", "800", "850", ".", "-", "0", "ID=cds-XP_1.1;Parent=rna-XM_1.1"],
    ["chr1", "pred", "mRNA", "500", "850", ".", "-", ".", "ID=rna-XM_2.1;Parent=gene-SELENOP"],
    ["chr1", "pred", "exon", "500", "850", ".", "-", ".", "Parent=rna-XM_2.1"],
    ["chr1", "pred", "CDS", "550", "600", ".", "-", "0", "Parent=rna-XM_2.1"],
    ["chr1", "pred", "CDS", "800", "850", ".", "-", "0", "Parent=rna-XM_2.1"],
    ["chr2", "pred", "gene", "10", "90", ".", "+", ".", "ID=gene1"],
    ["chr2", "pred", "mRNA", "10", "90", ".", "+", ".", "ID=gene1.t1;Parent=gene1"],
    ["chr2", "pred", "CDS", "10", "90", ".", "+", "0", "ID=gene1.t1.cds;Parent=gene1.t1"],
]) + "\n"
# tRNAscan-like: same "gene1" ID as the predictor on another file; one gene left of chr1's.
TRNA = H + "\n".join("\t".join(r) for r in [
    ["chr1", "trna", "gene", "100", "172", ".", "+", ".", "ID=gene1"],
    ["chr1", "trna", "tRNA", "100", "172", ".", "+", ".", "ID=tRNA1;Parent=gene1"],
    ["chr1", "barrnap", "rRNA", "2000", "3500", ".", "+", ".", "ID=rrn1;Name=16S_rRNA"],
]) + "\n"


def run(tmp_path, *texts):
    paths = []
    for i, t in enumerate(texts):
        p = tmp_path / f"in{i}.gff3"
        p.write_text(t)
        paths.append(str(p))
    out, mp = tmp_path / "out.gff3", tmp_path / "map.tsv"
    assert main(["--gff", *paths, "--out", str(out), "--map", str(mp)]) == 0
    return out.read_text(), mp.read_text()


def ids(text):
    return [dict(kv.split("=", 1) for kv in line.split("\t")[8].split(";")).get("ID")
            for line in text.splitlines() if line and not line.startswith("#")]


def test_genes_numbered_per_seqid_across_files_in_coordinate_order(tmp_path):
    out, _ = run(tmp_path, PRED, TRNA)
    doc = parse(out)
    genes = [(f.spans[0].seqid, f.spans[0].start, f.id) for f in doc.features if f.type == "gene"]
    assert genes == [("chr1", 100, "chr1_gene1"), ("chr1", 500, "chr1_gene2"), ("chr2", 10, "chr2_gene1")]


def test_hierarchy_and_parents(tmp_path):
    doc = parse(run(tmp_path, PRED, TRNA)[0])
    idx = doc.feature_index
    assert idx["chr1_gene1-tRNA1"].parents[0].id == "chr1_gene1"
    assert idx["chr1_gene2-mRNA1"].parents[0].id == "chr1_gene2"
    assert idx["chr2_gene1-mRNA1-CDS1"].parents[0].id == "chr2_gene1-mRNA1"
    assert not doc.diagnostics or all(d.code != "dangling-parent" for d in doc.diagnostics)


def test_children_in_transcription_order(tmp_path):
    doc = parse(run(tmp_path, PRED)[0])
    idx = doc.feature_index
    # minus strand: the mRNA reaching further 5' (end 900) is mRNA1; exon at 800..900 is exon1
    assert idx["chr1_gene1-mRNA1"].spans[0].end == 900
    assert idx["chr1_gene1-mRNA1-exon1"].spans[0].start == 800
    assert idx["chr1_gene1-mRNA1-exon2"].spans[0].start == 500


def test_cds_rows_of_one_mrna_share_one_id(tmp_path):
    out, _ = run(tmp_path, PRED)
    cds = [i for i, line in zip(ids(out), [l for l in out.splitlines() if l and l[0] != "#"])
           if "\tCDS\t" in line]
    # the mRNA with ID-less CDS rows gets one ID too
    assert cds == ["chr1_gene1-mRNA1-CDS1"] * 2 + ["chr1_gene1-mRNA2-CDS1"] * 2 + ["chr2_gene1-mRNA1-CDS1"]
    assert len(parse(out).feature_index["chr1_gene1-mRNA2-CDS1"].spans) == 2


def test_parentless_non_gene_numbered_by_type(tmp_path):
    out, _ = run(tmp_path, TRNA)
    assert "chr1_rRNA1" in ids(out)
    assert "Name=16S_rRNA" in out  # other attributes untouched


def test_no_old_ids_left(tmp_path):
    out, _ = run(tmp_path, PRED, TRNA)
    assert "XM_" not in out and "XP_" not in out and "gene-SELENOP;" not in out


def test_map_table(tmp_path):
    _, mp = run(tmp_path, PRED, TRNA)
    rows = [line.split("\t") for line in mp.splitlines()]
    assert rows[0] == ["new_id", "old_id", "file", "type", "seqid", "start", "end"]
    by_old = {(r[1], r[2].rsplit("/", 1)[-1]): r for r in rows[1:]}
    assert by_old[("rna-XM_1.1", "in0.gff3")][0] == "chr1_gene2-mRNA1"
    assert by_old[("gene1", "in0.gff3")][0] == "chr2_gene1"
    assert by_old[("gene1", "in1.gff3")][0] == "chr1_gene1"
    assert by_old[("cds-XP_1.1", "in0.gff3")][4:] == ["chr1", "550", "850"]
