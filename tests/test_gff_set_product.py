from ddbj_submission_tools.nuc.ddbj_gff import parse
from ddbj_submission_tools.nuc.ddbj_gff.set_product import main

GFF = "##gff-version 3\n" + "\n".join("\t".join(r) for r in [
    ["c1", "x", "gene", "1", "900", ".", "+", ".", "ID=g1"],
    ["c1", "x", "mRNA", "1", "900", ".", "+", ".", "ID=g1.t1;Parent=g1;product=transcript variant X1"],
    ["c1", "x", "CDS", "1", "300", ".", "+", "0", "ID=g1.t1.cds;Parent=g1.t1"],
    ["c1", "x", "CDS", "601", "900", ".", "+", "0", "ID=g1.t1.cds;Parent=g1.t1"],
    ["c1", "x", "mRNA", "1", "900", ".", "+", ".", "ID=g1.t2;Parent=g1"],
    ["c1", "x", "CDS", "1", "900", ".", "+", "0", "Parent=g1.t2"],
    ["c1", "x", "gene", "1000", "1072", ".", "+", ".", "ID=g2"],
    ["c1", "x", "tRNA", "1000", "1072", ".", "+", ".", "ID=g2.r;Parent=g2"],
    ["c1", "x", "rRNA", "2000", "3500", ".", "+", ".", "ID=rrn1"],
]) + "\n"


def run(tmp_path, table, capsys=None):
    g, t, o = tmp_path / "in.gff3", tmp_path / "p.tsv", tmp_path / "out.gff3"
    g.write_text(GFF)
    t.write_text(table)
    rc = main(["--gff", str(g), "--table", str(t), "--out", str(o)])
    return rc, parse(o.read_text())


def products(doc, ftype):
    return [(f.id, f.parents[0].id if f.parents else None, f.product)
            for f in doc.features if f.type == ftype]


def test_gene_id_sets_every_cds_below(tmp_path):
    _, doc = run(tmp_path, "g1\tactin\n")
    assert [p for *_, p in products(doc, "CDS")] == ["actin", "actin"]


def test_more_specific_key_wins(tmp_path):
    _, doc = run(tmp_path, "g1.t1.cds\tbeta-actin\ng1\tactin\ng1.t2\tgamma-actin\n")
    assert [(par, p) for _, par, p in products(doc, "CDS")] == [("g1.t1", "beta-actin"), ("g1.t2", "gamma-actin")]


def test_product_goes_on_cds_not_mrna(tmp_path):
    _, doc = run(tmp_path, "g1.t1\tactin\n")
    assert doc.feature_index["g1.t1"].product == "transcript variant X1"  # untouched
    assert doc.feature_index["g1.t1.cds"].product == "actin"


def test_multi_row_cds_gets_product_on_every_row(tmp_path):
    g, t, o = tmp_path / "in.gff3", tmp_path / "p.tsv", tmp_path / "out.gff3"
    g.write_text(GFF)
    t.write_text("g1.t1.cds\tactin\n")
    main(["--gff", str(g), "--table", str(t), "--out", str(o)])
    rows = [line for line in o.read_text().splitlines() if "ID=g1.t1.cds" in line]
    assert len(rows) == 2 and all("product=actin" in r for r in rows)


def test_noncoding_gets_product_on_the_rna(tmp_path):
    _, doc = run(tmp_path, "g2\ttRNA-Ala\nrrn1\t16S ribosomal RNA\n")
    assert doc.feature_index["g2.r"].product == "tRNA-Ala"
    assert doc.feature_index["g2"].product is None
    assert doc.feature_index["rrn1"].product == "16S ribosomal RNA"


def test_unknown_id_warns_and_exits_1(tmp_path, capsys):
    rc, doc = run(tmp_path, "g1\tactin\nnosuch\tkinase\n")
    assert rc == 1
    assert "nosuch" in capsys.readouterr().err
    assert doc.feature_index["g1.t1.cds"].product == "actin"


def test_non_ascii_product_is_skipped_with_message(tmp_path, capsys):
    rc, doc = run(tmp_path, "g1\tβ-actin\ng2\ttRNA-Ala\n")
    assert rc == 1
    assert "non-ascii" in capsys.readouterr().err
    assert doc.feature_index["g1.t1.cds"].product is None
    assert doc.feature_index["g2.r"].product == "tRNA-Ala"
