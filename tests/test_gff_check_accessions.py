import pytest

from ddbj_submission_tools.nuc.ddbj_gff.check_accessions import find, main


@pytest.mark.parametrize("value,kind", [
    ("rna-XM_049863084.1", "RefSeq"),
    ("cds-XP_049719041.1", "RefSeq"),
    ("NC_064819.1", "RefSeq"),
    ("gene-LOC126071616", "NCBI Gene"),
    ("ENSG00000139618", "Ensembl"),
    ("transcript:ENSMUST00000070533.4", "Ensembl"),
    ("BAA12345.1", "INSDC"),
    ("AB123456.1", "INSDC"),
    ("BDQV01000200.1", "INSDC"),
    ("P69905", "UniProt"),
    ("FBgn0000490", "FlyBase"),
    ("WBGene00000001", "WormBase"),
])
def test_finds(value, kind):
    assert kind in [k for k, _ in find(value)]


@pytest.mark.parametrize("value", [
    "chr1_gene1-mRNA2-exon3", "g1.t1", "Bra000001", "scaffold_12", "evm.TU.ctg1.5",
    "maker-ctg1-snap-gene-0.3-mRNA-1", "ANN1130", "SELENOP",
])
def test_ignores_submitter_style_ids(value):
    assert find(value) == []


def test_cli_reports_id_name_dbxref_and_exit_code(tmp_path, capsys):
    gff = tmp_path / "a.gff3"
    gff.write_text("##gff-version 3\n"
                   "chr1\tx\tgene\t1\t90\t.\t+\t.\tID=chr1_gene1;Name=LOC126071616;Dbxref=GeneID:126071616\n"
                   "chr1\tx\tmRNA\t1\t90\t.\t+\t.\tID=rna-XM_1.1;Parent=chr1_gene1;Note=XM_9.1 ok in note\n")
    assert main([str(gff)]) == 1
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split("\t") == ["file", "line", "seqid", "type", "attribute", "value", "match", "database"]
    got = {(r.split("\t")[4], r.split("\t")[6]) for r in lines[1:]}
    assert got == {("Name", "LOC126071616"), ("Dbxref", "GeneID:126071616"), ("ID", "XM_1.1")}


def test_cli_clean_file_exits_zero(tmp_path, capsys):
    gff = tmp_path / "a.gff3"
    gff.write_text("chr1\tx\tregion\t1\t90\t.\t+\t.\tID=chr1;Dbxref=taxon:9606\n"
                   "chr1\tx\tgene\t1\t90\t.\t+\t.\tID=chr1_gene1;Name=abc1\n")
    assert main([str(gff)]) == 0
    assert len(capsys.readouterr().out.splitlines()) == 1
