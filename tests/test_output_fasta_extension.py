"""The FASTA written next to the .ann is <prefix>.fasta: DDBJ's registration system asks for .fasta."""
import sys

from tests.test_egapx2mss_gene_locus_tag import FASTA, TBL


def test_mss_builder_writes_fasta(monkeypatch, tmp_path):
    from ddbj_submission_tools.nuc.mss_builder.cli import main
    (tmp_path / "g.fa").write_text(">s1\nACGTACGT\n")
    monkeypatch.setattr(sys, "argv", ["mss_builder", str(tmp_path / "g.fa"), "-o", str(tmp_path / "out"), "-p", "x"])
    main()
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["x.ann", "x.fasta"]


def test_egapx2mss_writes_fasta(monkeypatch, tmp_path):
    from ddbj_submission_tools.nuc.egapx2mss.cli import main
    (tmp_path / "a.tbl").write_text(TBL)
    (tmp_path / "a.fa").write_text(FASTA)
    monkeypatch.setattr(sys, "argv", ["egapx2mss", "--tbl", str(tmp_path / "a.tbl"), "--fsa", str(tmp_path / "a.fa"),
                                      "-o", str(tmp_path / "out"), "-p", "x"])
    main()
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["x.ann", "x.fasta"]
