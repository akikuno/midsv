from pathlib import Path

import pytest

from src.midsv import io

###########################################################
# Read sam
###########################################################


def test_check_read_sam_str():
    path = str(Path("tests", "data", "subindel", "subindel_cslong.sam"))
    test = io.read_sam(path)
    test = list(test)
    answer = eval(Path("tests", "data", "read_sam", "answer.txt").read_text())
    assert test == answer


def test_check_read_sam_Path():
    path = Path("tests", "data", "subindel", "subindel_cslong.sam")
    test = io.read_sam(path)
    test = list(test)
    answer = eval(Path("tests", "data", "read_sam", "answer.txt").read_text())
    assert test == answer


def test_check_read_sam_TypeError():
    with pytest.raises(TypeError):
        assert io.read_sam(1)


def test_check_read_sam_FileNotFoundError():
    with pytest.raises(FileNotFoundError):
        assert io.read_sam("hoge")


###########################################################
# Read / Write jsonl
###########################################################


def test_read_jsonl():
    path_jsonl = Path("tests", "data", "read_jsonl", "test_midsv.jsonl")
    test = io.read_jsonl(path_jsonl)
    test = list(test)
    answer = [{"hoge": 1, "fuga": 2}, {"foo": "3", "bar": "4"}]
    assert test == answer


def test_write_jsonl(tmp_path):
    dicts = [{"hoge": 1, "fuga": 2}, {"foo": "3", "bar": "4"}]
    output_path = Path(tmp_path, "tmp.jsonl")
    io.write_jsonl(dicts, output_path)
    assert output_path.read_text() == '{"hoge": 1, "fuga": 2}\n{"foo": "3", "bar": "4"}\n'


def test_write_vcf(tmp_path):
    alignments = [
        {"QNAME": "large-deletion", "RNAME": "example", "MIDSV": "=A,=C,=N,=N,=N,=N,=N,=N,=G,=T"},
        {"QNAME": "indel_sub", "RNAME": "example", "MIDSV": "=A,=C,=G,=T,*AG,+T|+T|+T|=C,-A,-A,=G,=T"},
        {"QNAME": "inversion", "RNAME": "example", "MIDSV": "=A,=C,=G,=T,=A,=c,=g,=t,=A,=C"},
        {"QNAME": "long-ins", "RNAME": "longins", "MIDSV": "+AAAAAA|=G,=T"},
    ]
    output_path = Path(tmp_path, "variants.vcf")
    io.write_vcf(alignments, output_path, large_sv_threshold=5)
    content = output_path.read_text().strip().split("\n")
    header = [line for line in content if line.startswith("##")]
    assert header[0] == "##fileformat=VCFv4.3"
    assert header[-2:] == ["##contig=<ID=example,length=10>", "##contig=<ID=longins,length=2>"]
    expected = [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "example\t2\t.\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;TYPE=DEL;SVLEN=-6;SEQ=NNNNNN;QNAME=large-deletion;END=8",
        "example\t5\t.\tA\tATTT\t.\tPASS\tTYPE=INS;SEQ=TTT;QNAME=indel_sub",
        "example\t5\t.\tA\tG\t.\tPASS\tTYPE=SUB;QNAME=indel_sub",
        "example\t5\t.\tA\t<INV>\t.\tPASS\tSVTYPE=INV;SEQ=CGT;QNAME=inversion;END=8",
        "example\t6\t.\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;TYPE=DEL;SVLEN=-2;SEQ=AA;QNAME=indel_sub;END=8",
        "longins\t1\t.\tG\tAAAAAAG\t.\tPASS\tTYPE=INS;SEQ=AAAAAA;QNAME=long-ins",
    ]
    content = [line for line in content if not line.startswith("##")]
    assert content == expected


def _write_vcf_records(tmp_path, midsv_tags: str, qname: str = "read") -> list[tuple[str, ...]]:
    path_output = Path(tmp_path, "test.vcf")
    io.write_vcf([{"QNAME": qname, "RNAME": "ref", "MIDSV": midsv_tags}], path_output, large_sv_threshold=5)
    records = [line.split("\t") for line in path_output.read_text().splitlines() if not line.startswith("#")]
    return [(r[1], r[3], r[4], r[7]) for r in records]


@pytest.mark.parametrize(
    "midsv_tags, expected",
    [
        pytest.param("-A,-C,=G", [("1", "ACG", "G")], id="deletion_at_the_first_base"),
        pytest.param("=a,=c,=T", [("1", "ACT", "GTT")], id="inversion_at_the_first_base"),
        pytest.param("=A,+T|+T|-C,-G,=T", [("2", "CG", "TT")], id="insertion_and_deletion"),
        pytest.param("=A,+T|*CG,=T", [("1", "A", "AT"), ("2", "C", "G")], id="insertion_and_substitution"),
        pytest.param("=N,=N,=A,=N,=C,=N", [("3", "A", "<DEL>")], id="unsequenced_ends"),
        pytest.param("=A,+C|+C|+C|+C|+C|+C|=T", [("1", "A", "<INS>")], id="symbolic_insertion"),
        pytest.param("=A,=c,*gt,=a,=T", [("1", "A", "<INV>"), ("3", "G", "T")], id="mutation_in_inversion"),
        pytest.param("-A,*CT,=G", [("1", "AC", "T")], id="deletion_and_substitution_at_the_first_base"),
        pytest.param("+T|*AC,=G", [("1", "A", "TC")], id="insertion_and_substitution_at_the_first_base"),
        pytest.param("-A,+T|*CG,=G", [("1", "A", "T"), ("2", "C", "G")], id="replacement_at_the_first_base"),
        pytest.param("=A,=N,=N,+T|=C", [("1", "A", "<DEL>"), ("1", "A", "AT")], id="insertion_after_unknown_bases"),
        pytest.param("+A|*GT,=N,=N,=A", [("1", "G", "<DEL>"), ("1", "G", "AT")], id="first_event_and_unknown_bases"),
        pytest.param("+G|*AC,=c,=g,=a", [("1", "A", "<INV>"), ("1", "A", "GC")], id="first_event_and_inversion"),
        pytest.param("-A,*ct,=g,=T", [("1", "A", "<INV>"), ("1", "AC", "T")], id="first_deletion_and_inversion"),
        pytest.param("=A,=C", [], id="no_mutation"),
    ],
)
def test_write_vcf_follows_specification(tmp_path, midsv_tags, expected):
    assert [record[:3] for record in _write_vcf_records(tmp_path, midsv_tags)] == expected


def test_write_vcf_escapes_info(tmp_path):
    info = _write_vcf_records(tmp_path, "*AG", qname="read;1=a b%")[0][3]
    assert info == "TYPE=SUB;QNAME=read%3B1%3Da%20b%25"


def test_write_vcf_does_not_report_n_in_the_read_as_deletion(tmp_path):
    path_output = Path(tmp_path, "test.vcf")
    alignment = {"QNAME": "read", "RNAME": "ref", "MIDSV": "=A,=N,=C,=N,=N,=G", "QSCORE": "20,3,20,-1,-1,20"}
    io.write_vcf([alignment], path_output)
    records = [line.split("\t") for line in path_output.read_text().splitlines() if not line.startswith("#")]
    assert [(r[1], r[4]) for r in records] == [("3", "<DEL>")]
