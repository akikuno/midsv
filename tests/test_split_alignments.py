"""
Merge split alignments whose correct answers are known.

The alignments are built from the coordinates without an aligner.
Each read is compared with the sequence restored from the MIDSV.
"""

from __future__ import annotations

import random

import pytest

from src import midsv

RNG = random.Random(0)
REFERENCE = "".join(RNG.choices("ACGT", k=1000))
INSERT = "".join(RNG.choices("ACGT", k=120))


def revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def make_sam_record(
    read: str,
    reference: str,
    ref_start: int,
    query_start: int,
    length: int,
    strand: str,
    flag: int = 0,
    clip: str = "S",
) -> list[str]:
    """Align read[query_start:query_start + length] to reference[ref_start:ref_start + length] without indels."""
    left, right = query_start, len(read) - query_start - length
    sequence = read
    if strand == "-":
        flag += 16
        left, right = right, left
        sequence = revcomp(read)
    aligned = sequence[left : left + length]
    assert aligned == reference[ref_start : ref_start + length]
    cigar = (f"{left}{clip}" if left else "") + f"{length}M" + (f"{right}{clip}" if right else "")
    if clip == "H":
        sequence = aligned
    qual = "".join(chr(33 + i % 40) for i in range(len(read)))
    if strand == "-":
        qual = qual[::-1]
    if clip == "H":
        qual = qual[left : left + length]
    fields = ["read", flag, "ref", ref_start + 1, 60, cigar, "*", 0, 0, sequence, qual, f"cs:Z:={aligned}"]
    return [str(field) for field in fields]


def transform(tmp_path, records: list[list[str]], reference: str, qscore: bool = True) -> dict[str, str]:
    path_sam = tmp_path / "test.sam"
    header = [["@SQ", "SN:ref", f"LN:{len(reference)}"]]
    path_sam.write_text("\n".join("\t".join(record) for record in header + records) + "\n")
    results = midsv.transform(path_sam, qscore=qscore)
    assert len(results) == 1
    return results[0]


def restore_read(tags: str) -> str:
    """Restore the sequence of a read without small mutations in the inversion."""
    sequence, inverted = [], []
    for token in tags.split(","):
        if token[-1].islower():
            sequence.append("".join(base[1:] for base in token.split("|")[:-1]))
            inverted.append(token[-1])
            continue
        sequence.append(revcomp("".join(inverted).upper()))
        inverted = []
        if token == "=N":
            continue
        sequence.append("".join(base[1:] for base in token.split("|") if base[0] in "+="))
    return "".join(sequence) + revcomp("".join(inverted).upper())


def flip(read: str, alignments: list[tuple[int, int, int, str]]) -> tuple[str, list[tuple[int, int, int, str]]]:
    """Sequence the opposite strand of the same molecule."""
    flipped = [(r, len(read) - q - n, n, "-" if strand == "+" else "+") for r, q, n, strand in alignments]
    return revcomp(read), flipped


def make_deletion(homology: int):
    reference = REFERENCE[:700] + REFERENCE[300 : 300 + homology] + REFERENCE[700 + homology :]
    read = reference[:300] + reference[700:]
    return reference, read, [(0, 0, 300 + homology, "+"), (700, 300, 300, "+")]


def make_inversion(homology: int):
    end = 700 - homology
    reference = REFERENCE[:end] + revcomp(REFERENCE[300 : 300 + homology]) + REFERENCE[700:]
    read = reference[:300] + revcomp(reference[300:700]) + reference[700:]
    return (
        reference,
        read,
        [(0, 0, 300 + homology, "+"), (300, 300, 400, "-"), (end, end, 300 + homology, "+")],
    )


def make_insertion_before_inversion(_: int):
    read = REFERENCE[:300] + INSERT + revcomp(REFERENCE[300:700]) + REFERENCE[700:]
    return REFERENCE, read, [(0, 0, 300, "+"), (300, 420, 400, "-"), (700, 820, 300, "+")]


def make_insertion(_: int):
    read = REFERENCE[:500] + INSERT + REFERENCE[500:]
    return REFERENCE, read, [(0, 0, 500, "+"), (500, 620, 500, "+")]


def make_deletion_with_insertion(_: int):
    read = REFERENCE[:300] + "ACG" + REFERENCE[700:]
    return REFERENCE, read, [(0, 0, 300, "+"), (700, 303, 300, "+")]


def make_duplication(_: int):
    read = REFERENCE[:500] + REFERENCE[400:]
    return REFERENCE, read, [(0, 0, 500, "+"), (400, 500, 600, "+")]


@pytest.mark.parametrize("clip", ["S", "H"])
@pytest.mark.parametrize("is_flipped", [False, True])
@pytest.mark.parametrize(
    "make_case, homology",
    [(make_deletion, k) for k in (0, 1, 8, 20)]
    + [(make_inversion, k) for k in (0, 1, 8, 20)]
    + [(make_insertion, 0), (make_duplication, 0), (make_deletion_with_insertion, 0)]
    + [(make_insertion_before_inversion, 0)],
)
def test_split_alignments_restore_the_read(tmp_path, make_case, homology, is_flipped, clip):
    reference, read, alignments = make_case(homology)
    expected = read
    if is_flipped:
        read, alignments = flip(read, alignments)
    records = [
        make_sam_record(read, reference, *alignment, flag=0 if i == 0 else 2048, clip="S" if i == 0 else clip)
        for i, alignment in enumerate(alignments)
    ]
    result = transform(tmp_path, records, reference)

    tags = result["MIDSV"].split(",")
    scores = result["QSCORE"].split(",")
    assert len(tags) == len(scores) == len(reference)
    assert [tag.count("|") for tag in tags] == [score.count("|") for score in scores]
    assert restore_read(result["MIDSV"]) == expected


def test_inverted_region_is_lowercase(tmp_path):
    reference, read, alignments = make_inversion(8)
    records = [make_sam_record(read, reference, *alignment) for alignment in alignments]
    tags = transform(tmp_path, records, reference)["MIDSV"].split(",")
    inverted = [i for i, tag in enumerate(tags) if tag[1].islower()]
    # The homologous bases at both ends of the inversion have the same sequence on either strand
    assert inverted == list(range(308, 692))


def test_deleted_region_is_unknown(tmp_path):
    reference, read, alignments = make_deletion(8)
    records = [make_sam_record(read, reference, *alignment) for alignment in alignments]
    tags = transform(tmp_path, records, reference)["MIDSV"].split(",")
    assert [i for i, tag in enumerate(tags) if tag == "=N"] == list(range(308, 708))


@pytest.mark.parametrize("qscore", [True, False])
def test_accidental_match_at_junction_is_not_trimmed(tmp_path, qscore):
    """The bases at the junction match, but the alignments share no read base."""
    reference = "ACGTACGTAC" + "G" * 10 + "CTTTTTTTTT"
    read = "ACGTACGTAC" + "CTTTTTTTTT"
    records = [make_sam_record(read, reference, 0, 0, 10, "+"), make_sam_record(read, reference, 20, 10, 10, "+")]
    tags = transform(tmp_path, records, reference, qscore=qscore)["MIDSV"].split(",")
    assert tags[20:] == ["=C"] + ["=T"] * 9


def test_secondary_alignment_is_not_merged(tmp_path):
    read = REFERENCE[:400]
    reference = read + REFERENCE[400:600] + read
    records = [
        make_sam_record(read, reference, 0, 0, 400, "+"),
        make_sam_record(read, reference, 600, 0, 400, "+", flag=256),
    ]
    tags = transform(tmp_path, records, reference)["MIDSV"].split(",")
    assert set(tags[400:]) == {"=N"}


def test_alignments_on_different_references_are_not_merged(tmp_path):
    path_sam = tmp_path / "test.sam"
    lines = [
        "@SQ\tLN:10\tSN:ref1",
        "@SQ\tSN:ref2\tLN:12",
        "read\t0\tref1\t1\t60\t5M5S\t*\t0\t0\tACGTACCCCC\t0123456789\tcs:Z:=ACGTA",
        "read\t2048\tref2\t6\t60\t5S5M\t*\t0\t0\tACGTACCCCC\t0123456789\tcs:Z:=CCCCC",
    ]
    path_sam.write_text("\n".join(lines) + "\n")
    results = midsv.transform(path_sam)
    assert [(x["RNAME"], x["MIDSV"]) for x in results] == [
        ("ref1", "=A,=C,=G,=T,=A" + ",=N" * 5),
        ("ref2", "=N," * 5 + "=C,=C,=C,=C,=C" + ",=N" * 2),
    ]


def test_duplication_with_mutation(tmp_path):
    """The two copies differ, but they are different parts of the read."""
    copy = REFERENCE[400:500]
    base = "A" if copy[50] != "A" else "C"
    read = REFERENCE[:450] + base + REFERENCE[451:500] + REFERENCE[400:]
    records = [
        ["read", "0", "ref", "1", "60", "500M600S", "*", "0", "0", read, "*"],
        make_sam_record(read, REFERENCE, 400, 500, 600, "+", flag=2048),
    ]
    records[0].append(f"cs:Z:={REFERENCE[:450]}*{copy[50].lower()}{base.lower()}={REFERENCE[451:500]}")
    tags = transform(tmp_path, records, REFERENCE, qscore=False)["MIDSV"].split(",")
    assert tags[450] == f"*{copy[50]}{base}"
    assert tags[500].count("+") == 100


def test_split_alignments_without_quality(tmp_path):
    reference, read, alignments = make_insertion(0)
    records = [make_sam_record(read, reference, *alignment) for alignment in alignments]
    for record in records:
        record[10] = "*"
    assert restore_read(transform(tmp_path, records, reference, qscore=False)["MIDSV"]) == read


def test_order_on_the_read_differs_from_the_reference(tmp_path):
    """The bases of a later alignment must not be described as an insertion."""
    read = REFERENCE[:300] + REFERENCE[600:1000] + REFERENCE[300:600]
    records = [
        make_sam_record(read, REFERENCE, 0, 0, 300, "+"),
        make_sam_record(read, REFERENCE, 300, 700, 300, "+"),
        make_sam_record(read, REFERENCE, 600, 300, 400, "+"),
    ]
    tags = transform(tmp_path, records, REFERENCE)["MIDSV"].split(",")
    assert tags == [f"={base}" for base in REFERENCE]


def _transform_lines(tmp_path, reference_length: int, lines: list[str], qscore: bool = True) -> list[dict[str, str]]:
    path_sam = tmp_path / "test.sam"
    path_sam.write_text("\n".join([f"@SQ\tSN:ref\tLN:{reference_length}", *lines]) + "\n")
    return midsv.transform(path_sam, qscore=qscore)


def test_insertion_at_the_end_of_split_alignment(tmp_path):
    lines = [
        "read\t0\tref\t1\t60\t3M1I3S\t*\t0\t0\tACGTTCA\tABCDEFG\tcs:Z:=ACG+t",
        "read\t2048\tref\t4\t60\t4H3M\t*\t0\t0\tTCA\tEFG\tcs:Z:=TCA",
    ]
    [result] = _transform_lines(tmp_path, 6, lines)
    assert result["MIDSV"] == "=A,=C,=G,+T|=T,=C,=A"
    assert result["QSCORE"] == "32,33,34,35|36,37,38"


def test_quality_after_clips_and_n_in_the_read(tmp_path):
    lines = ["read\t0\tref\t1\t60\t2H1S3M\t*\t0\t0\tTANG\t!ABC\tcs:Z:=ANG"]
    [result] = _transform_lines(tmp_path, 3, lines)
    assert (result["MIDSV"], result["QSCORE"]) == ("=A,=N,=G", "32,33,34")


def test_read_names_are_not_changed_and_secondary_without_cs_is_ignored(tmp_path):
    lines = [f"{name}\t0\tref\t1\t60\t3M\t*\t0\t0\tACG\tABC\tcs:Z:=ACG" for name in ("q,1", "q_1")]
    lines.append("q_1\t256\tref\t1\t60\t3M\t*\t0\t0\tACG\t*")
    assert {result["QNAME"] for result in _transform_lines(tmp_path, 3, lines)} == {"q,1", "q_1"}


@pytest.mark.parametrize("cigar", ["4M2I", "4=2I"])
def test_insertion_at_the_end_of_alignment_does_not_discard_the_read(tmp_path, cigar):
    path_sam = tmp_path / "test.sam"
    path_sam.write_text(f"@SQ\tSN:ref\tLN:4\nread\t0\tref\t1\t60\t{cigar}\t*\t0\t0\tACGTCC\t012345\tcs:Z:=ACGT+cc\n")
    results = midsv.transform(path_sam, qscore=True)
    assert results == [{"QNAME": "read", "RNAME": "ref", "MIDSV": "=A,=C,=G,=T", "QSCORE": "15,16,17,18"}]


def test_alignment_without_retained_bases_is_ignored(tmp_path):
    """All read bases of the second alignment are placed by the first one, which it overlaps on the reference."""
    reference = REFERENCE[:500] + revcomp(REFERENCE[300:500]) + REFERENCE[700:]
    read = reference[:600] + INSERT[:20]
    records = [
        make_sam_record(read, reference, 0, 0, 600, "+"),
        make_sam_record(read, reference, 500, 300, 200, "-", flag=2048),
    ]
    tags = transform(tmp_path, records, reference)["MIDSV"].split(",")
    assert tags == [f"={base}" for base in reference[:600]] + ["=N"] * 400


@pytest.mark.parametrize("starts", [((0, 990), (5, 995)), ((5, 995), (0, 990)), ((0, 1000), (0, 1000))])
def test_two_molecules_in_a_read_are_not_a_duplication(tmp_path, starts):
    """A concatemer is described as a single molecule, not as a large insertion."""
    read = REFERENCE + REFERENCE
    (start1, end1), (start2, end2) = starts
    records = [
        make_sam_record(read, REFERENCE, start1, start1, end1 - start1, "+"),
        make_sam_record(read, REFERENCE, start2, 1000 + start2, end2 - start2, "+", flag=2048),
    ]
    tags = transform(tmp_path, records, REFERENCE)["MIDSV"].split(",")
    assert not any("+" in tag for tag in tags)
    assert sum(tag != "=N" for tag in tags) == max(end1 - start1, end2 - start2)


def test_alignment_within_another_on_the_read_is_ignored(tmp_path):
    """The second alignment uses the same read bases as the third one."""
    first, repeat, spacer = REFERENCE[:100], REFERENCE[100:200], REFERENCE[200:300]
    middle, last = REFERENCE[300:550], REFERENCE[650:]
    reference = first + repeat + spacer + middle + repeat + last
    read = first + middle + repeat + last
    records = [
        make_sam_record(read, reference, 0, 0, 100, "+"),
        make_sam_record(read, reference, 100, 350, 100, "+", flag=2048),
        make_sam_record(read, reference, 300, 100, 700, "+", flag=2048),
    ]
    tags = transform(tmp_path, records, reference)["MIDSV"].split(",")
    assert tags == [f"={b}" for b in first] + ["=N"] * 200 + [f"={b}" for b in reference[300:]]


def test_alignment_of_the_whole_read_has_no_clips(tmp_path):
    reference = REFERENCE[:500] + revcomp(REFERENCE[300:500]) + REFERENCE[700:]
    read = reference[:600]
    records = [
        make_sam_record(read, reference, 0, 0, 600, "+"),
        make_sam_record(read, reference, 500, 300, 200, "-", flag=2048),
    ]
    tags = transform(tmp_path, records, reference)["MIDSV"].split(",")
    assert tags == [f"={base}" for base in reference[:600]] + ["=N"] * 400


@pytest.mark.parametrize("is_flipped", [False, True])
@pytest.mark.parametrize("start, end", [(60, 940), (400, 940), (60, 600), (300, 600)])
def test_duplication_close_to_the_end_of_the_reference(tmp_path, start, end, is_flipped):
    """The copies overlap mostly on the reference, but the read is not a concatemer."""
    read = REFERENCE[:end] + REFERENCE[start:]
    alignments = [(0, 0, end, "+"), (start, end, 1000 - start, "+")]
    if is_flipped:
        read, alignments = flip(read, alignments)
    records = [
        make_sam_record(read, REFERENCE, *alignment, flag=2048 if i else 0) for i, alignment in enumerate(alignments)
    ]
    tags = transform(tmp_path, records, REFERENCE)["MIDSV"].split(",")
    assert max(tag.count("+") for tag in tags) == end - start


@pytest.mark.parametrize("is_flipped", [False, True])
@pytest.mark.parametrize("length", [520, 530, 531, 540])
def test_insertion_is_retained_when_later_alignments_overlap(tmp_path, length, is_flipped):
    """The second copy of a duplication is aligned as two overlapping alignments without its first 200 bases."""
    read = REFERENCE[:900] + REFERENCE[200:]
    alignments = [(0, 0, 900, "+"), (400, 1100, length, "+"), (850, 1550, 150, "+")]
    if is_flipped:
        read, alignments = flip(read, alignments)
    records = [
        make_sam_record(read, REFERENCE, *alignment, flag=2048 if i else 0) for i, alignment in enumerate(alignments)
    ]
    tags = transform(tmp_path, records, REFERENCE)["MIDSV"].split(",")
    assert max(tag.count("+") for tag in tags) == 700
    restored = "".join(token[1:] for tag in tags for token in tag.split("|"))
    assert restored in (read, revcomp(read))
