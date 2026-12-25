from __future__ import annotations

from itertools import groupby

from midsv.converter import ascii_to_phred
from midsv.formatter import _complement_sequence, calculate_query_interval, is_query_comparable


def is_forward_strand(flag: int) -> bool:
    """
    Determines if the read is mapped to the forward strand.

    Args:
    flag (int): The SAM flag value.

    Returns:
    bool: True if the read is mapped to the forward strand, False otherwise.
    """
    # Check if the bit 4 (0-based) is NOT set
    return not (flag & 16)


def process_inversion(current_alignment: dict[str, int | str], first_strand: bool) -> None:
    """Detect and mark inversion in the current alignment."""
    current_read_is_forward = is_forward_strand(current_alignment["FLAG"])
    if first_strand is not current_read_is_forward:
        current_alignment["MIDSV"] = current_alignment["MIDSV"].lower()


def count_query_bases(token: str) -> int:
    """Count the read bases in a MIDSV token."""
    num_insertion = token.count("+")
    has_anchor_base = token.split("|")[-1][0] not in "+-" and token.split("|")[-1] != "=N"
    return num_insertion + has_anchor_base


def trim_start(alignment: dict[str, int | str], num_query: int) -> int:
    """
    Remove `num_query` read bases from the start of an alignment on the reference.

    Return the number of removed read bases.
    """
    midsv = alignment["MIDSV"].split(",")
    num_tokens = num_trimmed = num_partial = 0
    for token in midsv:
        if num_trimmed >= num_query:
            break
        num_bases = count_query_bases(token)
        if num_trimmed + num_bases > num_query:
            # Only a part of the inserted bases is removed
            num_partial = num_query - num_trimmed
            num_trimmed = num_query
            break
        num_trimmed += num_bases
        num_tokens += 1

    _slice_alignment(alignment, num_tokens, len(midsv))
    if num_partial:
        for key in ("MIDSV", "QSCORE"):
            if key in alignment:
                first, separator, others = alignment[key].partition(",")
                alignment[key] = "|".join(first.split("|")[num_partial:]) + separator + others
    return num_trimmed


def trim_end(alignment: dict[str, int | str], num_query: int) -> int:
    """
    Remove at least `num_query` read bases from the end of an alignment on the reference.

    An insertion is removed with the following base because it has no base to be anchored.
    Return the number of removed read bases.
    """
    midsv = alignment["MIDSV"].split(",")
    num_retained = len(midsv)
    num_trimmed = 0
    while num_retained and num_trimmed < num_query:
        num_retained -= 1
        num_trimmed += count_query_bases(midsv[num_retained])
    _slice_alignment(alignment, 0, num_retained)
    return num_trimmed


def _slice_alignment(alignment: dict[str, int | str], start: int, end: int) -> None:
    for key in ("MIDSV", "QSCORE"):
        if key in alignment:
            alignment[key] = ",".join(alignment[key].split(",")[start:end])
    alignment["POS"] += start


def trim_query_overlap(
    placed_interval: tuple[int, int], interval: tuple[int, int], alignment: dict[str, int | str], is_reversed: bool
) -> tuple[int, int]:
    """
    Remove the read bases that are already placed by another alignment.

    `is_reversed` is True when the start of the alignment on the reference is the end on the read.
    Return the interval of the retained read bases.
    """
    start, end = interval
    placed_start, placed_end = placed_interval
    if placed_start <= start < placed_end:
        num_overlap = min(placed_end, end) - start
        start += trim_end(alignment, num_overlap) if is_reversed else trim_start(alignment, num_overlap)
    elif placed_start < end <= placed_end:
        num_overlap = end - placed_start
        end -= trim_start(alignment, num_overlap) if is_reversed else trim_end(alignment, num_overlap)
    return start, end


def trim_reference_overlap(
    num_overlap: int, interval: tuple[int, int], alignment: dict[str, int | str], is_reversed: bool
) -> tuple[int, int]:
    """Remove `num_overlap` reference bases from the start of an alignment, and return the retained interval."""
    start, end = interval
    midsv = alignment["MIDSV"].split(",")
    num_trimmed = sum(count_query_bases(token) for token in midsv[:num_overlap])
    _slice_alignment(alignment, num_overlap, len(midsv))
    return (start, end - num_trimmed) if is_reversed else (start + num_trimmed, end)


def remove_unanchored_insertion(alignment: dict[str, int | str]) -> int:
    """
    Remove an insertion after the last aligned base because it has no reference base to be anchored.

    Return the number of removed read bases.
    """
    midsv = alignment["MIDSV"].split(",")
    if not midsv[-1].split("|")[-1].startswith("+"):
        return 0
    _slice_alignment(alignment, 0, len(midsv) - 1)
    return midsv[-1].count("+")


def add_insertion_between_alignments(
    alignment: dict[str, int | str], read: str, read_qual: str, start: int, end: int
) -> None:
    """Add read[start:end] as an insertion before the first base of an alignment."""
    insertion = "|".join(f"+{base}" for base in read[start:end].upper())
    alignment["MIDSV"] = f"{insertion}|{alignment['MIDSV']}"
    if "QSCORE" in alignment:
        scores = "|".join(ascii_to_phred(ascii) for ascii in read_qual[start:end])
        alignment["QSCORE"] = f"{scores}|{alignment['QSCORE']}"


def merge_alignments_of_a_read(records: list[dict[str, int | str]]) -> dict[str, int | str]:
    """
    Merge split alignments of a read on a reference.

    - Each reference base corresponds to a single MIDSV token, and each read base is used only once.
    - The reference bases between alignments are described as "=N".
    - The read bases between alignments are described as an insertion. Otherwise, inserted bases at the junction
      are lost, and a read with a large insertion or duplication looks the same as a read without mutations.
      The inserted bases before an inversion are described in uppercase (e.g. "+G|=t").
    """
    query_intervals = []
    for record in records:
        start, end, length = calculate_query_interval(record)
        num_removed = remove_unanchored_insertion(record)
        if is_forward_strand(record["FLAG"]):
            query_intervals.append((start, end - num_removed, length))
        else:
            query_intervals.append((start + num_removed, end, length))

    template = records[0]
    is_forward_template = is_forward_strand(template["FLAG"])
    is_query_available = is_query_comparable(records)

    read, read_qual = template.get("READ", ""), template.get("READ_QUAL", "")
    read_length = query_intervals[0][2]
    if not is_forward_template:
        # Use the coordinates on the strand of the template
        query_intervals = [(read_length - end, read_length - start, length) for start, end, length in query_intervals]
        read, read_qual = _complement_sequence(read)[::-1], read_qual[::-1]

    is_read_available = len(read) == read_length and ("QSCORE" not in template or len(read_qual) == read_length)

    # All alignments are trimmed first, because the bases to be inserted depend on what the later alignments retain
    placed_intervals = [query_intervals[0][:2]]
    retained_records = []
    next_position = template["POS"] + len(template["MIDSV"].split(","))
    for record, (start, end, _) in zip(records[1:], query_intervals[1:]):
        interval = (start, end)
        is_reversed = is_forward_strand(record["FLAG"]) is not is_forward_template

        if is_query_available:
            for placed_interval in placed_intervals:
                if record["MIDSV"]:
                    interval = trim_query_overlap(placed_interval, interval, record, is_reversed)
        if not record["MIDSV"]:
            continue
        num_overlap = next_position - record["POS"]
        if num_overlap > 0:
            interval = trim_reference_overlap(num_overlap, interval, record, is_reversed)
        if not record["MIDSV"]:
            continue

        retained_records.append((record, record["POS"] - next_position))
        next_position = record["POS"] + len(record["MIDSV"].split(","))
        placed_intervals.append(interval)

    merged = {key: [template[key]] for key in ("MIDSV", "QSCORE") if key in template}
    for i, (record, gap) in enumerate(retained_records, 1):
        process_inversion(record, is_forward_template)

        if is_query_available and is_read_available:
            last_end = max(end for _, end in placed_intervals[:i])
            # The bases can belong to a later alignment when the order on the read differs from the reference
            insertion_end = min(
                start for j, (start, end) in enumerate(placed_intervals) if j == i or (j > i and end > last_end)
            )
            if insertion_end > last_end:
                add_insertion_between_alignments(record, read, read_qual, last_end, insertion_end)

        for key, padding in (("MIDSV", "=N"), ("QSCORE", "-1")):
            if key in merged:
                merged[key].extend([padding] * gap)
                merged[key].append(record[key])

    for key, values in merged.items():
        template[key] = ",".join(values)
    return template


def merge(alignments: list[dict[str, int | str]]) -> list[dict[str, int | str]]:
    """Merge splitted reads including large deletion or inversion.

    Args:
        alignments (list[dict[str, int | str]]): dictionarized SAM

    Returns:
        list[dict[str, int | str]]: SAM with joined splitted reads to single read
    """
    sam_sorted = sorted(alignments, key=lambda x: (x["QNAME"], x["RNAME"], x["POS"]))
    sam_groupby = groupby(sam_sorted, key=lambda x: (x["QNAME"], x["RNAME"]))
    return [merge_alignments_of_a_read(list(records)) for _, records in sam_groupby]


def pad(alignments: list[dict[str, int | str]], sqheaders: dict[str, int]) -> list[dict[str, int | str]]:
    """Padding left and right flanks as "=" in MIDSV, "-1" in QUAL

    Args:
        sam (list[dict[str, int | str]]): dictionarized SAM
        sqheaders (dict[str, int]): dictionary as {SQ:LN}

    Returns:
        list[dict[str, int | str]]: dictionarized SAM with padding as "=N" in MIDSV and CSSPLIT, and "-1" in QUAL
    """
    alignments_padding = []
    for alignment in alignments:
        ref_length = sqheaders[alignment["RNAME"]]
        left_pad = max(0, alignment["POS"] - 1)
        right_pad = max(0, ref_length - (len(alignment["MIDSV"].split(",")) + left_pad))
        left_pad_midsv, right_pad_midsv = "=N," * left_pad, ",=N" * right_pad
        left_pad_qscore, right_pad_qscore = "-1," * left_pad, ",-1" * right_pad

        alignment["MIDSV"] = left_pad_midsv + alignment["MIDSV"] + right_pad_midsv
        if "QSCORE" in alignment:
            alignment["QSCORE"] = left_pad_qscore + alignment["QSCORE"] + right_pad_qscore

        alignments_padding.append(alignment)

    return alignments_padding


def remove_different_length(
    alignments: list[dict[str, int | str]], sqheaders: dict[str, int]
) -> list[dict[str, int | str]]:
    """remove different sequence length of the reference

    Args:
        sam (list[dict[str, int | str]]): dictionarized SAM
        sqheaders (dict[str, int]): dictionary as {SQ:LN}

    Returns:
        list[dict[str, int | str]]: filtered SAM by different sequence length of the reference
    """
    alignments_filtered = []
    for alignment in alignments:
        ref_length = sqheaders[alignment["RNAME"]]
        if len(alignment["MIDSV"].split(",")) != ref_length:
            continue
        alignments_filtered.append(alignment)
    return alignments_filtered


def select(alignments: list[dict[str, int | str]], keep: list[str] = None) -> list[dict[str, int | str]]:
    """Select QNAME, RNAME, MIDSV, CSSPLIT and QSCORE

    Args:
        alignments (list[dict[str, int | str]]): dictionarized SAM
        keep (list(str), optional): Subset of ['FLAG', 'POS', 'SEQ', 'QUAL', 'CIGAR', 'CSTAG'] to keep. Defaults to None.
    Returns:
        list[dict[str, int | str]]: dictionarized SAM of QNAME, RNAME, MIDSV, CSSPLIT and QSCORE
    """
    keep = set(keep) if keep else set()
    keys_to_delete = {"FLAG", "POS", "SEQ", "QUAL", "CIGAR", "CSTAG"} - keep
    selected = []
    for record in alignments:
        for key in keys_to_delete:
            record.pop(key)
        record.pop("READ", None)
        record.pop("READ_QUAL", None)
        selected.append(record)
    return selected


###############################################################################
# main
###############################################################################


def polish(
    alignments: list[dict[str, int | str]], sqheaders: dict[str, int], keep: list[str] = None
) -> list[dict[str, int | str]]:
    """Polish SAM by merging splitted reads, padding, removing different length, and selecting fields
    Args:
        alignments (list[dict[str, int | str]]): dictionarized SAM
        sqheaders (dict[str, int]): dictionary as {SQ:LN}
        keep (list(str), optional): Subset of ['FLAG', 'POS', 'SEQ', 'QUAL', 'CIGAR', 'CSTAG'] to keep. Defaults to None.

    Returns:
        list[dict[str, int | str]]: polished SAM
    """
    alignments_polished = merge(alignments)
    alignments_polished = pad(alignments_polished, sqheaders)
    alignments_polished = remove_different_length(alignments_polished, sqheaders)
    for alignment in alignments_polished:
        # "=Z" is N in the read, which is distinguished from the reference bases without read bases until here
        alignment["MIDSV"] = alignment["MIDSV"].replace("=Z", "=N").replace("=z", "=n")
    return select(alignments_polished, keep)
